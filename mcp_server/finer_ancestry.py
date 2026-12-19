"""`lineage().finer_ancestry` (specs/finer-ancestry/spec.md): which of 13 groups of
1000 Genomes reference samples a genome is closest to, or an honest refusal.

Pure Python and sqlite3 — no numpy, and nothing from `build_finer_ancestry.py` (which
imports the study, which imports numpy). The panel is `data/finer_ancestry.db`, built
offline by `build_finer_ancestry.py`; until it is seeded the section reports
`available: false`.

Every number a user sees is read from that db (`meta`, `group_accuracy`,
`reference_gap_test`); the only hand-written constants are the thresholds on the spec's
allow-list, the display precisions, the 13 group labels and the 26 verbatim 1000 Genomes
sampling descriptions. `classify()` is the one classification rule: the runtime calls it
for one genome and `finer_ancestry_study.shipped_rule` calls it per held-out sample, so
the accuracy quoted here cannot drift from the accuracy measured.
"""

from __future__ import annotations

import json
import logging
import math
import os
import re
import sqlite3
import time

from collections.abc import Mapping, Sequence
from typing import Literal, NotRequired, TypedDict, TypeGuard, Unpack

from pydantic import BaseModel

from . import config
from .coverage import build_callable_lookup, chrom_key, coverage_source

_log = logging.getLogger("genoscope.finer_ancestry")
_DIPLOID_GT = re.compile(r"[01][/|][01]")

SCHEMA_VERSION = 1

# Thresholds (spec section 5 "Rules" allow-list; every other number comes from the db).
GROUP_THRESHOLD = 0.60          # D4: below this the section reports it cannot place the genome
MIN_USABLE_FRACTION = 0.80      # D16: provisional, from a random-dropout curve
EPS = 1e-9
MIX_TOPN = 6                    # pairs are searched among the 6 best single populations
MAX_BIND_VARS = 900             # sqlite bound-variable budget per chunked lookup
MAX_AUTOSOMES = 22
MS_PER_SECOND = 1000
# Display precisions (named so the static check of spec section 5 rule (iii) passes).
DISPLAY_PLACES = 3
MIXTURE_PLACES = 5
FRACTION_PLACES = 4
FIGURE_SCALE = 10
TOP_N_POPULATIONS = 3
PERCENT = 100

AMERICAS_GROUP = "CLM+MXL+PEL+PUR"

# `meta` (spec section 4): every key is required, and the reader says which one is missing
# rather than rendering a sentence with a hole in it. The type map is also how the builder's
# text values are read back.
META_INT_KEYS = frozenset({
    "schema_version", "n_markers", "n_reference_samples", "mix_topn", "study_n_folds",
    "main_n", "overall_n_placed", "overall_n_flagged", "overall_n_flagged_reported",
    "overall_n_not_placed", "overall_n_correct_placed"})
META_FLOAT_KEYS = frozenset({
    "temper", "group_threshold", "admix_margin_threshold", "min_usable_fraction",
    "maf_min", "r2_max", "overall_accuracy", "overall_ci_lo", "overall_ci_hi",
    "overall_top1_placed", "overall_ci_placed_lo", "overall_ci_placed_hi",
    "admix_xcont_backcross_min", "admix_xcont_backcross_max",
    "admix_within_backcross_median", "admix_within_backcross_min",
    "admix_within_backcross_max"})
META_JSON_KEYS = frozenset({"source_urls", "clustered_dropout"})
META_STR_KEYS = frozenset({
    "release", "assembly", "build_date", "chroms", "partition", "ld_regions_excluded",
    "ld_effect", "ld_regions_reason", "results_sha256"})
REQUIRED_META_KEYS = (META_INT_KEYS | META_FLOAT_KEYS | META_JSON_KEYS | META_STR_KEYS)

# The 26 phase 3 population codes with the project's own sampling description, verbatim,
# transcribed once from
#   https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/README_populations.md
# cross-checked against
#   https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/20131219.populations.tsv
# The README is the source; CHS is taken from the phase 3 .tsv ("Southern Han Chinese,
# China") because the README's third column there is the short form "Han Chinese South",
# not a sampling description. Where the two differ elsewhere the README is used: the .tsv
# spells Beijing "Bejing", drops "(CEPH)" from CEU, writes "Toscani in Italy" for
# "Toscani in Italia", and omits the space in "Houston,TX" and "Lahore,Pakistan".
POPULATION_DESCRIPTIONS = {
    "ACB": "African Caribbean in Barbados",
    "ASW": "African Ancestry in Southwest US",
    "BEB": "Bengali in Bangladesh",
    "CDX": "Chinese Dai in Xishuangbanna, China",
    "CEU": "Utah residents (CEPH) with Northern and Western European ancestry",
    "CHB": "Han Chinese in Beijing, China",
    "CHS": "Southern Han Chinese, China",
    "CLM": "Colombian in Medellin, Colombia",
    "ESN": "Esan in Nigeria",
    "FIN": "Finnish in Finland",
    "GBR": "British in England and Scotland",
    "GIH": "Gujarati Indian in Houston, TX",
    "GWD": "Gambian in Western Division, The Gambia",
    "IBS": "Iberian populations in Spain",
    "ITU": "Indian Telugu in the UK",
    "JPT": "Japanese in Tokyo, Japan",
    "KHV": "Kinh in Ho Chi Minh City, Vietnam",
    "LWK": "Luhya in Webuye, Kenya",
    "MSL": "Mende in Sierra Leone",
    "MXL": "Mexican Ancestry in Los Angeles, California",
    "PEL": "Peruvian in Lima, Peru",
    "PJL": "Punjabi in Lahore, Pakistan",
    "PUR": "Puerto Rican in Puerto Rico",
    "STU": "Sri Lankan Tamil in the UK",
    "TSI": "Toscani in Italia",
    "YRI": "Yoruba in Ibadan, Nigeria",
}

# The "from-phrase": what follows "the 1000 Genomes reference samples from" in sentence
# 7.1(a). No bare demonym outside a parenthetical that reproduces the project's own
# sampling description (spec section 4).
GROUP_LABELS = {
    "ACB+ASW+ESN+YRI": "Nigeria (Yoruba and Esan people), Barbados and the southwestern "
                       "United States (people of African ancestry)",
    "BEB+GIH+PJL": "Bangladesh (Bengali people), Lahore, Pakistan (Punjabi people) and "
                   "Houston, Texas (Gujarati Indians)",
    "CDX+KHV": "Xishuangbanna, China (Dai people) and Ho Chi Minh City, Vietnam "
               "(Kinh people)",
    "CEU+GBR": "England and Scotland, and Utah residents of northern and western "
               "European ancestry",
    "CHB+CHS": "Beijing and southern China (Han Chinese)",
    "CLM+MXL+PEL+PUR": "Medellin (Colombia), Lima (Peru), Puerto Rico, and Los Angeles "
                       "(people of Mexican ancestry)",
    "FIN": "Finland",
    "GWD": "the Western Division of The Gambia (Gambian people)",
    "IBS+TSI": "Spain and Tuscany, Italy",
    "ITU+STU": "the UK (Indian Telugu people and Sri Lankan Tamil people sampled there)",
    "JPT": "Tokyo",
    "LWK": "Webuye, Kenya (Luhya people)",
    "MSL": "Sierra Leone (Mende people)",
}


type Marker = Sequence[int | str | Sequence[float]]
type Classification = tuple[Literal["placed", "flagged", "not_placed"], str | None, bool]


class PanelTables(TypedDict):
    freq_rows: list[list[float]]
    l1_rows: list[list[float]]
    dif_rows: list[list[float]]
    total_l1: list[float]


class ReferencePanel(TypedDict):
    populations: list[str]
    groups: list[list[str]]


class ScoringPanel(ReferencePanel):
    markers: list[Marker]
    temper: float
    group_threshold: float
    admix_margin_threshold: float
    tables: NotRequired[PanelTables]


class PlacedGroupFigures(TypedDict):
    n: int
    placed: float
    flagged: float
    not_placed: float
    top1: float
    lo: float
    hi: float


class GroupAccuracy(TypedDict):
    group_id: NotRequired[str]
    n: int
    n_placed: int
    n_flagged: int
    n_not_placed: int
    n_flagged_reported: int
    n_correct_placed: int
    top1_placed: float
    ci_placed_lo: float
    ci_placed_hi: float
    top1_all: float
    ci_all_lo: float
    ci_all_hi: float


class ReferenceGap(TypedDict):
    population: str
    n: int
    nearest_called: str
    nearest_called_n: int
    flagged_n: int
    median_posterior: float


class PanelMeta(TypedDict):
    release: str
    assembly: str
    build_date: str
    n_markers: int
    n_reference_samples: int
    chroms: str
    ld_regions_excluded: str
    ld_effect: str
    ld_regions_reason: str
    overall_accuracy: float
    overall_ci_lo: float
    overall_ci_hi: float
    overall_top1_placed: float
    partition: str
    source_urls: list[str]
    temper: float
    group_threshold: float
    admix_margin_threshold: float
    min_usable_fraction: float
    admix_xcont_backcross_min: float
    admix_xcont_backcross_max: float
    admix_within_backcross_median: float
    admix_within_backcross_min: float
    admix_within_backcross_max: float
    clustered_dropout: object


class ReportingPanel(ReferencePanel):
    descriptions: dict[str, str]
    group_ids: list[str]
    group_labels: dict[str, str]
    group_accuracy: dict[str, GroupAccuracy]
    gap: ReferenceGap
    meta: PanelMeta


class LoadedPanel(ReportingPanel):
    n_samples: dict[str, int]
    markers: list[Marker]
    temper: float
    group_threshold: float
    admix_margin_threshold: float
    tables: PanelTables


class NearestPopulation(TypedDict):
    population: str
    score: float


class ScoredGenome(TypedDict):
    group: str
    group_confidence: float
    group_posteriors: dict[str, float]
    nearest_populations: list[NearestPopulation]
    between_or_outside_reference_groups: bool
    mixture_margin_per_marker: float
    closest_two_population_mixture: list[str]
    n_markers_scored: int


# ── classification (one rule, shared with the study) ──────────────────────────────────
def classify(group_posteriors: Mapping[str, float], margin_per_marker: float,
             admix_threshold: float, group_threshold: float) -> Classification:
    """The 6.2 order for one genome: flag, then abstain, then place.

    `(outcome, group | None, flagged_reported)` where `outcome` is "placed", "flagged" or
    "not_placed". Comparisons are unrounded. The flag is tested first, so a genome sitting
    between two groups is never silently answered as one of them (research 8.1.5: a
    European x West-African F1 was called ASW 99 times of 99). D19's exception: when the
    flagged genome's top group is the Americas group at or above `group_threshold` it is
    answered anyway, because that group's own definition is admixture, and the answer is
    marked `flagged_reported` so the caller can show the flag beside it.

    `finer_ancestry_study.shipped_rule` calls this per held-out sample, so the measured
    accuracy describes exactly this rule.
    """
    top = _top_group(group_posteriors)
    if margin_per_marker > admix_threshold:
        if top is not None and top == AMERICAS_GROUP \
                and group_posteriors[top] >= group_threshold:
            return "placed", top, True
        return "flagged", None, False
    if top is None or group_posteriors[top] < group_threshold:
        return "not_placed", None, False
    return "placed", top, False


def _top_group(group_posteriors: Mapping[str, float]) -> str | None:
    """The highest summed posterior; ties broken by `group_id` so it is deterministic."""
    if not group_posteriors:
        return None
    return min(group_posteriors, key=lambda g: (-group_posteriors[g], g))


# ── scoring ───────────────────────────────────────────────────────────────────────────
def _marker_frequencies(marker: Marker) -> Sequence[float]:
    frequencies = marker[4]
    if isinstance(frequencies, (int, str)):
        raise TypeError("expected a marker frequency vector")
    return frequencies


def panel_tables(markers: Sequence[Marker], n_pops: int) -> PanelTables:
    """Per-population log f / log(1-f) / f columns over the panel's markers.

    Built once per panel load (the reader caches it), so scoring a genome is sums and no
    logarithms over the 26 x 20,000 frequency table.
    """
    # The db rounds frequencies to 4 places, so there are at most a few thousand distinct
    # values: the logarithms are taken once per value, not once per cell (26 x 20,000
    # cells would otherwise cost a million logarithms on every panel load).
    clamped, log1ps, difs = {}, {}, {}
    frequency_vectors = [_marker_frequencies(row) for row in markers]
    for vector in frequency_vectors:
        for f in vector:
            if f not in clamped:
                c = min(max(f, EPS), 1 - EPS)
                clamped[f] = c
                log1ps[f] = math.log1p(-c)
                difs[f] = math.log(c) - log1ps[f]
    # Bound __getitem__ over the per-marker frequency list: the float objects are shared
    # with the three tables, so only the row lists themselves are new.
    cget, lget, dget = clamped.__getitem__, log1ps.__getitem__, difs.__getitem__
    freq_rows = [list(map(cget, vector)) for vector in frequency_vectors]
    l1_rows = [list(map(lget, vector)) for vector in frequency_vectors]
    dif_rows = [list(map(dget, vector)) for vector in frequency_vectors]
    total_l1 = [math.fsum(col) for col in zip(*l1_rows, strict=True)] if markers \
        else [0.0] * n_pops
    return {"freq_rows": freq_rows, "l1_rows": l1_rows, "dif_rows": dif_rows,
            "total_l1": total_l1}


def score(dos: Sequence[int | None], panel: ScoringPanel | LoadedPanel) -> ScoredGenome:
    """Per-population binomial log-likelihood over ALT copies, tempered softmax, group
    posterior, and the mixture-vs-single margin that flags a genome between or outside the
    reference groups. Moved from `specs/finer-ancestry/prototype_panel.py`.

    `dos[m]` is the ALT copy count at panel marker `m`, or `None` for a marker that could
    not be read: it contributes to neither the likelihoods nor the mixture, and the margin
    is divided by the number of markers actually scored. Every value is returned unrounded
    (spec 6.1): thresholds are compared unrounded and rounding happens only where the
    output model is filled.
    """
    pops = panel["populations"]
    tab = panel.get("tables") or panel_tables(panel["markers"], len(pops))
    freq_rows, l1_rows = tab["freq_rows"], tab["l1_rows"]
    dif_rows, total_l1 = tab["dif_rows"], tab["total_l1"]
    scored = [(m, g) for m, g in enumerate(dos) if g is not None]
    if not scored:
        raise ValueError("no panel marker could be scored")

    K = len(pops)
    # Per population: sum over the scored markers of g*log f + (2-g)*log(1-f), rewritten as
    # 2*sum(log(1-f)) + sum over the non-reference markers of g*(log f - log(1-f)). The
    # first term comes from the precomputed total minus the markers that could not be read,
    # so the work is proportional to the markers that are missed or non-reference rather
    # than to the whole panel.
    ll = list(total_l1)
    for m, g in enumerate(dos):
        if g is None:
            ll = [a - b for a, b in zip(ll, l1_rows[m], strict=True)]
    ll = [a + a for a in ll]
    for m, g in scored:
        if not g:
            continue
        row = dif_rows[m]
        ll = ([a + b for a, b in zip(ll, row, strict=True)] if g == 1
              else [a + b + b for a, b in zip(ll, row, strict=True)])

    T = panel["temper"]
    mx = max(x * T for x in ll)
    e = [math.exp(x * T - mx) for x in ll]
    z = math.fsum(e)
    post = [x / z for x in e]

    groups = panel["groups"]
    gid = ["+".join(sorted(g)) for g in groups]
    gof = {p: i for i, g in enumerate(groups) for p in g}
    gpost = [0.0] * len(groups)
    for k, p in enumerate(pops):
        gpost[gof[p]] += post[k]
    gpost_by_id = {gid[i]: gpost[i] for i in range(len(groups))}
    best_group = _top_group(gpost_by_id)
    if best_group is None:
        raise KeyError(best_group)

    # Best equal mixture of two reference populations against the best single one. Only
    # pairs among the MIX_TOPN best-fitting single populations are searched: research 5.6
    # measures that this is indistinguishable from the full 325-pair search and keeps the
    # tool inside its runtime budget.
    best_mix, best_pair = _best_mixture(ll, pops, scored, freq_rows)
    margin = (best_mix - max(ll)) / len(scored)

    order = sorted(range(K), key=lambda k: (-post[k], k))
    return {
        "group": best_group,
        "group_confidence": gpost_by_id[best_group],
        "group_posteriors": gpost_by_id,
        "nearest_populations": [{"population": pops[k], "score": post[k]} for k in order],
        "between_or_outside_reference_groups": margin > panel["admix_margin_threshold"],
        "mixture_margin_per_marker": margin,
        "closest_two_population_mixture": list(best_pair),
        "n_markers_scored": len(scored),
    }


def _best_mixture(ll: Sequence[float], pops: Sequence[str],
                  scored: Sequence[tuple[int, int]],
                  freq_rows: Sequence[Sequence[float]]) -> tuple[float, tuple[str, str]]:
    top = sorted(range(len(pops)), key=lambda k: -ll[k])[:MIX_TOPN]
    best_mix, best_pair = -float("inf"), None
    log, log1p = math.log, math.log1p
    memo: dict[float, tuple[float, float]] = {}
    for ai, i in enumerate(top):
        for j in top[ai + 1:]:
            total = 0.0
            for m, g in scored:
                row = freq_rows[m]
                f = (row[i] + row[j]) / 2
                pair = memo.get(f)
                if pair is None:
                    c = min(max(f, EPS), 1 - EPS)
                    pair = memo[f] = (log(c), log1p(-c))
                total += g * pair[0] + (2 - g) * pair[1]
            if total > best_mix:
                best_mix, best_pair = total, (pops[i], pops[j])
    if best_pair is None:
        raise TypeError("no population pair could be scored")
    return best_mix, best_pair


def gt_alt_copies(gt: object, ref: object, alt: object, want_ref: str, want_alt: str) -> int | None:
    """ALT copies at a panel marker from one genoscope `variants` row, or None if the row
    is a no-call or is not the panel's REF/ALT pair."""
    if ref != want_ref or alt != want_alt or not isinstance(gt, str):
        return None
    # Both likelihoods assume exactly two copies of a biallelic autosomal SNP.
    return gt.count("1") if _DIPLOID_GT.fullmatch(gt.strip()) else None


# ── output models (defined here, never in lineage.py, so there is no import cycle) ────
class FinerAccuracy(BaseModel):
    """Only the placed group's measured figures (D24): no overall figure sits beside
    them, so a person in the weakest group is never shown the strongest group's number."""
    group_top1_placed: float
    group_ci: list[float]
    n_group: int
    group_placed_fraction: float
    group_flagged_fraction: float
    group_not_placed_fraction: float
    n_reference_samples: int


class FinerProvenance(BaseModel):
    """What the panel is and how well it did overall. The study-wide figures live only
    here and are never rendered into a sentence (D24)."""
    release: str
    assembly: str
    build_date: str
    n_markers: int
    n_reference_samples: int
    chroms: str
    ld_regions_excluded: str
    ld_effect: str
    ld_regions_reason: str
    overall_accuracy_all: float
    overall_ci_all: list[float]
    overall_top1_placed: float
    partition: str
    source_urls: list[str]


SECTION_FIELDS = ("available", "reason", "caveats", "method", "resolution",
                  "nearest_populations", "accuracy_note", "status", "status_reason",
                  "group", "group_label", "confidence",
                  "between_or_outside_reference_groups", "closest_mixture",
                  "markers_in_panel", "markers_used", "markers_missed", "accuracy",
                  "statements", "provenance")
# Measured, not estimated (spec section 9 left it provisional at 8,000): the real worst
# case of `worst_case_fields()` serialises to 8,824 characters, so the bound is that
# measurement rounded up with headroom. The mandatory wording and D24's all-groups
# publication are never trimmed to fit a smaller number.
FINER_SECTION_MAX_CHARS = 9500

# ── wording (spec section 7; every number is filled from the db) ──────────────────────
A_PREFIX = "This is genetic similarity to a reference set: "
CLAUSE_PLACED = ("this genome is closest to the 1000 Genomes reference samples from "
                 "{label}.")
CLAUSE_WITHHELD = ("this genome does not sit closest to any single group of the "
                   "1000 Genomes reference samples.")
CLAUSE_FLAGGED_AMERICAS = ("this genome is closest to the 1000 Genomes reference samples "
                           "from {label}, and also fits a mixture of two reference "
                           "groups.")
CLAUSE_NOT_PLACED = ("the evidence does not single out any one group of the 1000 Genomes "
                     "reference samples as closest.")
B_REGIONS = ("The 1000 Genomes reference set has no samples from large parts of the world, "
             "among them the Middle East, Central Asia, Oceania, North and East Africa, "
             "eastern Europe, and Scandinavia outside Finland. A genome whose ancestry "
             "lies there is reported as the nearest group that does exist, with a "
             "confident-looking score.")
GAP_SENTENCE = ("In a test, a held-out genome from the reference sample set described as "
                "'{gap_description}' was called '{called_description}' "
                "{nearest_called_n} times out of {n}, and {flag_clause}.")
GAP_FLAG_NEVER = "was never flagged as between or outside the reference groups"
GAP_FLAG_SOME = ("was flagged as between or outside the reference groups at most "
                 "{flagged_n} times")
C_GENERAL = ("The accuracy figures apply to people the reference set represents; they say "
             "nothing about people it does not.")
C_FIGURE = ("In a held-out test on all {n_reference_samples} reference samples, applying "
            "the same rules as this result, {placed} of the {n_group} samples from this "
            "group were given a group answer and {top1} of those answers were correct "
            "(95% CI {lo}-{hi}); {flagged} were set aside as between or outside the "
            "reference groups and {not_placed} were not placed.")
# D30/D32/D36: the unflagged case carries its own qualifier, with both measured ranges
# from the build. "out of every hundred" is spelled out, so the only digit runs in this
# sentence are the five rendered integers and no `%` rule is loosened.
ADMIX_QUALIFIER = ("The check for a genome that sits between reference groups does not "
                   "catch every recently mixed genome: in simulated genomes with one "
                   "grandparent from a different continent, that check flagged {lo} to "
                   "{hi} out of every hundred, and in simulated genomes with one "
                   "grandparent from a different reference population on the same "
                   "continent it flagged a median of {wmed} out of every hundred, "
                   "ranging from {wlo} to {whi}.")
CANNOT_SEPARATE = ("In the reference data these cannot be told apart at any marker count: "
                   "{members}.")
MEMBER_JOIN = "; "
AMERICAS_SENTENCE = ("The 1000 Genomes reference samples from the Americas are themselves "
                     "recently admixed, so a match to them means the genome resembles "
                     "that mixture, not a single source population.")
WITHHELD_SENTENCE = ("This genome fits a mixture of two reference groups better than any "
                     "single one (closest: {x} and {y}). A single closest group is not "
                     "reported.")
FLAGGED_AMERICAS_SENTENCE = ("This genome is closest to the reference samples from "
                             "{label}, but it also fits a mixture of two reference groups "
                             "better than any single one (closest: {x} and {y}); the "
                             "group shown describes the closest reference samples, not a "
                             "single source.")
NOT_PLACED_REASON = ("Not reported: the evidence does not single out one reference group.")
METHOD = ("Naive Bayes on {n_markers} markers chosen to separate 1000 Genomes reference "
          "populations, with the evidence tempered; the group is the one with the highest "
          "summed population posterior.")
RESOLUTION = ("{n_groups} groups of reference populations; not individual populations, "
              "countries or regions.")

CAVEAT_POOL = "The marker pool came from {n_chroms} chromosomes."
CAVEAT_CIRCULAR = ("The grouping was partly derived from the same reference data it is "
                   "scored on, and the flag and abstention thresholds were set on the "
                   "same reference samples they are evaluated on, so the accuracy is "
                   "somewhat optimistic.")
CAVEAT_INTERVALS = ("Confidence intervals ignore variance from fold assignment and marker "
                    "selection, so they are narrower than the true uncertainty.")
CAVEAT_RELATEDNESS = "Relatedness among reference samples was not checked."
CAVEAT_LD = ("The long-range LD regions were not excluded from marker selection, and the "
             "effect of not excluding them was not measured.")
CAVEAT_FLOOR = ("A genome is scored only if at least {min_usable_fraction} of the panel's "
                "markers could be read. That floor is provisional: it rests on a "
                "random-dropout curve, and clustered dropout (missing markers "
                "concentrated in one region) was never measured when it was set, so a "
                "genome with a poorly covered region may be scored on less evidence than "
                "the accuracy figures assume.")
CAVEAT_FLOOR_EXPERIMENT = ("A genome is scored only if at least {min_usable_fraction} of "
                           "the panel's markers could be read. That floor stays at its "
                           "provisional setting: it was first set from a random-dropout "
                           "curve, and the clustered-dropout experiment (missing markers "
                           "concentrated in one region) was run but did not support a "
                           "different value, so a genome with a poorly covered region may "
                           "be scored on less evidence than the accuracy figures assume.")
CAVEAT_NO_TRACK = ("This genome has no coverage information, so a marker with no stored "
                   "variant was read as matching the reference; a poorly covered region "
                   "would be misread.")
CAVEAT_ESTIMATED = ("Coverage was estimated from VCF depth. Missing variants within "
                    "these intervals were assumed to match the reference.")
GROUP_ACCURACY_LINE = ("Accuracy, {label}: {placed} of {n} held-out samples were given a "
                       "group answer and {top1} of those were correct (95% CI {lo}-{hi}).")

REASON_NOT_INSTALLED = ("the finer-ancestry reference panel is not installed on this "
                        "server")
REASON_UNREADABLE = "the finer-ancestry reference panel could not be read"
REASON_SCHEMA = ("the finer-ancestry reference panel was built by a different version of "
                 "the builder and cannot be read")
REASON_NO_GAP_TEST = ("the finer-ancestry reference panel is incomplete: its "
                      "reference-gap test is missing or names a population with no "
                      "description.")
REASON_NO_ACCURACY = ("the finer-ancestry reference panel is incomplete: a group has no "
                      "measured accuracy to quote")
REASON_NOT_WGS = ("this genome is not whole-genome data, so a marker with no stored "
                  "variant cannot be read as matching the reference")
REASON_NO_VARIANTS = "this genome's variant table could not be read"
REASON_MISSING_META = ("the finer-ancestry reference panel is incomplete: it records no "
                       "{key}")
REASON_USABLE_FLOOR = ("only {used} of the panel's {total} markers could be read, and a "
                       "genome is scored only when at least {floor} of them can be")
# The fixed (non-template) unavailable reasons, for the shared forbidden-word scan.
FIXED_UNAVAILABLE_REASONS = (REASON_NOT_INSTALLED, REASON_UNREADABLE, REASON_SCHEMA,
                             REASON_NO_GAP_TEST, REASON_NO_ACCURACY, REASON_NOT_WGS,
                             REASON_NO_VARIANTS)


def _pct(x: float) -> str:
    return f"{PERCENT * x:.1f}%"


def _ci(lo: float, hi: float) -> str:
    return f"{_pct(lo)}-{_pct(hi)}"


def _fraction(x: float) -> str:
    """A plain decimal fraction, never a percentage: `%` is forbidden outside the three
    rendered accuracy strings (7.4)."""
    return f"{x:.2f}"


def _out_of_hundred(x: float) -> str:
    return f"{round(PERCENT * x)}"


# ── reading the panel ─────────────────────────────────────────────────────────────────
class PanelUnavailable(Exception):
    """A panel the section cannot honestly answer from; `args[0]` is the user-facing
    reason (6.2 rule 1)."""


def _meta_value(key: str, text: str) -> object:
    if key in META_INT_KEYS:
        return int(text)
    if key in META_FLOAT_KEYS:
        return float(text)
    if key in META_JSON_KEYS:
        return json.loads(text)
    return text


def _is_panel_meta(meta: dict[str, object]) -> TypeGuard[PanelMeta]:
    urls = meta["source_urls"]
    return (all(isinstance(meta[k], str) for k in META_STR_KEYS)
            and all(isinstance(meta[k], int) for k in META_INT_KEYS)
            and all(isinstance(value, float) and math.isfinite(value)
                    for value in (meta[k] for k in META_FLOAT_KEYS))
            and isinstance(urls, list) and all(isinstance(url, str) for url in urls))


def _frequency_vectors(raw: object, n_pops: int) -> list[list[float]]:
    if not isinstance(raw, list):
        raise PanelUnavailable(REASON_UNREADABLE)
    result: list[list[float]] = []
    for vector in raw:
        if not isinstance(vector, list) or len(vector) != n_pops or any(
                type(f) not in (int, float) or not 0 <= f <= 1 for f in vector):
            raise PanelUnavailable(REASON_UNREADABLE)
        result.append(vector)
    return result


def _read_accuracy(row: sqlite3.Row) -> GroupAccuracy:
    return {"group_id": row["group_id"], "n": row["n"], "top1_all": row["top1_all"],
            "ci_all_lo": row["ci_all_lo"], "ci_all_hi": row["ci_all_hi"],
            "n_placed": row["n_placed"], "n_flagged": row["n_flagged"],
            "n_flagged_reported": row["n_flagged_reported"],
            "n_not_placed": row["n_not_placed"],
            "n_correct_placed": row["n_correct_placed"], "top1_placed": row["top1_placed"],
            "ci_placed_lo": row["ci_placed_lo"], "ci_placed_hi": row["ci_placed_hi"]}


def _read_gap(row: sqlite3.Row) -> ReferenceGap:
    return {"population": row["population"], "n": row["n"], "nearest_called": row["nearest_called"],
            "nearest_called_n": row["nearest_called_n"], "flagged_n": row["flagged_n"],
            "median_posterior": row["median_posterior"]}


def _read_marker(row: sqlite3.Row, frequencies: list[float]) -> Marker:
    chrom: object = row["chrom"]
    pos: object = row["pos"]
    ref: object = row["ref"]
    alt: object = row["alt"]
    if (not isinstance(chrom, (int, str)) or not isinstance(pos, (int, str))
            or not isinstance(ref, str) or not isinstance(alt, str)):
        raise PanelUnavailable(REASON_UNREADABLE)
    if (isinstance(chrom, str) and not chrom_key(chrom).strip()) or not ref.strip() or not alt.strip():
        raise PanelUnavailable(REASON_UNREADABLE)
    try:
        coordinate = int(pos)
    except ValueError as exc:
        raise PanelUnavailable(REASON_UNREADABLE) from exc
    # VCF positions are one-based, and SQLite lookups bind them as signed 64-bit integers.
    if not 0 < coordinate < (1 << 63):
        raise PanelUnavailable(REASON_UNREADABLE)
    return [chrom, pos, ref, alt, frequencies]


def _read_panel(path: str) -> LoadedPanel:
    """Read and validate the panel db. Raises `PanelUnavailable` with the reason text."""
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        raw: dict[str, str] = {k: v for k, v in con.execute("SELECT key, value FROM meta")}
        for key in sorted(REQUIRED_META_KEYS):
            if raw.get(key) is None:
                raise PanelUnavailable(REASON_MISSING_META.format(key=key))
        if raw["schema_version"] != str(SCHEMA_VERSION):
            raise PanelUnavailable(REASON_SCHEMA)
        meta = {k: _meta_value(k, v) for k, v in raw.items()}
        pops = [dict(r) for r in con.execute(
            "SELECT ord, pop, superpop, n_samples, description FROM populations "
            "ORDER BY ord")]
        groups = [dict(r) for r in con.execute(
            "SELECT group_id, label, members FROM groups ORDER BY group_id")]
        accuracy = {r["group_id"]: _read_accuracy(r) for r in con.execute(
            "SELECT * FROM group_accuracy")}
        gap_row = con.execute("SELECT * FROM reference_gap_test").fetchone()
        rows = con.execute("SELECT chrom, pos, ref, alt, freqs FROM markers "
                           "ORDER BY chrom, pos").fetchall()
        # One parse for the whole frequency table: 20,000 separate json.loads calls cost
        # more than the rest of the load together.
        # A value must encode one complete vector. Counting the parsed vectors alone
        # would miss a vector split across adjacent SQLite values.
        encoded = []
        for row in rows:
            value: object = row["freqs"]
            if not isinstance(value, str):
                raise PanelUnavailable(REASON_UNREADABLE)
            fs = value.strip()
            if not fs.startswith("[") or not fs.endswith("]") \
                    or fs.count("[") != 1 or fs.count("]") != 1:
                raise PanelUnavailable(REASON_UNREADABLE)
            encoded.append(fs)
        raw_freqs: object = json.loads("[" + ",".join(encoded) + "]")
        freqs = _frequency_vectors(raw_freqs, len(pops))
        markers = [_read_marker(row, vector) for row, vector in zip(rows, freqs, strict=True)]
    finally:
        con.close()

    descriptions = {p["pop"]: p["description"] for p in pops}
    if (not _is_panel_meta(meta) or len(pops) < 2 or not groups or not markers
            or meta["assembly"] != "GRCh37"
            or len(markers) != meta["n_markers"]):
        raise PanelUnavailable(REASON_UNREADABLE)
    if meta["temper"] <= 0 or not 0 < meta["min_usable_fraction"] <= 1:
        raise PanelUnavailable(REASON_UNREADABLE)
    gap = _read_gap(gap_row) if gap_row is not None else None
    if not gap or not descriptions.get(gap["population"]) \
            or not descriptions.get(gap["nearest_called"]):
        raise PanelUnavailable(REASON_NO_GAP_TEST)
    # A group with no measured accuracy is a corrupt panel (there is no figure to quote).
    # A group with a *low* measured accuracy is not: D37 withdrew D24's 90% cutoff, so no
    # accuracy figure withholds the section — it is published to the person it describes.
    for g in groups:
        row = accuracy.get(g["group_id"])
        if row is None or not row.get("n_placed") or row.get("top1_placed") is None:
            raise PanelUnavailable(REASON_NO_ACCURACY)
    panel: LoadedPanel = {
        "populations": [p["pop"] for p in pops],
        "descriptions": descriptions,
        "n_samples": {p["pop"]: p["n_samples"] for p in pops},
        "groups": [json.loads(g["members"]) for g in groups],
        "group_ids": [g["group_id"] for g in groups],
        "group_labels": {g["group_id"]: g["label"] for g in groups},
        "group_accuracy": accuracy, "gap": gap, "markers": markers, "meta": meta,
        "temper": meta["temper"], "group_threshold": meta["group_threshold"],
        "admix_margin_threshold": meta["admix_margin_threshold"],
        "tables": panel_tables(markers, len(pops))}
    return panel


def load_panel(path: str) -> LoadedPanel:
    """The panel, cached per `config.catalog_sig` so a rebuilt file invalidates."""
    sig = config.catalog_sig(path)
    key = (path, sig)
    hit = _PANEL_CACHE.get(key)
    if hit is None:
        _PANEL_CACHE.clear()                 # one panel at a time
        hit = _PANEL_CACHE[key] = _read_panel(path)
    return hit


def clear_panel_cache() -> None:
    """Empty the in-process panel cache (test 12's cold call; env-var switches in tests)."""
    _PANEL_CACHE.clear()


_PANEL_CACHE: dict[tuple[str, str], LoadedPanel] = {}


# ── reading the genome at the panel's markers ─────────────────────────────────────────
def read_genome(gn: sqlite3.Connection, markers: Sequence[Marker],
                has_track: bool) -> tuple[list[int | None], int, int]:
    """`(dos, used, missed)` for the panel's markers.

    A marker with no stored row is 0 ALT copies **only** when the genome is whole-genome
    data without a coverage track, or lies inside a `status='callable'` interval when there
    is one: genoscope stores only non-reference rows, so "no row" means "reference" only
    where the genome was actually read (research 11.5). A no-call, or rows at the position
    none of which is the panel's REF/ALT pair, is missed, never a zero (research 6.6).
    """
    callable_at = build_callable_lookup(gn) if has_track else None
    by_site: dict[tuple[str, int], list[tuple[int, str, str]]] = {}
    by_chrom: dict[str, list[int]] = {}
    for i, (chrom, pos, ref, alt, _) in enumerate(markers):
        bare = chrom_key(chrom)
        if not isinstance(pos, (int, str)) or not isinstance(ref, str) or not isinstance(alt, str):
            raise TypeError("expected a marker position and allele pair")
        by_site.setdefault((bare, int(pos)), []).append((i, ref, alt))
        by_chrom.setdefault(bare, []).append(int(pos))
    dos: list[int | None] = [0] * len(markers)
    matched, saw_other, ambiguous = set(), set(), set()
    for bare, positions in sorted(by_chrom.items()):
        names = (bare, f"chr{bare}")
        step = MAX_BIND_VARS - len(names)
        uniq = sorted(set(positions))
        for start in range(0, len(uniq), step):
            chunk = uniq[start:start + step]
            marks = ",".join("?" * len(chunk))
            sql = (f"SELECT chrom, pos, ref, alt, gt FROM variants "
                   f"WHERE chrom IN (?,?) AND pos IN ({marks})")
            for row in gn.execute(sql, (*names, *chunk)):
                site = (chrom_key(row[0]), int(row[1]))
                for i, ref, alt in by_site.get(site, []):
                    r, a, gt = row[2], row[3], row[4]
                    if (r, a) != (ref, alt):
                        saw_other.add(i)
                        # A called competing SNP cannot be the panel's REF. An
                        # unused split ALT or unrelated anchored indel can coexist.
                        if len(r or "") == len(a or "") == 1 and (
                                r != ref or gt not in ("0/0", "0|0")):
                            ambiguous.add(i)
                        continue
                    n = gt_alt_copies(gt, r, a, ref, alt)
                    if n is None or (i in matched and dos[i] != n):
                        ambiguous.add(i)
                    else:
                        dos[i] = n
                        matched.add(i)
    missed = (saw_other - matched) | ambiguous
    if callable_at is not None:
        for (bare, pos), entries in by_site.items():
            if callable_at(bare, pos):
                continue
            for i, _, _ in entries:
                if i not in matched:
                    missed.add(i)
    for i in missed:
        dos[i] = None
    return dos, len(markers) - len(missed), len(missed)


# ── the outcome layer ─────────────────────────────────────────────────────────────────
def _group_figures(panel: ReportingPanel, group_id: str) -> PlacedGroupFigures:
    row = panel["group_accuracy"][group_id]
    n = row["n"]
    return {"n": n, "placed": row["n_placed"] / n, "flagged": row["n_flagged"] / n,
            "not_placed": row["n_not_placed"] / n, "top1": row["top1_placed"],
            "lo": row["ci_placed_lo"], "hi": row["ci_placed_hi"]}


def _figure_sentence(panel: ReportingPanel, group_id: str) -> str:
    f = _group_figures(panel, group_id)
    return C_FIGURE.format(n_reference_samples=panel["meta"]["n_reference_samples"],
                           placed=_pct(f["placed"]), n_group=f["n"],
                           top1=_pct(f["top1"]), lo=_pct(f["lo"]), hi=_pct(f["hi"]),
                           flagged=_pct(f["flagged"]),
                           not_placed=_pct(f["not_placed"]))


def _gap_statement(panel: ReportingPanel) -> str:
    gap = panel["gap"]
    clause = (GAP_FLAG_NEVER if not gap["flagged_n"]
              else GAP_FLAG_SOME.format(flagged_n=gap["flagged_n"]))
    return B_REGIONS + " " + GAP_SENTENCE.format(
        gap_description=panel["descriptions"][gap["population"]],
        called_description=panel["descriptions"][gap["nearest_called"]],
        nearest_called_n=gap["nearest_called_n"], n=gap["n"], flag_clause=clause)


def _admix_qualifier(meta: PanelMeta) -> str:
    """D30/D32/D36: the measured scope of the between/outside check, on every placed or
    not-placed response, so `between_or_outside_reference_groups: false` never silently
    promises that recent mixing was ruled out."""
    return ADMIX_QUALIFIER.format(
        lo=_out_of_hundred(meta["admix_xcont_backcross_min"]),
        hi=_out_of_hundred(meta["admix_xcont_backcross_max"]),
        wmed=_out_of_hundred(meta["admix_within_backcross_median"]),
        wlo=_out_of_hundred(meta["admix_within_backcross_min"]),
        whi=_out_of_hundred(meta["admix_within_backcross_max"]))


def _members_sentence(panel: ReportingPanel, group_id: str) -> str:
    members = group_id.split("+")
    order = {p: i for i, p in enumerate(panel["populations"])}
    members.sort(key=lambda p: order.get(p, len(order)))
    return CANNOT_SEPARATE.format(
        members=MEMBER_JOIN.join(panel["descriptions"][p] for p in members))


def _caveats(panel: ReportingPanel, *, has_track: bool) -> list[str]:
    meta = panel["meta"]
    out = []
    n_chroms = len([c for c in meta["chroms"].split(",") if c])
    if n_chroms < MAX_AUTOSOMES:
        out.append(CAVEAT_POOL.format(n_chroms=n_chroms))
    out += [CAVEAT_CIRCULAR, CAVEAT_INTERVALS, CAVEAT_RELATEDNESS]
    if meta["ld_regions_excluded"] == "none":
        out.append(CAVEAT_LD)
    raw_dropout = meta["clustered_dropout"]
    dropout = raw_dropout if isinstance(raw_dropout, dict) else {}
    measured = bool(dropout.get("schemes"))
    text = (CAVEAT_FLOOR_EXPERIMENT if measured and dropout.get("rule_floor") is None
            else CAVEAT_FLOOR)
    out.append(text.format(min_usable_fraction=_fraction(meta["min_usable_fraction"])))
    if not has_track:
        out.append(CAVEAT_NO_TRACK)
    for gid in panel["group_ids"]:
        f = _group_figures(panel, gid)
        out.append(GROUP_ACCURACY_LINE.format(
            label=panel["group_labels"][gid], placed=_pct(f["placed"]), n=f["n"],
            top1=_pct(f["top1"]), lo=_pct(f["lo"]), hi=_pct(f["hi"])))
    return out


def _provenance(meta: PanelMeta) -> FinerProvenance:
    return FinerProvenance(
        release=meta["release"], assembly=meta["assembly"],
        build_date=meta["build_date"], n_markers=meta["n_markers"],
        n_reference_samples=meta["n_reference_samples"], chroms=meta["chroms"],
        ld_regions_excluded=meta["ld_regions_excluded"], ld_effect=meta["ld_effect"],
        ld_regions_reason=meta["ld_regions_reason"],
        overall_accuracy_all=meta["overall_accuracy"],
        overall_ci_all=[meta["overall_ci_lo"], meta["overall_ci_hi"]],
        overall_top1_placed=meta["overall_top1_placed"],
        partition=meta["partition"], source_urls=list(meta["source_urls"]))


def _accuracy_block(panel: ReportingPanel, group_id: str) -> FinerAccuracy:
    f = _group_figures(panel, group_id)
    return FinerAccuracy(
        group_top1_placed=f["top1"],
        group_ci=[f["lo"], f["hi"]], n_group=f["n"],
        group_placed_fraction=round(f["placed"], FRACTION_PLACES),
        group_flagged_fraction=round(f["flagged"], FRACTION_PLACES),
        group_not_placed_fraction=round(f["not_placed"], FRACTION_PLACES),
        n_reference_samples=panel["meta"]["n_reference_samples"])


class LabeledPopulation(NearestPopulation):
    label: str


class MarkerCounts(TypedDict, total=False):
    markers_in_panel: int
    markers_used: int
    markers_missed: int


PlacementStatus = Literal["placed", "between_or_outside_reference", "not_placed"]


class Section(TypedDict):
    available: bool
    reason: str | None
    caveats: list[str]
    method: str | None
    resolution: str | None
    nearest_populations: list[LabeledPopulation]
    accuracy_note: str | None
    status: PlacementStatus | None
    status_reason: str | None
    group: str | None
    group_label: str | None
    confidence: float | None
    between_or_outside_reference_groups: bool | None
    closest_mixture: list[str] | None
    markers_in_panel: int | None
    markers_used: int | None
    markers_missed: int | None
    accuracy: FinerAccuracy | None
    statements: list[str]
    provenance: FinerProvenance | None


def unavailable(reason: str, **fields: Unpack[MarkerCounts]) -> Section:
    """Rule 1: a reason and nothing else (research 8.2) — every other field at its
    null/empty default, except the marker counts for the usable-floor cause."""
    return {
        "available": False, "reason": reason, "caveats": [], "method": None,
        "resolution": None, "nearest_populations": [], "accuracy_note": None,
        "status": None, "status_reason": None, "group": None, "group_label": None,
        "confidence": None, "between_or_outside_reference_groups": None,
        "closest_mixture": None, "markers_in_panel": fields.get("markers_in_panel"),
        "markers_used": fields.get("markers_used"), "markers_missed": fields.get("markers_missed"),
        "accuracy": None, "statements": [], "provenance": None,
    }


def decide(scored: ScoredGenome, panel: ReportingPanel, *,
           counts: tuple[int, int, int], has_track: bool) -> Section:
    """The 6.2 order on top of `score`, and the 6.3 field table.

    `counts` is `(markers_in_panel, markers_used, markers_missed)`. The group is withheld
    whenever the between/outside flag fires, except for the Americas group (D19), which is
    reported with the flag and its own mandatory sentence.
    """
    meta = panel["meta"]
    outcome, group, flagged_reported = classify(
        scored["group_posteriors"], scored["mixture_margin_per_marker"],
        meta["admix_margin_threshold"], meta["group_threshold"])
    flag = scored["between_or_outside_reference_groups"]
    in_panel, used, missed = counts
    out = unavailable("")
    out.update({
        "available": True, "reason": None, "caveats": _caveats(panel, has_track=has_track),
        "method": METHOD.format(n_markers=meta["n_markers"]),
        "resolution": RESOLUTION.format(n_groups=len(panel["group_ids"])),
        "nearest_populations": [], "between_or_outside_reference_groups": flag,
        "markers_in_panel": in_panel, "markers_used": used, "markers_missed": missed,
        "provenance": _provenance(meta), "statements": []})
    mixture = list(scored["closest_two_population_mixture"])
    pair = {"x": panel["descriptions"][mixture[0]],
            "y": panel["descriptions"][mixture[1]]}

    if outcome == "placed" and group is not None:
        label = panel["group_labels"][group]
        out["status"] = "between_or_outside_reference" if flagged_reported else "placed"
        out["group"], out["group_label"] = group, label
        out["confidence"] = round(scored["group_confidence"], DISPLAY_PLACES)
        out["nearest_populations"] = [
            {"population": p["population"], "label": panel["descriptions"][p["population"]],
             "score": round(p["score"], DISPLAY_PLACES)}
            for p in scored["nearest_populations"][:TOP_N_POPULATIONS]]
        out["accuracy"] = _accuracy_block(panel, group)
        accuracy_note = _figure_sentence(panel, group)
        out["accuracy_note"] = accuracy_note
        clause = (CLAUSE_FLAGGED_AMERICAS if flagged_reported else CLAUSE_PLACED)
        statements = [A_PREFIX + clause.format(label=label),
                      _gap_statement(panel), C_GENERAL, accuracy_note]
        if not flag:
            statements.append(_admix_qualifier(meta))
        if len(group.split("+")) > 1:
            statements.append(_members_sentence(panel, group))
        if group == AMERICAS_GROUP:
            statements.append(AMERICAS_SENTENCE)
        if flagged_reported:
            out["closest_mixture"] = mixture
            status_reason = FLAGGED_AMERICAS_SENTENCE.format(label=label, **pair)
            out["status_reason"] = status_reason
            statements.append(status_reason)
        out["statements"] = statements
    elif outcome == "flagged":
        out["status"] = "between_or_outside_reference"
        out["closest_mixture"] = mixture
        status_reason = WITHHELD_SENTENCE.format(**pair)
        out["status_reason"] = status_reason
        out["statements"] = [A_PREFIX + CLAUSE_WITHHELD,
                             _gap_statement(panel), C_GENERAL, status_reason]
    else:
        out["status"] = "not_placed"
        out["status_reason"] = NOT_PLACED_REASON
        out["statements"] = [A_PREFIX + CLAUSE_NOT_PLACED,
                             _gap_statement(panel), C_GENERAL,
                             _admix_qualifier(meta)]
    return out


# ── the worst case the size test measures (spec section 9) ────────────────────────────
# Widths a built panel could reach, used only to bound the section's size: no figure here
# is shown to anyone, and nothing is read from a db (worst_case_fields needs neither a
# panel nor the builder).
_WC_COUNT = 9999
_WC_MARKERS = 1750000
_WC_CONFIDENCE = 1 - 1 / (PERCENT * FIGURE_SCALE)   # the widest DISPLAY_PLACES value
_WC_REASON_CHARS = 160
_WC_URL_CHARS = 140
_WC_RELEASE_CHARS = 48


def _worst_case_panel() -> tuple[ReportingPanel, list[str]]:
    pops = sorted(POPULATION_DESCRIPTIONS)
    longest_desc = sorted(POPULATION_DESCRIPTIONS, key=lambda p: -len(
        POPULATION_DESCRIPTIONS[p]))
    longest_label = max(GROUP_LABELS.values(), key=len)
    labels = dict(GROUP_LABELS)
    labels[AMERICAS_GROUP] = longest_label      # the longest label on the longest list
    accuracy: dict[str, GroupAccuracy] = {gid: {"n": _WC_COUNT, "n_placed": _WC_COUNT, "n_flagged": _WC_COUNT,
                      "n_not_placed": _WC_COUNT, "n_flagged_reported": _WC_COUNT,
                      "n_correct_placed": _WC_COUNT, "top1_placed": 1.0,
                      "ci_placed_lo": 1.0, "ci_placed_hi": 1.0, "top1_all": 1.0,
                      "ci_all_lo": 1.0, "ci_all_hi": 1.0}
                for gid in GROUP_LABELS}
    # 21 autosomes: the pool caveat is present and costs more than the longer chrom list.
    chroms = ",".join(str(c) for c in range(1, MAX_AUTOSOMES))
    meta: PanelMeta = {"release": "e" * _WC_RELEASE_CHARS, "assembly": "GRCh37",
            "build_date": "2026-12-10", "n_markers": _WC_MARKERS,
            "n_reference_samples": _WC_COUNT, "chroms": chroms,
            "partition": "refined13", "temper": _WC_CONFIDENCE,
            "group_threshold": GROUP_THRESHOLD,
            "admix_margin_threshold": _WC_CONFIDENCE,
            "min_usable_fraction": MIN_USABLE_FRACTION,
            "ld_regions_excluded": "none", "ld_effect": "unmeasured",
            "ld_regions_reason": "r" * _WC_REASON_CHARS,
            "overall_accuracy": 1.0, "overall_ci_lo": 1.0, "overall_ci_hi": 1.0,
            "overall_top1_placed": 1.0,
            "admix_xcont_backcross_min": 1.0, "admix_xcont_backcross_max": 1.0,
            "admix_within_backcross_median": 1.0, "admix_within_backcross_min": 1.0,
            "admix_within_backcross_max": 1.0,
            "clustered_dropout": {"schemes": {"contiguous_blocks": [{}]},
                                  "rule_floor": None},
            "source_urls": ["u" * _WC_URL_CHARS] * len(("vcf", "mask", "panel"))}
    return {"populations": pops, "descriptions": dict(POPULATION_DESCRIPTIONS),
            "groups": [gid.split("+") for gid in sorted(GROUP_LABELS)],
            "group_ids": sorted(GROUP_LABELS), "group_labels": labels,
            "group_accuracy": accuracy,
            "gap": {"population": longest_desc[0], "n": _WC_COUNT,
                    "nearest_called": longest_desc[1],
                    "nearest_called_n": _WC_COUNT, "flagged_n": _WC_COUNT,
                    "median_posterior": _WC_CONFIDENCE},
            "meta": meta}, longest_desc


def _worst_case_scored(panel: ReportingPanel, longest_desc: list[str], *,
                       flagged: bool) -> ScoredGenome:
    meta = panel["meta"]
    thr = meta["admix_margin_threshold"]
    offset = (thr + thr) if flagged else -thr
    return {"group": AMERICAS_GROUP, "group_confidence": _WC_CONFIDENCE,
            "group_posteriors": {gid: (_WC_CONFIDENCE if gid == AMERICAS_GROUP else 0.0)
                                 for gid in panel["group_ids"]},
            "nearest_populations": [{"population": p, "score": _WC_CONFIDENCE}
                                    for p in longest_desc],
            "between_or_outside_reference_groups": flagged,
            "mixture_margin_per_marker": offset,
            "closest_two_population_mixture": longest_desc[:2],
            "n_markers_scored": _WC_MARKERS}


def worst_case_fields() -> Section:
    """The largest section the model can hold, for the size tests (spec section 9, D15).

    Built from `GROUP_LABELS` and `POPULATION_DESCRIPTIONS` only — the full 13-group label
    table and the 26 descriptions, not a test fixture — with maximal-width figures, every
    caveat including the 13 all-groups accuracy lines, and the longer of the two 7-element
    statement lists: placed in the Americas group (which carries the D30 qualifier) and
    flagged-Americas (which carries the duplicate of `status_reason`). It takes the
    maximum rather than assuming which of the two is longer.
    """
    panel, longest_desc = _worst_case_panel()
    best, best_len = None, -1
    for flagged in (False, True):
        out = decide(_worst_case_scored(panel, longest_desc, flagged=flagged), panel,
                     counts=(_WC_MARKERS, _WC_MARKERS, _WC_COUNT), has_track=False)
        size = len(json.dumps(out, default=lambda o: o.model_dump()))
        if size > best_len:
            best, best_len = out, size
    assert best is not None
    return best


def compute(gn: sqlite3.Connection, *, looks_wgs: bool, has_track: bool) -> Section:
    """The section's single entry point: a dict of exactly `SECTION_FIELDS`.

    Never raises for the expected causes of 6.2 rule 1 — a missing panel, an unreadable
    one, a genome that is not whole-genome data, or too few readable markers all come back
    as `available: false` with their own reason, so `lineage()` shows the reason rather
    than "this section could not be computed".
    """
    started = time.monotonic()
    path = config.finer_ancestry_db_path()
    if not os.path.exists(path):          # catalog_sig would raise on an absent file
        return unavailable(REASON_NOT_INSTALLED)
    try:
        panel = load_panel(path)
    except PanelUnavailable as e:
        return unavailable(str(e))
    except (sqlite3.Error, OSError, ValueError, KeyError, TypeError) as e:
        _log.warning("finer ancestry: unreadable panel (%s)", type(e).__name__)
        return unavailable(REASON_UNREADABLE)
    if not looks_wgs:
        return unavailable(REASON_NOT_WGS)
    meta = panel["meta"]
    try:
        dos, used, missed = read_genome(gn, panel["markers"], has_track)
    except sqlite3.Error:
        return unavailable(REASON_NO_VARIANTS)
    total = len(panel["markers"])
    if used < meta["min_usable_fraction"] * total:
        return unavailable(
            REASON_USABLE_FLOOR.format(used=used, total=total,
                                       floor=_fraction(meta["min_usable_fraction"])),
            markers_in_panel=total, markers_used=used, markers_missed=missed)
    out = decide(score(dos, panel), panel, counts=(total, used, missed),
                 has_track=has_track)
    if has_track and coverage_source(gn) == "estimated":
        out["caveats"].append(CAVEAT_ESTIMATED)
    _log.info("finer ancestry: %s, %d of %d markers used, %d ms", out["status"], used,
              total, round((time.monotonic() - started) * MS_PER_SECOND))
    return out
