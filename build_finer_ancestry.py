#!/usr/bin/env python3
"""Build data/finer_ancestry.db: the 1000 Genomes reference panel `lineage()`'s
finer_ancestry section scores against (specs/finer-ancestry/spec.md section 5).

    build_finer_ancestry.py all --work DIR                 # fetch, extract, build, measure, write
    build_finer_ancestry.py fetch|extract|build|measure|write --work DIR
    build_finer_ancestry.py table [--db PATH] [--doc PATH] # regenerate the data doc's figures

Five stages. `fetch` downloads the phase 3 genotype VCFs, the strict accessibility mask and
the sample panel file; `extract` LD-prunes each autosome on all 2,504 samples (so the pool
fits in memory, research 7.3); `build` selects the shipped markers and their frequencies;
`measure` runs `finer_ancestry_study.py` and writes `results.json`; `write` turns that into
the sqlite panel. Not run on Fly and not in the Dockerfile: it needs a 14.4 GiB download,
about 20 GB free and 3-6 hours, and the result is seeded onto the volume (DEPLOY.md).

No accuracy figure is typed in this file: everything a user sees is read out of
`results.json` (test 10 enforces that with an `ast` walk). The partition is frozen at
`refined13` (D23), so there is no candidate selection and no `--partition` flag. numpy is
imported lazily, inside the stages that need it, so the pure parts of this module stay
importable in the hermetic test suite.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import sqlite3
import sys

from collections.abc import Callable, Mapping, Sequence
from os import PathLike
from typing import TYPE_CHECKING, TypeGuard, TypedDict, TypeVar, Unpack

if TYPE_CHECKING:
    import subprocess
    from finer_ancestry_study import IntArray


type Path = str | PathLike[str]
type Population = tuple[str, str, int]
type LDSetting = tuple[str, str, str]
type Site = tuple[int, str, str]
type Region = tuple[int, int, int]
type PanelMarker = tuple[int, int, str, str, Sequence[float]]
T = TypeVar("T", bound=Sequence[object])


class SourcePlacedRow(TypedDict):
    n_placed: int
    n_flagged: int
    n_flagged_reported: int
    n_not_placed: int
    n_correct_placed: int
    top1_placed: float | None
    ci_placed: Sequence[float] | None


class SourcePlacedResults(TypedDict):
    per_group: dict[str, SourcePlacedRow]
    overall: SourcePlacedRow


class SourceGap(TypedDict):
    n: int
    nearest_calls: list[tuple[str, int]]
    median_posterior: float
    flagged_by_rule: float


class OverallGroupRow(TypedDict):
    n: int
    top1: float
    ci: Sequence[float]


class GroupComparison(TypedDict):
    groups: list[str]
    per_group: dict[str, OverallGroupRow]
    overall: float
    overall_ci: Sequence[float]


class StudyMetadata(TypedDict):
    n_samples: int
    chroms: Sequence[str | int]
    main_n: int | str
    maf_min: float
    r2_max: float
    nfold: int


class TemperatureSummary(TypedDict):
    T_mean: float


class Results(TypedDict):
    ship_partition: str
    admix_sim: dict[str, object]
    shipped_rule: SourcePlacedResults
    clustered_dropout: dict[str, object]
    leave_one_pop_out: dict[str, SourceGap]
    confusion_groups_posterior: GroupComparison
    calibration_tempered: TemperatureSummary
    admix_threshold_per_marker: float
    meta: StudyMetadata


class ShippedPanel(TypedDict):
    populations: list[str]
    sup_of_pop: dict[str, str]
    pop_counts: dict[str, int]
    markers: list[PanelMarker]


class BackcrossCell(TypedDict):
    scope: str
    flagged: float


class AdmixFigures(TypedDict):
    admix_xcont_backcross_min: float
    admix_xcont_backcross_max: float
    admix_within_backcross_median: float
    admix_within_backcross_min: float
    admix_within_backcross_max: float
    admix_backcross_cells: dict[str, BackcrossCell]


class PanelDbInputs(TypedDict):
    groups: list[str]
    group_accuracy: dict[str, dict[str, float | int | None]]
    reference_gap_test: dict[str, str | int | float]
    meta: dict[str, object]


class ExtractFile(TypedDict):
    bytes: int
    sha256: str


class Extraction(TypedDict, total=False):
    params: dict[str, float | str]
    ld_regions_sha256: str
    files: dict[str, ExtractFile]
    chrom: int
    n_markers: int


class ProcessOptions(TypedDict, total=False):
    cwd: str
    env: Mapping[str, str]


class RunOptions(ProcessOptions, total=False):
    capture_output: bool
    text: bool
    check: bool


from mcp_server.finer_ancestry import (AMERICAS_GROUP, EPS, FRACTION_PLACES,
                                       GROUP_LABELS, GROUP_THRESHOLD,
                                       MIN_USABLE_FRACTION, MIX_TOPN, PERCENT,
                                       POPULATION_DESCRIPTIONS, SCHEMA_VERSION)

ROOT = os.path.dirname(os.path.abspath(__file__))

SHIP_PARTITION = "refined13"       # frozen (D23): no candidate, no selection step
GAP_POPULATION = "JPT"             # the held-out population sentence 7.1(b) is built from
# D24's surviving per-group bar, the one D37 did not withdraw: the top-1 among genomes given
# an answer that every group of a candidate partition with **more** groups must clear for
# that partition to be adopted (D22's rule, at the 0.1% rounding the study used). It drives
# a build-time notice to the operator and nothing else: no build and no read is ever refused
# over it. It lives here, in the builder, so no reader path can consult it — the reader
# imports nothing from this module (spec test 14b) — and it is not on the static allow-list
# of hand-typed floats, being a whole percent.
UPGRADE_BAR_PERCENT = 93
UPGRADE_BAR_PLACES = 1             # D22's 0.1% rounding, so 0.92982 reads as the bar, not below it
RELEASE = "1000 Genomes phase 3, 20130502"
ASSEMBLY = "GRCh37"

# Marker selection (the prototype's parameters, research 5.2; not re-invented here).
MAF_MIN = 0.05
AF_PREFILTER = 0.02
R2_MAX = 0.1
SMOOTH = 1.0
LD_WIN = 100
LD_STEP = 50
SPACING_BP = 1000
SEED = 20130502
DEFAULT_MARKERS = 20000
MAX_AUTOSOME = 22
FLOOR_TOLERANCE = 0.01             # D21: one percentage point, compared unrounded
N_DROPOUT_FRACTIONS = 6            # D26: the measured grid the floor is chosen from
LD_REGION_COLUMNS = 3              # chrom start end

# Downloads. The autosome VCFs come from the AWS Open Data mirror of the IGSR release the
# study measured (research 3, 9.1); the mask and sample panel from the IGSR FTP release
# directory (research 9.1, 9.2).
VCF_DIR_URL = "https://1000genomes.s3.amazonaws.com/release/20130502/"
VCF_NAME = ("ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5a.20130502"
            ".genotypes.vcf.gz")
FTP_DIR_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
MASK_URL = (FTP_DIR_URL + "supporting/accessible_genome_masks/"
            "20140520.strict_mask.autosomes.bed")
PANEL_URL = FTP_DIR_URL + "integrated_call_samples_v3.20130502.ALL.panel"
SOURCE_URLS = [VCF_DIR_URL, MASK_URL, PANEL_URL]
FETCH_RETRIES = 1
DOWNLOAD_TIMEOUT_S = 120
DOWNLOAD_CHUNK = 1 << 20
MD5_READ_BYTES = 256
STREAM_BUFFER = 1 << 20
SITE_COLUMNS = 3                   # pos, ref, alt from `bcftools query -f`
GT_CHARS = 3                       # "0|1": allele, separator, allele
PANEL_MIN_COLUMNS = 3              # sample, pop, super_pop
PLOIDY = 2                         # ALT copies per diploid genotype
FREQ_PLACES = 4                    # the db stores frequencies to 4 places
# Sanity floors for files the publisher ships no checksum for (research 3: chr22 is
# 214,453,750 bytes, the mask 120,177,797, the panel file 55,156).
VCF_MIN_BYTES = 50_000_000
TBI_MIN_BYTES = 10_000
MASK_MIN_BYTES = 100_000_000
PANEL_MIN_BYTES = 50_000

DEFAULT_LD_REGIONS = os.path.join(ROOT, "ld_regions_price2008_grch37.txt")
LD_REGIONS_REASON_NONE = ("no long-range-LD region list from the primary table "
                          "(Price et al. 2008) was supplied to the build")

FLAGGED_FIELD = "flagged_by_shipped_rule"       # the top-six re-measurement (D32)
DOC_BEGIN = "<!-- measured-figures:begin -->"
DOC_END = "<!-- measured-figures:end -->"
DOC_DEFAULT = os.path.join(ROOT, "mcp_server", "FINER_ANCESTRY_DATA.md")


def log(msg: object) -> None:
    print(msg, flush=True)


# ── the sqlite panel ──────────────────────────────────────────────────────────────────
_SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE populations (ord INTEGER PRIMARY KEY, pop TEXT, superpop TEXT,
                          n_samples INTEGER, description TEXT);
CREATE TABLE groups (group_id TEXT PRIMARY KEY, label TEXT, members TEXT);
CREATE TABLE group_accuracy (group_id TEXT PRIMARY KEY, n INTEGER, top1_all REAL,
                             ci_all_lo REAL, ci_all_hi REAL, n_placed INTEGER,
                             n_flagged INTEGER, n_flagged_reported INTEGER,
                             n_not_placed INTEGER, n_correct_placed INTEGER,
                             top1_placed REAL, ci_placed_lo REAL, ci_placed_hi REAL);
CREATE TABLE reference_gap_test (population TEXT, n INTEGER, nearest_called TEXT,
                                 nearest_called_n INTEGER, flagged_n INTEGER,
                                 median_posterior REAL);
CREATE TABLE markers (id INTEGER PRIMARY KEY, chrom INTEGER, pos INTEGER, ref TEXT,
                      alt TEXT, freqs TEXT);
CREATE INDEX idx_markers_pos ON markers(chrom, pos);
"""

_GROUP_ACCURACY_COLUMNS = ("n", "top1_all", "ci_all_lo", "ci_all_hi", "n_placed",
                           "n_flagged", "n_flagged_reported", "n_not_placed",
                           "n_correct_placed", "top1_placed", "ci_placed_lo",
                           "ci_placed_hi")
_GAP_COLUMNS = ("population", "n", "nearest_called", "nearest_called_n", "flagged_n",
                "median_posterior")


def meta_text(value: object) -> str:
    """`meta.value` is text: structures as compact JSON, numbers as their repr."""
    if isinstance(value, (dict, list)):
        return json.dumps(value, sort_keys=True, separators=(",", ":"))
    return str(value)


def write_panel_db(path: str, *, populations: Sequence[Population], groups: Sequence[str],
                   markers: Sequence[PanelMarker], meta: Mapping[str, object],
                   group_accuracy: Mapping[str, Mapping[str, float | int | None]],
                   reference_gap_test: Mapping[str, str | int | float]) -> str:
    """Write the panel of spec section 4 atomically.

    `populations` is `(pop, superpop, n_samples)` in `ord` order and `groups` a list of
    `group_id`s. Descriptions and labels are **not** parameters: they are always written
    from `POPULATION_DESCRIPTIONS` and `GROUP_LABELS`, so every db — a fixture's included —
    carries the reviewed text users are shown, and an unknown code or group raises.
    """
    for pop, _, _ in populations:
        if pop not in POPULATION_DESCRIPTIONS:
            raise ValueError(f"no reviewed description for population {pop!r} "
                             "(mcp_server/finer_ancestry.py POPULATION_DESCRIPTIONS)")
    for gid in groups:
        if gid not in GROUP_LABELS:
            raise ValueError(f"no reviewed label for group {gid!r} "
                             "(mcp_server/finer_ancestry.py GROUP_LABELS)")
    tmp = path + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    con = sqlite3.connect(tmp)
    closed = False
    try:
        con.executescript(_SCHEMA)
        con.executemany("INSERT INTO meta VALUES (?,?)",
                        [(k, meta_text(v)) for k, v in sorted(meta.items())])
        con.executemany("INSERT INTO populations VALUES (?,?,?,?,?)",
                        [(i, pop, sup, n, POPULATION_DESCRIPTIONS[pop])
                         for i, (pop, sup, n) in enumerate(populations)])
        con.executemany("INSERT INTO groups VALUES (?,?,?)",
                        [(gid, GROUP_LABELS[gid],
                          json.dumps(gid.split("+"), separators=(",", ":")))
                         for gid in sorted(groups)])
        con.executemany(
            "INSERT INTO group_accuracy VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
            [tuple([gid] + [group_accuracy[gid].get(c) for c in _GROUP_ACCURACY_COLUMNS])
             for gid in sorted(group_accuracy)])
        con.execute("INSERT INTO reference_gap_test VALUES (?,?,?,?,?,?)",
                    tuple(reference_gap_test.get(c) for c in _GAP_COLUMNS))
        rows = sorted(markers, key=lambda r: (int(r[0]), int(r[1])))
        con.executemany(
            "INSERT INTO markers(chrom,pos,ref,alt,freqs) VALUES (?,?,?,?,?)",
            [(int(c), int(p), ref, alt,
              json.dumps([float(f) for f in freqs], separators=(",", ":")))
             for c, p, ref, alt, freqs in rows])
        con.commit()
        con.close()
        closed = True
        fd = os.open(tmp, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
        os.replace(tmp, path)
    except BaseException:
        if not closed:
            con.close()
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    return path


# ── results.json -> db rows ───────────────────────────────────────────────────────────
def _median(values: Sequence[float]) -> float:
    """Standard median; the mean of the two middle values for an even count."""
    s = sorted(values)
    mid = len(s) // 2
    if len(s) % 2:
        return s[mid]
    return (s[mid - 1] + s[mid]) / 2


def _record(value: object) -> Mapping[str, object]:
    """Read an optional JSON object without assuming types for its values."""
    if isinstance(value, dict) and all(isinstance(key, str) for key in value):
        return value
    return {}


def _is_number(value: object) -> TypeGuard[float]:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _number(value: object) -> float:
    if isinstance(value, (int, float, str)):
        return float(value)
    raise TypeError(f"expected a numeric value, got {value!r}")


def _integer(value: object) -> int:
    if isinstance(value, (int, float, str)):
        return int(value)
    raise TypeError(f"expected an integer value, got {value!r}")


def backcross_cells(results: Mapping[str, object], populations: Sequence[Population], *,
                    cross_continental: bool) -> dict[str, float]:
    """The simulated backcross cells of one scope, as `{key: flagged fraction}`.

    One rule for both scopes (D32, D36): the `admix_sim` keys ending in `:backcross` whose
    two parent populations' superpopulations differ (cross-continental) or agree
    (same-continent, same-group pairs included, so the span D36 quotes is the whole
    same-continent span). The fraction is the top-six re-measurement
    `flagged_by_shipped_rule` — the rule that actually ships — never the all-pairs
    `flagged_by_rule` D12's 54-97% came from.
    """
    sim = _record(results.get("admix_sim"))
    if not sim:
        raise ValueError("results.json has no admix_sim block: the admixture-detection "
                         "figures the mandatory wording quotes cannot be computed")
    sup = {pop: s for pop, s, _ in populations}
    out = {}
    for key, raw_cell in sorted(sim.items()):
        base, _, kind = key.rpartition(":")
        if kind != "backcross":
            continue
        a, _, b = base.partition("x")
        for parent in (a, b):
            if parent not in sup:
                raise ValueError(f"admix_sim cell {key!r} names population {parent!r}, "
                                 "which is not in the panel's populations")
        if a == b or (sup[a] != sup[b]) != cross_continental:
            continue
        cell = _record(raw_cell)
        if FLAGGED_FIELD not in cell:
            raise ValueError(f"admix_sim cell {key!r} has no {FLAGGED_FIELD}: the study "
                             "was not re-measured with the shipped top-six rule (D32)")
        value = cell[FLAGGED_FIELD]
        if not _is_number(value) or value < 0 or value > 1:
            raise ValueError(f"admix_sim cell {key!r} has {FLAGGED_FIELD}={value!r}, "
                             "which is not a fraction")
        out[key] = float(value)
    if not out:
        scope = "cross-continental" if cross_continental else "same-continent"
        raise ValueError(f"results.json has no {scope} :backcross cell: the mandatory "
                         "admixture-detection sentence has no measured range")
    return out


def admix_figures(results: Mapping[str, object], populations: Sequence[Population]) -> AdmixFigures:
    """The five `meta` figures the D30/D32/D36 qualifier sentence is rendered from, plus
    the per-cell values the builder logs and the data doc shows."""
    across = backcross_cells(results, populations, cross_continental=True)
    within = backcross_cells(results, populations, cross_continental=False)
    across_values, within_values = list(across.values()), list(within.values())
    within_mid = _median(within_values)
    cells: dict[str, BackcrossCell] = {
        k: {"scope": "cross_continental", "flagged": v} for k, v in across.items()}
    cells.update({k: {"scope": "same_continent", "flagged": v}
                  for k, v in within.items()})
    return {"admix_xcont_backcross_min": min(across_values),
            "admix_xcont_backcross_max": max(across_values),
            "admix_within_backcross_median": within_mid,
            "admix_within_backcross_min": min(within_values),
            "admix_within_backcross_max": max(within_values),
            "admix_backcross_cells": cells}


def admix_log_lines(results: Mapping[str, object], populations: Sequence[Population]) -> list[str]:
    """D36: the same-continent backcross flag rates are reported, never a gate. They are
    logged beside the cross-continental ones so the owner sees both scopes of the sentence
    the tool will show."""
    figures = admix_figures(results, populations)
    lines = []
    for scope in ("cross_continental", "same_continent"):
        cells = {k: v["flagged"] for k, v in figures["admix_backcross_cells"].items()
                 if v["scope"] == scope}
        detail = ", ".join(f"{k} {v:.2f}" for k, v in sorted(cells.items()))
        lines.append(f"admixture detection ({scope.replace('_', '-')}): "
                     f"median {_median(list(cells.values())):.2f}, "
                     f"min {min(cells.values()):.2f}, max {max(cells.values()):.2f} "
                     f"[{detail}]")
    return lines


def rule_floor(clustered_dropout: Mapping[str, object] | None, baseline_top1_placed: float | None) -> float | None:
    """D21/D26: the lowest **measured** usable fraction at which clustered dropout costs at
    most one percentage point, under the worse of the two clustered schemes. No
    interpolation, and `random` does not vote. `None` when no measured point qualifies.
    """
    schemes = _record(clustered_dropout.get("schemes")) if clustered_dropout else {}
    floor_schemes = ("contiguous_blocks", "whole_chromosomes")
    sets = {}
    by_scheme: dict[str, list[Mapping[str, object]]] = {}
    for name in floor_schemes:
        cells = schemes.get(name)
        if not isinstance(cells, (list, tuple)) or not cells:
            raise ValueError(f"clustered_dropout has no {name} cells")
        by_scheme[name] = [_record(cell) for cell in cells]
        sets[name] = {_number(c["fraction"]) for c in by_scheme[name]}
    if sets[floor_schemes[0]] != sets[floor_schemes[1]]:
        raise ValueError("the clustered-dropout schemes measure different dropout "
                         f"fractions ({sorted(sets[floor_schemes[0]])} against "
                         f"{sorted(sets[floor_schemes[1]])}): the floor rule has no "
                         "common grid to choose from")
    fractions = sets[floor_schemes[0]]
    if len(fractions) != N_DROPOUT_FRACTIONS:
        raise ValueError(f"the clustered-dropout grid has {len(fractions)} fractions, "
                         f"not the {N_DROPOUT_FRACTIONS} the floor rule is defined on "
                         "(D26)")
    qualifying = []
    for f in sorted(fractions, reverse=True):
        ok = True
        for name in floor_schemes:
            cell = next(c for c in by_scheme[name] if _number(c["fraction"]) == f)
            mean = cell.get("top1_placed")
            if mean is None:
                ok = False
                continue
            if baseline_top1_placed is None:
                raise TypeError("placed accuracy is missing from the dropout baseline")
            if not isinstance(mean, (int, float)):
                raise TypeError(f"expected numeric top1_placed, got {mean!r}")
            if baseline_top1_placed - mean > FLOOR_TOLERANCE + EPS:
                ok = False
        if ok:
            qualifying.append(round(1 - f, FRACTION_PLACES))
    return min(qualifying) if qualifying else None


def results_to_db_inputs(results: Results, *, populations: Sequence[Population],
                         chroms: Sequence[str | int], n_markers: int, group_threshold: float,
                         ld: LDSetting, results_sha256: str, build_date: str) -> PanelDbInputs:
    """`results.json` -> the `meta`, `group_accuracy` and `reference_gap_test` inputs of
    `write_panel_db`.

    Each figure has exactly one source (test 15 separates them with sentinels):
    `top1_all` / `ci_all_*` / `overall_accuracy` come from `confusion_groups_posterior`
    (the summed-group-posterior rule with no flag and no abstention, shown only as "if
    every genome were given an answer"), every `*_placed` / `n_flagged` figure from
    `shipped_rule` (the rule that ships), and nothing at all from `candidate_partitions`
    or `confusion_groups`, which are the mapped rule and differ.
    """
    cgp = results["confusion_groups_posterior"]
    shipped = results["shipped_rule"]
    groups = list(cgp["groups"])
    excluded, effect, reason = ld
    accuracy = {}
    for gid in groups:
        per = cgp["per_group"][gid]
        sr = shipped["per_group"][gid]
        ci_all, ci_placed = per["ci"], sr.get("ci_placed") or (None, None)
        accuracy[gid] = {
            "n": per["n"], "top1_all": per["top1"],
            "ci_all_lo": ci_all[0], "ci_all_hi": ci_all[1],
            "n_placed": sr["n_placed"], "n_flagged": sr["n_flagged"],
            "n_flagged_reported": sr["n_flagged_reported"],
            "n_not_placed": sr["n_not_placed"],
            "n_correct_placed": sr["n_correct_placed"],
            "top1_placed": sr["top1_placed"],
            "ci_placed_lo": ci_placed[0], "ci_placed_hi": ci_placed[1]}
    gap = results["leave_one_pop_out"][GAP_POPULATION]
    calls = sorted(gap["nearest_calls"], key=lambda kv: (-kv[1], kv[0]))
    gap_row: dict[str, str | int | float] = {"population": GAP_POPULATION, "n": gap["n"],
               "nearest_called": calls[0][0], "nearest_called_n": calls[0][1],
               "flagged_n": round(gap["flagged_by_rule"] * gap["n"]),
               "median_posterior": gap["median_posterior"]}
    sr_all = shipped["overall"]
    dropout = results["clustered_dropout"].copy()
    dropout["rule_floor"] = rule_floor(dropout, sr_all["top1_placed"])
    overall_ci = sr_all["ci_placed"]
    if overall_ci is None:
        raise TypeError("the overall placed accuracy has no confidence interval")
    meta = {
        "schema_version": SCHEMA_VERSION, "release": RELEASE, "assembly": ASSEMBLY,
        "source_urls": list(SOURCE_URLS), "build_date": build_date,
        "n_markers": n_markers, "n_reference_samples": results["meta"]["n_samples"],
        "chroms": ",".join(str(c) for c in chroms), "partition": SHIP_PARTITION,
        "temper": results["calibration_tempered"]["T_mean"],
        "group_threshold": group_threshold,
        "admix_margin_threshold": results["admix_threshold_per_marker"],
        "mix_topn": MIX_TOPN, "min_usable_fraction": MIN_USABLE_FRACTION,
        "maf_min": results["meta"]["maf_min"], "r2_max": results["meta"]["r2_max"],
        "ld_regions_excluded": excluded, "ld_effect": effect,
        "ld_regions_reason": reason,
        "overall_accuracy": cgp["overall"], "overall_ci_lo": cgp["overall_ci"][0],
        "overall_ci_hi": cgp["overall_ci"][1],
        "overall_n_placed": sr_all["n_placed"],
        "overall_n_flagged": sr_all["n_flagged"],
        "overall_n_flagged_reported": sr_all["n_flagged_reported"],
        "overall_n_not_placed": sr_all["n_not_placed"],
        "overall_n_correct_placed": sr_all["n_correct_placed"],
        "overall_top1_placed": sr_all["top1_placed"],
        "overall_ci_placed_lo": overall_ci[0],
        "overall_ci_placed_hi": overall_ci[1],
        "clustered_dropout": dropout, "results_sha256": results_sha256,
        "study_n_folds": results["meta"]["nfold"], "main_n": results["meta"]["main_n"]}
    meta.update(admix_figures(results, populations))
    return {"groups": groups, "group_accuracy": accuracy,
            "reference_gap_test": gap_row, "meta": meta}


def validate_results(results: Mapping[str, object], *, n_markers: int, chroms: Sequence[str | int],
                     group_threshold: float, populations: Sequence[Population],
                     allow_partial: bool = False) -> list[str]:
    """Everything the CLI refuses a `results.json` for (spec section 5 "Rules").

    Returns the warnings worth printing. There is **no accuracy gate** (D24, and D37 which
    withdrew the reader's 90% floor): a group's measured accuracy, however low, is written
    and published — in the response caveats and in `FINER_ANCESTRY_DATA.md` — to the person
    placed in it, and no accuracy figure makes the reader withhold the section. A group
    below `UPGRADE_BAR_PERCENT` is **noticed**, because the operator is the one person who
    can act on it, by choosing a different partition; the notice says in so many words that
    the panel is written, the section ships and the figure reaches the person.

    What is refused is missing or inconsistent data: a different partition, a different
    marker count, a group with no quotable accuracy, a missing study block, a gap row that
    would make sentence 7.1(b) false, and fewer than 22 autosomes without `--allow-partial`.
    """
    if results.get("ship_partition") != SHIP_PARTITION:
        raise ValueError(f"results.json ship_partition is "
                         f"{results.get('ship_partition')!r}, not {SHIP_PARTITION!r} "
                         "(the partition is frozen, D23)")
    cgp = _record(results.get("confusion_groups_posterior"))
    raw_groups = cgp.get("groups")
    groups = set(raw_groups) if isinstance(raw_groups, (tuple, list, set)) else set()
    if groups != set(GROUP_LABELS):
        raise ValueError("results.json groups are not the configured partition: "
                         f"missing {sorted(set(GROUP_LABELS) - groups)}, "
                         f"unexpected {sorted(groups - set(GROUP_LABELS))}")
    metadata = _record(results.get("meta"))
    main_n = metadata.get("main_n")
    if main_n is None:
        raise ValueError("results.json has no meta.main_n: it was not produced by this "
                         "builder's `measure` stage and the marker count cannot be "
                         "checked")
    if _integer(main_n) != n_markers:
        raise ValueError(f"results.json measured {main_n} markers, but {n_markers} are "
                         "being written")
    raw_chroms = metadata.get("chroms")
    measured = [str(c) for c in raw_chroms] if isinstance(raw_chroms, (list, tuple)) else []
    if measured != [str(c) for c in chroms]:
        raise ValueError(f"results.json measured chromosomes {measured}, but "
                         f"{[str(c) for c in chroms]} are being written")
    for key in ("shipped_rule", "clustered_dropout"):
        if not results.get(key):
            raise ValueError(f"results.json has no {key} block")
    if not _record(results["clustered_dropout"]).get("schemes"):
        raise ValueError("results.json clustered_dropout has no measured schemes")
    shipped = _record(results["shipped_rule"])
    by_group = _record(shipped.get("per_group"))
    warnings = []
    for gid in sorted(groups):
        raw_sr = by_group.get(gid)
        if raw_sr is None:
            raise ValueError(f"results.json shipped_rule has no row for group {gid}")
        sr = _record(raw_sr)
        top1_placed = sr.get("top1_placed")
        if not sr.get("n_placed") or top1_placed is None:
            raise ValueError(f"group {gid} was given no group answer in the study "
                             "(n_placed == 0): it has no accuracy to quote, so the db is "
                             "not written")
        if not isinstance(top1_placed, (int, float)):
            raise TypeError(f"expected numeric top1_placed, got {top1_placed!r}")
        if round(PERCENT * top1_placed, UPGRADE_BAR_PLACES) < UPGRADE_BAR_PERCENT:
            warnings.append(
                f"group {gid} measures {_pct(top1_placed)} top-1 among genomes given "
                f"an answer, below the {UPGRADE_BAR_PERCENT}% per-group bar that a "
                "partition with more groups must clear to be adopted (D22/D24). Published, "
                "not withheld (D37): the panel is written, the section ships, and this "
                "figure is what the people placed in that group are told. The only thing "
                "to act on here is the choice of partition")
    gap = _record(_record(results.get("leave_one_pop_out")).get(GAP_POPULATION))
    if not gap:
        raise ValueError(f"results.json has no leave_one_pop_out[{GAP_POPULATION!r}]: "
                         "the mandatory reference-gap sentence cannot be built")
    n_samples = {pop: n for pop, _, n in populations}.get(GAP_POPULATION)
    if gap.get("n") != n_samples:
        raise ValueError(f"the {GAP_POPULATION} gap test covers {gap.get('n')} genomes "
                         f"but the panel has {n_samples} {GAP_POPULATION} samples")
    gap_median = gap.get("median_posterior")
    if not isinstance(gap_median, (int, float)) or gap_median < group_threshold:
        raise ValueError(f"the {GAP_POPULATION} gap test median posterior "
                         f"{gap.get('median_posterior')} is below the group threshold "
                         f"{group_threshold}: sentence 7.1(b)'s \"with a confident-looking "
                         "score\" would not be true")
    admix_figures(results, populations)      # raises on missing or malformed cells
    present = sorted(int(c) for c in chroms)
    if not allow_partial and present != list(range(1, MAX_AUTOSOME + 1)):
        raise ValueError(f"only {len(present)} autosomes present ({present}); the shipped "
                         "panel is genome-wide (D7). Pass --allow-partial to write a "
                         "partial panel for testing")
    return warnings


# ── long-range LD regions ─────────────────────────────────────────────────────────────
def read_ld_regions(path: Path) -> list[Region]:
    """Parse the committed Price et al. 2008 region list. The header is mandatory: the
    paper predates GRCh37, so a file with no stated assembly is refused rather than
    assumed (D10)."""
    regions, assembly = [], None
    with open(path) as fh:
        for ln, line in enumerate(fh, start=1):
            line = line.strip()
            if line.startswith("#"):
                key, _, value = line.lstrip("#").strip().partition(":")
                if key.strip() == "assembly":
                    assembly = value.strip()
                continue
            if not line:
                continue
            parts = line.split()
            if len(parts) < LD_REGION_COLUMNS:
                raise ValueError(f"{path}:{ln}: expected chrom start end")
            chrom, start, end = int(parts[0]), int(parts[1]), int(parts[2])
            if not 1 <= chrom <= MAX_AUTOSOME:
                raise ValueError(f"{path}:{ln}: chromosome {chrom} is not an autosome")
            if start >= end:
                raise ValueError(f"{path}:{ln}: start {start} is not before end {end}")
            regions.append((chrom, start, end))
    if assembly is None:
        raise ValueError(f"{path} has no '# assembly:' header; the builder never guesses "
                         "an assembly (D10)")
    if assembly != ASSEMBLY:
        raise ValueError(f"{path} is in assembly {assembly!r}, not {ASSEMBLY!r}")
    return regions


def drop_ld_regions(markers: Sequence[T], regions: Sequence[Region]) -> list[T]:
    """Markers outside every long-range-LD region (boundaries inclusive)."""
    by_chrom: dict[int, list[tuple[int, int]]] = {}
    for chrom, start, end in regions:
        by_chrom.setdefault(int(chrom), []).append((int(start), int(end)))
    for spans in by_chrom.values():
        spans.sort()
    out = []
    for row in markers:
        chrom, pos = _integer(row[0]), _integer(row[1])
        if any(start <= pos <= end for start, end in by_chrom.get(chrom, [])):
            continue
        out.append(row)
    return out


def ld_setting_from_done(done_by_chrom: Mapping[str, Extraction] | Mapping[int, Extraction]) -> LDSetting:
    """`(ld_regions_excluded, ld_effect, ld_regions_reason)` from what `extract` recorded,
    so a panel can never be labelled differently from how it was built. Chromosomes that
    disagree are an error, not a majority vote."""
    seen: dict[str, list[str]] = {}
    for chrom, done in sorted(done_by_chrom.items(), key=lambda kv: int(kv[0])):
        sha = ((done.get("params") or {}).get("ld_regions_sha256")
               or done.get("ld_regions_sha256") or "none")
        seen.setdefault(str(sha), []).append(str(chrom))
    if len(seen) != 1:
        detail = "; ".join(f"{k}: chromosomes {','.join(v)}" for k, v in sorted(seen.items()))
        raise ValueError("the extracted chromosomes disagree about the long-range-LD "
                         f"region list ({detail}); re-extract them with one setting")
    value = next(iter(seen))
    if value == "none":
        return "none", "unmeasured", LD_REGIONS_REASON_NONE
    return "price2008", "not_applicable", ""


# ── the data doc's generated region ───────────────────────────────────────────────────
def _db_rows(con: sqlite3.Connection, sql: str) -> list[sqlite3.Row]:
    con.row_factory = sqlite3.Row
    return con.execute(sql).fetchall()


def _read_meta(con: sqlite3.Connection) -> dict[str, str]:
    return {k: v for k, v in con.execute("SELECT key, value FROM meta")}


def _pct(x: str | float | None) -> str:
    return "n/a" if x is None else f"{PERCENT * float(x):.1f}%"


def render_measured_figures(db_path: Path) -> str:
    """The data doc's generated region, rendered from a built db (spec section 10).

    Refuses a partial panel (D20): the five-chromosome study's figures must never reach the
    document readers cite.
    """
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        meta = _read_meta(con)
        chroms = [c for c in (meta.get("chroms") or "").split(",") if c]
        if len(chroms) < MAX_AUTOSOME:
            raise ValueError(f"{db_path} covers {len(chroms)} autosomes; no figure from a "
                             "partial panel goes into the data document (D20)")
        groups = {r["group_id"]: r for r in _db_rows(con, "SELECT * FROM groups")}
        acc = _db_rows(con, "SELECT * FROM group_accuracy ORDER BY group_id")
        dropout = json.loads(meta.get("clustered_dropout") or "{}")
        cells = json.loads(meta.get("admix_backcross_cells") or "{}")
    finally:
        con.close()
    out = [f"<!-- measured-figures:results_sha256={meta['results_sha256']} -->", "",
           f"Measured on {meta['n_markers']} markers from chromosomes {meta['chroms']} "
           f"of {meta['release']}, built {meta['build_date']}, on "
           f"{meta['n_reference_samples']} reference samples in "
           f"{meta['study_n_folds']} held-out folds. Every number below is generated from "
           "the panel by `build_finer_ancestry.py table`.", "",
           "### Accuracy by group", "",
           "| group | held-out samples | given a group answer | top-1 among those "
           "answers (95% CI) | if every genome were given an answer | flagged but "
           "answered |",
           "|---|---|---|---|---|---|"]
    for row in acc:
        group = groups.get(row["group_id"])
        label = group["label"] if group is not None else row["group_id"]
        share = None if not row["n"] else row["n_placed"] / row["n"]
        out.append(f"| {row['group_id']} ({label}) | {row['n']} | {_pct(share)} | "
                   f"{_pct(row['top1_placed'])} ({_pct(row['ci_placed_lo'])}-"
                   f"{_pct(row['ci_placed_hi'])}) | {_pct(row['top1_all'])} | "
                   f"{row['n_flagged_reported']} |")
    placed_share = (int(meta["overall_n_placed"]) / int(meta["n_reference_samples"]))
    out += ["",
            f"Overall: {_pct(meta['overall_top1_placed'])} top-1 among genomes given an "
            f"answer ({_pct(meta['overall_ci_placed_lo'])}-"
            f"{_pct(meta['overall_ci_placed_hi'])}), on the "
            f"{_pct(placed_share)} of reference samples that were given one; "
            f"{_pct(meta['overall_accuracy'])} "
            f"({_pct(meta['overall_ci_lo'])}-{_pct(meta['overall_ci_hi'])}) if every "
            "genome were given an answer. Partition: "
            f"{meta['partition']}.", "",
            "### Detection of recent mixed ancestry", "",
            "Simulated backcrosses (one grandparent from another population), scored with "
            "the shipped top-six mixture rule and the shipped threshold — the same rule "
            "the section applies:", "",
            "- one grandparent from a different continent: flagged in "
            f"{_pct(meta['admix_xcont_backcross_min'])} to "
            f"{_pct(meta['admix_xcont_backcross_max'])} of simulated genomes;",
            "- one grandparent from a different reference population on the same "
            f"continent: median {_pct(meta['admix_within_backcross_median'])}, range "
            f"{_pct(meta['admix_within_backcross_min'])} to "
            f"{_pct(meta['admix_within_backcross_max'])}.", "",
            "| simulated pair | scope | flagged |", "|---|---|---|"]
    for key in sorted(cells):
        out.append(f"| {key} | {cells[key]['scope'].replace('_', ' ')} | "
                   f"{_pct(cells[key]['flagged'])} |")
    out += ["", "### Marker selection and long-range LD", "",
            f"- long-range-LD regions excluded: {meta['ld_regions_excluded']}; measured "
            f"effect of not excluding them: {meta['ld_effect']}"
            + (f" ({meta['ld_regions_reason']})" if meta.get("ld_regions_reason") else ""),
            f"- MAF floor {meta['maf_min']}, LD prune r2 < {meta['r2_max']}, "
            f"temperature {meta['temper']}, group threshold {meta['group_threshold']}, "
            f"mixture-margin threshold {meta['admix_margin_threshold']}", "",
            "### Clustered dropout (D16, D21, D26)", "",
            "| scheme | usable fraction | top-1 among placed | given an answer | change "
            "against no dropout |", "|---|---|---|---|---|"]
    for scheme in sorted(dropout.get("schemes") or {}):
        for cell in sorted(dropout["schemes"][scheme], key=lambda c: -float(c["fraction"])):
            out.append(f"| {scheme} | {1 - float(cell['fraction']):.2f} | "
                       f"{_pct(cell.get('top1_placed'))} | "
                       f"{_pct(cell.get('placed_fraction'))} | "
                       f"{_pct(cell.get('delta_top1_placed'))} |")
    floor = dropout.get("rule_floor")
    out += ["",
            (f"Floor rule (D21/D26): the lowest measured usable fraction within one "
             f"percentage point of the no-dropout figure under the worse clustered scheme "
             f"is {floor}."
             if floor is not None else
             "Floor rule (D21/D26): the clustered-dropout experiment was run and did not "
             "support a value, so the usable-marker floor stays at its provisional "
             f"setting of {meta['min_usable_fraction']}."), ""]
    return "\n".join(out)


def write_doc_region(doc_path: str, text: str) -> str:
    """Replace exactly the text between the two marker lines; fail if either is absent."""
    with open(doc_path) as fh:
        doc = fh.read()
    begin, end = doc.find(DOC_BEGIN), doc.find(DOC_END)
    if begin < 0 or end < 0 or end < begin:
        raise ValueError(f"{doc_path} has no {DOC_BEGIN} / {DOC_END} marker pair")
    head = doc[:begin + len(DOC_BEGIN)]
    tail = doc[end:]
    with open(doc_path, "w") as fh:
        fh.write(head + "\n" + text.strip("\n") + "\n" + tail)
    return doc_path


# ── downloads and external tools ──────────────────────────────────────────────────────
# `download` and `run` are module-level on purpose: the hermetic tests replace them, so no
# test needs the network or bcftools (test 13b). Nothing else in this file shells out.
def download(url: str, dest: Path) -> int:
    """Fetch `url` to `dest`. Returns the number of bytes written."""
    import urllib.request
    with urllib.request.urlopen(url, timeout=DOWNLOAD_TIMEOUT_S) as src, \
            open(dest, "wb") as out:
        total = 0
        while True:
            chunk = src.read(DOWNLOAD_CHUNK)
            if not chunk:
                break
            out.write(chunk)
            total += len(chunk)
    return total


def run(cmd: Sequence[str], **kw: Unpack[RunOptions]) -> subprocess.CompletedProcess[str]:
    """Run an external tool (bcftools, tabix, bgzip)."""
    import subprocess
    return subprocess.run(cmd, **kw)


def popen(cmd: Sequence[str], **kw: Unpack[ProcessOptions]) -> subprocess.Popen[str]:
    """Stream an external tool's stdout."""
    import subprocess
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True,
                            bufsize=STREAM_BUFFER, **kw)


def _digest(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(DOWNLOAD_CHUNK), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_file(path: Path) -> str:
    return _digest(path, "sha256")


def published_md5(url: str) -> str | None:
    """The md5 published beside a release file, or None when the publisher ships none.

    Measured on 2026-12-10: the phase 3 release directory serves no `*.md5` for the
    autosome VCFs (404 on both the S3 mirror and the EBI FTP host), so this returns None
    there and the size plus index/header check below is what verifies the file. The attempt
    stays, because a published checksum is the stronger check when it exists.
    """
    import urllib.error
    try:
        import urllib.request
        with urllib.request.urlopen(url + ".md5", timeout=DOWNLOAD_TIMEOUT_S) as fh:
            text = fh.read(MD5_READ_BYTES).decode().split()
        return text[0] if text else None
    except (urllib.error.URLError, OSError, ValueError, UnicodeDecodeError) as e:
        log(f"  no published md5 for {os.path.basename(url)} ({e}); "
            "verifying by size and by reading the file instead")
        return None


def fetch_file(url: str, dest: str, *, min_bytes: int,
               check: Callable[[str], bool] | None = None) -> str:
    """Download `url` to `dest` unless a local copy already passes the same checks.

    Writes `dest.part` and renames on success; a failure removes the `.part` and raises
    naming the file. One retry, no more (the spec forbids a silent retry loop).
    """
    if os.path.exists(dest) and _file_ok(dest, min_bytes=min_bytes, check=check):
        log(f"  reusing {os.path.basename(dest)} ({os.path.getsize(dest)} bytes)")
        return dest
    md5 = published_md5(url)
    part = dest + ".part"
    last = None
    for attempt in range(FETCH_RETRIES + 1):
        try:
            log(f"  fetching {url}")
            download(url, part)
            if md5 is not None:
                got = _digest(part, "md5")
                if got != md5:
                    raise RuntimeError(f"md5 mismatch for {os.path.basename(dest)}: "
                                       f"published {md5}, downloaded {got}")
            os.replace(part, dest)
            if not _file_ok(dest, min_bytes=min_bytes, check=check):
                raise RuntimeError(f"{os.path.basename(dest)} downloaded but did not pass "
                                   "its sanity check")
            return dest
        except Exception as e:                        # noqa: BLE001 - reported, not hidden
            last = e
            # Neither a half file nor one that failed a check is left behind to be
            # "reused" by the next run.
            for path in (part, dest):
                if os.path.exists(path):
                    os.remove(path)
            log(f"  attempt {attempt + 1} for {os.path.basename(dest)} failed: {e}")
    raise RuntimeError(f"could not fetch {url}: {last}")


def _file_ok(path: str, *, min_bytes: int, check: Callable[[str], bool] | None = None) -> bool:
    if os.path.getsize(path) < min_bytes:
        return False
    return True if check is None else bool(check(path))


def _tbi_ok(vcf: str) -> bool:
    """The index is readable and names the chromosome: `tabix -l` is the cheapest check
    that a VCF plus its index can actually be queried."""
    try:
        out = run(["tabix", "-l", vcf], capture_output=True, text=True)
    except OSError as e:
        raise RuntimeError(f"tabix is not available: {e}") from e
    return out.returncode == 0 and bool(out.stdout.strip())


def _bed_ok(path: Path) -> bool:
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                return len(line.split()) >= LD_REGION_COLUMNS
    return False


def _panel_ok(path: Path) -> bool:
    with open(path) as fh:
        head = fh.readline().split("\t")
        row = fh.readline().split("\t")
    return len(head) >= PANEL_MIN_COLUMNS and len(row) >= PANEL_MIN_COLUMNS


def dl_dir(work: Path) -> str:
    path = os.path.join(work, "dl")
    os.makedirs(path, exist_ok=True)
    return path


def panel_path(args: argparse.Namespace) -> str:
    """`--sample-panel`, else the file `fetch` downloads."""
    return args.sample_panel or os.path.join(dl_dir(args.work),
                                             os.path.basename(PANEL_URL))


def vcf_path(work: Path, chrom: str | int) -> str:
    return os.path.join(dl_dir(work), VCF_NAME.format(c=chrom))


def fetch_vcf(work: Path, chrom: str | int) -> str:
    """A chromosome's VCF and its index (`extract` uses this too, same code)."""
    vcf = vcf_path(work, chrom)
    fetch_file(VCF_DIR_URL + VCF_NAME.format(c=chrom), vcf, min_bytes=VCF_MIN_BYTES)
    fetch_file(VCF_DIR_URL + VCF_NAME.format(c=chrom) + ".tbi", vcf + ".tbi",
               min_bytes=TBI_MIN_BYTES, check=lambda _p: _tbi_ok(vcf))
    return vcf


def fetch_mask(work: Path) -> str:
    return fetch_file(MASK_URL, os.path.join(dl_dir(work), os.path.basename(MASK_URL)),
                      min_bytes=MASK_MIN_BYTES, check=_bed_ok)


def fetch_panel(work: Path) -> str:
    return fetch_file(PANEL_URL, os.path.join(dl_dir(work), os.path.basename(PANEL_URL)),
                      min_bytes=PANEL_MIN_BYTES, check=_panel_ok)


def chrom_list(args: argparse.Namespace) -> list[str]:
    chroms = [c.strip() for c in str(args.chroms).split(",") if c.strip()]
    for c in chroms:
        if not c.isdigit() or not 1 <= int(c) <= MAX_AUTOSOME:
            raise ValueError(f"{c!r} is not an autosome (1-{MAX_AUTOSOME})")
    return chroms


# ── CLI ───────────────────────────────────────────────────────────────────────────────
def cmd_fetch(args: argparse.Namespace) -> int:
    chroms = chrom_list(args)
    log(f"fetch: {len(chroms)} autosomes, the strict mask and the sample panel into "
        f"{dl_dir(args.work)}")
    fetch_mask(args.work)
    fetch_panel(args.work)
    for c in chroms:
        fetch_vcf(args.work, c)
    return 0


def resolve_ld_regions(value: str | None) -> str | None:
    """`--ld-regions`: an explicit file, the literal `none`, or the committed default.

    With no flag and no default file the build stops before doing any work: silently
    building without the exclusion would mislabel the panel (D10/D17).
    """
    if value is None:
        if os.path.exists(DEFAULT_LD_REGIONS):
            return DEFAULT_LD_REGIONS
        raise ValueError(
            f"no long-range-LD region list: {DEFAULT_LD_REGIONS} does not exist, so pass "
            "--ld-regions FILE, or --ld-regions none to build without the exclusion "
            "(the panel then records ld_effect 'unmeasured')")
    if str(value).lower() == "none":
        return None
    if not os.path.exists(value):
        raise ValueError(f"--ld-regions {value} does not exist")
    return value


def extract_params(ld_sha: str) -> dict[str, float | str]:
    """What `done.<c>.json` records, so a rerun can tell whether a chromosome was built
    with this run's parameters."""
    return {"af_prefilter": AF_PREFILTER, "spacing_bp": SPACING_BP, "maf_min": MAF_MIN,
            "ld_win": LD_WIN, "ld_step": LD_STEP, "r2_max": R2_MAX,
            "ld_regions_sha256": ld_sha}


def extract_files(work: Path, chrom: str | int) -> list[str]:
    return [os.path.join(work, name.format(c=chrom))
            for name in ("h0.{c}.npy", "h1.{c}.npy", "pos.{c}.npy", "alleles.{c}.tsv")]


def done_path(work: Path, chrom: str | int) -> str:
    return os.path.join(work, f"done.{chrom}.json")


def read_done(work: Path, chrom: str | int) -> Extraction | None:
    path = done_path(work, chrom)
    if not os.path.exists(path):
        return None
    from pydantic import TypeAdapter

    try:
        with open(path) as fh:
            return TypeAdapter[Extraction](Extraction).validate_json(fh.read())
    except (ValueError, OSError):
        return None


def done_is_reusable(work: Path, chrom: str | int, params: Mapping[str, float | str]) -> bool:
    """A chromosome is skipped only if its marker file exists, every file it lists still
    matches byte for byte, and the parameters are this run's."""
    done = read_done(work, chrom)
    if not done or done.get("params") != params:
        return False
    for path in extract_files(work, chrom):
        rec = (done.get("files") or {}).get(os.path.basename(path))
        if not rec or not os.path.exists(path):
            return False
        if os.path.getsize(path) != rec.get("bytes"):
            return False
        if sha256_file(path) != rec.get("sha256"):
            return False
    return True


def _clear_chrom(work: Path, chrom: str | int) -> None:
    for path in extract_files(work, chrom) + [done_path(work, chrom)]:
        if os.path.exists(path):
            os.remove(path)


def mask_targets(work: Path, mask: Path, chrom: str | int) -> str:
    """A `bcftools -T` targets file holding the strict mask's intervals for one chromosome,
    with the chromosome named as the VCFs name it.

    Measured against the real release on 2026-12-10: the published autosome strict-mask BED
    names chromosomes `chr1`...`chr22`, while the phase 3 VCFs use bare `1`...`22`. Passing
    the BED straight to `bcftools -T` therefore matches nothing and yields no sites at all,
    with no error - so the mask is translated here, once per chromosome, and a chromosome
    the mask does not cover is a loud failure rather than an empty extraction.
    """
    path = os.path.join(work, f"mask.{chrom}.bed")
    if os.path.exists(path) and os.path.getsize(path):
        return path
    want = {f"chr{chrom}", str(chrom)}
    tmp = path + ".part"
    kept = 0
    try:
        with open(mask) as src, open(tmp, "w") as out:
            for line in src:
                if line.startswith(("#", "track", "browser")):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= LD_REGION_COLUMNS and parts[0] in want:
                    out.write(f"{chrom}\t{parts[1]}\t{parts[2]}\n")
                    kept += 1
        if not kept:
            raise ValueError(f"the accessibility mask {mask} has no interval for "
                             f"chromosome {chrom} (it names chromosomes "
                             "differently than expected)")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    log(f"chr{chrom}: {kept} strict-mask intervals")
    return path


def extract_sites(vcf: str, mask: str, chrom: str, regions: Sequence[Region]) -> list[Site]:
    """Steps (a)-(d): biallelic SNVs in the strict mask above the AF prefilter, duplicate
    positions dropped, thinned to SPACING_BP, long-range-LD regions removed."""
    expr = f'TYPE="snp" && N_ALT=1 && AF>={AF_PREFILTER} && AF<={1 - AF_PREFILTER}'
    proc = popen(["bcftools", "query", "-T", mask, "-i", expr,
                  "-f", "%POS\t%REF\t%ALT\n", vcf])
    cand = []
    assert proc.stdout is not None  # popen opens a pipe for stdout.
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) == SITE_COLUMNS and len(parts[1]) == 1 and len(parts[2]) == 1:
            cand.append((int(parts[0]), parts[1], parts[2]))
    proc.wait()
    if proc.returncode:
        raise RuntimeError(f"bcftools failed reading sites on chr{chrom}")
    counts: dict[int, int] = {}
    for pos, _, _ in cand:
        counts[pos] = counts.get(pos, 0) + 1
    dup = {pos for pos, n in counts.items() if n > 1}
    kept, last = [], None
    for pos, ref, alt in cand:
        if pos in dup or (last is not None and pos - last < SPACING_BP):
            continue
        last = pos
        kept.append((chrom, pos, ref, alt))
    before_ld = len(kept)
    if regions:
        kept = drop_ld_regions(kept, regions)
    log(f"chr{chrom}: {len(cand)} candidate biallelic SNVs in the mask with "
        f"AF>={AF_PREFILTER}; {len(dup)} duplicated positions dropped; {before_ld} after "
        f"{SPACING_BP}bp thinning; {len(kept)} after long-range-LD exclusion")
    return [(pos, ref, alt) for _, pos, ref, alt in kept]


def extract_genotypes(vcf: str, work: Path, chrom: str | int,
                      sites: Sequence[Site]) -> tuple[IntArray, IntArray, str]:
    """Step (a) again at the selected sites only, decoding genotypes into two haplotype
    matrices (markers x samples), as the prototype's `extract` does."""
    import numpy as np
    sel = os.path.join(work, f"sites.{chrom}.tsv")
    with open(sel, "w") as fh:
        for pos, _, _ in sites:
            fh.write(f"{chrom}\t{pos}\n")
    run(["bgzip", "-f", sel], check=True)
    run(["tabix", "-s1", "-b2", "-e2", "-f", sel + ".gz"], check=True)
    out = run(["bcftools", "query", "-l", vcf], capture_output=True, text=True, check=True)
    samples = out.stdout
    nsamp = samples.count("\n")
    if not nsamp:
        raise RuntimeError(f"no samples in {vcf}")
    expr = f'TYPE="snp" && N_ALT=1 && AF>={AF_PREFILTER} && AF<={1 - AF_PREFILTER}'
    h0 = np.zeros((len(sites), nsamp), dtype=np.uint8)
    h1 = np.zeros((len(sites), nsamp), dtype=np.uint8)
    idx = {(pos, ref, alt): i for i, (pos, ref, alt) in enumerate(sites)}
    proc = popen(["bcftools", "query", "-T", sel + ".gz", "-i", expr,
                  "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf])
    seen = 0
    assert proc.stdout is not None  # popen opens a pipe for stdout.
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        i = idx.get((int(f[0]), f[1], f[2]))
        if i is None:
            continue
        g = np.frombuffer("".join(f[SITE_COLUMNS:]).encode(),
                          dtype=np.uint8).reshape(nsamp, GT_CHARS)
        h0[i], h1[i] = g[:, 0] - ord("0"), g[:, 2] - ord("0")
        seen += 1
    proc.wait()
    os.remove(sel + ".gz")
    if os.path.exists(sel + ".gz.tbi"):
        os.remove(sel + ".gz.tbi")
    if proc.returncode or seen != len(sites):
        raise RuntimeError(f"bcftools failed reading genotypes on chr{chrom} "
                           f"({seen} of {len(sites)} selected sites)")
    if h0.max() > 1 or h1.max() > 1:
        raise RuntimeError(f"chr{chrom}: unexpected allele codes (not biallelic?)")
    return h0, h1, samples


def extract_chromosome(args: argparse.Namespace, chrom: str, mask: str,
                       regions: Sequence[Region], ld_sha: str, wrote_samples: bool) -> bool:
    """One chromosome, steps (a)-(f), then the four files and `done.<c>.json` last."""
    import numpy as np
    import finer_ancestry_study as study
    params = extract_params(ld_sha)
    if done_is_reusable(args.work, chrom, params):
        log(f"chr{chrom}: reusing the extracted markers (done.{chrom}.json matches)")
        return wrote_samples
    _clear_chrom(args.work, chrom)
    vcf = vcf_path(args.work, chrom)
    downloaded = not os.path.exists(vcf)
    if downloaded:
        fetch_vcf(args.work, chrom)
    sites = extract_sites(vcf, mask_targets(args.work, mask, chrom), chrom, regions)
    if not sites:
        raise RuntimeError(f"chr{chrom}: no site survived the mask, prefilter and thinning")
    h0, h1, samples = extract_genotypes(vcf, args.work, chrom, sites)
    pos = np.array([s[0] for s in sites], dtype=np.int64)

    dos = (h0 + h1).T                                    # (samples, markers)
    maf = dos.mean(axis=0) / PLOIDY
    ok = (maf >= MAF_MIN) & (maf <= 1 - MAF_MIN)
    keep = study.ld_prune(dos, np.full(len(pos), int(chrom)), ok)
    log(f"chr{chrom}: {int(ok.sum())} markers pass MAF>={MAF_MIN}, "
        f"{int(keep.sum())} after LD pruning r2<{R2_MAX}")
    if not keep.any():
        raise RuntimeError(f"chr{chrom}: no marker survived the MAF filter and LD prune")
    sel = np.flatnonzero(keep)
    h0, h1, pos = h0[sel], h1[sel], pos[sel]
    kept_sites = [sites[i] for i in sel]

    if not wrote_samples:
        with open(os.path.join(args.work, "samples.txt"), "w") as fh:
            fh.write(samples)
        wrote_samples = True
    files = extract_files(args.work, chrom)
    np.save(files[0], h0)
    np.save(files[1], h1)
    np.save(files[2], pos)
    with open(files[3], "w") as fh:
        for p, ref, alt in kept_sites:
            fh.write(f"{chrom}\t{p}\t{ref}\t{alt}\n")
    done = {"chrom": int(chrom), "n_markers": int(len(pos)), "params": params,
            "files": {os.path.basename(p): {"bytes": os.path.getsize(p),
                                            "sha256": sha256_file(p)} for p in files}}
    with open(done_path(args.work, chrom), "w") as fh:
        json.dump(done, fh, indent=1, sort_keys=True)
    if not args.keep_vcf:
        for path in (vcf, vcf + ".tbi"):
            if os.path.exists(path):
                os.remove(path)
    log(f"chr{chrom}: wrote {len(pos)} markers x {h0.shape[1]} samples")
    return wrote_samples


def cmd_extract(args: argparse.Namespace) -> int:
    os.makedirs(args.work, exist_ok=True)
    chroms = chrom_list(args)
    ld_file = resolve_ld_regions(args.ld_regions)
    regions = read_ld_regions(ld_file) if ld_file else []
    ld_sha = sha256_file(ld_file) if ld_file else "none"
    log(f"extract: {len(chroms)} autosomes, long-range-LD regions "
        f"{os.path.basename(ld_file) if ld_file else 'none'} ({len(regions)} regions)")
    mask = fetch_mask(args.work)
    wrote_samples = os.path.exists(os.path.join(args.work, "samples.txt"))
    for c in chroms:
        wrote_samples = extract_chromosome(args, c, mask, regions, ld_sha, wrote_samples)
    return 0


def extracted_chromosomes(work: Path, chroms: Sequence[str] | None = None) -> dict[str, Extraction]:
    """`{chrom: done}` for every chromosome `extract` finished, in numeric order."""
    out = {}
    for name in sorted(os.listdir(work)):
        if not (name.startswith("done.") and name.endswith(".json")):
            continue
        chrom = name[len("done."):-len(".json")]
        if chroms is not None and chrom not in chroms:
            continue
        done = read_done(work, chrom)
        if done:
            out[chrom] = done
    if not out:
        raise ValueError(f"no extracted chromosome in {work}: run `extract` first")
    return out


def load_pool(work: Path, chroms: Sequence[str | int]) -> tuple[IntArray, IntArray, IntArray, IntArray, list[str]]:
    """The pruned pool of every extracted chromosome, in the study's shapes."""
    import numpy as np
    h0 = np.concatenate([np.load(os.path.join(work, f"h0.{c}.npy")) for c in chroms])
    h1 = np.concatenate([np.load(os.path.join(work, f"h1.{c}.npy")) for c in chroms])
    pos = np.concatenate([np.load(os.path.join(work, f"pos.{c}.npy")) for c in chroms])
    chrom = np.concatenate([np.full(len(np.load(os.path.join(work, f"pos.{c}.npy"))),
                                    int(c)) for c in chroms])
    with open(os.path.join(work, "samples.txt")) as fh:
        samples = [line.strip() for line in fh if line.strip()]
    return h0, h1, pos, chrom, samples


def sample_populations(panel_file: Path, samples: Sequence[str]) -> tuple[list[str], list[str]]:
    """`(pops, sups)` per sample, refusing a panel file that names a population this
    build has no reviewed description for (that code would reach a user's screen)."""
    import finer_ancestry_study as study
    panel = study.read_sample_panel(panel_file)
    missing = sorted({panel[s][0] for s in samples if s in panel}
                     - set(POPULATION_DESCRIPTIONS))
    if missing:
        raise ValueError(f"the sample panel {panel_file} names population(s) "
                         f"{', '.join(missing)} with no reviewed description in "
                         "mcp_server/finer_ancestry.py POPULATION_DESCRIPTIONS")
    absent = [s for s in samples if s not in panel]
    if absent:
        raise ValueError(f"{len(absent)} VCF samples are missing from {panel_file} "
                         f"(first: {absent[0]})")
    return ([panel[s][0] for s in samples], [panel[s][1] for s in samples])


def shipped_panel_path(work: Path) -> str:
    return os.path.join(work, "shipped_panel.json")


def cmd_build(args: argparse.Namespace) -> int:
    import numpy as np
    import finer_ancestry_study as study
    if AMERICAS_GROUP not in GROUP_LABELS:
        raise ValueError(f"the shipped partition {SHIP_PARTITION} has no group "
                         f"{AMERICAS_GROUP!r}, so the D19 exception could never fire; "
                         "the partition and the constant disagree")
    chroms = sorted(extracted_chromosomes(args.work), key=int)
    h0, h1, pos, chrom, samples = load_pool(args.work, chroms)
    pops, sups = sample_populations(panel_path(args), samples)
    dos = (h0 + h1).T.astype(np.uint8)
    del h0, h1
    pops_arr = np.array(pops)
    pops_list = sorted(set(pops))
    pop_idx = np.array([pops_list.index(p) for p in pops])
    sup_of_pop = dict(zip(pops, sups, strict=True))
    log(f"build: {dos.shape[0]} samples x {dos.shape[1]} pooled pruned markers over "
        f"chromosomes {','.join(chroms)}")
    freqs, _n = study.allele_freqs(dos, pop_idx, len(pops_list))
    # The pool is already MAF-filtered and LD-pruned by `extract`, and greedy window
    # pruning is not idempotent, so the mask passed here is all-true (spec stage 2).
    mask = np.ones(dos.shape[1], dtype=bool)
    mk = study.select_markers(dos, pop_idx, pops_list, sup_of_pop, chrom, int(args.markers),
                              mask, freqs)
    if not len(mk):
        raise ValueError("no marker was selected: the extracted pool is empty")
    alleles = study.read_alleles(args.work, chroms)
    markers = []
    for m in mk:
        key = (int(chrom[m]), int(pos[m]))
        if key not in alleles:
            raise ValueError(f"no REF/ALT for chr{key[0]}:{key[1]} in the extracted "
                             "alleles files")
        ref, alt = alleles[key]
        markers.append([key[0], key[1], ref, alt,
                        [round(float(freqs[k, m]), FREQ_PLACES)
                         for k in range(len(pops_list))]])
    panel = {"populations": pops_list, "n_samples": int(dos.shape[0]),
             "pop_counts": {p: int((pops_arr == p).sum()) for p in pops_list},
             "sup_of_pop": {p: sup_of_pop[p] for p in pops_list},
             "chroms": chroms, "markers": markers}
    with open(shipped_panel_path(args.work), "w") as fh:
        json.dump(panel, fh, separators=(",", ":"))
    log(f"build: selected {len(markers)} markers of {dos.shape[1]}; wrote "
        f"{shipped_panel_path(args.work)}")
    return 0


def cmd_measure(args: argparse.Namespace) -> int:
    import finer_ancestry_study as study
    chroms = sorted(extracted_chromosomes(args.work), key=int)
    out = os.path.join(args.work, "results.json")
    log(f"measure: the held-out study on chromosomes {','.join(chroms)} with "
        f"{args.markers} markers")
    study.main(work=args.work, out=out, chroms=chroms, markers=int(args.markers),
               sample_panel=panel_path(args), group_threshold=GROUP_THRESHOLD)
    with open(out) as fh:
        meta = (json.load(fh) or {}).get("meta") or {}
    log(f"measure: wrote {out} (peak RSS {meta.get('peak_rss_mb')} MB, stage seconds "
        f"{meta.get('stage_seconds')})")
    return 0


def cmd_write(args: argparse.Namespace) -> int:
    results_path = os.path.join(args.work, "results.json")
    if not os.path.exists(results_path):
        raise ValueError(f"{results_path} does not exist: run `measure` first")
    with open(results_path) as fh:
        raw_results = _record(json.load(fh))
    results_sha = sha256_file(results_path)
    panel_file = shipped_panel_path(args.work)
    if not os.path.exists(panel_file):
        raise ValueError(f"{panel_file} does not exist: run `build` first")
    from pydantic import TypeAdapter

    with open(panel_file) as fh:
        shipped = TypeAdapter[ShippedPanel](ShippedPanel).validate_python(json.load(fh))
    if raw_results.get("ship_partition") != SHIP_PARTITION:
        raise ValueError(f"results.json was measured for partition "
                         f"{raw_results.get('ship_partition')!r}, not {SHIP_PARTITION!r}")
    done = extracted_chromosomes(args.work)
    chroms = sorted(done, key=int)
    ld = ld_setting_from_done(done)
    pops = list(shipped["populations"])
    missing = sorted(set(pops) - set(POPULATION_DESCRIPTIONS))
    if missing:
        raise ValueError(f"the shipped panel names population(s) {', '.join(missing)} "
                         "with no reviewed description")
    populations = [(p, shipped["sup_of_pop"][p], shipped["pop_counts"][p]) for p in pops]
    warnings = validate_results(raw_results, n_markers=len(shipped["markers"]),
                                chroms=[int(c) for c in chroms],
                                group_threshold=GROUP_THRESHOLD,
                                populations=populations,
                                allow_partial=args.allow_partial)
    for warning in warnings:
        log(f"WARNING: {warning}")
    results = TypeAdapter[Results](Results).validate_python(raw_results)
    inputs = results_to_db_inputs(
        results, populations=populations, chroms=[int(c) for c in chroms],
        n_markers=len(shipped["markers"]), group_threshold=GROUP_THRESHOLD, ld=ld,
        results_sha256=results_sha,
        build_date=datetime.date.today().isoformat())
    write_panel_db(args.out, populations=populations, groups=inputs["groups"],
                   markers=shipped["markers"], meta=inputs["meta"],
                   group_accuracy=inputs["group_accuracy"],
                   reference_gap_test=inputs["reference_gap_test"])
    log(f"write: {args.out} ({len(shipped['markers'])} markers, {len(pops)} populations, "
        f"{len(inputs['groups'])} groups, chromosomes {','.join(chroms)}, "
        f"long-range-LD {ld[0]})")
    for line in admix_log_lines(results, populations):
        log(line)
    return 0


def cmd_all(args: argparse.Namespace) -> int:
    for stage in (cmd_fetch, cmd_extract, cmd_build, cmd_measure, cmd_write):
        rc = stage(args)
        if rc:
            return rc
    return 0


def cmd_table(args: argparse.Namespace) -> int:
    text = render_measured_figures(args.db)
    write_doc_region(args.doc, text)
    log(f"rewrote the generated region of {args.doc} from {args.db}")
    return 0


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Build the finer-ancestry reference panel (spec: "
                    "specs/finer-ancestry/spec.md).")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def with_work(name: str, help_text: str) -> argparse.ArgumentParser:
        p = sub.add_parser(name, help=help_text)
        p.add_argument("--work", required=True, help="working directory (downloads, "
                                                     "intermediates, results.json)")
        return p

    def with_chroms(p: argparse.ArgumentParser) -> argparse.ArgumentParser:
        p.add_argument("--chroms", default=",".join(str(c) for c in
                                                    range(1, MAX_AUTOSOME + 1)),
                       help="comma-separated autosomes (default 1-22)")
        return p

    def with_ld(p: argparse.ArgumentParser) -> argparse.ArgumentParser:
        p.add_argument("--ld-regions", default=None,
                       help=f"long-range-LD region file, or 'none' to build without the "
                            f"exclusion (default {DEFAULT_LD_REGIONS} when it exists)")
        return p

    def with_markers(p: argparse.ArgumentParser) -> argparse.ArgumentParser:
        p.add_argument("--markers", type=int, default=DEFAULT_MARKERS,
                       help=f"markers in the shipped panel (default {DEFAULT_MARKERS})")
        p.add_argument("--sample-panel", default=None,
                       help="the 1000 Genomes .panel file (default {work}/dl/<panel>)")
        return p

    f = with_chroms(with_work("fetch", "download the VCFs, strict mask and sample panel"))
    f.set_defaults(func=cmd_fetch)
    e = with_ld(with_chroms(with_work("extract", "per-chromosome extraction and LD prune")))
    e.add_argument("--keep-vcf", action="store_true",
                   help="keep each downloaded VCF instead of deleting it after use")
    e.set_defaults(func=cmd_extract)
    b = with_markers(with_work("build", "select the shipped markers and frequencies"))
    b.set_defaults(func=cmd_build)
    m = with_markers(with_work("measure", "run the held-out study, write results.json"))
    m.set_defaults(func=cmd_measure)
    w = with_markers(with_work("write", "write the sqlite panel from results.json"))
    w.add_argument("--allow-partial", action="store_true",
                   help="write a panel with fewer than 22 autosomes (testing only)")
    w.add_argument("--out", default=None, help="output db (default "
                                               "config.finer_ancestry_db_path())")
    w.set_defaults(func=cmd_write)
    a = with_ld(with_markers(with_chroms(with_work("all", "every stage, in order"))))
    a.add_argument("--keep-vcf", action="store_true", help="see `extract`")
    a.add_argument("--allow-partial", action="store_true", help="see `write`")
    a.add_argument("--out", default=None, help="see `write`")
    a.set_defaults(func=cmd_all)
    t = sub.add_parser("table", help="regenerate the data doc's measured-figures region")
    t.add_argument("--db", default=None, help="panel db (default "
                                              "config.finer_ancestry_db_path())")
    t.add_argument("--doc", default=DOC_DEFAULT, help=f"doc to rewrite (default {DOC_DEFAULT})")
    t.set_defaults(func=cmd_table)
    return ap


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    from mcp_server import config
    if getattr(args, "db", "sentinel") is None:
        args.db = config.finer_ancestry_db_path()
    if getattr(args, "out", "sentinel") is None:
        args.out = config.finer_ancestry_db_path()
    try:
        return args.func(args) or 0
    except (ValueError, OSError, RuntimeError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
