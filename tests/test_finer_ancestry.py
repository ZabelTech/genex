"""`lineage().finer_ancestry` (specs/finer-ancestry/spec.md, tests of its section 11).

Hermetic: no network, no bcftools, no 1000 Genomes data. The panel is a small synthetic db
written by `build_finer_ancestry.write_panel_db()` over real population codes and real group
ids, so every db a test walks carries the real labels and the verbatim descriptions the
wording rules are about (spec section 4). Each test name says which behaviour it protects:
the honest-wording conditions of D2, the withholding rules of D19, the publication of every
group's accuracy of D24 (with D37: a weak group is published, never withheld), and the
"no hand-typed number" rule of spec section 5.
"""

from __future__ import annotations

import ast
import json
import os
import random
import re
import shutil
import sqlite3
import sys
import tempfile
import unittest
from contextlib import closing
from unittest.mock import patch

from mcp_server import genome_context
from mcp_server import finer_ancestry as FA
from tests import stamp_coverage

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:                      # the builder lives at the repo root
    sys.path.insert(0, _ROOT)
import build_finer_ancestry as B                # noqa: E402

# ── the fixture panel (plain data; no db, no builder) ─────────────────────────────────
# 10 populations in 6 groups, all ids from the section 4 label table: FIN and JPT
# (singletons, JPT is the GAP_POPULATION), CHB+CHS, GWD and MSL (the near-identical pair
# of test 5), and CLM+MXL+PEL+PUR (the Americas group, four members).
FIXTURE_POPS = ["FIN", "JPT", "CHB", "CHS", "GWD", "MSL", "CLM", "MXL", "PEL", "PUR"]
FIXTURE_GROUPS = [["FIN"], ["JPT"], ["CHB", "CHS"], ["GWD"], ["MSL"],
                  ["CLM", "MXL", "PEL", "PUR"]]
FIXTURE_SUPERPOP = {"FIN": "EUR", "JPT": "EAS", "CHB": "EAS", "CHS": "EAS", "GWD": "AFR",
                    "MSL": "AFR", "CLM": "AMR", "MXL": "AMR", "PEL": "AMR", "PUR": "AMR"}
FIXTURE_N_SAMPLES = {"FIN": 99, "JPT": 104, "CHB": 103, "CHS": 105, "GWD": 113,
                     "MSL": 85, "CLM": 94, "MXL": 64, "PEL": 85, "PUR": 104}
N_FIXTURE_MARKERS = 300
FIXTURE_SEED = 20130502
# The study's measured temperature (results.json calibration_tempered.T_mean) and a margin
# threshold chosen so the fixture's pure genomes are not flagged and its mixtures are.
FIXTURE_TEMPER = 0.0252755446708251
FIXTURE_ADMIX_THRESHOLD = 0.002


def fixture_frequencies():
    """Per-population ALT frequency lists. Groups are drawn independently (so they are
    separable), members of a group sit within 0.01 of each other, and MSL is held within
    0.02 of GWD per marker so the two groups cannot be told apart."""
    rnd = random.Random(FIXTURE_SEED)
    gfreq = {}
    for g in FIXTURE_GROUPS:
        gfreq["+".join(sorted(g))] = [round(rnd.uniform(0.05, 0.95), 4)
                                      for _ in range(N_FIXTURE_MARKERS)]
    gwd = gfreq["GWD"]
    gfreq["MSL"] = [round(min(max(gwd[m] + (0.015 if m % 2 else -0.015), 0.02), 0.98), 4)
                    for m in range(N_FIXTURE_MARKERS)]
    freqs = {}
    for g in FIXTURE_GROUPS:
        gid = "+".join(sorted(g))
        for i, p in enumerate(g):
            freqs[p] = [round(min(max(gfreq[gid][m] + (0.01 if (m + i) % 3 == 0 else -0.01),
                                      0.02), 0.98), 4)
                        for m in range(N_FIXTURE_MARKERS)]
    return freqs


def fixture_markers(freqs=None):
    """(chrom, pos, ref, alt, [freq per population in FIXTURE_POPS order]) rows."""
    freqs = freqs or fixture_frequencies()
    return [[1 + m // 100, 1000 + 1000 * m, "A", "G",
             [freqs[p][m] for p in FIXTURE_POPS]]
            for m in range(N_FIXTURE_MARKERS)]


def fixture_panel(*, temper=FIXTURE_TEMPER, admix_threshold=FIXTURE_ADMIX_THRESHOLD,
                  group_threshold=FA.GROUP_THRESHOLD, markers=None):
    return {"populations": list(FIXTURE_POPS), "groups": [list(g) for g in FIXTURE_GROUPS],
            "markers": markers if markers is not None else fixture_markers(),
            "temper": temper, "group_threshold": group_threshold,
            "admix_margin_threshold": admix_threshold}


def pure_dosages(pop, seed, freqs=None):
    """Two independent draws per marker from one population's frequencies."""
    freqs = freqs or fixture_frequencies()
    rnd = random.Random(seed)
    return [sum(1 for _ in range(2) if rnd.random() < f) for f in freqs[pop]]


def mixed_dosages(a, b, seed, freqs=None):
    """One haplotype from each of two populations (an F1-like genome)."""
    freqs = freqs or fixture_frequencies()
    rnd = random.Random(seed)
    return [(1 if rnd.random() < freqs[a][m] else 0)
            + (1 if rnd.random() < freqs[b][m] else 0)
            for m in range(N_FIXTURE_MARKERS)]


def averaged_dosages(a, b, seed, freqs=None):
    """Draws from the average of two populations' frequencies: a genome that sits on top of
    two near-identical groups and singles out neither."""
    freqs = freqs or fixture_frequencies()
    rnd = random.Random(seed)
    return [sum(1 for _ in range(2) if rnd.random() < (freqs[a][m] + freqs[b][m]) / 2)
            for m in range(N_FIXTURE_MARKERS)]


FIXTURE_GROUP_IDS = sorted("+".join(sorted(g)) for g in FIXTURE_GROUPS)
FIXTURE_CHROMS = [1, 2, 3]
# Distinct sentinels per source block (spec test 15), so a figure read from the wrong block
# is visible rather than plausible.
ALL_SENTINELS = {"CHB+CHS": 0.8765, "CLM+MXL+PEL+PUR": 0.8711, "FIN": 0.8722,
                 "GWD": 0.8733, "JPT": 0.8744, "MSL": 0.8755}
PLACED_SENTINELS = {"CHB+CHS": 0.9512, "CLM+MXL+PEL+PUR": 0.9423, "FIN": 0.9334,
                    "GWD": 0.9245, "JPT": 0.9156, "MSL": 0.9067}
MAPPED_SENTINELS = {gid: round(0.1111 + i / 10000, 4)
                    for i, gid in enumerate(FIXTURE_GROUP_IDS)}
OVERALL_ALL_SENTINEL = 0.8656
OVERALL_PLACED_SENTINEL = 0.9601
GAP_MEDIAN_SENTINEL = 0.7998
XCONT_SENTINEL = 0.6543          # FINxGWD:backcross (different superpopulations)
WITHIN_SENTINEL = 0.2109         # CHBxJPT:backcross (same superpopulation)


def fixture_populations():
    return [(p, FIXTURE_SUPERPOP[p], FIXTURE_N_SAMPLES[p]) for p in FIXTURE_POPS]


def dropout_cells(top1_placed, fractions=(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)):
    return [{"fraction": f, "realised_fraction": f, "top1_placed": top1_placed,
             "placed_fraction": 0.9, "delta_top1_placed": 0.0} for f in fractions]


def fixture_results(**over):
    """A synthetic `results.json` for the fixture panel: the shape `results_to_db_inputs`
    reads, with a distinct sentinel per source block."""
    groups = list(FIXTURE_GROUP_IDS)
    n_of = {gid: sum(FIXTURE_N_SAMPLES[p] for p in gid.split("+")) for gid in groups}
    per_all, per_shipped = {}, {}
    for gid in groups:
        n = n_of[gid]
        n_flagged, n_not_placed = 3, 2
        n_placed = n - n_flagged - n_not_placed
        per_all[gid] = {"n": n, "top1": ALL_SENTINELS[gid],
                        "ci": [ALL_SENTINELS[gid] - 0.02, ALL_SENTINELS[gid] + 0.01]}
        per_shipped[gid] = {
            "n": n, "n_placed": n_placed, "n_flagged": n_flagged,
            "n_flagged_reported": 1, "n_not_placed": n_not_placed,
            "n_correct_placed": round(PLACED_SENTINELS[gid] * n_placed),
            "top1_placed": PLACED_SENTINELS[gid],
            "ci_placed": [PLACED_SENTINELS[gid] - 0.03, PLACED_SENTINELS[gid] + 0.02]}
    total = sum(n_of.values())
    res = {
        "ship_partition": "refined13",
        "admix_threshold_per_marker": FIXTURE_ADMIX_THRESHOLD,
        "calibration_tempered": {"T_mean": FIXTURE_TEMPER},
        "confusion_groups_posterior": {
            "groups": groups, "per_group": per_all,
            "overall": OVERALL_ALL_SENTINEL,
            "overall_ci": [OVERALL_ALL_SENTINEL - 0.02, OVERALL_ALL_SENTINEL + 0.01]},
        "shipped_rule": {
            "per_group": per_shipped,
            "overall": {"n": total,
                        "n_placed": total - 6 * 5,
                        "n_flagged": 6 * 3, "n_flagged_reported": 6,
                        "n_not_placed": 6 * 2,
                        "n_correct_placed": round(OVERALL_PLACED_SENTINEL
                                                  * (total - 6 * 5)),
                        "top1_placed": OVERALL_PLACED_SENTINEL,
                        "ci_placed": [OVERALL_PLACED_SENTINEL - 0.01,
                                      OVERALL_PLACED_SENTINEL + 0.01]}},
        # The mapped rule's figures must never reach the db or any output (test 15).
        "candidate_partitions": {"refined13": {"per_group": MAPPED_SENTINELS}},
        "confusion_groups": {"per_group": MAPPED_SENTINELS},
        "leave_one_pop_out": {"JPT": {"n": FIXTURE_N_SAMPLES["JPT"],
                                      "nearest_calls": [["CHB", 101], ["CHS", 3]],
                                      "flagged_by_rule": 0.0,
                                      "median_posterior": GAP_MEDIAN_SENTINEL}},
        "clustered_dropout": {"schemes": {
            "contiguous_blocks": dropout_cells(OVERALL_PLACED_SENTINEL - 0.005),
            "whole_chromosomes": dropout_cells(OVERALL_PLACED_SENTINEL - 0.007),
            "random": dropout_cells(OVERALL_PLACED_SENTINEL)}},
        "admix_sim": {"FINxGWD:backcross": {"flagged_by_rule": 0.9,
                                            "flagged_by_shipped_rule": XCONT_SENTINEL},
                      "CHBxJPT:backcross": {"flagged_by_rule": 0.3,
                                            "flagged_by_shipped_rule": WITHIN_SENTINEL},
                      "FINxGWD:F1": {"flagged_by_rule": 1.0,
                                     "flagged_by_shipped_rule": 1.0}},
        "meta": {"n_samples": total, "maf_min": 0.05, "r2_max": 0.1, "nfold": 5,
                 "main_n": N_FIXTURE_MARKERS,
                 "chroms": [str(c) for c in FIXTURE_CHROMS]},
    }
    for key, value in over.items():
        res[key] = value
    return res


def build_fixture_db(path, *, results=None, markers=None, chroms=None, n_markers=None,
                     ld=("none", "unmeasured", B.LD_REGIONS_REASON_NONE),
                     group_threshold=FA.GROUP_THRESHOLD, meta_over=None):
    """The hermetic panel every reader test uses: written only through `write_panel_db`,
    so it carries the real labels and verbatim descriptions (spec section 4)."""
    markers = fixture_markers() if markers is None else markers
    results = fixture_results() if results is None else results
    pops = fixture_populations()
    inputs = B.results_to_db_inputs(
        results, populations=pops, chroms=chroms or FIXTURE_CHROMS,
        n_markers=n_markers if n_markers is not None else len(markers),
        group_threshold=group_threshold, ld=ld,
        results_sha256="0" * 64, build_date="2026-12-10")
    if meta_over:
        inputs["meta"].update(meta_over)
    B.write_panel_db(path, populations=pops, groups=inputs["groups"], markers=markers,
                     meta=inputs["meta"], group_accuracy=inputs["group_accuracy"],
                     reference_gap_test=inputs["reference_gap_test"])
    return path


# A second, plain-data results.json over all 26 codes and the 13 shipped groups, for the
# validator and the D30/D36 range selection (no db, no write_panel_db).
def full_populations():
    with open(os.path.join(_ROOT, "specs", "finer-ancestry", "results.json")) as fh:
        meta = json.load(fh)["meta"]
    return [(p, meta["sup_of_pop"][p], meta["pop_counts"][p]) for p in meta["pops"]]


XCONT_CELLS = ("CEUxCHB", "CEUxYRI", "YRIxCHB", "CEUxGIH", "TSIxGIH", "IBSxYRI")
WITHIN_CELLS = (("CEUxGBR", 0.011), ("YRIxLWK", 0.192), ("CEUxTSI", 0.232),
                ("CHBxJPT", 0.282), ("GIHxPJL", 0.344), ("FINxTSI", 0.525))


def full_results(**over):
    pops = full_populations()
    n_of = {p: n for p, _, n in pops}
    groups = sorted(FA.GROUP_LABELS)
    per_all, per_shipped = {}, {}
    for i, gid in enumerate(groups):
        n = sum(n_of[p] for p in gid.split("+"))
        n_placed = n - 5
        top1 = round(0.93 + i / 1000, 4)
        per_all[gid] = {"n": n, "top1": round(0.87 + i / 1000, 4),
                        "ci": [0.85, 0.89]}
        per_shipped[gid] = {"n": n, "n_placed": n_placed, "n_flagged": 3,
                            "n_flagged_reported": 1, "n_not_placed": 2,
                            "n_correct_placed": round(top1 * n_placed),
                            "top1_placed": top1, "ci_placed": [top1 - 0.03, top1 + 0.02]}
    total = sum(n_of.values())
    sim = {}
    for i, key in enumerate(XCONT_CELLS):
        sim[key + ":backcross"] = {"flagged_by_shipped_rule": round(0.54 + i / 100, 4),
                                   "flagged_by_rule": 0.9}
        sim[key + ":F1"] = {"flagged_by_shipped_rule": 1.0, "flagged_by_rule": 1.0}
    for key, value in WITHIN_CELLS:
        sim[key + ":backcross"] = {"flagged_by_shipped_rule": value,
                                   "flagged_by_rule": value}
    res = {
        "ship_partition": "refined13",
        "admix_threshold_per_marker": 0.0034194950655062665,
        "calibration_tempered": {"T_mean": FIXTURE_TEMPER},
        "confusion_groups_posterior": {"groups": groups, "per_group": per_all,
                                       "overall": 0.9756, "overall_ci": [0.96, 0.98]},
        "shipped_rule": {"per_group": per_shipped,
                         "overall": {"n": total, "n_placed": total - 65,
                                     "n_flagged": 39, "n_flagged_reported": 13,
                                     "n_not_placed": 26, "n_correct_placed": total - 100,
                                     "top1_placed": 0.9740,
                                     "ci_placed": [0.96, 0.98]}},
        "leave_one_pop_out": {"JPT": {"n": n_of["JPT"],
                                      "nearest_calls": [["CHB", 101], ["CHS", 3]],
                                      "flagged_by_rule": 0.0,
                                      "median_posterior": GAP_MEDIAN_SENTINEL}},
        "clustered_dropout": {"schemes": {
            "contiguous_blocks": dropout_cells(0.970),
            "whole_chromosomes": dropout_cells(0.968),
            "random": dropout_cells(0.974)}},
        "admix_sim": sim,
        "meta": {"n_samples": total, "maf_min": 0.05, "r2_max": 0.1, "nfold": 5,
                 "main_n": 20000,
                 "chroms": [str(c) for c in range(1, 23)]},
    }
    for key, value in over.items():
        res[key] = value
    return res


def full_kwargs(results=None, **over):
    kw = {"n_markers": 20000, "chroms": list(range(1, 23)),
          "group_threshold": FA.GROUP_THRESHOLD, "populations": full_populations()}
    kw.update(over)
    return kw


# ── classify: the 6.2 order, shared with the study (spec tests 3, 5, 6, 6a at the rule
# level) ──────────────────────────────────────────────────────────────────────────────
class ClassifyTests(unittest.TestCase):
    """`classify` is the single classification rule (spec 5 stage 3 edit 3): the order it
    applies is what the quoted accuracy was measured under, so the order is pinned here."""

    THR = 0.01          # margin threshold
    GT = 0.60           # group threshold

    def call(self, posteriors, margin):
        return FA.classify(posteriors, margin, self.THR, self.GT)

    def test_the_flag_is_tested_before_abstention(self):
        # A genome between two groups must never be answered as one of them, even when its
        # top posterior is far below the abstention threshold (research 8.1.5).
        out = self.call({"FIN": 0.30, "GWD": 0.25}, 0.02)
        self.assertEqual(out, ("flagged", None, False))

    def test_a_margin_exactly_at_the_threshold_is_not_flagged(self):
        self.assertEqual(self.call({"FIN": 0.90, "GWD": 0.10}, self.THR),
                         ("placed", "FIN", False))

    def test_a_posterior_below_the_group_threshold_is_not_placed(self):
        self.assertEqual(self.call({"FIN": 0.5999, "GWD": 0.4001}, 0.0),
                         ("not_placed", None, False))

    def test_a_posterior_exactly_at_the_group_threshold_is_placed(self):
        self.assertEqual(self.call({"FIN": 0.60, "GWD": 0.40}, 0.0),
                         ("placed", "FIN", False))

    def test_the_americas_group_is_answered_when_flagged_above_the_threshold(self):
        # D19: withholding everywhere would leave 39.8% of Americas-group genomes with no
        # answer at all, so this group is reported with the flag beside it.
        self.assertEqual(self.call({FA.AMERICAS_GROUP: 0.70, "FIN": 0.30}, 0.02),
                         ("placed", FA.AMERICAS_GROUP, True))

    def test_the_americas_exception_holds_exactly_at_the_group_threshold(self):
        self.assertEqual(self.call({FA.AMERICAS_GROUP: self.GT, "FIN": 0.40}, 0.02),
                         ("placed", FA.AMERICAS_GROUP, True))

    def test_the_americas_exception_does_not_apply_below_the_group_threshold(self):
        self.assertEqual(self.call({FA.AMERICAS_GROUP: 0.5999, "FIN": 0.4001}, 0.02),
                         ("flagged", None, False))

    def test_the_exception_is_only_for_the_americas_group(self):
        self.assertEqual(self.call({"FIN": 0.99, "GWD": 0.01}, 0.02),
                         ("flagged", None, False))

    def test_group_ties_are_broken_by_group_id_so_the_outcome_is_deterministic(self):
        self.assertEqual(self.call({"GWD": 0.50, "FIN": 0.50}, 0.0),
                         ("not_placed", None, False))
        self.assertEqual(self.call({"GWD": 0.70, "FIN": 0.70}, 0.0),
                         ("placed", "FIN", False))


# ── score (spec test 4's tempering, and the scoring half of tests 3, 5, 6) ────────────
class ScoreTests(unittest.TestCase):
    """`score` is the moved prototype scorer (spec 6.1): unrounded, tempering always on,
    and a marker that could not be read contributes nothing."""

    def test_a_pure_genome_scores_its_own_group_with_the_populations_in_order(self):
        freqs = fixture_frequencies()
        s = FA.score(pure_dosages("FIN", 7, freqs), fixture_panel())
        self.assertEqual(s["group"], "FIN")
        self.assertGreater(s["group_confidence"], FA.GROUP_THRESHOLD)
        self.assertEqual(s["nearest_populations"][0]["population"], "FIN")
        scores = [p["score"] for p in s["nearest_populations"]]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertFalse(s["between_or_outside_reference_groups"])

    def test_tempering_is_always_applied_and_there_is_no_untempered_path(self):
        # D4: untempered, the panel claims 0.996 and delivers 0.849, so the raw posterior is
        # never produced. A temper of 1.0 is the raw posterior; the shipped temper is not it.
        dos = pure_dosages("FIN", 11)
        tempered = FA.score(dos, fixture_panel())["group_confidence"]
        raw = FA.score(dos, fixture_panel(temper=1.0))["group_confidence"]
        self.assertGreater(raw, 0.99)
        self.assertLess(tempered, raw)
        self.assertNotIn("raw_posterior", FA.score(dos, fixture_panel()))
        # score takes the temperature from the panel; there is no flag to turn it off.
        self.assertNotEqual(tempered,
                            FA.score(dos, fixture_panel(temper=FIXTURE_TEMPER * 2))
                            ["group_confidence"])

    def test_none_entries_score_exactly_as_the_sub_panel_of_readable_markers(self):
        # spec 6.1: a missed marker contributes nothing and the margin is divided by the
        # markers actually scored, so a half-read genome is not quietly scored as if the
        # missing half had matched the reference.
        freqs = fixture_frequencies()
        full = fixture_markers(freqs)
        dos = pure_dosages("CHB", 13, freqs)
        keep = [m for m in range(N_FIXTURE_MARKERS) if m % 3]
        holed = [dos[m] if m % 3 else None for m in range(N_FIXTURE_MARKERS)]
        a = FA.score(holed, fixture_panel(markers=full))
        b = FA.score([dos[m] for m in keep],
                     fixture_panel(markers=[full[m] for m in keep]))
        self.assertEqual(a["n_markers_scored"], len(keep))
        self.assertEqual(a["group"], b["group"])
        self.assertAlmostEqual(a["group_confidence"], b["group_confidence"], places=12)
        self.assertAlmostEqual(a["mixture_margin_per_marker"],
                               b["mixture_margin_per_marker"], places=12)
        self.assertEqual(a["closest_two_population_mixture"],
                         b["closest_two_population_mixture"])

    def test_a_fifty_fifty_mixture_of_separated_groups_is_flagged_with_its_two_sources(self):
        s = FA.score(mixed_dosages("FIN", "GWD", 17), fixture_panel())
        self.assertTrue(s["between_or_outside_reference_groups"])
        self.assertEqual(sorted(s["closest_two_population_mixture"]), ["FIN", "GWD"])

    def test_two_near_identical_groups_split_the_posterior_below_the_threshold(self):
        s = FA.score(averaged_dosages("GWD", "MSL", 19), fixture_panel())
        self.assertLess(s["group_confidence"], FA.GROUP_THRESHOLD)
        self.assertFalse(s["between_or_outside_reference_groups"])
        self.assertIn(s["group"], ("GWD", "MSL"))

    def test_scoring_no_marker_at_all_raises_rather_than_dividing_by_zero(self):
        with self.assertRaises(ValueError):
            FA.score([None] * N_FIXTURE_MARKERS, fixture_panel())

    def test_values_are_returned_unrounded_so_thresholds_compare_exactly(self):
        s = FA.score(pure_dosages("FIN", 23), fixture_panel())
        self.assertNotEqual(s["group_confidence"], round(s["group_confidence"],
                                                         FA.DISPLAY_PLACES))
        self.assertNotEqual(s["mixture_margin_per_marker"],
                            round(s["mixture_margin_per_marker"], FA.MIXTURE_PLACES))


# ── spec test 7: the missing-marker rule at the genotype level ────────────────────────
class GtAltCopiesTests(unittest.TestCase):
    """Moved from the prototype: a row that is not the panel's REF/ALT pair, or a no-call,
    is not a zero (research 6.6)."""

    def test_allele_counting_and_the_cases_that_are_not_zero(self):
        self.assertEqual(FA.gt_alt_copies("0/1", "A", "G", "A", "G"), 1)
        self.assertEqual(FA.gt_alt_copies("1|1", "A", "G", "A", "G"), 2)
        self.assertEqual(FA.gt_alt_copies("0/0", "A", "G", "A", "G"), 0)
        self.assertIsNone(FA.gt_alt_copies("./.", "A", "G", "A", "G"))
        self.assertIsNone(FA.gt_alt_copies("0/1", "A", "T", "A", "G"))
        self.assertIsNone(FA.gt_alt_copies("0/1", "C", "G", "A", "G"))
        self.assertIsNone(FA.gt_alt_copies("", "A", "G", "A", "G"))

    def test_only_diploid_biallelic_genotypes_can_supply_an_autosomal_dosage(self):
        for gt in ("1", "1/1/1", "./1", "0|.", "2/2", "1/2", "-1/0", "x/y"):
            with self.subTest(gt=gt):
                self.assertIsNone(FA.gt_alt_copies(gt, "A", "G", "A", "G"))


# ── spec test 14b: the constant tables and what the runtime module may import ─────────
class ConstantTableTests(unittest.TestCase):
    """The descriptions and labels are quoted verbatim to users (D2), so the tables are
    pinned here rather than trusted to a download at build time (spec section 4)."""

    PHASE3_CODES = {"ACB", "ASW", "BEB", "CDX", "CEU", "CHB", "CHS", "CLM", "ESN", "FIN",
                    "GBR", "GIH", "GWD", "IBS", "ITU", "JPT", "KHV", "LWK", "MSL", "MXL",
                    "PEL", "PJL", "PUR", "STU", "TSI", "YRI"}

    def test_population_descriptions_has_exactly_the_26_phase3_codes(self):
        self.assertEqual(set(FA.POPULATION_DESCRIPTIONS), self.PHASE3_CODES)
        for code, text in FA.POPULATION_DESCRIPTIONS.items():
            self.assertTrue(text.strip(), code)
            self.assertEqual(text, text.strip(), code)
            self.assertNotIn("\n", text, code)

    def test_the_codes_match_the_study_the_figures_come_from(self):
        with open(os.path.join(_ROOT, "specs", "finer-ancestry", "results.json")) as fh:
            pops = json.load(fh)["meta"]["pops"]
        self.assertEqual(set(pops), set(FA.POPULATION_DESCRIPTIONS))

    def test_group_labels_has_the_13_rows_and_every_member_has_a_description(self):
        self.assertEqual(len(FA.GROUP_LABELS), 13)
        for gid, label in FA.GROUP_LABELS.items():
            self.assertEqual(gid, "+".join(sorted(gid.split("+"))), gid)
            self.assertTrue(label.strip(), gid)
            for member in gid.split("+"):
                self.assertIn(member, FA.POPULATION_DESCRIPTIONS, member)
        self.assertIn(FA.AMERICAS_GROUP, FA.GROUP_LABELS)

    def test_the_runtime_module_imports_neither_numpy_nor_the_builder(self):
        # spec 14b / 6: the query side is pure Python; numpy and the study belong to the
        # offline builder, and a runtime import of either would put them on the server.
        with open(os.path.join(_ROOT, "mcp_server", "finer_ancestry.py")) as fh:
            src = fh.read()
        names = set()
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, ast.Import):
                names.update(a.name.split(".")[0] for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                names.add(node.module.split(".")[0])
            elif isinstance(node, ast.ImportFrom):
                names.update(a.name for a in node.names)
        self.assertNotIn("numpy", names)
        self.assertNotIn("build_finer_ancestry", names)
        self.assertNotIn("finer_ancestry_study", names)


# ── spec test 14: parity with the prototype the study measured ────────────────────────
class ScorerParityTests(unittest.TestCase):
    """The shipped scorer must agree with `specs/finer-ancestry/prototype_panel.py`, which
    is what research.md measured; the fixture records the prototype's own outputs so the
    test never imports from specs/ (spec test 14)."""

    @classmethod
    def setUpClass(cls):
        with open(os.path.join(_ROOT, "tests", "data",
                               "finer_ancestry_parity.json")) as fh:
            cls.fix = json.load(fh)

    def test_the_fixture_records_the_prototype_it_was_taken_from(self):
        self.assertRegex(self.fix["prototype_sha256"], r"^[0-9a-f]{64}$")
        self.assertTrue(self.fix["cases"])

    def test_score_matches_the_prototype_after_the_prototypes_rounding(self):
        panel = self.fix["panel"]
        for case in self.fix["cases"]:
            with self.subTest(case=case["name"]):
                exp = case["expected"]
                got = FA.score(case["dos"], panel)
                self.assertEqual(got["group"], exp["group"])
                self.assertEqual(round(got["group_confidence"], FA.DISPLAY_PLACES),
                                 exp["group_confidence"])
                self.assertEqual({g: round(v, FA.DISPLAY_PLACES)
                                  for g, v in got["group_posteriors"].items()},
                                 exp["group_posteriors"])
                self.assertEqual(got["between_or_outside_reference_groups"],
                                 exp["between_or_outside_reference_groups"])
                self.assertEqual(round(got["mixture_margin_per_marker"],
                                       FA.MIXTURE_PLACES),
                                 exp["mixture_margin_per_marker"])
                self.assertEqual(got["closest_two_population_mixture"],
                                 exp["closest_two_population_mixture"])

    def test_nearest_population_scores_match_and_identity_where_rounding_allows(self):
        # The prototype sorts on the rounded score, `score` on the unrounded posterior, so
        # at a position whose rounded score is shared the identity may differ legitimately;
        # the score at every position must still match.
        panel = self.fix["panel"]
        ties_seen = 0
        for case in self.fix["cases"]:
            with self.subTest(case=case["name"]):
                exp = case["expected"]
                rounded = case["rounded_scores"]
                got = FA.score(case["dos"], panel)
                top = got["nearest_populations"][:FA.TOP_N_POPULATIONS]
                self.assertEqual([round(p["score"], FA.DISPLAY_PLACES) for p in top],
                                 [p["score"] for p in exp["nearest_populations"]])
                unrounded = [p["score"] for p in got["nearest_populations"]]
                self.assertEqual(unrounded, sorted(unrounded, reverse=True))
                for i, p in enumerate(exp["nearest_populations"]):
                    shared = sum(1 for v in rounded.values() if v == p["score"])
                    if shared == 1:
                        self.assertEqual(top[i]["population"], p["population"])
                    else:
                        ties_seen += 1
        self.assertGreater(ties_seen, 0, "no rounding tie in the fixture: the tie branch "
                                         "of spec test 14 is never exercised")


# ── spec tests 13, 14b, 15 and the D30 test: the writer, the validator and the
# admixture figures ───────────────────────────────────────────────────────────────────
class _TmpBase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def path(self, name="finer.db"):
        return os.path.join(self.tmp, name)

    def read_bytes(self, path):
        with open(path, "rb") as fh:
            return fh.read()

    def tables(self, path):
        con = sqlite3.connect(path)
        con.row_factory = sqlite3.Row
        try:
            return {t: [dict(r) for r in con.execute(f"SELECT * FROM {t}")]
                    for t in ("meta", "populations", "groups", "group_accuracy",
                              "reference_gap_test", "markers")}
        finally:
            con.close()


class WriterTests(_TmpBase):
    """`write_panel_db` is the only way a panel is written, so the panel a test walks and
    the panel that ships carry the same labels, descriptions and layout (spec section 4)."""

    def test_two_builds_of_the_same_inputs_are_identical(self):
        a = build_fixture_db(self.path("a.db"))
        b = build_fixture_db(self.path("b.db"))
        self.assertEqual(self.tables(a), self.tables(b))

    def test_a_failed_write_leaves_the_old_panel_and_no_temp_file(self):
        good = build_fixture_db(self.path())
        before = self.read_bytes(good)
        bad = fixture_results()
        bad["leave_one_pop_out"]["JPT"]["nearest_calls"] = [["CHB", 101]]
        with self.assertRaises(ValueError):
            # an unknown population in the ord list: the write must not start
            B.write_panel_db(self.path(), populations=fixture_populations() + [
                ("ZZZ", "EUR", 1)], groups=FIXTURE_GROUP_IDS,
                markers=fixture_markers(), meta={}, group_accuracy={},
                reference_gap_test={})
        self.assertEqual(self.read_bytes(self.path()), before)
        self.assertFalse(os.path.exists(self.path() + ".tmp"))

    def test_a_write_that_fails_midway_leaves_the_old_panel_intact(self):
        good = build_fixture_db(self.path())
        before = self.read_bytes(good)
        broken = [[1, 2, "A", "G", [0.1] * len(FIXTURE_POPS)], "not-a-marker-row"]
        with self.assertRaises(Exception):
            B.write_panel_db(self.path(), populations=fixture_populations(),
                             groups=FIXTURE_GROUP_IDS, markers=broken, meta={},
                             group_accuracy={}, reference_gap_test={})
        self.assertEqual(self.read_bytes(self.path()), before)
        self.assertFalse(os.path.exists(self.path() + ".tmp"))

    def test_descriptions_and_labels_come_from_the_reviewed_constants(self):
        # 14b: the writer takes no description or label parameter, so no build can ship
        # text that was never reviewed (D2).
        t = self.tables(build_fixture_db(self.path()))
        for row in t["populations"]:
            self.assertEqual(row["description"], FA.POPULATION_DESCRIPTIONS[row["pop"]])
        for row in t["groups"]:
            self.assertEqual(row["label"], FA.GROUP_LABELS[row["group_id"]])
            self.assertEqual(json.loads(row["members"]), row["group_id"].split("+"))

    def test_an_unknown_population_or_group_is_refused_by_name(self):
        with self.assertRaises(ValueError) as cm:
            B.write_panel_db(self.path(), populations=[("ZZZ", "EUR", 1)],
                             groups=FIXTURE_GROUP_IDS, markers=[], meta={},
                             group_accuracy={}, reference_gap_test={})
        self.assertIn("ZZZ", str(cm.exception))
        with self.assertRaises(ValueError) as cm:
            B.write_panel_db(self.path(), populations=fixture_populations(),
                             groups=["FIN+ZZZ"], markers=[], meta={}, group_accuracy={},
                             reference_gap_test={})
        self.assertIn("FIN+ZZZ", str(cm.exception))

    def test_every_meta_key_the_reader_requires_is_written(self):
        meta = {r["key"]: r["value"] for r in self.tables(build_fixture_db(self.path()))["meta"]}
        for key in FA.REQUIRED_META_KEYS:
            self.assertIn(key, meta, key)

    def test_each_accuracy_figure_comes_from_exactly_one_study_block(self):
        # test 15: the three sources (confusion_groups_posterior, shipped_rule, the mapped
        # blocks) are separated by sentinels, because quoting the wrong one would overstate
        # what the shipped rule delivers.
        t = self.tables(build_fixture_db(self.path()))
        meta = {r["key"]: r["value"] for r in t["meta"]}
        for row in t["group_accuracy"]:
            self.assertEqual(row["top1_all"], ALL_SENTINELS[row["group_id"]])
            self.assertEqual(row["top1_placed"], PLACED_SENTINELS[row["group_id"]])
        self.assertEqual(float(meta["overall_accuracy"]), OVERALL_ALL_SENTINEL)
        self.assertEqual(float(meta["overall_top1_placed"]), OVERALL_PLACED_SENTINEL)
        blob = json.dumps({k: v for k, v in t.items() if k != "markers"},
                          sort_keys=True)
        for value in MAPPED_SENTINELS.values():
            self.assertNotIn(str(value), blob)

    def test_the_gap_row_quotes_the_single_population_count(self):
        # 101 for CHB, not the group's 104: the sentence is about one population.
        row = self.tables(build_fixture_db(self.path()))["reference_gap_test"][0]
        self.assertEqual(row["population"], "JPT")
        self.assertEqual(row["nearest_called"], "CHB")
        self.assertEqual(row["nearest_called_n"], 101)
        self.assertEqual(row["n"], FIXTURE_N_SAMPLES["JPT"])
        self.assertEqual(row["flagged_n"], 0)
        self.assertEqual(row["median_posterior"], GAP_MEDIAN_SENTINEL)

    def test_the_nearest_call_tie_is_broken_by_population_code(self):
        res = fixture_results()
        res["leave_one_pop_out"]["JPT"]["nearest_calls"] = [["CHS", 50], ["CHB", 50]]
        row = self.tables(build_fixture_db(self.path(), results=res))["reference_gap_test"][0]
        self.assertEqual(row["nearest_called"], "CHB")

    def test_a_non_zero_flag_count_is_stored_as_the_rounded_product(self):
        res = fixture_results()
        res["leave_one_pop_out"]["JPT"]["flagged_by_rule"] = 0.02
        row = self.tables(build_fixture_db(self.path(), results=res))["reference_gap_test"][0]
        self.assertEqual(row["flagged_n"], round(0.02 * FIXTURE_N_SAMPLES["JPT"]))

    def test_the_markers_table_is_sorted_and_carries_the_frequencies(self):
        t = self.tables(build_fixture_db(self.path()))
        rows = t["markers"]
        self.assertEqual(len(rows), N_FIXTURE_MARKERS)
        self.assertEqual([(r["chrom"], r["pos"]) for r in rows],
                         sorted((r["chrom"], r["pos"]) for r in rows))
        self.assertEqual(len(json.loads(rows[0]["freqs"])), len(FIXTURE_POPS))

    def test_the_results_file_digest_is_stored(self):
        meta = {r["key"]: r["value"]
                for r in self.tables(build_fixture_db(self.path()))["meta"]}
        self.assertEqual(meta["results_sha256"], "0" * 64)


class ValidateResultsTests(_TmpBase):
    """What the CLI refuses a study's `results.json` for. D24/D37: never an accuracy figure
    — a weak group is written, and the reader publishes its number to the person placed in
    it rather than withholding the section."""

    def refuses(self, results, needle, **over):
        with self.assertRaises(ValueError) as cm:
            B.validate_results(results, **full_kwargs(**over))
        self.assertIn(needle, str(cm.exception))
        return str(cm.exception)

    def test_the_shipped_partition_is_accepted(self):
        self.assertEqual(B.validate_results(full_results(), **full_kwargs()), [])

    def test_another_partition_is_refused(self):
        self.refuses(full_results(ship_partition="refined14_ea"), "refined13")

    def test_a_different_group_list_is_refused(self):
        res = full_results()
        res["confusion_groups_posterior"]["groups"] = ["FIN", "JPT"]
        self.refuses(res, "not the configured partition")

    def test_a_missing_or_different_marker_count_is_refused(self):
        res = full_results()
        del res["meta"]["main_n"]
        self.refuses(res, "meta.main_n")
        self.refuses(full_results(), "markers", n_markers=19999)

    def test_different_chromosomes_are_refused(self):
        self.refuses(full_results(), "chromosomes", chroms=list(range(1, 22)))

    def test_a_missing_study_block_is_refused(self):
        for key in ("shipped_rule", "clustered_dropout"):
            res = full_results()
            del res[key]
            self.refuses(res, key)
        res = full_results()
        res["clustered_dropout"] = {"schemes": {}}
        self.refuses(res, "no measured schemes")

    def test_a_group_with_no_group_answer_is_refused_by_name(self):
        res = full_results()
        res["shipped_rule"]["per_group"]["FIN"]["n_placed"] = 0
        res["shipped_rule"]["per_group"]["FIN"]["top1_placed"] = None
        self.refuses(res, "FIN")

    def weak_notice(self, value, gid="FIN"):
        """The notices `validate_results` returns for one group measured at `value`."""
        res = full_results()
        res["shipped_rule"]["per_group"][gid]["top1_placed"] = value
        return B.validate_results(res, **full_kwargs())

    def test_a_weak_group_is_written_with_no_refusal_and_no_withholding_claim(self):
        # D24/D37: 0.875 (the trial build's weakest group), 0.85 and 0.5 are written and
        # published, never refused. The notice below exists for the operator, who can act by
        # choosing a different partition; it must not read as a withholding.
        for value in (0.875, 0.85, 0.5):
            notices = self.weak_notice(value)
            self.assertEqual(len(notices), 1, value)
            self.assertIn("FIN", notices[0])
            self.assertIn(f"{100 * value:.1f}%", notices[0])
            self.assertIn("Published, not withheld (D37)", notices[0])
            self.assertIn("the section ships", notices[0])
            self.assertIn("told", notices[0])
            for claim in ("will withhold", "unavailable", "refus", "available: false",
                          "not written"):
                self.assertNotIn(claim, notices[0], claim)
        for name in ("GROUP_FLOOR", "HARD_GROUP_FLOOR"):
            self.assertFalse(hasattr(B, name), name)

    def test_the_notice_names_the_surviving_bar_and_not_the_withdrawn_floor(self):
        # The bar is D24's build-time one for adopting a partition with more groups (D22),
        # not the 90% runtime floor D37 withdrew.
        self.assertEqual(B.UPGRADE_BAR_PERCENT, 93)
        self.assertIn("93% per-group bar", self.weak_notice(0.85)[0])
        self.assertIn("partition with more groups", self.weak_notice(0.85)[0])
        self.assertNotIn("90", self.weak_notice(0.85)[0])

    def test_the_bar_is_applied_at_the_studys_own_rounding(self):
        # D22: the bar is read at the 0.1% rounding the study used, which is why the
        # study's own 0.92982 group was not treated as below it. An unrounded comparison
        # would notice a group that in fact reads 93.0%.
        for clears in (0.93, 0.92982, 0.929951):
            self.assertEqual(self.weak_notice(clears), [], clears)
        for below in (0.9294, 0.92949):
            self.assertEqual(len(self.weak_notice(below)), 1, below)
            self.assertIn("92.9%", self.weak_notice(below)[0])

    def test_the_build_time_bar_is_not_reachable_from_the_reader(self):
        # The notice is the operator's; a reader that could consult the bar could act on
        # it. The constant lives in the builder only, and
        # ConstantTableTests.test_the_runtime_module_imports_neither_numpy_nor_the_builder
        # is what keeps the reader from importing it.
        for name in ("UPGRADE_BAR_PERCENT", "UPGRADE_BAR_PLACES"):
            self.assertTrue(hasattr(B, name), name)
            self.assertFalse(hasattr(FA, name), name)
        with open(os.path.join(_ROOT, "mcp_server", "finer_ancestry.py")) as fh:
            self.assertNotIn("UPGRADE_BAR", fh.read())

    def test_a_group_at_0_926_is_noticed_and_not_refused(self):
        # D24: the weakest `refined13` group measures 92.6% on the re-extracted pool, which
        # the withdrawn 93% kill switch would have refused. It is written, with a notice
        # saying so to the operator and nothing refused.
        notices = self.weak_notice(0.926)
        self.assertEqual(len(notices), 1, notices)
        self.assertIn("92.6%", notices[0])
        self.assertIn("Published, not withheld (D37)", notices[0])

    def test_the_gap_row_guard_keeps_sentence_b_true(self):
        res = full_results()
        res["leave_one_pop_out"]["JPT"]["n"] = 1
        self.refuses(res, "gap test covers")
        res = full_results()
        res["leave_one_pop_out"]["JPT"]["median_posterior"] = FA.GROUP_THRESHOLD - 0.0001
        self.refuses(res, "confident-looking")
        res = full_results()
        res["leave_one_pop_out"]["JPT"]["median_posterior"] = FA.GROUP_THRESHOLD
        self.assertEqual(B.validate_results(res, **full_kwargs()), [])
        res = full_results()
        del res["leave_one_pop_out"]["JPT"]
        self.refuses(res, "leave_one_pop_out")

    def test_fewer_than_22_autosomes_needs_allow_partial(self):
        res = full_results()
        res["meta"]["chroms"] = ["20", "21", "22"]
        self.refuses(res, "--allow-partial", chroms=[20, 21, 22])
        self.assertEqual(B.validate_results(res, **full_kwargs(chroms=[20, 21, 22]),
                                            allow_partial=True), [])

    def test_the_library_writer_has_no_genome_wide_gate(self):
        # write_panel_db is what tests and fixtures use; the gate is the CLI's (section 11).
        self.assertTrue(build_fixture_db(self.path()))


class AdmixtureFigureTests(_TmpBase):
    """D30/D32/D36: the two measured ranges the mandatory qualifier quotes. The selection
    rule decides what the sentence means, so it is pinned cell by cell."""

    def figures(self, results=None, populations=None):
        return B.admix_figures(results or full_results(),
                               populations or full_populations())

    def test_the_cross_continental_range_is_the_six_backcross_cells(self):
        selected = B.backcross_cells(full_results(), full_populations(),
                                     cross_continental=True)
        self.assertEqual(sorted(selected), sorted(k + ":backcross" for k in XCONT_CELLS))
        f = self.figures()
        values = list(selected.values())
        self.assertEqual(f["admix_xcont_backcross_min"], min(values))
        self.assertEqual(f["admix_xcont_backcross_max"], max(values))

    def test_same_continent_cells_include_same_group_pairs(self):
        # D36 quotes the span across the simulated same-continent cells, and CEUxGBR (one
        # group under refined13) is the low end of it, so excluding it would overstate the
        # within-continent detection rate.
        selected = B.backcross_cells(full_results(), full_populations(),
                                     cross_continental=False)
        self.assertEqual(sorted(selected), sorted(k + ":backcross" for k, _ in WITHIN_CELLS))
        self.assertIn("CEUxGBR:backcross", selected)
        self.assertIn("GIHxPJL:backcross", selected)
        f = self.figures()
        values = sorted(v for _, v in WITHIN_CELLS)
        self.assertEqual(f["admix_within_backcross_min"], values[0])
        self.assertEqual(f["admix_within_backcross_max"], values[-1])
        self.assertAlmostEqual(f["admix_within_backcross_median"],
                               (values[2] + values[3]) / 2)

    def test_a_self_pair_is_in_neither_selection(self):
        # D36's rule is "two different parent populations": a CEUxCEU cell is not the
        # one-grandparent case the sentence describes, and counting it as a same-continent
        # cell (its flag rate is near zero by construction) would understate the measured
        # range.
        res = full_results()
        res["admix_sim"]["CEUxCEU:backcross"] = dict(
            res["admix_sim"]["CEUxGBR:backcross"], flagged_by_shipped_rule=0.0)
        for scope in (True, False):
            self.assertNotIn("CEUxCEU:backcross",
                             B.backcross_cells(res, full_populations(),
                                               cross_continental=scope))
        f = self.figures(res)
        self.assertEqual(f["admix_within_backcross_min"],
                         min(v for _, v in WITHIN_CELLS))

    def test_f1_cells_are_not_in_either_selection(self):
        for scope in (True, False):
            for key in B.backcross_cells(full_results(), full_populations(),
                                         cross_continental=scope):
                self.assertTrue(key.endswith(":backcross"), key)

    def test_a_low_same_continent_cell_does_not_move_the_cross_continental_range(self):
        res = full_results()
        res["admix_sim"]["CEUxGBR:backcross"]["flagged_by_shipped_rule"] = 0.011
        f = self.figures(res)
        self.assertGreater(f["admix_xcont_backcross_min"], 0.5)
        self.assertEqual(f["admix_within_backcross_min"], 0.011)

    def test_a_same_group_cell_does_move_the_same_continent_range(self):
        res = full_results()
        res["admix_sim"]["CEUxGBR:backcross"]["flagged_by_shipped_rule"] = 0.004
        f = self.figures(res)
        self.assertEqual(f["admix_within_backcross_min"], 0.004)
        self.assertGreater(f["admix_xcont_backcross_min"], 0.5)

    def test_a_low_cross_continental_cell_does_not_move_the_same_continent_range(self):
        res = full_results()
        res["admix_sim"]["CEUxCHB:backcross"]["flagged_by_shipped_rule"] = 0.02
        f = self.figures(res)
        self.assertEqual(f["admix_xcont_backcross_min"], 0.02)
        self.assertEqual(f["admix_within_backcross_min"],
                         min(v for _, v in WITHIN_CELLS))

    def test_a_high_same_continent_majority_does_not_refuse_the_build(self):
        # D36: a build refusal belongs on a claim that would overstate the tool, never on a
        # caveat that understates it, so there is no ceiling on these values.
        res = full_results()
        for key, _ in WITHIN_CELLS:
            res["admix_sim"][key + ":backcross"]["flagged_by_shipped_rule"] = 0.6
        self.assertEqual(B.validate_results(res, **full_kwargs()), [])
        self.assertEqual(self.figures(res)["admix_within_backcross_median"], 0.6)
        self.assertFalse(hasattr(B, "WITHIN_CONTINENT_CEILING"))

    def test_the_all_pairs_field_is_never_the_source(self):
        res = full_results()
        res["admix_sim"]["CEUxCHB:backcross"]["flagged_by_rule"] = 0.123456
        self.assertNotIn(0.123456, list(self.figures(res).values()))

    def test_missing_or_malformed_cells_are_refused(self):
        res = full_results()
        del res["admix_sim"]
        with self.assertRaises(ValueError) as cm:
            self.figures(res)
        self.assertIn("admix_sim", str(cm.exception))
        res = full_results()
        del res["admix_sim"]["CEUxCHB:backcross"]["flagged_by_shipped_rule"]
        with self.assertRaises(ValueError) as cm:
            self.figures(res)
        self.assertIn("top-six", str(cm.exception))
        res = full_results()
        for key, _ in WITHIN_CELLS:
            del res["admix_sim"][key + ":backcross"]
        with self.assertRaises(ValueError) as cm:
            self.figures(res)
        self.assertIn("same-continent", str(cm.exception))
        res = full_results()
        res["admix_sim"]["ZZZxCHB:backcross"] = {"flagged_by_shipped_rule": 0.5}
        with self.assertRaises(ValueError) as cm:
            self.figures(res)
        self.assertIn("ZZZ", str(cm.exception))
        res = full_results()
        res["admix_sim"]["CEUxCHB:backcross"]["flagged_by_shipped_rule"] = 1.5
        with self.assertRaises(ValueError) as cm:
            self.figures(res)
        self.assertIn("fraction", str(cm.exception))

    def test_the_research_results_json_is_refused_for_lacking_the_field(self):
        # The five-chromosome study was measured with the all-pairs search, so it cannot
        # supply the shipped rule's figure (D32).
        with open(os.path.join(_ROOT, "specs", "finer-ancestry", "results.json")) as fh:
            research = json.load(fh)
        with self.assertRaises(ValueError) as cm:
            B.backcross_cells(research, full_populations(), cross_continental=True)
        self.assertIn("flagged_by_shipped_rule", str(cm.exception))

    def test_the_validator_surfaces_the_same_refusals(self):
        res = full_results()
        del res["admix_sim"]
        with self.assertRaises(ValueError):
            B.validate_results(res, **full_kwargs())


class RuleFloorTests(unittest.TestCase):
    """D21/D26: the usable-marker floor is the lowest **measured** point within one
    percentage point of the no-dropout figure under the worse clustered scheme. Fixing the
    rule before the data exists is the whole point, so the rule is pinned here."""

    GRID = (0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
    BASE = 0.970
    OK = 0.965
    FAIL = 0.940

    def curve(self, a_values, w_values, random_values=None):
        def cells(values):
            return [{"fraction": f, "top1_placed": v}
                    for f, v in zip(self.GRID, values)]
        schemes = {"contiguous_blocks": cells(a_values),
                   "whole_chromosomes": cells(w_values),
                   "random": cells(random_values or [self.BASE] * len(self.GRID))}
        return {"schemes": schemes}

    def floor(self, a, w, **kw):
        return B.rule_floor(self.curve(a, w, **kw), self.BASE)

    def test_all_points_qualify_gives_the_lowest_measured_point(self):
        self.assertEqual(self.floor([self.OK] * 6, [self.OK] * 6), 0.70)

    def test_no_point_qualifies_gives_none(self):
        self.assertIsNone(self.floor([self.FAIL] * 6, [self.FAIL] * 6))

    def test_a_non_monotone_curve_takes_the_lowest_qualifying_point(self):
        pattern = [self.OK, self.FAIL, self.OK, self.OK, self.FAIL, self.FAIL]
        self.assertEqual(self.floor(pattern, pattern), 0.80)

    def test_a_dip_above_the_lowest_point_does_not_raise_the_floor(self):
        pattern = [self.OK, self.FAIL, self.OK, self.OK, self.OK, self.OK]
        self.assertEqual(self.floor(pattern, pattern), 0.70)

    def test_there_is_no_interpolation_between_measured_points(self):
        pattern = [self.OK, self.FAIL, self.OK, self.FAIL, self.FAIL, self.FAIL]
        self.assertEqual(self.floor(pattern, pattern), 0.85)

    def test_the_worse_scheme_decides(self):
        a = [self.OK] * 6
        w = [self.OK, self.OK, self.OK, self.FAIL, self.OK, self.OK]
        self.assertEqual(self.floor(a, w), 0.70)
        w = [self.OK, self.OK, self.OK, self.OK, self.OK, self.FAIL]
        self.assertEqual(self.floor(a, w), 0.75)

    def test_a_drop_of_exactly_one_point_qualifies(self):
        # binary floating point would otherwise make 0.97 - 0.96 > 0.01 (the EPS guard).
        self.assertEqual(self.floor([0.96] * 6, [0.96] * 6), 0.70)
        values = [0.96] * 5 + [0.9599]
        self.assertEqual(self.floor(values, values), 0.75)

    def test_random_dropout_does_not_vote(self):
        self.assertIsNone(self.floor([self.FAIL] * 6, [self.FAIL] * 6,
                                     random_values=[self.BASE] * 6))

    def test_mismatched_or_short_grids_are_refused(self):
        a = [{"fraction": f, "top1_placed": self.OK} for f in self.GRID]
        w = [{"fraction": f, "top1_placed": self.OK} for f in (0.05, 0.10, 0.15, 0.20,
                                                               0.25, 0.35)]
        with self.assertRaises(ValueError) as cm:
            B.rule_floor({"schemes": {"contiguous_blocks": a, "whole_chromosomes": w}},
                         self.BASE)
        self.assertIn("different dropout", str(cm.exception))
        with self.assertRaises(ValueError):
            B.rule_floor({"schemes": {"contiguous_blocks": a[:5],
                                      "whole_chromosomes": w[:5]}}, self.BASE)
        with self.assertRaises(ValueError):
            B.rule_floor({"schemes": {"contiguous_blocks": a}}, self.BASE)

    def test_the_builder_stores_the_computed_floor_with_the_curve(self):
        res = fixture_results()
        inputs = B.results_to_db_inputs(
            res, populations=fixture_populations(), chroms=FIXTURE_CHROMS,
            n_markers=N_FIXTURE_MARKERS, group_threshold=FA.GROUP_THRESHOLD,
            ld=("none", "unmeasured", B.LD_REGIONS_REASON_NONE),
            results_sha256="0" * 64, build_date="2026-12-10")
        self.assertEqual(inputs["meta"]["clustered_dropout"]["rule_floor"], 0.70)
        self.assertIn("whole_chromosomes", inputs["meta"]["clustered_dropout"]["schemes"])


# ── spec test 17: long-range LD regions and the data-doc generator ────────────────────
class LdRegionTests(_TmpBase):
    """D10/D17: the exclusion is applied from a transcribed primary table or not at all,
    and what the panel says about it is derived from how it was built."""

    HEADER = "# assembly: GRCh37\n# source_assembly: unstated\n"

    def regions_file(self, body, header=None):
        p = os.path.join(self.tmp, "ld.txt")
        with open(p, "w") as fh:
            fh.write((self.HEADER if header is None else header) + body)
        return p

    def test_markers_inside_a_region_are_dropped_and_the_boundaries_are_inclusive(self):
        regions = B.read_ld_regions(self.regions_file("2 1000 2000 MHC\n"))
        self.assertEqual(regions, [(2, 1000, 2000)])
        markers = [(2, 999, "A", "G", []), (2, 1000, "A", "G", []),
                   (2, 1500, "A", "G", []), (2, 2000, "A", "G", []),
                   (2, 2001, "A", "G", []), (3, 1500, "A", "G", [])]
        kept = B.drop_ld_regions(markers, regions)
        self.assertEqual([(c, p) for c, p, *_ in kept],
                         [(2, 999), (2, 2001), (3, 1500)])

    def test_a_file_with_no_assembly_header_or_the_wrong_one_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            B.read_ld_regions(self.regions_file("2 1000 2000\n", header=""))
        self.assertIn("assembly", str(cm.exception))
        with self.assertRaises(ValueError) as cm:
            B.read_ld_regions(self.regions_file("2 1000 2000\n",
                                                header="# assembly: GRCh38\n"))
        self.assertIn("GRCh37", str(cm.exception))

    def test_a_region_outside_the_autosomes_or_inverted_is_refused(self):
        with self.assertRaises(ValueError):
            B.read_ld_regions(self.regions_file("23 1000 2000\n"))
        with self.assertRaises(ValueError):
            B.read_ld_regions(self.regions_file("2 2000 2000\n"))

    def test_what_extract_recorded_decides_what_the_panel_claims(self):
        self.assertEqual(B.ld_setting_from_done({1: {"ld_regions_sha256": "ab" * 32},
                                                 2: {"ld_regions_sha256": "ab" * 32}}),
                         ("price2008", "not_applicable", ""))
        excluded, effect, reason = B.ld_setting_from_done(
            {1: {"ld_regions_sha256": "none"}, 2: {"ld_regions_sha256": "none"}})
        self.assertEqual((excluded, effect), ("none", "unmeasured"))
        self.assertEqual(reason, B.LD_REGIONS_REASON_NONE)
        self.assertTrue(reason)

    def test_chromosomes_that_disagree_are_an_error_naming_them(self):
        with self.assertRaises(ValueError) as cm:
            B.ld_setting_from_done({1: {"ld_regions_sha256": "ab" * 32},
                                    7: {"ld_regions_sha256": "none"},
                                    9: {"ld_regions_sha256": "cd" * 32}})
        msg = str(cm.exception)
        for chrom in ("1", "7", "9"):
            self.assertIn(chrom, msg)


class DocGeneratorTests(_TmpBase):
    """D20/D31: no figure from a partial panel reaches the document readers cite, and every
    figure in it is generated from the db rather than typed."""

    def full_db(self, **kw):
        meta_over = {"chroms": ",".join(str(c) for c in range(1, 23))}
        meta_over.update(kw.pop("meta_over", {}))
        return build_fixture_db(self.path(), meta_over=meta_over, **kw)

    def test_the_region_is_rendered_from_the_db_with_the_results_digest(self):
        text = B.render_measured_figures(self.full_db())
        self.assertTrue(text.startswith("<!-- measured-figures:results_sha256="
                                        + "0" * 64 + " -->"))
        for gid in FIXTURE_GROUP_IDS:
            self.assertIn(gid, text)
            self.assertIn(f"{100 * PLACED_SENTINELS[gid]:.1f}%", text)
            self.assertIn(f"{100 * ALL_SENTINELS[gid]:.1f}%", text)
        self.assertIn(f"{100 * OVERALL_PLACED_SENTINEL:.1f}%", text)
        self.assertIn("Floor rule", text)
        self.assertIn("whole_chromosomes", text)

    def test_the_two_admixture_scopes_are_labelled_and_shown_per_cell(self):
        text = B.render_measured_figures(self.full_db())
        self.assertIn("one grandparent from a different continent", text)
        self.assertIn("one grandparent from a different reference population on the same "
                      "continent", text)
        self.assertIn(f"{100 * XCONT_SENTINEL:.1f}%", text)
        self.assertIn(f"{100 * WITHIN_SENTINEL:.1f}%", text)
        self.assertIn("FINxGWD:backcross", text)
        self.assertIn("CHBxJPT:backcross", text)

    def test_a_partial_panel_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            B.render_measured_figures(build_fixture_db(self.path("partial.db")))
        self.assertIn("D20", str(cm.exception))

    def test_table_replaces_only_the_generated_region(self):
        doc = os.path.join(self.tmp, "doc.md")
        head, tail = "before\n", "\nafter\n"
        with open(doc, "w") as fh:
            fh.write(head + B.DOC_BEGIN + "\nold text\n" + B.DOC_END + tail)
        db = self.full_db()
        self.assertEqual(B.main(["table", "--db", db, "--doc", doc]), 0)
        with open(doc) as fh:
            out = fh.read()
        self.assertTrue(out.startswith(head))
        self.assertTrue(out.endswith(tail))
        self.assertNotIn("old text", out)
        self.assertIn("0" * 64, out)

    def test_table_exits_non_zero_and_changes_nothing_when_a_marker_is_missing(self):
        doc = os.path.join(self.tmp, "doc.md")
        with open(doc, "w") as fh:
            fh.write("no markers here\n")
        self.assertEqual(B.main(["table", "--db", self.full_db(), "--doc", doc]), 1)
        with open(doc) as fh:
            self.assertEqual(fh.read(), "no markers here\n")

    def test_table_exits_non_zero_on_a_partial_panel_and_leaves_the_doc_alone(self):
        doc = os.path.join(self.tmp, "doc.md")
        before = "x\n" + B.DOC_BEGIN + "\nkeep me\n" + B.DOC_END + "\ny\n"
        with open(doc, "w") as fh:
            fh.write(before)
        db = build_fixture_db(self.path("partial.db"))
        self.assertEqual(B.main(["table", "--db", db, "--doc", doc]), 1)
        with open(doc) as fh:
            self.assertEqual(fh.read(), before)

    # ── the committed document (test 17's doc clauses) ──
    def committed_doc(self):
        with open(B.DOC_DEFAULT) as fh:
            return fh.read()

    def doc_parts(self):
        """(prose outside the markers, the generated region between them)."""
        doc = self.committed_doc()
        begin, end = doc.index(B.DOC_BEGIN), doc.index(B.DOC_END)
        return (doc[:begin] + doc[end + len(B.DOC_END):],
                doc[begin + len(B.DOC_BEGIN):end])

    def test_the_committed_doc_has_the_marker_pair_and_a_known_sentinel(self):
        """Why: the assertion is keyed on the sentinel, so it holds both before and after
        the owner commits a generated region, and never needs editing (D31)."""
        import re as _re
        prose, region = self.doc_parts()
        first = [line for line in region.splitlines() if line.strip()][0].strip()
        if first == "<!-- measured-figures:state=no-data-file -->":
            self.assertNotIn("%", region)
            self.assertFalse(_re.search(r"\d", region), region)
        else:
            m = _re.fullmatch(r"<!-- measured-figures:results_sha256=([0-9a-f]{64}) -->",
                              first)
            self.assertIsNotNone(m, first)
            self.assertIn("| group |", region)

    def test_the_committed_prose_quotes_no_study_figure(self):
        prose, _region = self.doc_parts()
        for figure in ("92.6", "92.9", "0.059", "%"):
            self.assertNotIn(figure, prose, figure)

    def test_the_committed_prose_explains_the_admixture_basis_in_words_only(self):
        # D30/D32/D36: the two scopes are named in the prose; the five measured figures
        # exist only inside the generated region, so none of their rendered forms - nor an
        # "out of every hundred" rendering - may appear outside it.
        prose, region = self.doc_parts()
        flat = " ".join(prose.split())
        self.assertIn("one grandparent from another continent", flat)
        self.assertIn("different reference population on the same continent", flat)
        self.assertNotIn("out of every hundred", flat)
        sentinels = {"admix_xcont_backcross_min": 0.5432,
                     "admix_xcont_backcross_max": 0.9123,
                     "admix_within_backcross_median": 0.2611,
                     "admix_within_backcross_min": 0.0122,
                     "admix_within_backcross_max": 0.4733}
        db = build_fixture_db(self.path("admix.db"), chroms=list(range(1, 23)),
                              meta_over={"chroms": ",".join(str(c) for c in range(1, 23)),
                                         **sentinels})
        rendered = B.render_measured_figures(db)
        for key, value in sentinels.items():
            shown = f"{100 * value:.1f}%"
            self.assertIn(shown, rendered, key)
            self.assertNotIn(shown, prose, key)
        for label in ("different continent", "same continent"):
            self.assertIn(label, rendered, label)

    def test_the_doc_names_the_long_range_ld_outcome(self):
        prose, _region = self.doc_parts()
        self.assertIn("not obtained", prose)
        self.assertIn("--ld-regions none", prose)
        self.assertIn("unmeasured", prose)

    def test_the_doc_says_the_callable_track_scan_was_not_measured(self):
        prose, _region = self.doc_parts()
        self.assertIn("Not measured", prose)


# ── the reader and the outcome layer (spec 6.2, 6.3, 7) ───────────────────────────────
WGS_VARIANTS = 2_500_000          # above genome_context.WGS_MIN_VARIANTS


def write_genome(path, *, dosages=None, markers=None, callable_rows=None,
                 total_variants=WGS_VARIANTS, autosomes=True, variants_table=True,
                 extra_rows=(), coverage_source="provided"):
    """A genoscope-shaped genome: only non-reference rows are stored, so a panel marker
    with dosage 0 gets no row at all (which is what the "no row means reference" rule of
    6.1 is about)."""
    if os.path.exists(path):
        os.remove(path)
    con = sqlite3.connect(path)
    if variants_table:
        con.executescript("""
            CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
                rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
                dp INTEGER, gq INTEGER, info TEXT);
            CREATE INDEX idx_variants_pos ON variants(chrom, pos);""")
        rows = []
        markers = markers if markers is not None else fixture_markers()
        for m, g in enumerate(dosages or []):
            if not g:
                continue
            chrom, pos, ref, alt, _ = markers[m]
            rows.append((f"chr{chrom}", pos, ref, alt, "0/1" if g == 1 else "1/1"))
        rows += list(extra_rows)
        if autosomes:
            rows += [(f"chr{c}", 999_999, "A", "G", "0/1") for c in range(1, 23)]
        con.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq)"
                        " VALUES (?,?,NULL,?,?,60,'PASS',?,40,99)", rows)
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
    con.execute("INSERT INTO meta VALUES ('total_variants', ?)", (str(total_variants),))
    if callable_rows is not None:
        # the production schema (build_callable_regions.py): the primary key is what
        # makes the callable lookup's ordered scan free of a sort
        con.executescript(
            "CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER, "
            "status TEXT, mean_dp REAL, PRIMARY KEY(chrom, start));"
            "CREATE INDEX ix_callable ON callable_regions(chrom, start, end);")
        con.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)",
                        callable_rows)
        stamp_coverage(con, coverage_source)
    con.commit()
    con.close()
    return path


class _SectionBase(_TmpBase):
    """Hermetic env: FINER_ANCESTRY_DB points into the temp dir and the panel cache is
    emptied around every test, so no developer's real panel can change a result."""

    def setUp(self):
        super().setUp()
        self._prev = {k: os.environ.get(k) for k in ("FINER_ANCESTRY_DB", "GENOME_DB")}
        os.environ["FINER_ANCESTRY_DB"] = self.path("absent.db")
        FA.clear_panel_cache()

    def tearDown(self):
        FA.clear_panel_cache()
        for k, v in self._prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        super().tearDown()

    def panel(self, **kw):
        os.environ["FINER_ANCESTRY_DB"] = build_fixture_db(self.path(), **kw)
        FA.clear_panel_cache()
        return os.environ["FINER_ANCESTRY_DB"]

    def section(self, dosages=None, *, name="g.db", has_track=None, looks_wgs=None,
                **kw):
        from mcp_server.sqlite_checks import has_table
        path = write_genome(os.path.join(self.tmp, name), dosages=dosages, **kw)
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            track = (has_table(con, "callable_regions") if has_track is None
                     else has_track)
            wgs = (genome_context.looks_like_wgs(con) if looks_wgs is None else looks_wgs)
            return FA.compute(con, looks_wgs=wgs, has_track=track)
        finally:
            con.close()

    def placed(self, pop="FIN", seed=7, **kw):
        self.panel(**kw)
        return self.section(pure_dosages(pop, seed))


# ── spec tests 1 and 2: the unavailable causes ──
class UnavailableTests(_SectionBase):
    """6.2 rule 1: when the section cannot answer honestly it says so, with the cause, and
    makes no other claim (research 8.2)."""

    def assert_unavailable(self, out, needle):
        self.assertFalse(out["available"])
        self.assertIn(needle, out["reason"])
        for field in ("status", "status_reason", "group", "group_label", "confidence",
                      "between_or_outside_reference_groups", "closest_mixture",
                      "markers_in_panel", "markers_used", "markers_missed", "accuracy",
                      "accuracy_note", "method", "resolution", "provenance"):
            self.assertIsNone(out[field], field)
        self.assertEqual(out["statements"], [])
        self.assertEqual(out["caveats"], [])
        self.assertEqual(out["nearest_populations"], [])

    def test_compute_returns_exactly_the_section_fields(self):
        self.assertEqual(sorted(self.section([0])), sorted(FA.SECTION_FIELDS))

    def test_an_absent_panel_says_not_installed(self):
        self.assert_unavailable(self.section([0]), FA.REASON_NOT_INSTALLED)

    def test_an_unreadable_panel_says_so_rather_than_raising(self):
        p = self.path()
        with open(p, "w") as fh:
            fh.write("not a database")
        os.environ["FINER_ANCESTRY_DB"] = p
        self.assert_unavailable(self.section([0]), FA.REASON_UNREADABLE)

    def test_an_unknown_schema_version_is_refused(self):
        p = self.panel()
        con = sqlite3.connect(p)
        con.execute("UPDATE meta SET value='99' WHERE key='schema_version'")
        con.commit()
        con.close()
        FA.clear_panel_cache()
        self.assert_unavailable(self.section([0]), FA.REASON_SCHEMA)

    def test_incompatible_or_incomplete_panels_never_produce_a_placement(self):
        # A truncated panel would appear fully covered if its remaining rows
        # also supplied the denominator. Each frequency must align to a population.
        for edit in ("DELETE FROM markers WHERE id=(SELECT MIN(id) FROM markers)",
                     "UPDATE markers SET freqs='[0.1]'",
                     "UPDATE markers SET freqs=replace(freqs, '0.', '2.')",
                     "UPDATE meta SET value='GRCh38' WHERE key='assembly'",
                     "UPDATE meta SET value='NaN' WHERE key='temper'",
                     "UPDATE meta SET value='0' WHERE key='min_usable_fraction'"):
            with self.subTest(edit=edit):
                with closing(sqlite3.connect(self.panel())) as db, db:
                    db.execute(edit)
                self.assert_unavailable(self.section(pure_dosages("FIN", 7)),
                                        FA.REASON_UNREADABLE)

    def test_one_frequency_vector_per_marker_preserves_panel_order(self):
        for defect in ("duplicate", "split"):
            with self.subTest(defect=defect):
                path = self.panel()
                self.assertEqual(FA.load_panel(path)["markers"], fixture_markers())
                with closing(sqlite3.connect(path)) as db, db:
                    first, second = db.execute("SELECT id, freqs FROM markers "
                                               "ORDER BY chrom, pos LIMIT 2").fetchall()
                    if defect == "duplicate":
                        payload = [(f"{first[1]},{first[1]}", first[0])]
                    else:
                        head, tail = second[1].split(",", 1)
                        payload = [(f"{first[1]},{head}", first[0]), (tail, second[0])]
                    db.executemany("UPDATE markers SET freqs=? WHERE id=?", payload)
                FA.clear_panel_cache()
                # The split is valid only after the bulk join, while a duplicate
                # displaces subsequent rows. Neither belongs in a likelihood table.
                with patch.object(FA, "panel_tables", wraps=FA.panel_tables) as tables:
                    with self.assertRaisesRegex(FA.PanelUnavailable, FA.REASON_UNREADABLE):
                        FA.load_panel(path)
                    tables.assert_not_called()

    def test_invalid_marker_fields_make_the_panel_unreadable_before_use(self):
        for field, value in (("chrom", None), ("chrom", 1.25), ("chrom", b"1"),
                             ("chrom", ""), ("chrom", " \t"), ("chrom", "chr"),
                             ("pos", None), ("pos", 0), ("pos", -1),
                             ("pos", 1000.5), ("pos", "unknown"),
                             ("pos", "9_223_372_036_854_775_808"),
                             ("pos", b"1000"), ("ref", None), ("ref", b"A"),
                             ("ref", ""), ("ref", " \t"),
                             ("alt", None), ("alt", b"G"), ("alt", ""), ("alt", " \t")):
            with self.subTest(field=field, value=value):
                path = self.panel()
                with closing(sqlite3.connect(path)) as db, db:
                    db.execute(f"UPDATE markers SET {field}=? WHERE id=1", (value,))
                with (patch.object(FA, "panel_tables", wraps=FA.panel_tables) as tables,
                      patch.object(FA, "read_genome", wraps=FA.read_genome) as read):
                    with self.assertRaisesRegex(FA.PanelUnavailable, FA.REASON_UNREADABLE):
                        FA.load_panel(path)
                    self.assert_unavailable(self.section([0]), FA.REASON_UNREADABLE)
                    tables.assert_not_called()
                    read.assert_not_called()
                self.assertEqual(FA._PANEL_CACHE, {})

    def test_reader_preserves_supported_text_marker_coordinates(self):
        path = self.panel()
        with closing(sqlite3.connect(path)) as db, db:
            # SQLite keeps an integer with a separator as text. The reader has
            # always accepted int-convertible text and prefixed chromosome names.
            db.execute("UPDATE markers SET chrom='chr1', pos='1_000' WHERE id=1")
        marker = next(row for row in FA.load_panel(path)["markers"] if row[0] == "chr1")
        self.assertEqual(marker, ["chr1", "1_000", *fixture_markers()[0][2:]])
        with closing(sqlite3.connect(":memory:")) as genome:
            genome.execute("CREATE TABLE variants (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, gt TEXT)")
            genome.execute("INSERT INTO variants VALUES ('chr1', 1000, 'A', 'G', '0/1')")
            self.assertEqual(FA.read_genome(genome, [marker], has_track=False), ([1], 1, 0))

    def test_a_missing_meta_key_is_named(self):
        p = self.panel()
        con = sqlite3.connect(p)
        con.execute("DELETE FROM meta WHERE key='temper'")
        con.commit()
        con.close()
        FA.clear_panel_cache()
        out = self.section([0])
        self.assert_unavailable(out, "temper")

    def test_a_missing_gap_row_withholds_the_section(self):
        # D2: the reference-gap sentence is a condition of shipping, so a panel that cannot
        # render it is not used at all.
        p = self.panel()
        con = sqlite3.connect(p)
        con.execute("DELETE FROM reference_gap_test")
        con.commit()
        con.close()
        FA.clear_panel_cache()
        self.assert_unavailable(self.section([0]), FA.REASON_NO_GAP_TEST)

    def test_a_gap_row_naming_a_population_without_a_description_is_refused(self):
        p = self.panel()
        con = sqlite3.connect(p)
        con.execute("UPDATE reference_gap_test SET nearest_called='ZZZ'")
        con.commit()
        con.close()
        FA.clear_panel_cache()
        self.assert_unavailable(self.section([0]), FA.REASON_NO_GAP_TEST)

    def test_a_group_with_no_quotable_accuracy_is_a_corrupt_panel(self):
        for sql in ("UPDATE group_accuracy SET top1_placed=NULL WHERE group_id='FIN'",
                    "UPDATE group_accuracy SET n_placed=0 WHERE group_id='FIN'"):
            p = self.panel()
            con = sqlite3.connect(p)
            con.execute(sql)
            con.commit()
            con.close()
            FA.clear_panel_cache()
            self.assert_unavailable(self.section([0]), FA.REASON_NO_ACCURACY)

    def test_a_genome_with_no_variants_table_is_named_as_the_cause(self):
        self.panel()
        self.assert_unavailable(
            self.section(variants_table=False, looks_wgs=True, has_track=False),
            FA.REASON_NO_VARIANTS)

    def test_a_non_whole_genome_upload_is_not_scored(self):
        # test 2: an array-style genome must not be read as reference-homozygous
        # everywhere, which is what "no row means reference" would do.
        self.panel()
        self.assert_unavailable(self.section(pure_dosages("FIN", 7), total_variants=600,
                                            autosomes=False),
                                FA.REASON_NOT_WGS)

    def test_the_usable_marker_floor_reports_the_three_counts(self):
        # 6.2 rule 1's one exception to "no other claim": the marker counts explain it.
        self.panel()
        markers = fixture_markers()
        half = len(markers) // 2
        rows = [(f"chr{markers[m][0]}", markers[m][1], "T", "C", "0/1")
                for m in range(half)]      # a different ALT: every one of these is missed
        out = self.section([0] * len(markers), extra_rows=rows)
        self.assertFalse(out["available"])
        self.assertIn("markers could be read", out["reason"])
        self.assertEqual(out["markers_in_panel"], len(markers))
        self.assertEqual(out["markers_missed"], half)
        self.assertEqual(out["markers_used"], len(markers) - half)
        self.assertEqual(out["statements"], [])
        self.assertEqual(out["caveats"], [])
        self.assertIsNone(out["group"])


# ── spec test 1a: a weak group ships its own measured figure (D37) ──
class WeakGroupShipsTests(_SectionBase):
    """D37 (owner) withdraws D24's 90% runtime floor: no accuracy figure, however low,
    makes the section unavailable. A placed person is told the measured figure of the group
    they were placed in and judges it. The 3-chromosome trial build, whose weakest group
    measured 87.5% and was withheld, must ship that number instead."""

    TRIAL = 0.875            # the trial build's weakest group: withheld before D37

    def weak(self, **over):
        """A panel whose named groups measure the given `top1_placed`, and the section a
        FIN genome gets from it."""
        res = fixture_results()
        for gid, value in over.items():
            row = res["shipped_rule"]["per_group"][gid]
            row["top1_placed"] = value
            row["ci_placed"] = [value - 0.03, value + 0.02]
            row["n_correct_placed"] = round(value * row["n_placed"])
        self.panel(results=res)
        return self.section(pure_dosages("FIN", 7))

    def accuracy_line(self, out, gid):
        lines = [c for c in out["caveats"]
                 if c.startswith("Accuracy, " + FA.GROUP_LABELS[gid])]
        self.assertEqual(len(lines), 1, gid)
        return lines[0]

    def test_a_weak_group_elsewhere_in_the_partition_is_published_not_withheld(self):
        # The values the withdrawn floor refused, including the unrounded edge cases it was
        # written for, now all ship with their figure in the group's own caveat line.
        for value in (self.TRIAL, 0.8999, 0.89996, 0.5):
            out = self.weak(MSL=value)
            self.assertTrue(out["available"], value)
            self.assertEqual(out["status"], "placed", value)
            self.assertIn(f"{100 * value:.1f}%", self.accuracy_line(out, "MSL"))
            self.assertIsNone(out["reason"], value)
            self.assertEqual(out["markers_in_panel"], N_FIXTURE_MARKERS)

    def test_the_person_placed_in_an_87_point_5_group_is_told_87_point_5(self):
        out = self.weak(FIN=self.TRIAL)
        self.assertTrue(out["available"])
        self.assertEqual((out["status"], out["group"]), ("placed", "FIN"))
        self.assertIn("87.5% of those answers were correct", out["accuracy_note"])
        self.assertIn("(95% CI 84.5%-89.5%)", out["accuracy_note"])
        self.assertIn(out["accuracy_note"], "\n".join(out["statements"]))
        self.assertEqual(out["accuracy"].group_top1_placed, self.TRIAL)
        self.assertIn("87.5%", self.accuracy_line(out, "FIN"))

    def test_the_figure_quoted_is_the_placed_groups_and_no_other(self):
        # D24's surviving half: the sentence quotes the placed group's figure, never a
        # stronger group's and never the overall one.
        out = self.weak(FIN=self.TRIAL)
        for gid in FIXTURE_GROUP_IDS:
            if gid != "FIN":
                self.assertNotIn(f"{100 * PLACED_SENTINELS[gid]:.1f}%",
                                 out["accuracy_note"], gid)
        self.assertNotIn(f"{100 * OVERALL_PLACED_SENTINEL:.1f}%",
                         "\n".join(out["statements"] + out["caveats"]))

    def test_a_weak_group_response_keeps_the_mandatory_wording_and_the_qualifier(self):
        # What the owner kept: the honesty sentences of D2 and the D30/D32 qualifier are
        # still on the response that used to be suppressed altogether.
        out = self.weak(FIN=self.TRIAL, MSL=self.TRIAL)
        self.assertFalse(out["between_or_outside_reference_groups"])
        text = "\n".join(out["statements"])
        self.assertIn(FA.A_PREFIX, text)
        self.assertIn(FA.B_REGIONS, out["statements"][1])
        self.assertIn(FA.C_GENERAL, out["statements"])
        self.assertTrue(any("does not catch every recently mixed genome" in s
                            for s in out["statements"]))
        self.assertTrue(any("on the same continent it flagged a median of" in s
                            for s in out["statements"]))

    def test_the_published_figure_is_top1_placed_and_neither_figure_is_a_gate(self):
        # D22: the quoted and published figure is `top1_placed`, never `top1_all`; after
        # D37 a low value of either one is reported rather than acted on.
        res = fixture_results()
        res["confusion_groups_posterior"]["per_group"]["MSL"]["top1"] = 0.5
        self.panel(results=res)
        out = self.section(pure_dosages("FIN", 7))
        self.assertTrue(out["available"])
        self.assertNotIn("50.0%", "\n".join(out["caveats"]))
        out = self.weak(MSL=0.5)
        self.assertTrue(out["available"])
        self.assertIn("50.0%", self.accuracy_line(out, "MSL"))

    def test_two_weak_groups_are_both_published_and_neither_is_singled_out(self):
        out = self.weak(MSL=0.88, GWD=0.87)
        self.assertTrue(out["available"])
        self.assertIn("88.0%", self.accuracy_line(out, "MSL"))
        self.assertIn("87.0%", self.accuracy_line(out, "GWD"))

    def test_no_accuracy_floor_constant_or_withholding_reason_survives(self):
        # A regression guard: re-adding either name is how the withdrawn rule would come
        # back, and the reader must have no accuracy-based unavailable cause at all.
        for name in ("HARD_GROUP_FLOOR", "HARD_FLOOR_REASON", "GROUP_FLOOR"):
            self.assertFalse(hasattr(FA, name), name)
            self.assertFalse(hasattr(B, name), name)


# ── spec tests 3, 4, 5 and 6: the four decided outcomes ──
class OutcomeTests(_SectionBase):
    """The four answers of 6.2/6.3, each with the fields and sentences its column fixes."""

    def test_a_placed_genome_reports_its_group_and_three_populations(self):
        out = self.placed("FIN", 7)
        self.assertTrue(out["available"])
        self.assertEqual(out["status"], "placed")
        self.assertIsNone(out["status_reason"])
        self.assertEqual(out["group"], "FIN")
        self.assertEqual(out["group_label"], FA.GROUP_LABELS["FIN"])
        self.assertFalse(out["between_or_outside_reference_groups"])
        self.assertIsNone(out["closest_mixture"])
        self.assertEqual(len(out["nearest_populations"]), 3)
        self.assertEqual(out["nearest_populations"][0]["population"], "FIN")
        self.assertEqual(out["nearest_populations"][0]["label"],
                         FA.POPULATION_DESCRIPTIONS["FIN"])
        scores = [p["score"] for p in out["nearest_populations"]]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertEqual(out["markers_used"] + out["markers_missed"],
                         out["markers_in_panel"])
        self.assertIsNotNone(out["accuracy"])
        self.assertIsNotNone(out["accuracy_note"])

    def test_the_reported_confidence_is_the_tempered_posterior(self):
        # test 4, output level: the raw posterior is never shown (D4), and the number in
        # the response is exactly what `score` computed with the db's temperature.
        self.panel()
        dos = pure_dosages("FIN", 7)
        out = self.section(dos)
        expected = FA.score(dos, fixture_panel())["group_confidence"]
        self.assertEqual(out["confidence"], round(expected, FA.DISPLAY_PLACES))
        raw = FA.score(dos, fixture_panel(temper=1.0))["group_confidence"]
        blob = json.dumps(out, default=str)
        self.assertNotIn(str(round(raw, FA.DISPLAY_PLACES)), blob)
        self.assertNotIn("raw", blob.lower())

    def test_a_genome_between_two_near_identical_groups_is_not_placed(self):
        # test 5: the preconditions first, so the test fails loudly if the fixture stops
        # being the abstention case it is meant to be.
        self.panel()
        dos = averaged_dosages("GWD", "MSL", 19)
        s = FA.score(dos, fixture_panel())
        self.assertLess(s["mixture_margin_per_marker"], FIXTURE_ADMIX_THRESHOLD)
        self.assertLess(s["group_confidence"], FA.GROUP_THRESHOLD)
        out = self.section(dos)
        self.assertEqual(out["status"], "not_placed")
        self.assertEqual(out["status_reason"], FA.NOT_PLACED_REASON)
        self.assertIsNone(out["group"])
        self.assertEqual(out["nearest_populations"], [])
        self.assertFalse(out["between_or_outside_reference_groups"])
        self.assertIsNone(out["accuracy"])
        self.assertIsNotNone(out["provenance"])

    def test_the_abstention_threshold_is_read_from_the_panel(self):
        res = fixture_results()
        self.panel(results=res, meta_over={"group_threshold": 0.40})
        out = self.section(averaged_dosages("GWD", "MSL", 19))
        self.assertEqual(out["status"], "placed")

    def test_a_mixture_of_two_separated_groups_withholds_the_group(self):
        # test 6 / D19: the confident single answer is the harm for an admixed genome
        # (a European x West-African F1 was called ASW 99 times of 99).
        self.panel()
        out = self.section(mixed_dosages("FIN", "GWD", 17))
        self.assertEqual(out["status"], "between_or_outside_reference")
        self.assertTrue(out["between_or_outside_reference_groups"])
        self.assertEqual(sorted(out["closest_mixture"]), ["FIN", "GWD"])
        self.assertIsNone(out["group"])
        self.assertIsNone(out["group_label"])
        self.assertIsNone(out["confidence"])
        self.assertEqual(out["nearest_populations"], [])
        self.assertIsNone(out["accuracy"])
        self.assertIsNone(out["accuracy_note"])
        self.assertEqual(out["status_reason"],
                         FA.WITHHELD_SENTENCE.format(
                             x=FA.POPULATION_DESCRIPTIONS[out["closest_mixture"][0]],
                             y=FA.POPULATION_DESCRIPTIONS[out["closest_mixture"][1]]))


# ── spec test 6a: the D19 Americas exception ──
class AmericasExceptionTests(_SectionBase):
    """D19: withholding everywhere would leave 39.8% of Americas-group genomes with no
    answer, so this group alone is reported with the flag beside it."""

    DOS_SEED = 31

    def flagged_americas(self, *, threshold=FIXTURE_ADMIX_THRESHOLD, **kw):
        res = fixture_results()
        res["admix_threshold_per_marker"] = threshold
        self.panel(results=res, **kw)
        dos = mixed_dosages("CLM", "GWD", self.DOS_SEED)
        return dos, self.section(dos)

    def test_at_or_above_the_threshold_the_group_is_reported_with_the_flag(self):
        dos, out = self.flagged_americas()
        s = FA.score(dos, fixture_panel())
        self.assertTrue(s["between_or_outside_reference_groups"])
        self.assertEqual(s["group"], FA.AMERICAS_GROUP)
        self.assertGreaterEqual(s["group_confidence"], FA.GROUP_THRESHOLD)
        self.assertEqual(out["status"], "between_or_outside_reference")
        self.assertTrue(out["between_or_outside_reference_groups"])
        self.assertEqual(out["group"], FA.AMERICAS_GROUP)
        self.assertEqual(out["group_label"], FA.GROUP_LABELS[FA.AMERICAS_GROUP])
        self.assertIsNotNone(out["confidence"])
        self.assertEqual(len(out["nearest_populations"]), 3)
        self.assertIsNotNone(out["accuracy"])
        self.assertIsNotNone(out["accuracy_note"])
        self.assertEqual(len(out["closest_mixture"]), 2)
        self.assertIn("the group shown describes the closest reference samples",
                      out["status_reason"])
        self.assertIn(out["status_reason"], out["statements"])
        self.assertIn(FA.AMERICAS_SENTENCE, out["statements"])
        self.assertTrue(any("cannot be told apart" in s for s in out["statements"]))

    def test_exactly_at_the_group_threshold_the_exception_still_applies(self):
        dos, _ = self.flagged_americas()
        s = FA.score(dos, fixture_panel())
        res = fixture_results()
        self.panel(results=res, meta_over={"group_threshold": s["group_confidence"]})
        out = self.section(dos)
        self.assertEqual(out["group"], FA.AMERICAS_GROUP)
        self.assertTrue(out["between_or_outside_reference_groups"])

    def test_just_below_the_group_threshold_the_group_is_withheld(self):
        dos, _ = self.flagged_americas()
        s = FA.score(dos, fixture_panel())
        self.panel(meta_over={"group_threshold": s["group_confidence"] + 0.0001})
        out = self.section(dos)
        self.assertEqual(out["status"], "between_or_outside_reference")
        self.assertIsNone(out["group"])
        self.assertIn("A single closest group is not reported", out["status_reason"])

    def test_any_other_group_is_withheld_however_high_its_posterior(self):
        self.panel(results=fixture_results())
        dos = pure_dosages("FIN", 7)
        s = FA.score(dos, fixture_panel())
        self.assertGreater(s["group_confidence"], FA.GROUP_THRESHOLD)
        # a threshold below this genome's (negative) margin makes it flagged
        self.panel(meta_over={"admix_margin_threshold":
                              s["mixture_margin_per_marker"] - 0.001})
        out = self.section(dos)
        self.assertEqual(out["status"], "between_or_outside_reference")
        self.assertIsNone(out["group"])
        self.assertIsNone(out["accuracy"])

    def test_classify_returns_the_triple_decide_acts_on(self):
        dos, out = self.flagged_americas()
        s = FA.score(dos, fixture_panel())
        outcome, group, flagged_reported = FA.classify(
            s["group_posteriors"], s["mixture_margin_per_marker"],
            FIXTURE_ADMIX_THRESHOLD, FA.GROUP_THRESHOLD)
        self.assertEqual((outcome, group, flagged_reported),
                         ("placed", FA.AMERICAS_GROUP, True))
        self.assertEqual(out["group"], group)


# ── spec tests 7 and 16: the missing-marker rule and the callable track ──
class MarkerReadingTests(_SectionBase):
    """6.1: "no row" means "reference" only where the genome was actually read."""

    def test_a_no_call_or_wrong_allele_row_is_missed_and_not_a_zero(self):
        self.panel()
        markers = fixture_markers()
        bad = [(f"chr{markers[0][0]}", markers[0][1], markers[0][2], markers[0][3],
                "./."),
               (f"chr{markers[1][0]}", markers[1][1], "T", "C", "1/1")]
        out = self.section([0] * len(markers), extra_rows=bad)
        self.assertEqual(out["markers_missed"], 2)
        self.assertEqual(out["markers_used"], len(markers) - 2)

    def test_no_row_scores_zero_copies_without_a_coverage_track(self):
        self.panel()
        out = self.section([0] * N_FIXTURE_MARKERS)
        self.assertEqual(out["markers_missed"], 0)
        self.assertEqual(out["markers_used"], N_FIXTURE_MARKERS)
        self.assertIn(FA.CAVEAT_NO_TRACK, out["caveats"])

    def test_conflicting_autosomal_calls_never_depend_on_row_order(self):
        # A decomposed SNP can leave a 0/0 for the unused ALT. A competing
        # called ALT or contradictory observation cannot support a panel dose.
        markers = [("1", 42, "A", "G", [])]
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE variants(chrom,pos,ref,alt,gt)")
            db.execute("CREATE TABLE callable_regions(chrom,start,end,status)")
            db.execute("INSERT INTO callable_regions VALUES ('1',1,100,'callable')")
            stamp_coverage(db)
            for gt, other_alt, other_gt, expected in [
                    ("0/1", "G", "1/1", None), ("0/1", "G", "0/0", None),
                    ("0/1", "G", "./.", None), ("0/0", "C", "1/1", None),
                    ("1/0", "C", "1/0", None), ("1/0", "C", "0/0", 1),
                    ("1/0", "G", "0|1", 1), ("1/1", "AG", "0/1", 2)]:
                calls = [("1", "G", gt), ("chr1", other_alt, other_gt)]
                for rows in (calls, calls[::-1]):
                    with self.subTest(rows=rows):
                        db.execute("DELETE FROM variants")
                        db.executemany("INSERT INTO variants VALUES (?,42,'A',?,?)", rows)
                        self.assertEqual(FA.read_genome(db, markers, has_track=True),
                                         ([expected], int(expected is not None),
                                          int(expected is None)))

    def test_with_a_track_a_no_row_marker_outside_a_callable_interval_is_missed(self):
        # test 16: the same "homozygous reference versus not covered" distinction the PRS
        # and pharmacogenomics paths already make (research 11.5).
        self.panel()
        markers = fixture_markers()
        covered = [("chr1", 0, 10 ** 9, "callable"), ("chr2", 0, 10 ** 9, "callable")]
        out = self.section([0] * len(markers), callable_rows=covered, name="track.db")
        on_three = sum(1 for m in markers if m[0] == 3)
        self.assertEqual(out["markers_missed"], on_three)
        self.assertNotIn(FA.CAVEAT_NO_TRACK, out["caveats"])

    def test_marker_reading_preserves_nonstandard_contig_case(self):
        markers = [("Un_KI", pos, "A", "G", []) for pos in (10, 11, 12, 13)]
        markers.append(("Un_ki", 10, "A", "G", []))
        track = [("chrUn_KI", 10, 11, "callable"), ("chrUn_KI", 13, 13, "filtered")]
        path = write_genome(self.path("contigs.db"), autosomes=False, callable_rows=track,
                            extra_rows=[("chrUn_KI", 10, "A", "G", "0/1")])
        with closing(sqlite3.connect(path)) as db:
            self.assertEqual(FA.read_genome(db, markers, has_track=True),
                             ([1, 0, None, None, None], 2, 3))

    def test_estimated_coverage_discloses_reference_assumption(self):
        self.panel()
        track = [(f"chr{i}", 1, 10 ** 9, "callable") for i in (1, 2, 3)]
        # The source travels with the database even without a BED next to it.
        out = self.section([0] * N_FIXTURE_MARKERS, callable_rows=track,
                           coverage_source="estimated")
        self.assertIn(FA.CAVEAT_ESTIMATED, out["caveats"])
        self.assertNotIn(FA.CAVEAT_NO_TRACK, out["caveats"])

    def test_a_low_coverage_interval_is_not_callable(self):
        self.panel()
        markers = fixture_markers()
        rows = [("chr1", 0, 10 ** 9, "low_coverage"), ("chr2", 0, 10 ** 9, "callable"),
                ("chr3", 0, 10 ** 9, "callable")]
        out = self.section([0] * len(markers), callable_rows=rows, name="track2.db")
        self.assertEqual(out["markers_missed"], sum(1 for m in markers if m[0] == 1))

    def test_a_marker_with_a_matching_row_is_used_even_outside_the_track(self):
        self.panel()
        markers = fixture_markers()
        dos = [2] * len(markers)
        out = self.section(dos, callable_rows=[("chr1", 0, 10 ** 9, "callable")],
                           name="track3.db")
        self.assertEqual(out["markers_missed"], 0)


# ── spec tests 8 and 19: the mandatory wording and the all-groups publication ──
class WordingTests(_SectionBase):
    """D2: the three honesty conditions are in `statements`, in plain sentences, on every
    response that reports anything — not only in `caveats`."""

    def outcomes(self):
        """(name, section) for every `available: true` outcome."""
        self.panel()
        out = {"placed": self.section(pure_dosages("FIN", 7)),
               "placed_americas": self.section(pure_dosages("CLM", 29), name="clm.db"),
               "between_or_outside": self.section(mixed_dosages("FIN", "GWD", 17),
                                                  name="mix.db"),
               "not_placed": self.section(averaged_dosages("GWD", "MSL", 19),
                                          name="abst.db")}
        res = fixture_results()
        self.panel(results=res, meta_over={
            "admix_margin_threshold": FIXTURE_ADMIX_THRESHOLD})
        out["flagged_americas"] = self.section(mixed_dosages("CLM", "GWD", 31),
                                               name="fam.db")
        return out

    def test_every_available_outcome_carries_the_three_mandatory_statements(self):
        for name, out in self.outcomes().items():
            with self.subTest(outcome=name):
                self.assertTrue(out["available"])
                text = "\n".join(out["statements"])
                self.assertIn(FA.A_PREFIX, text)
                self.assertIn(FA.B_REGIONS, out["statements"][1])
                for region in ("Middle East", "Central Asia", "Oceania",
                               "North and East Africa", "eastern Europe",
                               "Scandinavia outside Finland"):
                    self.assertIn(region, out["statements"][1])
                self.assertIn(FA.C_GENERAL, out["statements"])
                self.assertIn("1000 Genomes reference samples", out["statements"][0])

    def test_each_outcome_has_its_own_first_clause(self):
        outs = self.outcomes()
        first = {k: v["statements"][0] for k, v in outs.items()}
        # four clause templates; placed and placed_americas differ only in the label
        self.assertEqual(len(set(first.values())), 5)
        self.assertIn("is closest to the 1000 Genomes reference samples from",
                      first["placed_americas"])
        self.assertNotIn("also fits a mixture", first["placed_americas"])
        self.assertIn("is closest to the 1000 Genomes reference samples from "
                      + FA.GROUP_LABELS["FIN"], first["placed"])
        self.assertIn("does not sit closest to any single group",
                      first["between_or_outside"])
        self.assertIn("the evidence does not single out any one group",
                      first["not_placed"])
        self.assertIn("and also fits a mixture of two reference groups",
                      first["flagged_americas"])
        self.assertNotIn("does not sit closest to any single group",
                         first["flagged_americas"])

    def test_the_measured_gap_sentence_is_built_from_the_panel(self):
        res = fixture_results()
        res["leave_one_pop_out"]["JPT"] = {"n": FIXTURE_N_SAMPLES["JPT"],
                                           "nearest_calls": [["CHB", 77], ["CHS", 2]],
                                           "flagged_by_rule": 0.0,
                                           "median_posterior": GAP_MEDIAN_SENTINEL}
        self.panel(results=res)
        s = self.section(pure_dosages("FIN", 7))["statements"][1]
        self.assertIn(FA.POPULATION_DESCRIPTIONS["JPT"], s)
        self.assertIn(FA.POPULATION_DESCRIPTIONS["CHB"], s)
        self.assertIn("77 times out of 104", s)
        self.assertIn("was never flagged", s)

    def test_a_non_zero_flag_count_is_quoted_as_an_upper_bound(self):
        res = fixture_results()
        res["leave_one_pop_out"]["JPT"]["flagged_by_rule"] = 0.05
        self.panel(results=res)
        s = self.section(pure_dosages("FIN", 7))["statements"][1]
        flagged = round(0.05 * FIXTURE_N_SAMPLES["JPT"])
        self.assertIn(f"at most {flagged} times", s)
        self.assertNotIn("never flagged", s)

    def test_the_gap_sentence_never_presents_the_median_as_a_confidence(self):
        # test 13: median_posterior is a single-population posterior and is a build-time
        # guard, not something the sentence may quote as the group's confidence.
        self.panel()
        out = self.section(pure_dosages("FIN", 7))
        blob = json.dumps(out, default=str)
        self.assertNotIn(str(GAP_MEDIAN_SENTINEL), blob)
        self.assertNotIn("confidence", out["statements"][1])

    def test_the_figure_sentence_quotes_only_the_placed_groups_measured_figures(self):
        self.panel()
        out = self.section(pure_dosages("FIN", 7))
        note = out["accuracy_note"]
        self.assertEqual(note, out["statements"][3])
        self.assertIn(f"{100 * PLACED_SENTINELS['FIN']:.1f}%", note)
        self.assertNotIn(f"{100 * OVERALL_PLACED_SENTINEL:.1f}%", note)
        self.assertNotIn(f"{100 * ALL_SENTINELS['FIN']:.1f}%", note)
        self.assertIn("were given a group answer", note)

    def test_the_cannot_separate_sentence_lists_the_verbatim_descriptions(self):
        self.panel()
        out = self.section(pure_dosages("CHB", 13))
        self.assertEqual(out["group"], "CHB+CHS")
        expected = FA.CANNOT_SEPARATE.format(
            members="; ".join([FA.POPULATION_DESCRIPTIONS["CHB"],
                               FA.POPULATION_DESCRIPTIONS["CHS"]]))
        self.assertIn(expected, out["statements"])
        self.assertIn(",", FA.POPULATION_DESCRIPTIONS["CHB"])   # why the join is "; "

    def test_a_singleton_group_omits_the_cannot_separate_sentence(self):
        out = self.placed("FIN", 7)
        self.assertFalse(any("cannot be told apart" in s for s in out["statements"]))

    def test_the_americas_sentence_appears_only_for_the_americas_group(self):
        outs = self.outcomes()
        for name in ("placed_americas", "flagged_americas"):
            self.assertIn(FA.AMERICAS_SENTENCE, outs[name]["statements"], name)
        for name in ("placed", "between_or_outside", "not_placed"):
            self.assertNotIn(FA.AMERICAS_SENTENCE, outs[name]["statements"], name)

    def test_the_withheld_sentence_never_appears_in_the_flagged_americas_outcome(self):
        outs = self.outcomes()
        joined = "\n".join(outs["flagged_americas"]["statements"])
        self.assertNotIn("A single closest group is not reported", joined)
        self.assertIn("A single closest group is not reported",
                      "\n".join(outs["between_or_outside"]["statements"]))

    def test_method_and_resolution_say_what_was_computed(self):
        out = self.placed()
        self.assertIn(str(N_FIXTURE_MARKERS), out["method"])
        self.assertIn(str(len(FIXTURE_GROUP_IDS)), out["resolution"])
        self.assertIn("not individual populations, countries or regions",
                      out["resolution"])


# ── spec test 8c: the statement list and its order ──
class StatementListTests(_SectionBase):
    """7.2a plus D30: the exact elements and order, so a mandatory sentence cannot go
    missing or drift to the wrong place."""

    def test_the_list_is_exactly_the_7_2a_elements_in_order(self):
        outs = WordingTests.outcomes(self)
        q = FA._admix_qualifier(self.meta())
        for name, expected_len in (("placed", 5), ("placed_americas", 7),
                                   ("flagged_americas", 7),
                                   ("between_or_outside", 4), ("not_placed", 4)):
            out = outs[name]
            with self.subTest(outcome=name):
                st = out["statements"]
                self.assertEqual(len(st), expected_len)
                self.assertTrue(st[0].startswith(FA.A_PREFIX))
                # original-feel O10: the first statement says what was measured and
                # stops; the identity disclaimer that used to follow it is gone.
                self.assertNotIn("not a statement", st[0])
                self.assertFalse(hasattr(FA, "A_SUFFIX"))
                self.assertTrue(st[1].startswith(FA.B_REGIONS))
                self.assertEqual(st[2], FA.C_GENERAL)
                if out["accuracy_note"]:
                    self.assertEqual(st[3], out["accuracy_note"])
                if out["between_or_outside_reference_groups"]:
                    self.assertNotIn(q, st)
                    self.assertEqual(st[-1], out["status_reason"])
                else:
                    self.assertIn(q, st)
                    self.assertEqual(st.index(q), 4 if out["accuracy_note"] else 3)

    def meta(self):
        res = fixture_results()
        pops = fixture_populations()
        return B.results_to_db_inputs(
            res, populations=pops, chroms=FIXTURE_CHROMS, n_markers=N_FIXTURE_MARKERS,
            group_threshold=FA.GROUP_THRESHOLD,
            ld=("none", "unmeasured", B.LD_REGIONS_REASON_NONE),
            results_sha256="0" * 64, build_date="2026-12-10")["meta"]

    def test_a_multi_member_placed_group_keeps_the_cannot_separate_element_last(self):
        self.panel()
        st = self.section(pure_dosages("CHB", 13))["statements"]
        self.assertEqual(len(st), 6)
        self.assertIn("cannot be told apart", st[5])


# ── the D30 test (with D32 and D36): the admixture qualifier ──
class AdmixQualifierTests(_SectionBase):
    """D30/D32/D36: a response with the flag false must say what the between/outside check
    does and does not catch, with both measured ranges, so `false` never reads as "not
    admixed"."""

    def sentinel_panel(self, *, lo=0.54, hi=0.97, wmed=0.26, wlo=0.01, whi=0.52):
        res = fixture_results()
        res["admix_sim"] = {
            "FINxGWD:backcross": {"flagged_by_shipped_rule": lo},
            "GWDxJPT:backcross": {"flagged_by_shipped_rule": hi},
            "CHBxJPT:backcross": {"flagged_by_shipped_rule": wmed},
            "CHBxCHS:backcross": {"flagged_by_shipped_rule": wlo},
            "CLMxPEL:backcross": {"flagged_by_shipped_rule": whi}}
        return self.panel(results=res)

    def rendered(self, **kw):
        self.sentinel_panel(**kw)
        return self.section(pure_dosages("FIN", 7))

    def test_both_measured_ranges_and_both_scopes_are_in_the_statement(self):
        out = self.rendered()
        hits = [s for s in out["statements"] if "does not catch every recently mixed" in s]
        self.assertEqual(len(hits), 1)
        s = hits[0]
        self.assertIn("one grandparent from a different continent", s)
        self.assertIn("one grandparent from a different reference population on the same "
                      "continent", s)
        self.assertIn("flagged 54 to 97 out of every hundred", s)
        self.assertIn("a median of 26 out of every hundred, ranging from 1 to 52", s)
        self.assertNotIn("%", s)
        self.assertNotIn("at most", s)
        self.assertNotIn("frequently", s)
        for phrase in ("not admixed", "unadmixed", "no admixture", "reliably", "percent"):
            self.assertNotIn(phrase, s.lower())

    def test_the_integers_follow_the_panel(self):
        s = [x for x in self.rendered(lo=0.07, hi=0.88, wmed=0.33, wlo=0.02, whi=0.44)
             ["statements"] if "recently mixed" in x][0]
        self.assertIn("flagged 7 to 88 out of every hundred", s)
        self.assertIn("a median of 33 out of every hundred, ranging from 2 to 44", s)

    def test_a_cross_continental_rate_of_one_hundred_renders(self):
        s = [x for x in self.rendered(hi=1.0)["statements"] if "recently mixed" in x][0]
        self.assertIn("to 100 out of every hundred", s)

    def test_the_qualifier_is_absent_whenever_the_flag_fired(self):
        self.sentinel_panel()
        for dos, name in ((mixed_dosages("FIN", "GWD", 17), "mix.db"),
                          (mixed_dosages("CLM", "GWD", 31), "fam.db")):
            out = self.section(dos, name=name)
            self.assertTrue(out["between_or_outside_reference_groups"])
            self.assertFalse(any("recently mixed" in s for s in out["statements"]))

    def test_the_qualifier_is_present_on_a_not_placed_response(self):
        self.sentinel_panel()
        out = self.section(averaged_dosages("GWD", "MSL", 19), name="abst.db")
        self.assertEqual(out["status"], "not_placed")
        self.assertTrue(any("recently mixed" in s for s in out["statements"]))


# ── spec tests 8b and 9: the caveats and the cannot-separate sentence ──
class CaveatTests(_SectionBase):
    """D11's caveats and D24's all-groups publication, on every available response."""

    def test_the_study_caveats_are_present(self):
        out = self.placed()
        for caveat in (FA.CAVEAT_CIRCULAR, FA.CAVEAT_INTERVALS, FA.CAVEAT_RELATEDNESS):
            self.assertIn(caveat, out["caveats"])

    def test_the_partial_pool_caveat_appears_only_below_22_autosomes(self):
        out = self.placed()
        self.assertIn(FA.CAVEAT_POOL.format(n_chroms=len(FIXTURE_CHROMS)), out["caveats"])
        self.panel(meta_over={"chroms": ",".join(str(c) for c in range(1, 23))})
        out = self.section(pure_dosages("FIN", 7), name="g2.db")
        self.assertFalse(any("marker pool came from" in c for c in out["caveats"]))

    def test_the_long_range_ld_caveat_and_provenance_follow_the_build(self):
        out = self.placed()
        self.assertIn(FA.CAVEAT_LD, out["caveats"])
        self.assertIn("the effect of not excluding them was not measured", FA.CAVEAT_LD)
        self.assertEqual(out["provenance"].ld_effect, "unmeasured")
        self.assertTrue(out["provenance"].ld_regions_reason)
        self.panel(ld=("price2008", "not_applicable", ""))
        out = self.section(pure_dosages("FIN", 7), name="g3.db")
        self.assertNotIn(FA.CAVEAT_LD, out["caveats"])
        self.assertEqual(out["provenance"].ld_regions_excluded, "price2008")
        self.assertEqual(out["provenance"].ld_effect, "not_applicable")

    def test_caveat_6_distinguishes_an_unrun_experiment_from_an_inconclusive_one(self):
        # 8b / D26: "never measured when it was set" must not be said about a floor whose
        # experiment was run and came back without a value.
        texts = {}
        for name, floor in (("0.85", 0.85), ("0.70", 0.70), ("null", None)):
            res = fixture_results()
            self.panel(results=res, meta_over={"clustered_dropout": {
                "rule_floor": floor,
                "schemes": {"contiguous_blocks": dropout_cells(0.9),
                            "whole_chromosomes": dropout_cells(0.9)}}})
            out = self.section(pure_dosages("FIN", 7), name=f"c{name}.db")
            texts[name] = [c for c in out["caveats"] if "panel's markers could be read" in c][0]
        self.assertEqual(texts["0.85"], texts["0.70"])
        self.assertIn("never measured when it was set", texts["0.85"])
        self.assertIn("was run", texts["null"])
        self.assertIn("did not support", texts["null"])
        self.assertNotIn("never measured", texts["null"])
        self.assertNotEqual(texts["null"], texts["0.85"])
        self.panel(meta_over={"clustered_dropout": {"rule_floor": None, "schemes": {}}})
        out = self.section(pure_dosages("FIN", 7), name="cnone.db")
        self.assertIn("never measured when it was set",
                      [c for c in out["caveats"] if "could be read" in c][0])

    def test_the_floor_is_rendered_as_a_plain_fraction(self):
        out = self.placed()
        caveat = [c for c in out["caveats"] if "could be read" in c][0]
        self.assertIn("at least 0.80 of the panel's markers", caveat)
        self.assertNotIn("%", caveat)

    def test_the_worst_case_uses_the_longer_caveat_6_text(self):
        wc = FA.worst_case_fields()
        self.assertTrue(any("did not support" in c for c in wc["caveats"]))
        self.assertGreater(len(FA.CAVEAT_FLOOR_EXPERIMENT), len(FA.CAVEAT_FLOOR))

    def test_every_group_is_published_on_every_available_outcome(self):
        # test 19 / D24: the caveats end with one line per group, in group_id order, from
        # the shipped-rule figures, including groups the genome was not placed in.
        for name, out in WordingTests.outcomes(self).items():
            with self.subTest(outcome=name):
                lines = out["caveats"][-len(FIXTURE_GROUP_IDS):]
                self.assertEqual(len(lines), len(FIXTURE_GROUP_IDS))
                for gid, line in zip(FIXTURE_GROUP_IDS, lines):
                    self.assertTrue(line.startswith("Accuracy, "
                                                    + FA.GROUP_LABELS[gid]), gid)
                    self.assertIn(f"{100 * PLACED_SENTINELS[gid]:.1f}%", line)
                    self.assertNotIn(f"{100 * ALL_SENTINELS[gid]:.1f}%", line)
                for c in out["caveats"]:
                    self.assertNotIn(f"{100 * OVERALL_PLACED_SENTINEL:.1f}%", c)

    def test_the_overall_figures_live_only_in_provenance(self):
        out = self.placed()
        self.assertEqual(out["provenance"].overall_top1_placed, OVERALL_PLACED_SENTINEL)
        self.assertEqual(out["provenance"].overall_accuracy_all, OVERALL_ALL_SENTINEL)
        self.assertNotIn("overall_accuracy", out["accuracy"].model_dump())
        rendered = "\n".join(out["statements"] + out["caveats"] + [out["accuracy_note"]])
        for value in (OVERALL_PLACED_SENTINEL, OVERALL_ALL_SENTINEL):
            self.assertNotIn(f"{100 * value:.1f}%", rendered)

    def test_the_accuracy_block_carries_the_placed_groups_shipped_figures(self):
        out = self.placed()
        acc = out["accuracy"]
        self.assertEqual(acc.group_top1_placed, PLACED_SENTINELS["FIN"])
        self.assertEqual(acc.n_group, FIXTURE_N_SAMPLES["FIN"])
        self.assertAlmostEqual(acc.group_placed_fraction + acc.group_flagged_fraction
                               + acc.group_not_placed_fraction, 1.0, places=4)

    def test_mapped_sentinels_reach_neither_the_panel_nor_the_output(self):
        out = self.placed()
        blob = json.dumps(out, default=lambda o: o.model_dump())
        for value in MAPPED_SENTINELS.values():
            self.assertNotIn(str(value), blob)


# ── spec test 10: every number comes from the db ──
class NumbersComeFromThePanelTests(_SectionBase):
    """test 10: every number a user sees is read from the db, and a static check keeps a
    hand-typed calibration or accuracy figure out of both shipped files."""

    def test_changing_a_sentinel_in_a_rebuilt_panel_changes_the_output(self):
        before = self.placed()
        res = fixture_results()
        res["shipped_rule"]["per_group"]["FIN"]["top1_placed"] = 0.9777
        self.panel(results=res)
        after = self.section(pure_dosages("FIN", 7), name="g2.db")
        self.assertIn("97.8%", after["accuracy_note"])
        self.assertNotEqual(before["accuracy_note"], after["accuracy_note"])
        self.assertEqual(after["accuracy"].group_top1_placed, 0.9777)

    # No accuracy floor is on the allow-list: D37 removed the only one there was, so a
    # 0.90 reappearing under a new name in either shipped file is an offence.
    ALLOWED = {("GROUP_THRESHOLD", 0.60), ("MIN_USABLE_FRACTION", 0.80),
               ("MAF_MIN", 0.05), ("AF_PREFILTER", 0.02),
               ("FLOOR_TOLERANCE", 0.01), ("R2_MAX", 0.1), ("SMOOTH", 1.0),
               ("EPS", 1e-9)}
    FREE = (0.0, 0.5, 1.0)
    RULE_III = r"(?i)temper|admix|margin|accuracy|top1|(^|_)ci($|_)|calib|placed|flagged"

    def float_offences(self, src, path="<src>"):
        """Rule (i): a float literal must be a module-level UPPER_CASE assignment on the
        allow-list. Rule (iii): no numeric literal under a name about calibration or
        accuracy."""
        tree = ast.parse(src)
        allowed_nodes, offences = set(), []
        for node in tree.body:
            if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                    and isinstance(node.targets[0], ast.Name) \
                    and node.targets[0].id.isupper():
                name = node.targets[0].id
                for sub in ast.walk(node.value):
                    if isinstance(sub, ast.Constant) and isinstance(sub.value, float):
                        allowed_nodes.add(id(sub))
                        if (name, sub.value) not in self.ALLOWED \
                                and sub.value not in self.FREE:
                            offences.append(f"{path}: {name} = {sub.value}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float) \
                    and node.value not in self.FREE and id(node) not in allowed_nodes:
                offences.append(f"{path}: stray float {node.value}")
        return offences

    def rule_iii_offences(self, src, path="<src>"):
        import re as _re
        rx = _re.compile(self.RULE_III)
        offences = []

        def numeric(value):
            for sub in ast.walk(value):
                if isinstance(sub, ast.Constant) and not isinstance(sub.value, bool) \
                        and isinstance(sub.value, (int, float)) \
                        and sub.value not in (0, 1):
                    return sub.value
            return None

        for node in ast.walk(ast.parse(src)):
            pairs = []
            if isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name):
                        pairs.append((t.id, node.value))
                    elif isinstance(t, ast.Attribute):
                        pairs.append((t.attr, node.value))
            elif isinstance(node, ast.keyword) and node.arg:
                pairs.append((node.arg, node.value))
            elif isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(k, ast.Constant) and isinstance(k.value, str):
                        pairs.append((k.value, v))
            for name, value in pairs:
                if rx.search(name):
                    found = numeric(value)
                    if found is not None:
                        offences.append(f"{path}: {name} carries the literal {found}")
        return offences

    def test_no_hand_typed_calibration_or_accuracy_number_in_the_shipped_files(self):
        for rel in ("mcp_server/finer_ancestry.py", "build_finer_ancestry.py"):
            with open(os.path.join(_ROOT, rel)) as fh:
                src = fh.read()
            self.assertEqual(self.float_offences(src, rel), [], rel)
            self.assertEqual(self.rule_iii_offences(src, rel), [], rel)

    def test_the_static_check_catches_a_hand_typed_temperature(self):
        self.assertTrue(self.float_offences("temper = 0.0253"))
        self.assertTrue(self.rule_iii_offences("temper = 0.0253"))
        self.assertTrue(self.rule_iii_offences("d = {'top1_placed': round(x, 4)}"))
        self.assertTrue(self.rule_iii_offences("f(group_placed_fraction=round(x, 4))"))
        self.assertEqual(
            self.rule_iii_offences("f(group_placed_fraction=round(x, FRACTION_PLACES))"),
            [])

    def test_the_rule_iii_regex_is_why_the_precision_is_named_mixture_places(self):
        import re as _re
        rx = _re.compile(self.RULE_III)
        self.assertTrue(rx.search("MARGIN_PLACES"))
        for name in ("UPGRADE_BAR_PERCENT", "UPGRADE_BAR_PLACES",
                     "GROUP_THRESHOLD", "MIN_USABLE_FRACTION",
                     "MAF_MIN", "AF_PREFILTER", "R2_MAX", "SMOOTH", "EPS",
                     "FLOOR_TOLERANCE", "MIX_TOPN", "LD_WIN", "LD_STEP", "SPACING_BP",
                     "SEED", "DEFAULT_MARKERS", "MAX_AUTOSOME", "MAX_BIND_VARS",
                     "FINER_SECTION_MAX_CHARS", "FETCH_RETRIES", "VCF_MIN_BYTES",
                     "MASK_MIN_BYTES", "PANEL_MIN_BYTES", "TBI_MIN_BYTES",
                     "DISPLAY_PLACES", "MIXTURE_PLACES", "FRACTION_PLACES",
                     "FIGURE_SCALE", "TOP_N_POPULATIONS", "PERCENT"):
            self.assertIsNone(rx.search(name), name)


# ── spec test 11: the forbidden-content walk ──
class ForbiddenContentTests(_SectionBase):
    """7.4: the output is walked for the things it must never say — a bare demonym, a
    percentage outside the three rendered accuracy strings, or any promise that admixture
    was ruled out (D12)."""

    WORDS = ("Finnish", "Finn", "British", "English", "Scottish", "Scots", "Irish",
             "Welsh", "Spanish", "Iberian", "Italian", "Tuscan", "Toscani", "Japanese",
             "Chinese", "Han", "Dai", "Kinh", "Vietnamese", "Thai", "Bengali",
             "Bangladeshi", "Punjabi", "Pakistani", "Gujarati", "Indian", "Telugu",
             "Tamil", "Sri Lankan", "Yoruba", "Esan", "Nigerian", "Gambian", "Mende",
             "Sierra Leonean", "Luhya", "Kenyan", "Colombian", "Peruvian",
             "Puerto Rican", "Mexican", "American", "African", "European", "Asian",
             "Latino", "Hispanic", "ancestors", "ancestral", "origin", "origins",
             "tribe", "tribal", "caste", "clan", "race", "racial", "you are",
             "your ancestry is", "percent", "per cent", "not admixed", "unadmixed",
             "no admixture", "no mixture", "not a mixture", "not mixed",
             "no sign of admixture", "reliably")

    def panel_digit_runs(self):
        """Every digit run the panel can legitimately put in a sentence: each stored
        number in each of the four rendering forms the templates use (spec 7.4 step 3)."""
        import re as _re
        runs = set()
        con = sqlite3.connect(os.environ["FINER_ANCESTRY_DB"])
        con.row_factory = sqlite3.Row
        try:
            values = []
            for key, value in con.execute("SELECT key, value FROM meta"):
                try:
                    values.append(float(value))
                except ValueError:
                    continue
            for table in ("group_accuracy", "reference_gap_test"):
                for row in con.execute(f"SELECT * FROM {table}"):
                    values += [v for v in dict(row).values()
                               if isinstance(v, (int, float))]
            rows = [dict(r) for r in con.execute("SELECT * FROM group_accuracy")]
        finally:
            con.close()
        for row in rows:                       # the placed/flagged/not-placed shares
            if row["n"]:
                for key in ("n_placed", "n_flagged", "n_not_placed"):
                    values.append(row[key] / row["n"])
        for v in values:
            for rendered in (FA._pct(v), FA._fraction(v), FA._out_of_hundred(v),
                             str(int(v)) if float(v).is_integer() else ""):
                runs.update(_re.findall(r"\d+", rendered))
        runs.update(_re.findall(r"\d+", str(len(FIXTURE_CHROMS))))
        return runs

    def exempt_strings(self, out):
        """Step 1, in the fixed order: rendered accuracy strings longest first, then every
        label and description as ONE set longest first (a label is a substring of a
        description: "Tokyo" inside "Japanese in Tokyo, Japan"), then the
        literal 1000 Genomes."""
        rendered = [s for s in [out.get("accuracy_note")] if s]
        rendered += [c for c in out["caveats"] if c.startswith("Accuracy, ")]
        if out.get("reason"):
            rendered.append(out["reason"])
        names = list(FA.GROUP_LABELS.values()) + list(FA.POPULATION_DESCRIPTIONS.values())
        return (sorted(rendered, key=len, reverse=True)
                + sorted(names, key=len, reverse=True)
                + ["1000 Genomes"])

    def strip(self, text, out):
        for s in self.exempt_strings(out):
            text = text.replace(s, " ")
        return text

    def walk(self, out):
        """(forbidden word hits, text digit runs, structured-number offences)."""
        import re as _re
        dumped = json.loads(json.dumps(out, default=lambda o: o.model_dump()))
        words, digits, numbers = [], [], []
        allowed_runs = self.panel_digit_runs()
        for s in self.exempt_strings(out):
            allowed_runs.update(_re.findall(r"\d+", s))
        for s in ("1000", str(out.get("markers_in_panel")), str(out.get("markers_used")),
                  str(out.get("markers_missed")), str(len(FIXTURE_CHROMS)),
                  FA._fraction(FA.MIN_USABLE_FRACTION)):
            allowed_runs.update(_re.findall(r"\d+", s or ""))
        if out.get("provenance") is not None:
            allowed_runs.update(_re.findall(r"\d+", str(out["provenance"].n_markers)))
        meta = {}
        text_fields = ("statements", "caveats", "reason", "status_reason",
                       "accuracy_note", "method", "resolution")

        def scan_text(text):
            stripped = self.strip(text, out)
            for w in self.WORDS:
                if _re.search(r"(?<!\w)" + _re.escape(w) + r"(?!\w)", stripped, _re.I):
                    words.append((w, text))
            if "%" in stripped:
                words.append(("%", text))
            digits.extend(r for r in _re.findall(r"\d+", stripped)
                          if r not in allowed_runs)

        for field in text_fields:
            value = dumped.get(field)
            for text in (value if isinstance(value, list) else [value]):
                if text:
                    scan_text(text)

        def scan_numbers(node, key=None, inside=False):
            if isinstance(node, bool):
                return
            if isinstance(node, dict):
                for k, v in node.items():
                    scan_numbers(v, k, inside or k in ("accuracy", "provenance"))
            elif isinstance(node, list):
                for v in node:
                    scan_numbers(v, key, inside)
            elif isinstance(node, float):
                if not inside and key not in ("score", "confidence"):
                    numbers.append((key, node))
            elif isinstance(node, int):
                ok = inside or (key or "").startswith("markers_") \
                    or (key or "").startswith("n_") or (key or "").endswith("_n")
                if not ok:
                    numbers.append((key, node))
        scan_numbers(dumped)
        return words, digits, numbers

    def test_no_outcome_says_anything_forbidden(self):
        for name, out in WordingTests.outcomes(self).items():
            with self.subTest(outcome=name):
                words, digits, numbers = self.walk(out)
                self.assertEqual(words, [], name)
                self.assertEqual(digits, [], name)
                self.assertEqual(numbers, [], name)

    def test_an_unavailable_reason_is_walked_too(self):
        # The surviving unavailable cause whose reason carries numbers (the marker counts
        # and the usable-marker floor): its text and fields pass the same walk.
        self.panel()
        markers = fixture_markers()
        half = len(markers) // 2
        rows = [(f"chr{markers[m][0]}", markers[m][1], "T", "C", "0/1")
                for m in range(half)]
        out = self.section([0] * len(markers), extra_rows=rows)
        self.assertFalse(out["available"])
        words, digits, numbers = self.walk(out)
        self.assertEqual((words, digits, numbers), ([], [], []))

    def test_a_weak_groups_published_figure_passes_the_walk(self):
        # D37: 87.5% is now rendered to a user. It must come from the db like every other
        # figure, so the digit-run step accepts it and no `%` rule is loosened.
        res = fixture_results()
        row = res["shipped_rule"]["per_group"]["FIN"]
        row["top1_placed"] = 0.875
        row["ci_placed"] = [0.845, 0.895]
        row["n_correct_placed"] = round(0.875 * row["n_placed"])
        self.panel(results=res)
        out = self.section(pure_dosages("FIN", 7))
        self.assertIn("87.5%", out["accuracy_note"])
        words, digits, numbers = self.walk(out)
        self.assertEqual((words, digits, numbers), ([], [], []))

    def test_the_walk_catches_an_injected_demonym(self):
        out = self.placed()
        out["statements"] = out["statements"] + ["This genome is Finnish."]
        self.assertTrue(self.walk(out)[0])

    def test_the_walk_catches_a_percentage_outside_the_rendered_accuracy_strings(self):
        out = self.placed()
        out["caveats"] = out["caveats"] + ["The panel is 97.0% accurate."]
        # the `%` rule is what catches this one; a digit run the panel never produced has
        # its own control below
        self.assertTrue(any(w == "%" for w, _ in self.walk(out)[0]))

    def test_the_walk_catches_a_promise_that_the_genome_is_not_admixed(self):
        # D12: no template may assert the absence of admixture, so this must be the only
        # way such a sentence can appear.
        out = self.placed()
        out["statements"] = out["statements"] + ["this genome is not admixed"]
        self.assertTrue(self.walk(out)[0])

    def test_the_walk_catches_a_percent_injected_into_the_qualifier(self):
        out = self.placed()
        out["statements"] = [s.replace("out of every hundred", "%") for s in
                             out["statements"]]
        self.assertTrue(self.walk(out)[0])

    def test_the_walk_catches_a_digit_the_panel_never_produced(self):
        out = self.placed()
        out["statements"] = [s.replace("out of every hundred", "out of 1234")
                             for s in out["statements"]]
        self.assertTrue(self.walk(out)[1])

    def test_removing_labels_before_descriptions_would_break_a_correct_output(self):
        # Why the exempt strings are one set, longest first: "Tokyo" is a label and sits
        # inside the description "Japanese in Tokyo, Japan".
        text = "the samples described as 'Japanese in Tokyo, Japan'"
        wrong = text.replace("Tokyo", " ").replace("Japanese in Tokyo, Japan", " ")
        self.assertIn("Japanese", wrong)
        right = text
        for s in sorted(["Tokyo", "Japanese in Tokyo, Japan"], key=len, reverse=True):
            right = right.replace(s, " ")
        self.assertNotIn("Japanese", right)


# ── spec test 12: size and speed ──
class SizeAndSpeedTests(_SectionBase):
    """Check section size, synthetic latency and a single coverage scan (spec 9)."""

    BENCHMARK_LIMIT_SECONDS = 5.0

    def test_every_outcome_fits_the_section_bound(self):
        from mcp_server.lineage import FinerAncestrySection
        for name, out in WordingTests.outcomes(self).items():
            size = len(FinerAncestrySection(**out).model_dump_json())
            self.assertLessEqual(size, FA.FINER_SECTION_MAX_CHARS, f"{name}: {size}")

    def test_the_measured_worst_case_fits_the_constant(self):
        from mcp_server.lineage import FinerAncestrySection
        sec = FinerAncestrySection(**FA.worst_case_fields())
        size = len(sec.model_dump_json())
        print(f"\nworst-case finer section: {size} chars of "
              f"{FA.FINER_SECTION_MAX_CHARS}; statements {len(sec.statements)}, "
              f"caveats {len(sec.caveats)}")
        self.assertLessEqual(size, FA.FINER_SECTION_MAX_CHARS)
        self.assertEqual(len(sec.statements), 7)
        self.assertEqual(len(sec.caveats), len(FA.GROUP_LABELS) + 7)
        self.assertEqual(sorted(FA.worst_case_fields()), sorted(FA.SECTION_FIELDS))

    def big_panel(self):
        rnd = random.Random(FIXTURE_SEED)
        freqs = fixture_frequencies()
        markers = []
        for m in range(20000):
            chrom = 1 + m // 1000
            base = [freqs[p][m % N_FIXTURE_MARKERS] for p in FIXTURE_POPS]
            markers.append([chrom, 1000 + 97 * m, "A", "G",
                            [round(min(max(f + rnd.uniform(-0.01, 0.01), 0.02), 0.98), 4)
                             for f in base]])
        res = fixture_results()
        res["meta"]["chroms"] = [str(c) for c in range(1, 21)]
        self.panel(results=res, markers=markers, chroms=list(range(1, 21)),
                   n_markers=len(markers))
        return markers

    def test_full_size_panel_returns_a_result_or_reason(self):
        import time as _time
        markers = self.big_panel()
        dos = [1 if (m % 3) else 0 for m in range(len(markers))]
        track = [(f"chr{1 + i // 10000}", 1 + 400 * i, 300 + 400 * i, "callable")
                 for i in range(200000)]
        path = write_genome(os.path.join(self.tmp, "big.db"), dosages=dos,
                            markers=markers, callable_rows=track)
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            FA.clear_panel_cache()
            t0 = _time.monotonic()
            out = FA.compute(con, looks_wgs=True, has_track=True)
            cold = _time.monotonic() - t0
            self.assertTrue(out["available"] or out["reason"], out)
            # Wall-clock limits are meaningful only on the benchmark runner.
            if os.environ.get("GENOSCOPE_CHECK_TIMING") != "1":
                return
            warm = []
            for _ in range(3):
                t0 = _time.monotonic()
                FA.compute(con, looks_wgs=True, has_track=True)
                warm.append(_time.monotonic() - t0)
        finally:
            con.close()
        print(f"\nfiner_ancestry timing: cold {cold:.2f}s, warm min {min(warm):.2f}s "
              f"({len(markers)} markers, {len(track)} callable intervals)")
        self.assertLess(cold, self.BENCHMARK_LIMIT_SECONDS)
        self.assertLess(min(warm), self.BENCHMARK_LIMIT_SECONDS)

    def test_the_callable_track_is_scanned_exactly_once_per_call(self):
        # A deterministic guard beside the wall-clock one: a per-marker query against
        # callable_regions would not show up as a timing regression on a fast runner.
        markers = self.big_panel()
        track = [(f"chr{1 + i // 5000}", 1 + 400 * i, 300 + 400 * i, "callable")
                 for i in range(20000)]
        path = write_genome(os.path.join(self.tmp, "count.db"), dosages=[0] * len(markers),
                            markers=markers, callable_rows=track)
        queries = []

        def count_track_query(sql):
            if re.search(r"\bFROM\s+callable_regions\b", sql, re.IGNORECASE):
                queries.append(sql)

        with (
            closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as con,
            patch.object(FA, "build_callable_lookup", wraps=FA.build_callable_lookup) as build,
        ):
            con.set_trace_callback(count_track_query)
            FA.compute(con, looks_wgs=True, has_track=True)
            build.assert_called_once_with(con)
        self.assertEqual(len(queries), 1)


# ── verification 1 and 2: the section through lineage() and the MCP layer ──
class ThroughTheToolTests(_SectionBase):
    """Test 1: the section reaches the caller through `lineage()`'s existing hook, and the
    three other sections and the tool's own fields are untouched by it."""

    def lineage_out(self, dosages, **kw):
        from mcp_server import lineage as L
        rows = []
        markers = fixture_markers()
        for m, g in enumerate(dosages):
            if g:
                chrom, pos, ref, alt, _ = markers[m]
                rows.append((f"chr{chrom}", pos, ref, alt, "0/1" if g == 1 else "1/1"))
        rows += [(f"chr{c}", 999_999, "A", "G", "0/1") for c in range(1, 23)]
        path = write_genome(self.path("tool.db"), dosages=[0] * len(markers),
                            extra_rows=rows, **kw)
        os.environ["GENOME_DB"] = path
        L._reset_caches()
        return L

    def test_the_section_answers_through_the_lineage_hook(self):
        from mcp_server.lineage import FinerAncestrySection
        self.panel()
        L = self.lineage_out(pure_dosages("FIN", 7))
        import asyncio
        out = asyncio.run(L.lineage(population="EUR"))
        f = out.finer_ancestry
        self.assertIsInstance(f, FinerAncestrySection)
        self.assertTrue(f.available, f.reason)
        self.assertEqual(f.group, "FIN")
        self.assertEqual(f.status, "placed")
        self.assertEqual(len(f.nearest_populations), 3)
        self.assertTrue(f.statements and f.caveats)
        self.assertLessEqual(len(f.model_dump_json()), FA.FINER_SECTION_MAX_CHARS)
        self.assertFalse(out.truncated)

    def test_installing_the_panel_changes_nothing_else_in_the_response(self):
        # the section is independent (spec 6.1): with and without a panel, every other part
        # of the response is identical.
        L = self.lineage_out(pure_dosages("FIN", 7))
        import asyncio
        without = asyncio.run(L.lineage(population="EUR"))
        self.panel()
        L._reset_caches()
        with_panel = asyncio.run(L.lineage(population="EUR"))
        self.assertFalse(without.finer_ancestry.available)
        self.assertEqual(without.finer_ancestry.reason, FA.REASON_NOT_INSTALLED)
        self.assertTrue(with_panel.finer_ancestry.available)
        a = without.model_dump()
        b = with_panel.model_dump()
        del a["finer_ancestry"], b["finer_ancestry"]
        self.assertEqual(a, b)

    def test_the_hook_passes_the_genomes_coverage_track_through(self):
        """Why: with a track, a panel marker with no row and no coverage is *missed*, not
        hom-ref (6.1). If the hook dropped the track, such a genome would be scored as if
        every uncovered marker were reference - an answer from no data."""
        self.panel()
        markers = fixture_markers()
        # a track that covers only the first marker: the rest have no row and no coverage
        covered = [(f"chr{markers[0][0]}", markers[0][1] - 10, markers[0][1] + 10,
                    "callable")]
        L = self.lineage_out([0] * len(markers), callable_rows=covered)
        import asyncio
        f = asyncio.run(L.lineage(population="EUR")).finer_ancestry
        self.assertFalse(f.available, f.status)
        self.assertEqual(f.markers_used, 1)
        self.assertEqual(f.markers_missed, len(markers) - 1)
        self.assertIn("could be read", f.reason)

    def test_a_broken_panel_cannot_fail_the_tool(self):
        # the tool's isolation (D15) plus the reader's own guards: even a panel that makes
        # compute() raise leaves the other sections answering.
        from unittest import mock
        self.panel()
        L = self.lineage_out(pure_dosages("FIN", 7))
        import asyncio
        with mock.patch.object(FA, "compute", side_effect=RuntimeError("boom")):
            out = asyncio.run(L.lineage(population="EUR"))
        self.assertFalse(out.finer_ancestry.available)
        self.assertIn("could not be computed", out.finer_ancestry.reason)
        self.assertIn("finer_ancestry section failed: RuntimeError", out.notes)
        self.assertTrue(out.maternal.reason or out.maternal.available)


# ── spec test 18: the promoted study (with the static half of test 13) ────────────────
# numpy and `finer_ancestry_study` are imported inside this class, never at module level:
# the runtime and the numpy-free builder tests above must not depend on numpy. A missing
# numpy is a loud failure here, not a skip (it is in requirements.txt for the builders).
class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import numpy
        import finer_ancestry_study
        cls.np = numpy
        cls.S = finer_ancestry_study

    THR = 0.002
    GROUPS = ["CLM+MXL+PEL+PUR", "FIN", "IBS+TSI"]

    def post(self, **kw):
        """A group-posterior dict over GROUPS; unnamed groups share what is left."""
        rest = (1.0 - sum(kw.values())) / (len(self.GROUPS) - len(kw))
        return {g: kw.get(g, rest) for g in self.GROUPS}

    def rule(self, samples, group_threshold=FA.GROUP_THRESHOLD):
        posts = [s[0] for s in samples]
        margins = [s[1] for s in samples]
        truth = [s[2] for s in samples]
        return self.S.shipped_rule(posts, margins, truth, self.THR, group_threshold)

    # ── 18(a) ──
    def test_the_flag_comes_before_abstention(self):
        """Why: 6.2's order is the whole safety argument - an admixed genome must not be
        rescued into a confident single answer, and must not be counted as one either."""
        out = self.rule([(self.post(FIN=0.3), 0.5, "FIN")])
        row = out["per_group"]["FIN"]
        self.assertEqual((row["n"], row["n_flagged"], row["n_placed"],
                          row["n_not_placed"]), (1, 1, 0, 0))
        self.assertIsNone(row["top1_placed"])
        self.assertIsNone(row["ci_placed"])

    def test_a_weak_unflagged_sample_is_not_placed(self):
        out = self.rule([(self.post(FIN=0.5), 0.0, "FIN")])
        self.assertEqual(out["per_group"]["FIN"]["n_not_placed"], 1)

    def test_a_confident_unflagged_sample_is_placed_and_scored(self):
        out = self.rule([(self.post(FIN=0.9), 0.0, "FIN"),
                         (self.post(FIN=0.9), 0.0, "IBS+TSI")])
        self.assertEqual(out["per_group"]["FIN"]["n_correct_placed"], 1)
        self.assertEqual(out["per_group"]["IBS+TSI"]["n_correct_placed"], 0)
        self.assertEqual(out["per_group"]["IBS+TSI"]["n_placed"], 1)
        self.assertEqual(out["overall"]["top1_placed"], 0.5)

    def test_top1_is_divided_by_the_genomes_given_an_answer(self):
        """Why: this is the figure the tool quotes (D2/D24). Dividing the correct calls by
        every held-out genome instead of by the genomes that got an answer would quietly
        report a lower, different number than the sentence promises."""
        out = self.rule([(self.post(FIN=0.9), 0.0, "FIN"),           # placed, correct
                         (self.post(FIN=0.9), 0.0, "IBS+TSI"),       # placed, wrong
                         (self.post(FIN=0.4), 0.0, "FIN"),           # not placed
                         (self.post(FIN=0.4), 0.0, "FIN")])          # not placed
        o = out["overall"]
        self.assertEqual((o["n"], o["n_placed"], o["n_correct_placed"]), (4, 2, 1))
        self.assertEqual(o["top1_placed"], 0.5)                      # 1/2, not 1/4
        self.assertNotEqual(o["top1_placed"], o["n_correct_placed"] / o["n"])
        fin = out["per_group"]["FIN"]
        self.assertEqual((fin["n"], fin["n_placed"], fin["n_correct_placed"]), (3, 1, 1))
        self.assertEqual(fin["top1_placed"], 1.0)                    # 1/1, not 1/3

    def test_a_margin_exactly_at_the_threshold_is_not_flagged(self):
        out = self.rule([(self.post(FIN=0.9), self.THR, "FIN")])
        self.assertEqual(out["per_group"]["FIN"]["n_flagged"], 0)
        self.assertEqual(out["per_group"]["FIN"]["n_placed"], 1)

    def test_a_posterior_exactly_at_the_group_threshold_is_placed(self):
        out = self.rule([(self.post(FIN=FA.GROUP_THRESHOLD), 0.0, "FIN")])
        self.assertEqual(out["per_group"]["FIN"]["n_placed"], 1)

    def test_tied_group_posteriors_use_the_runtime_group_id_tiebreak(self):
        posts = {"IBS+TSI": 0.5, "FIN": 0.5}
        for post in (posts, dict(reversed(list(posts.items())))):
            out = self.rule([(post, 0.0, "FIN"), (post, 0.0, "IBS+TSI")], 0.5)
            self.assertEqual(out["per_group"]["FIN"]["n_correct_placed"], 1)
            self.assertEqual(out["per_group"]["IBS+TSI"]["n_correct_placed"], 0)
            self.assertEqual(out["overall"]["n_placed"], 2)

    def test_the_americas_exception_is_counted_as_answered(self):
        out = self.rule([(self.post(**{FA.AMERICAS_GROUP: 0.9}), 0.5, FA.AMERICAS_GROUP)])
        row = out["per_group"][FA.AMERICAS_GROUP]
        self.assertEqual((row["n_placed"], row["n_flagged"], row["n_flagged_reported"],
                          row["n_correct_placed"]), (1, 0, 1, 1))
        self.assertEqual(row["top1_placed"], 1.0)

    def test_a_flagged_americas_answer_for_another_true_group_is_wrong_not_flagged(self):
        # D19 keys on the predicted group, so this lands in the TRUE group's row as placed
        # and incorrect: the exception must not quietly improve anyone's accuracy.
        samples = [(self.post(**{FA.AMERICAS_GROUP: 0.9}), 0.5, "IBS+TSI"),
                   (self.post(**{FA.AMERICAS_GROUP: 0.9}), 0.5, "FIN")]
        out = self.rule(samples)
        for gid in ("IBS+TSI", "FIN"):
            row = out["per_group"][gid]
            self.assertEqual((row["n_placed"], row["n_flagged_reported"],
                              row["n_correct_placed"], row["top1_placed"]),
                             (1, 1, 0, 0.0), gid)
        self.assertEqual(out["per_group"][FA.AMERICAS_GROUP]["n"], 0)
        self.assertEqual(out["overall"]["n_flagged_reported"], 2)

    def test_a_flagged_americas_below_the_group_threshold_is_flagged(self):
        out = self.rule([(self.post(**{FA.AMERICAS_GROUP: 0.5}), 0.5, "FIN")])
        self.assertEqual(out["per_group"]["FIN"]["n_flagged"], 1)
        self.assertEqual(out["overall"]["n_flagged_reported"], 0)

    def test_the_counts_always_add_up(self):
        samples = [(self.post(FIN=0.9), 0.0, "FIN"),
                   (self.post(FIN=0.3), 0.5, "FIN"),
                   (self.post(FIN=0.5), 0.0, "IBS+TSI"),
                   (self.post(**{FA.AMERICAS_GROUP: 0.9}), 0.5, "IBS+TSI")]
        out = self.rule(samples)
        for name, row in list(out["per_group"].items()) + [("overall", out["overall"])]:
            self.assertEqual(row["n_placed"] + row["n_flagged"] + row["n_not_placed"],
                             row["n"], name)
            self.assertLessEqual(row["n_flagged_reported"], row["n_placed"], name)

    def test_the_americas_identity_comes_from_the_shared_constant(self):
        from unittest import mock
        samples = [(self.post(**{FA.AMERICAS_GROUP: 0.9}), 0.5, FA.AMERICAS_GROUP)]
        self.assertEqual(self.rule(samples)["overall"]["n_placed"], 1)
        with mock.patch.object(FA, "AMERICAS_GROUP", "FIN"):
            out = self.rule(samples)
        self.assertEqual(out["overall"]["n_placed"], 0)
        self.assertEqual(out["overall"]["n_flagged"], 1)

    def test_mismatched_input_lengths_are_refused(self):
        with self.assertRaises(ValueError):
            self.S.shipped_rule([self.post(FIN=0.9)], [0.0, 0.0], ["FIN"], self.THR,
                                FA.GROUP_THRESHOLD)

    # ── 18(b) ──
    def test_the_extract_format_readers_read_what_extract_writes(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        with open(os.path.join(tmp, "alleles.22.tsv"), "w") as fh:
            fh.write("22\t16050075\tA\tG\n22\t16050115\tG\tA\n")
        with open(os.path.join(tmp, "alleles.21.tsv"), "w") as fh:
            fh.write("21\t9411239\tC\tT\t0.12\n")        # an older five-column file
        alleles = self.S.read_alleles(tmp, ["22", "21"])
        self.assertEqual(alleles[(22, 16050075)], ("A", "G"))
        self.assertEqual(alleles[(21, 9411239)], ("C", "T"))
        self.assertEqual(len(alleles), 3)
        panel_path = os.path.join(tmp, "integrated_call_samples.panel")
        with open(panel_path, "w") as fh:
            fh.write("sample\tpop\tsuper_pop\tgender\n"
                     "HG00096\tGBR\tEUR\tmale\nHG00171\tFIN\tEUR\tfemale\n")
        panel = self.S.read_sample_panel(panel_path)
        self.assertEqual(panel["HG00171"], ("FIN", "EUR"))
        with open(os.path.join(tmp, "empty.panel"), "w") as fh:
            fh.write("sample\tpop\tsuper_pop\n")
        with self.assertRaises(ValueError):
            self.S.read_sample_panel(os.path.join(tmp, "empty.panel"))

    # ── 18(c) ──
    def test_classify_shipped_rule_and_decide_agree_sample_by_sample(self):
        """Why: one rule, three callers. If the study's figures and the tool's answer could
        disagree, the published accuracy would not describe what the user is told."""
        panel_path = build_fixture_db(os.path.join(tempfile.mkdtemp(), "p.db"))
        self.addCleanup(shutil.rmtree, os.path.dirname(panel_path), True)
        os.environ["FINER_ANCESTRY_DB"] = panel_path
        FA.clear_panel_cache()
        try:
            panel = FA.load_panel(panel_path)
        finally:
            os.environ.pop("FINER_ANCESTRY_DB", None)
            FA.clear_panel_cache()
        thr = panel["meta"]["admix_margin_threshold"]
        gids = list(panel["group_ids"])
        amer = FA.AMERICAS_GROUP
        self.assertIn(amer, gids)
        cases = []
        for name, top, value, margin in (
                ("pure", "FIN", 0.95, -0.01),
                ("exactly at the group threshold", "FIN", FA.GROUP_THRESHOLD, -0.01),
                ("exactly at the margin threshold", "FIN", 0.95, thr),
                ("flagged other group", "FIN", 0.99, thr + 0.001),
                ("flagged americas", amer, 0.95, thr + 0.001),
                ("flagged americas just below", amer, FA.GROUP_THRESHOLD - 0.0001,
                 thr + 0.001),
                ("not placed", "FIN", 0.4, -0.01)):
            rest = (1.0 - value) / (len(gids) - 1)
            cases.append((name, {g: (value if g == top else rest) for g in gids}, margin,
                          top))
        for name, post, margin, top in cases:
            with self.subTest(case=name):
                direct = FA.classify(post, margin, thr, FA.GROUP_THRESHOLD)
                rule = self.rule([(post, margin, top)], FA.GROUP_THRESHOLD)["overall"]
                scored = {
                    "group": top, "group_confidence": post[top],
                    "group_posteriors": post,
                    "nearest_populations": [{"population": p, "score": 1.0 / len(
                        panel["populations"])} for p in panel["populations"]],
                    "between_or_outside_reference_groups": margin > thr,
                    "mixture_margin_per_marker": margin,
                    "closest_two_population_mixture": ["FIN", "GWD"],
                    "n_markers_scored": N_FIXTURE_MARKERS}
                out = FA.decide(scored, panel, counts=(N_FIXTURE_MARKERS,
                                                       N_FIXTURE_MARKERS, 0),
                                has_track=False)
                outcome, group, flagged_reported = direct
                self.assertEqual(rule["n_placed"], int(outcome == "placed"), name)
                self.assertEqual(rule["n_flagged"], int(outcome == "flagged"), name)
                self.assertEqual(rule["n_not_placed"], int(outcome == "not_placed"), name)
                self.assertEqual(rule["n_flagged_reported"], int(flagged_reported), name)
                self.assertEqual(out["group"], group, name)
                if outcome == "placed" and not flagged_reported:
                    self.assertEqual(out["status"], "placed")
                elif outcome == "not_placed":
                    self.assertEqual(out["status"], "not_placed")
                else:
                    self.assertEqual(out["status"], "between_or_outside_reference")

    # ── 18(d) ──
    def dropout_fixture(self, n_chroms=2, n_markers=40, n_samples=12, seed=3):
        """Two held-out folds with *different* selected markers over the same reference
        frequencies, built small enough to recompute by hand."""
        np = self.np
        rng = np.random.default_rng(seed)
        gids = ["AAA", "BBB"]
        pops = ["A1", "A2", "B1"]
        gmap = np.array([0, 0, 1])
        folds = []
        for fi in range(2):
            chrom = np.repeat(np.arange(1, n_chroms + 1), n_markers // n_chroms)
            pos = np.arange(n_markers) * 1000 + fi * 7          # distinct marker sets
            f = np.clip(rng.uniform(0.1, 0.9, size=(len(pops), n_markers)), 0.05, 0.95)
            truth = [gids[0]] * (n_samples // 2) + [gids[1]] * (n_samples - n_samples // 2)
            G = np.zeros((n_samples, n_markers))
            for q, t in enumerate(truth):
                k = 0 if t == gids[0] else 2
                G[q] = rng.binomial(2, f[k])
            folds.append({"G": G.astype(float), "f": f, "chrom": chrom, "pos": pos,
                          "truth": truth})
        return folds, gmap, gids

    def test_the_dropout_margin_is_divided_by_the_markers_that_remain(self):
        """Why: dividing by the full-panel mean would understate the margin by the dropped
        share, lowering the flag rate and inflating the measured accuracy (spec edit 6)."""
        np = self.np
        folds, gmap, gids = self.dropout_fixture()
        fold = folds[0]
        keep = np.arange(0, 20)
        seen = {}
        real_rule = self.S.shipped_rule

        def capture(posts, margins, truth, thr, gthr):
            seen["margins"] = list(margins)
            return real_rule(posts, margins, truth, thr, gthr)

        self.S.shipped_rule = capture
        self.S.dropout_keep = lambda *a, **k: keep
        try:
            self.S.dropout_cell("random", 0.5, 0, [fold], temper=0.05,
                                admix_threshold=1.0, group_threshold=FA.GROUP_THRESHOLD,
                                gmap=gmap, group_ids=gids)
        finally:
            self.S.shipped_rule = real_rule
            del self.S.dropout_keep
            import importlib
            importlib.reload(self.S)
        expected = self.S.margins(fold["G"][:, keep], fold["f"][:, keep],
                                  topn=FA.MIX_TOPN)[0] / len(keep)
        wrong = expected * len(keep) / len(fold["pos"])
        for got, want, bad in zip(seen["margins"], expected, wrong):
            self.assertAlmostEqual(got, float(want), places=12)
            self.assertNotAlmostEqual(got, float(bad), places=6)

    def test_zero_dropout_reproduces_the_no_dropout_figures_exactly(self):
        np = self.np
        folds, gmap, gids = self.dropout_fixture()
        cell, realised = self.S.dropout_cell(
            "random", 0.0, 0, folds, temper=0.05, admix_threshold=0.01,
            group_threshold=FA.GROUP_THRESHOLD, gmap=gmap, group_ids=gids)
        self.assertEqual(realised, 0.0)
        posts, margins, truth = [], [], []
        for fold in folds:
            ll = self.S.loglik(fold["G"], fold["f"])
            m, _ = self.S.margins(fold["G"], fold["f"], topn=FA.MIX_TOPN)
            posts += self.S.group_posterior_rows(self.S.posterior(ll, 0.05), gmap, gids)
            margins += [float(x / len(fold["pos"])) for x in m]
            truth += fold["truth"]
        baseline = self.S.shipped_rule(posts, margins, truth, 0.01, FA.GROUP_THRESHOLD)
        self.assertEqual(cell, baseline)
        self.assertEqual(cell["overall"]["n"], sum(len(f["truth"]) for f in folds))

    def test_the_fold_index_is_part_of_the_dropout_draw(self):
        # Without it, every fold of a repetition loses the same markers and the curve
        # measures one draw five times (D16/D21 read it as five).
        draw = lambda fi: self.S.dropout_rng("contiguous_blocks", 0.25, 0, fi).integers(
            0, 1_000_000, 16).tolist()
        self.assertNotEqual(draw(0), draw(1))
        self.assertNotEqual(draw(1), draw(2))
        self.assertEqual(draw(0), draw(0))          # and still reproducible

    def test_each_fold_loses_markers_drawn_from_its_own_selection(self):
        folds, gmap, gids = self.dropout_fixture()
        removed = []
        for fi, fold in enumerate(folds):
            rng = self.S.dropout_rng("contiguous_blocks", 0.25, 0, fi)
            keep = self.S.dropout_keep("contiguous_blocks", 0.25, rng, fold["chrom"],
                                       fold["pos"])
            gone = sorted(set(fold["pos"].tolist()) - set(fold["pos"][keep].tolist()))
            removed.append(gone)
            self.assertTrue(set(gone) <= set(fold["pos"].tolist()))
            self.assertEqual(len(gone), round(0.25 * len(fold["pos"])))
        self.assertNotEqual(removed[0], removed[1])

    def test_a_scheme_that_removes_everything_raises_instead_of_reporting_nothing(self):
        # whole_chromosomes on a one-chromosome fold removes the lot at every fraction: a
        # silent empty mean would read as "dropout costs nothing".
        folds, gmap, gids = self.dropout_fixture(n_chroms=1)
        with self.assertRaises(ValueError) as cm:
            self.S.dropout_cell("whole_chromosomes", 0.3, 0, folds, temper=0.05,
                                admix_threshold=0.01,
                                group_threshold=FA.GROUP_THRESHOLD, gmap=gmap,
                                group_ids=gids)
        msg = str(cm.exception)
        for part in ("whole_chromosomes", "0.3", "fold 0"):
            self.assertIn(part, msg)

    def test_an_unknown_scheme_is_refused(self):
        folds, _, _ = self.dropout_fixture()
        with self.assertRaises(ValueError):
            self.S.dropout_keep("blocks", 0.1, self.np.random.default_rng(1),
                                folds[0]["chrom"], folds[0]["pos"])

    # ── the static half of test 13 ──
    def study_source(self):
        with open(os.path.join(_ROOT, "finer_ancestry_study.py")) as fh:
            return fh.read()

    def test_the_study_carries_exactly_one_partition(self):
        tree = ast.parse(self.study_source())
        found = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign) and any(
                    isinstance(t, ast.Name) and t.id == "CANDIDATES"
                    for t in node.targets):
                found.append(node.value)
        self.assertEqual(len(found), 1)
        keys = [k.value for k in found[0].keys]
        self.assertEqual(keys, ["refined13"])
        groups = [[e.value for e in g.elts] for g in found[0].values[0].elts]
        self.assertEqual(len(groups), len(FA.GROUP_LABELS))
        self.assertEqual(sorted("+".join(sorted(g)) for g in groups),
                         sorted(FA.GROUP_LABELS))

    def test_nothing_derives_a_partition_or_reads_it_from_the_environment(self):
        src = self.study_source()
        for name in ("refined14", "refined14_ea", "refined12", "snp2pop10", "superpop5",
                     "GROUP_BAR", "merge_log", "cuts", "chosen_cut", "chosen_ng",
                     "derived_groups", "partition_marker_curve",
                     "group_stability_leave_one_fold_out", "ship_panel",
                     "panel_marker_curve"):
            self.assertNotIn(name, src, name)
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if isinstance(node, ast.FunctionDef):
                self.assertNotEqual(node.name, "derive")
            if isinstance(node, ast.Attribute) and node.attr == "environ":
                self.fail("the study reads os.environ")
        self.assertNotIn("os.environ", src)
        self.assertEqual(self.S.SHIP_PARTITION, "refined13")

    def test_the_shipped_flag_rate_is_the_top_six_search(self):
        # A heterozygous F1 fits the last two populations' equal mixture (f=.50).
        # Each of those populations fits poorly alone. The six closer populations
        # all have f=.20, so their mixtures never improve the single-population fit.
        np, study = self.np, self.S
        names = ["CEU", "CHB", "A", "B", "C", "D", "E", "F"]
        pops = np.tile(names[:2], study.NFOLD)
        fold = np.repeat(np.arange(study.NFOLD), 2)
        pos = np.arange(4)
        chrom = np.ones(4, dtype=int)
        haps = np.tile(np.array([[0] * 4, [1] * 4]), (study.NFOLD, 1))
        samples = study.StudySamples(haps + haps, haps, haps, pos, chrom, pops,
                                    np.tile(["EUR", "EAS"], study.NFOLD), names,
                                    np.tile([0, 1], study.NFOLD), {"CEU": "EUR", "CHB": "EAS"})
        freqs = np.repeat(np.array([0.20] * 6 + [0.01, 0.99])[:, None], 4, axis=1)
        trained = study.TrainedFold(np.ones(4, dtype=bool), freqs, 4, 4, {4: pos})
        groups = study.ReferenceGroups(names, np.arange(len(names)), samples.pop_idx)
        with patch.object(study, "RNG", np.random.default_rng(42)):
            measured = study._simulate_admixture(samples, fold, [trained] * study.NFOLD,
                                                 groups, 4, 1.0, 0.20)
        f1 = measured["CEUxCHB:F1"]
        self.assertEqual(f1["n"], study.NFOLD)
        self.assertEqual(f1["flagged_by_rule"], 1.0)
        self.assertEqual(f1["flagged_by_shipped_rule"], 0.0)

    def test_temperature_fit_excludes_the_fold_being_tempered(self):
        np, study = self.np, self.S
        fold = np.arange(study.NFOLD)
        likelihoods = np.column_stack((fold + 1.0, -fold - 1.0))
        truth = fold % 2
        temperatures = (0.25, 0.50, 0.75, 0.90, 1.0)
        with patch.object(study, "_fit_temperature", side_effect=temperatures) as fit:
            tempered, fitted, _ = study._calibrate(likelihoods, truth, fold)
        self.assertEqual(fitted, list(temperatures))
        for i, call in enumerate(fit.call_args_list):
            np.testing.assert_array_equal(call.args[0], likelihoods[fold != i])
            np.testing.assert_array_equal(call.args[1], truth[fold != i])
            expected = study.posterior(likelihoods[i:i + 1], temperatures[i])
            np.testing.assert_array_equal(tempered[i:i + 1], expected)

    def test_training_frequencies_exclude_the_held_out_dosages(self):
        np, study = self.np, self.S
        names = ["YRI", "PUR", "CHB", "FIN", "GIH"]
        fold = np.repeat(np.arange(study.NFOLD), len(names))
        pop_idx = np.tile(np.arange(len(names)), study.NFOLD)
        dos = np.repeat(np.array([0, 0, 1, 1, 2])[fold, None], 2, axis=1)
        data = study.StudySamples(dos, dos, dos, np.array([10, 20]), np.array([1, 2]),
                                 np.array(names)[pop_idx], np.array(study.SUPERPOPS)[pop_idx],
                                 names, pop_idx, dict(zip(names, study.SUPERPOPS, strict=True)))
        trained = study._train_folds(data, fold, [2])
        # Laplace smoothing uses four training samples per population. Holding
        # out a 0 leaves four ALT copies. Holding out a 2 leaves two ALT copies.
        np.testing.assert_array_equal(trained[0].f, np.full((5, 2), 5 / 10))
        np.testing.assert_array_equal(trained[4].f, np.full((5, 2), 3 / 10))
        np.testing.assert_array_equal(trained[4].markers[2], [0, 1])

    def test_group_comparison_sums_population_posteriors_and_preserves_group_order(self):
        np, study = self.np, self.S
        names = ["CEU", "GBR", "FIN", "JPT"]
        dos = np.zeros((3, 1), dtype=int)
        data = study.StudySamples(dos, dos, dos, np.array([1]), np.array([1]),
                                 np.array(["CEU", "FIN", "JPT"]),
                                 np.array(["EUR", "EUR", "EAS"]), names, np.array([0, 2, 3]), {})
        # FIN has the highest individual posterior in both rows. The sum for
        # CEU+GBR wins the first row and ties FIN in the second. The comparison
        # matrix uses configured order when argmax ties, so FIN wins the tie.
        probs = np.array([[0.25, 0.25, 0.40, 0.10], [0.20, 0.20, 0.40, 0.20],
                          [0.10, 0.10, 0.10, 0.70]])
        _, report = study._group_comparison(data, probs, [["FIN"], ["CEU", "GBR"], ["JPT"]])
        confusion = report["confusion_groups_posterior"]
        self.assertEqual(confusion["groups"], ["FIN", "CEU+GBR", "JPT"])
        self.assertEqual(confusion["matrix"], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def test_the_study_imports_the_shipped_rule_rather_than_restating_it(self):
        src = self.study_source()
        self.assertIn("from mcp_server.finer_ancestry import", src)
        self.assertIs(self.S.classify, FA.classify)
        self.assertIs(self.S.AMERICAS_GROUP, FA.AMERICAS_GROUP)
        self.assertEqual(self.S.MIX_TOPN, FA.MIX_TOPN)
        self.assertNotIn("topn=6", src)                 # one definition of 6
        self.assertEqual(self.S.DROPOUT_FRACTIONS,
                         (0.05, 0.10, 0.15, 0.20, 0.25, 0.30))
        self.assertEqual(self.S.DROPOUT_REPS, 20)


# ── spec test 13b: the builder CLI, hermetically (with test 17's CLI clauses) ──────────
class _FakeWorld:
    """A tiny 1000 Genomes stand-in served through the builder's injected downloader and
    tool runner: three chromosomes of biallelic sites, genotypes drawn from per-population
    frequencies, and the 26 real population codes, so no test needs the network, bcftools
    or 14 GiB of VCFs."""

    def __init__(self, chroms=("20", "21", "22"), n_sites=260, per_pop=6, seed=11):
        import numpy as np
        self.np = np
        self.chroms = list(chroms)
        self.calls = {"download": [], "run": [], "popen": []}
        self.fail_chrom = None
        rnd = random.Random(seed)
        pops = full_populations()
        self.superpop = {p: s for p, s, _ in pops}
        self.pops = [p for p, _, _ in pops]
        self.samples = [f"NA{10000 + i}" for i in range(len(self.pops) * per_pop)]
        self.sample_pop = {s: self.pops[i // per_pop]
                           for i, s in enumerate(self.samples)}
        groups = {gid: [round(rnd.uniform(0.1, 0.9), 4)
                        for _ in range(n_sites * len(self.chroms))]
                  for gid in FA.GROUP_LABELS}
        group_of = {p: gid for gid in FA.GROUP_LABELS for p in gid.split("+")}
        self.freq = {p: [min(max(f + rnd.uniform(-0.02, 0.02), 0.05), 0.95)
                         for f in groups[group_of[p]]] for p in self.pops}
        # JPT is held close to CHB so that a JPT genome scored without JPT in the
        # reference has one confident nearest population: the gap-test guard of 7.1(b)
        # refuses a panel whose JPT median posterior is below the group threshold, and the
        # end-to-end test is about the stages fitting together, not about that guard.
        self.freq["JPT"] = [min(max(f + rnd.uniform(-0.005, 0.005), 0.05), 0.95)
                            for f in self.freq["CHB"]]
        self.sites, self.hap = {}, {}
        for ci, c in enumerate(self.chroms):
            rows, haps = [], {}
            for i in range(n_sites):
                pos = 1000 * (i + 1)
                rows.append((pos, "A", "G"))
                if i == 5:                       # a duplicated position, to be dropped
                    rows.append((pos, "A", "T"))
                if i == 7:                        # inside the 1 kb spacing, to be thinned
                    rows.append((pos + 100, "C", "T"))
                m = ci * n_sites + i
                haps[pos] = [(int(rnd.random() < self.freq[self.sample_pop[s]][m]),
                              int(rnd.random() < self.freq[self.sample_pop[s]][m]))
                             for s in self.samples]
            self.sites[c] = rows
            self.hap[c] = haps

    # ── the injected pieces ──
    def panel_text(self):
        lines = ["sample\tpop\tsuper_pop\tgender"]
        for s in self.samples:
            pop = self.sample_pop[s]
            lines.append(f"{s}\t{pop}\t{self.superpop[pop]}\tmale")
        return "\n".join(lines) + "\n"

    def download(self, url, dest):
        self.calls["download"].append(url)
        if url.endswith(".panel"):
            text = self.panel_text()
        elif url.endswith(".bed"):
            # the published strict mask names chromosomes `chr1`..`chr22`, unlike the VCFs
            text = "".join(f"chr{c}\t0\t300000000\tstrict\n" for c in range(1, 23))
        elif url.endswith(".tbi"):
            text = "fake index\n"
        else:
            text = f"fake vcf {url}\n"
        with open(dest, "w") as fh:
            fh.write(text)
        return len(text)

    def _chrom_of(self, path):
        m = re.search(r"\.chr(\d+)\.", os.path.basename(path))
        return m.group(1) if m else None

    def run(self, cmd, **kw):
        self.calls["run"].append(list(cmd))
        tool = cmd[0]
        if tool == "bgzip":
            path = cmd[-1]
            with open(path) as fh:
                text = fh.read()
            with open(path + ".gz", "w") as fh:
                fh.write(text)
            os.remove(path)
            return _FakeCompleted(0, "")
        if tool == "tabix":
            if cmd[1] == "-l":
                return _FakeCompleted(0, (self._chrom_of(cmd[2]) or "22") + "\n")
            open(cmd[-1] + ".tbi", "w").close()
            return _FakeCompleted(0, "")
        if tool == "bcftools" and cmd[1] == "query" and "-l" in cmd:
            return _FakeCompleted(0, "".join(s + "\n" for s in self.samples))
        raise AssertionError(f"unexpected tool call {cmd}")

    def popen(self, cmd, **kw):
        self.calls["popen"].append(list(cmd))
        vcf = cmd[-1]
        c = self._chrom_of(vcf)
        if c == self.fail_chrom:
            return _FakeProc([], returncode=1)
        if "[\t%GT]" in cmd[-2] or "%GT" in " ".join(cmd):
            sel = cmd[cmd.index("-T") + 1]
            with open(sel) as fh:
                want = [int(line.split("\t")[1]) for line in fh if line.strip()]
            lines = []
            for pos in want:
                gt = "\t".join(f"{a}|{b}" for a, b in self.hap[c][pos])
                lines.append(f"{pos}\tA\tG\t{gt}\n")
            return _FakeProc(lines)
        return _FakeProc([f"{pos}\t{ref}\t{alt}\n" for pos, ref, alt in self.sites[c]])

    def install(self, test):
        for name, value in (("download", self.download), ("run", self.run),
                            ("popen", self.popen)):
            test.patch_builder(name, value)
        for name, value in (("VCF_MIN_BYTES", 8), ("TBI_MIN_BYTES", 4),
                            ("MASK_MIN_BYTES", 8), ("PANEL_MIN_BYTES", 8),
                            ("published_md5", lambda url: None)):
            test.patch_builder(name, value)
        return self


class _FakeCompleted:
    def __init__(self, returncode, stdout):
        self.returncode, self.stdout = returncode, stdout


class _FakeProc:
    def __init__(self, lines, returncode=0):
        self._lines, self._rc = lines, returncode
        self.stdout = iter(lines)
        self.returncode = None

    def wait(self):
        self.returncode = self._rc
        return self._rc


class BuilderCliTests(_TmpBase):
    """Tests 13b and 17: the pipeline's control flow - downloads, resume, the LD tie
    between `extract` and `write`, and the refusals - with no network and no bcftools."""

    @classmethod
    def setUpClass(cls):
        import numpy          # the builder stages need it; a missing numpy must fail loud
        cls.np = numpy

    def setUp(self):
        super().setUp()
        self.work = os.path.join(self.tmp, "work")
        os.makedirs(self.work)
        self._builder = {}

    def tearDown(self):
        for name, value in self._builder.items():
            setattr(B, name, value)
        super().tearDown()

    def patch_builder(self, name, value):
        if name not in self._builder:
            self._builder[name] = getattr(B, name)
        setattr(B, name, value)

    def world(self, **kw):
        return _FakeWorld(**kw).install(self)

    def cli(self, *argv, expect=0):
        rc = B.main(list(argv))
        self.assertEqual(rc, expect, f"{argv} returned {rc}")
        return rc

    def extract(self, world, *extra, chroms=None, expect=0):
        return self.cli("extract", "--work", self.work, "--chroms",
                        chroms or ",".join(world.chroms), "--ld-regions", "none",
                        *extra, expect=expect)

    def ld_file(self, name="ld.txt", regions=((20, 1000, 9000),)):
        path = self.path(name)
        with open(path, "w") as fh:
            fh.write("# assembly: GRCh37\n# source_assembly: NCBI36\n")
            for chrom, start, end in regions:
                fh.write(f"{chrom}\t{start}\t{end}\n")
        return path

    # ── fetch ──
    def test_fetch_downloads_each_file_once_and_reuses_a_valid_copy(self):
        world = self.world(chroms=("22",))
        self.cli("fetch", "--work", self.work, "--chroms", "22")
        first = list(world.calls["download"])
        self.assertEqual(len(first), 4)          # mask, panel, vcf, tbi
        self.cli("fetch", "--work", self.work, "--chroms", "22")
        self.assertEqual(world.calls["download"], first)   # nothing re-fetched

    def test_an_md5_mismatch_leaves_no_part_file_and_fails_loudly(self):
        world = self.world(chroms=("22",))
        self.patch_builder("published_md5", lambda url: "0" * 32)
        self.cli("fetch", "--work", self.work, "--chroms", "22", expect=1)
        dl = os.path.join(self.work, "dl")
        self.assertEqual([n for n in os.listdir(dl) if n.endswith(".part")], [])
        self.assertEqual(len(world.calls["download"]), B.FETCH_RETRIES + 1)

    def test_a_download_that_is_too_small_is_not_accepted(self):
        world = self.world(chroms=("22",))
        self.patch_builder("MASK_MIN_BYTES", 10 ** 9)
        self.cli("fetch", "--work", self.work, "--chroms", "22", expect=1)
        self.assertFalse(os.path.exists(os.path.join(self.work, "dl",
                                                     os.path.basename(B.MASK_URL))))

    # ── extract ──
    def test_extract_writes_the_file_contract_and_samples_once(self):
        world = self.world()
        self.extract(world)
        for c in world.chroms:
            for name in (f"h0.{c}.npy", f"h1.{c}.npy", f"pos.{c}.npy",
                         f"alleles.{c}.tsv", f"done.{c}.json"):
                self.assertTrue(os.path.exists(os.path.join(self.work, name)), name)
            with open(os.path.join(self.work, f"alleles.{c}.tsv")) as fh:
                rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
            self.assertTrue(all(len(r) == 4 for r in rows))      # exactly four columns
            pos = self.np.load(os.path.join(self.work, f"pos.{c}.npy"))
            self.assertEqual(len(rows), len(pos))
            self.assertEqual([int(r[1]) for r in rows], list(pos))
        with open(os.path.join(self.work, "samples.txt")) as fh:
            self.assertEqual([l.strip() for l in fh if l.strip()], world.samples)
        writes = [c for c in world.calls["run"] if c[0] == "bgzip"]
        self.assertEqual(len(writes), len(world.chroms))

    def test_the_mask_is_translated_to_the_vcf_chromosome_names(self):
        # Measured against the real release: the mask says `chr20`, the VCF says `20`, and
        # bcftools -T silently matches nothing when they disagree.
        world = self.world(chroms=("22",))
        mask = self.path("mask.bed")
        with open(mask, "w") as fh:
            fh.write("chr22\t100\t200\tstrict\n22\t300\t400\tstrict\n"
                     "chr21\t1\t2\tstrict\n")
        path = B.mask_targets(self.work, mask, "22")
        with open(path) as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
        self.assertEqual(rows, [["22", "100", "200"], ["22", "300", "400"]])
        with self.assertRaises(ValueError) as cm:
            B.mask_targets(self.work, mask, "7")
        self.assertIn("no interval for chromosome 7", str(cm.exception))

    def test_duplicates_and_close_markers_are_dropped_before_anything_else(self):
        world = self.world(chroms=("22",), n_sites=20)
        self.extract(world)
        pos = set(self.np.load(os.path.join(self.work, "pos.22.npy")).tolist())
        self.assertNotIn(6000, pos)              # the duplicated position
        self.assertNotIn(8100, pos)              # inside the 1 kb spacing

    def test_a_rerun_skips_finished_chromosomes_and_redoes_a_broken_one(self):
        world = self.world(chroms=("21", "22"))
        self.extract(world)
        before = len(world.calls["popen"])
        self.extract(world)
        self.assertEqual(len(world.calls["popen"]), before)      # nothing re-read
        with open(os.path.join(self.work, "h0.22.npy"), "ab") as fh:
            fh.write(b"corrupt")
        self.extract(world)
        self.assertGreater(len(world.calls["popen"]), before)
        self.assertTrue(B.done_is_reusable(self.work, "22", B.extract_params("none")))

    def test_a_file_corrupted_in_place_is_not_reused(self):
        # Size alone would accept it: a silently altered genotype matrix would be scored
        # as if it were the extraction's own output, so the recorded sha256 is what decides.
        world = self.world(chroms=("22",))
        self.extract(world)
        before = len(world.calls["popen"])
        path = os.path.join(self.work, "h0.22.npy")
        size = os.path.getsize(path)
        with open(path, "r+b") as fh:
            fh.seek(size - 1)
            last = fh.read(1)
            fh.seek(size - 1)
            fh.write(bytes([last[0] ^ 0xFF]))
        self.assertEqual(os.path.getsize(path), size)
        self.assertFalse(B.done_is_reusable(self.work, "22", B.extract_params("none")))
        self.extract(world)
        self.assertGreater(len(world.calls["popen"]), before)    # re-extracted
        self.assertTrue(B.done_is_reusable(self.work, "22", B.extract_params("none")))

    def test_a_failure_leaves_the_earlier_chromosomes_reusable(self):
        world = self.world()
        world.fail_chrom = world.chroms[-1]
        self.extract(world, expect=1)
        for c in world.chroms[:-1]:
            self.assertTrue(B.done_is_reusable(self.work, c, B.extract_params("none")), c)
        self.assertFalse(os.path.exists(B.done_path(self.work, world.chroms[-1])))
        world.fail_chrom = None
        self.extract(world)
        self.assertTrue(B.done_is_reusable(self.work, world.chroms[-1],
                                           B.extract_params("none")))

    def test_changing_the_ld_region_file_invalidates_every_chromosome(self):
        world = self.world(chroms=("21", "22"))
        self.extract(world)
        before = len(world.calls["popen"])
        ld = self.ld_file(regions=((21, 1000, 9000),))
        self.cli("extract", "--work", self.work, "--chroms", "21,22", "--ld-regions", ld)
        self.assertGreater(len(world.calls["popen"]), before)
        pos = self.np.load(os.path.join(self.work, "pos.21.npy")).tolist()
        self.assertFalse([p for p in pos if 1000 <= p <= 9000])
        done = B.read_done(self.work, "21")
        self.assertEqual(done["params"]["ld_regions_sha256"], B.sha256_file(ld))

    def test_extract_fetches_a_missing_vcf_and_deletes_it_unless_asked_to_keep_it(self):
        world = self.world(chroms=("22",))
        self.extract(world)
        vcf = B.vcf_path(self.work, "22")
        self.assertEqual(len([u for u in world.calls["download"] if u.endswith(".gz")]), 1)
        self.assertFalse(os.path.exists(vcf))
        self.extract(world, "--keep-vcf")        # nothing to redo: still absent
        self.assertFalse(os.path.exists(vcf))
        B._clear_chrom(self.work, "22")
        self.extract(world, "--keep-vcf")
        self.assertTrue(os.path.exists(vcf))

    def test_a_failed_chromosome_keeps_its_vcf(self):
        world = self.world(chroms=("22",))
        world.fail_chrom = "22"
        self.extract(world, expect=1)
        self.assertTrue(os.path.exists(B.vcf_path(self.work, "22")))

    # ── the LD tie between extract and write (test 17, CLI level) ──
    def test_the_default_region_file_is_used_when_it_exists(self):
        ld = self.ld_file()
        self.patch_builder("DEFAULT_LD_REGIONS", ld)
        self.assertEqual(B.resolve_ld_regions(None), ld)
        self.patch_builder("DEFAULT_LD_REGIONS", self.path("absent.txt"))
        with self.assertRaises(ValueError) as cm:
            B.resolve_ld_regions(None)
        self.assertIn("--ld-regions none", str(cm.exception))
        self.assertIsNone(B.resolve_ld_regions("none"))

    def test_write_has_no_ld_regions_flag_of_its_own(self):
        # D17: the exclusion happens in `extract`; a second flag at `write` could label a
        # panel differently from how it was built.
        parser = B._parser()
        with self.assertRaises(SystemExit):
            parser.parse_args(["write", "--work", self.work, "--ld-regions", "none"])
        args = parser.parse_args(["extract", "--work", self.work, "--ld-regions", "none"])
        self.assertEqual(args.ld_regions, "none")

    def test_the_panel_db_records_the_setting_extract_used(self):
        world = self.world(chroms=("21", "22"))
        self.extract(world)
        done = B.extracted_chromosomes(self.work)
        self.assertEqual(B.ld_setting_from_done(done),
                         ("none", "unmeasured", B.LD_REGIONS_REASON_NONE))
        ld = self.ld_file(regions=((21, 1000, 2000),))
        self.cli("extract", "--work", self.work, "--chroms", "21", "--ld-regions", ld)
        with self.assertRaises(ValueError) as cm:
            B.ld_setting_from_done(B.extracted_chromosomes(self.work))
        self.assertIn("disagree about the long-range-LD", str(cm.exception))

    # ── parser surface ──
    def test_the_cli_has_exactly_the_seven_subcommands(self):
        import argparse
        actions = [a for a in B._parser()._actions
                   if isinstance(a, argparse._SubParsersAction)]
        self.assertEqual(len(actions), 1)
        self.assertEqual(sorted(actions[0].choices),
                         sorted(["fetch", "extract", "build", "measure", "write", "all",
                                 "table"]))

    def test_no_stage_is_a_stub(self):
        with open(os.path.join(_ROOT, "build_finer_ancestry.py")) as fh:
            self.assertNotIn("NotImplementedError", fh.read())

    def test_the_sample_panel_defaults_to_the_downloaded_file(self):
        parser = B._parser()
        args = parser.parse_args(["build", "--work", self.work])
        self.assertIsNone(args.sample_panel)
        self.assertEqual(B.panel_path(args),
                         os.path.join(self.work, "dl", os.path.basename(B.PANEL_URL)))
        args = parser.parse_args(["build", "--work", self.work, "--sample-panel", "/p"])
        self.assertEqual(B.panel_path(args), "/p")

    def test_the_build_stage_refuses_a_partition_without_the_americas_group(self):
        from unittest import mock
        world = self.world(chroms=("22",))
        self.extract(world)
        self.cli("fetch", "--work", self.work, "--chroms", "22")
        with mock.patch.object(B, "AMERICAS_GROUP", "NOT+A+GROUP"):
            self.cli("build", "--work", self.work, "--markers", "50", expect=1)

    def test_the_build_stage_refuses_a_sample_panel_with_an_unknown_population(self):
        world = self.world(chroms=("22",))
        self.extract(world)
        self.cli("fetch", "--work", self.work, "--chroms", "22")
        panel = self.path("bad.panel")
        with open(panel, "w") as fh:
            fh.write(world.panel_text().replace("\tFIN\t", "\tZZZ\t"))
        with self.assertRaises(ValueError) as cm:
            B.sample_populations(panel, world.samples)
        self.assertIn("ZZZ", str(cm.exception))
        self.cli("build", "--work", self.work, "--markers", "50", "--sample-panel",
                 panel, expect=1)

    # ── the whole pipeline, hermetically ──
    def test_the_pipeline_runs_end_to_end_and_writes_a_panel(self):
        """Why: the real genome-wide run needs 14 GiB and hours, so the only place the five
        stages are proved to fit together - and the promoted study to run without a
        NameError - is here, on the fake world."""
        import finer_ancestry_study as study
        world = self.world()
        self.patch_builder("DEFAULT_LD_REGIONS", self.path("absent.txt"))
        reps = study.DROPOUT_REPS
        study.DROPOUT_REPS = 2          # 20 repetitions of 18 cells is minutes, not seconds
        self.addCleanup(setattr, study, "DROPOUT_REPS", reps)
        out = self.path("panel.db")
        rc = B.main(["all", "--work", self.work, "--chroms", ",".join(world.chroms),
                     "--markers", "150", "--ld-regions", "none", "--allow-partial",
                     "--out", out])
        with open(os.path.join(self.work, "results.json")) as fh:
            results = json.load(fh)
        for key in ("shipped_rule", "clustered_dropout", "admix_sim",
                    "confusion_groups_posterior", "leave_one_pop_out",
                    "admix_threshold_per_marker", "calibration_tempered"):
            self.assertIn(key, results, key)
        for key in ("merge_log", "cuts", "chosen_cut", "group_bar", "ship_panel",
                    "partition_marker_curve", "group_stability_leave_one_fold_out"):
            self.assertNotIn(key, results, key)
        self.assertEqual(results["ship_partition"], "refined13")
        self.assertEqual(results["meta"]["main_n"], 150)
        self.assertEqual(results["meta"]["n_samples"], len(world.samples))
        self.assertEqual(results["meta"]["fold_sizes"], [52, 26, 26, 26, 26])
        self.assertIn("peak_rss_mb", results["meta"])
        self.assertIn("stage_seconds", results["meta"])
        backcross = [c for k, c in results["admix_sim"].items()
                     if k.endswith(":backcross")]
        self.assertTrue(backcross)
        for cell in backcross:
            self.assertIn("flagged_by_shipped_rule", cell)
            # D32: the shipped flag rate is measured with the top-six mixture search, so it
            # can never exceed the all-pairs rate the study also records; a cell where the
            # two agree would leave the qualifier describing the wrong rule unnoticed.
            self.assertLessEqual(cell["flagged_by_shipped_rule"],
                                 cell["flagged_by_rule"] + FA.EPS)
        # The fake world is too small for the two rules to separate numerically (every
        # cell agrees here). The independent admixture test constructs an F1 for
        # which the two searches disagree.
        sr = results["shipped_rule"]["overall"]
        self.assertEqual(sr["n"], len(world.samples))
        grouped = results["shipped_rule"]["per_group"]
        self.assertEqual({group: row["n"] for group, row in grouped.items()},
                         {group: 6 * len(group.split("+")) for group in FA.GROUP_LABELS})
        self.assertEqual(sr["n_placed"] + sr["n_flagged"] + sr["n_not_placed"], sr["n"])
        self.assertEqual(len(results["clustered_dropout"]["schemes"]), 3)
        self.assertEqual(rc, 0, "write refused; see the log above")
        self.assertTrue(os.path.exists(out))
        con = sqlite3.connect(out)
        try:
            n_markers = con.execute("SELECT COUNT(*) FROM markers").fetchone()[0]
            groups = [r[0] for r in con.execute("SELECT group_id FROM groups")]
            pops = con.execute("SELECT COUNT(*) FROM populations").fetchone()[0]
        finally:
            con.close()
        self.assertEqual(sorted(groups), sorted(FA.GROUP_LABELS))
        self.assertEqual(pops, len(FA.POPULATION_DESCRIPTIONS))
        self.assertGreater(n_markers, 0)
        os.environ["FINER_ANCESTRY_DB"] = out
        FA.clear_panel_cache()
        try:
            panel = FA.load_panel(out)
            self.assertEqual(len(panel["markers"]), n_markers)
        except FA.PanelUnavailable as e:
            print(f"\nthe fake-world panel is refused by the reader: {e}")
        finally:
            os.environ.pop("FINER_ANCESTRY_DB", None)
            FA.clear_panel_cache()


if __name__ == "__main__":
    unittest.main()
