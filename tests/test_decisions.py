"""Small public-behavior examples for the candidate mutation checks."""

import math
import sqlite3
import unittest
from contextlib import closing
from types import SimpleNamespace
from unittest.mock import Mock, patch

import numpy as np

import build_prs_distributions as panel
from mcp_server import call_quality, clinical, pgx, scoring
from tests import stamp_coverage
from tests.test_prs import _model, _rec


def observation(gt="0/1", dp=20, gq=40, filt="PASS", placeholder=False):
    return dict(gt=gt, dp=dp, gq=gq, filter=filt, placeholder=placeholder, g_rsid="rs1")


class QualityTests(unittest.TestCase):
    def test_zero_is_an_observation_but_negative_or_unknown_quality_cannot_win(self):
        zero = observation(dp=0)
        self.assertEqual(call_quality.clear_winner([zero]), 0)
        for bad in (observation(dp=-1), observation(gq=True), observation(filt=".")):
            self.assertIsNone(call_quality.clear_winner([bad, observation()]))
        self.assertIsNone(call_quality.clear_winner([observation(filt="LowQual")]))
        self.assertEqual(call_quality.clear_winner([zero, observation()]), 1)
        self.assertIsNone(call_quality.clear_winner([observation(), observation(dp=30, gq=10)]))

    def test_only_exact_siblings_are_discarded(self):
        ref = observation("0/0", placeholder=True)
        other = observation("0/0", dp=21, placeholder=True)
        self.assertEqual(call_quality.independent_references([ref, other], [observation()]), [other])

    def test_sqlite_rows_keep_zero_distinct_from_missing_quality(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.row_factory = sqlite3.Row
            zero, missing, measured = db.execute(
                "SELECT 0 AS dp, 40 AS gq, 'PASS' AS filter "
                "UNION ALL SELECT NULL, 40, 'PASS' "
                "UNION ALL SELECT 20, 40, 'PASS'"
            ).fetchall()
        self.assertEqual(call_quality.clear_winner([zero]), 0)
        self.assertEqual(call_quality.clear_winner([zero, measured]), 1)
        self.assertIsNone(call_quality.clear_winner([missing, measured]))
        independent, = call_quality.independent_references([zero, missing], iter([zero]))
        self.assertIs(independent, missing)


class ClinicalTests(unittest.TestCase):
    def test_reference_can_beat_a_conflicting_call(self):
        alt, ref = observation(), observation("0/0", dp=21)
        self.assertEqual(clinical._resolve_genotype([alt, ref]), (ref, "resolved"))
        ref["placeholder"] = True
        self.assertEqual(clinical._resolve_genotype([alt, ref]), (ref, "resolved"))
        self.assertEqual(clinical._resolve_genotype([observation("./.")]), (None, "no_call"))

    def test_concordant_calls_keep_weakest_evidence(self):
        weak = observation("1|0", dp=2)
        self.assertEqual(clinical._resolve_genotype([observation(), weak]), (weak, None))


class SiteTests(unittest.TestCase):
    def resolve(self, rows, *, site=None, others=(), coverage=None):
        site = site or dict(id="one", chrom="1", pos37=1, ref37="A", type="snv",
                            alts37=["G"], min={"G": ("A", "G")})
        bundle = SimpleNamespace(pos_index={("1", 1): [site, *others]})
        with closing(sqlite3.connect(":memory:")) as db:
            db.row_factory = sqlite3.Row
            db.execute("CREATE TABLE variants(chrom,pos,ref,alt,gt,filter,dp,gq)")
            db.executemany("INSERT INTO variants VALUES ('1',1,?,?,?,'PASS',?,40)", rows)
            if coverage:
                source, status = coverage
                db.execute("CREATE TABLE callable_regions(chrom,start,end,status,mean_dp)")
                db.execute("INSERT INTO callable_regions VALUES ('1',1,1,?,20)", (status,))
                stamp_coverage(db, source)
            return pgx.resolve_site(pgx._Ctx(db, bundle, _wgs=True), site)

    def test_diploid_copy_limit_and_duplicates(self):
        alt = ("A", "G", "1/1", 20)
        self.assertEqual(self.resolve([alt]).genotype, ("G", "G"))
        self.assertFalse(self.resolve([alt]).quality_selected)
        self.assertEqual(self.resolve([alt, alt]).call, "conflicting")
        ref = ("A", "G", "0/0", 25)
        self.assertEqual(self.resolve([alt, ref]).genotype, ("A", "A"))
        self.assertEqual(self.resolve([("A", "G", "0/1", 20)]).genotype, ("A", "G"))
        self.assertEqual(self.resolve([("A", "G", ".", 20)]).call, "no_call")
        self.assertEqual(self.resolve([("A", "<NON_REF>", "0/1", 20)]).call, "unexpected_allele")

    def test_trimmed_indel_and_an_unselected_placeholder(self):
        indel = dict(id="repeat", chrom="1", pos37=1, ref37="CAT", type="indel",
                     alts37=["CATAT"], min={"CATAT": ("C", "CAT")})
        rows = [("C", "CAT", "0/1", 20), ("C", "<NON_REF>", "0/0", 20)]
        self.assertEqual(self.resolve(rows, site=indel).genotype, ("CAT", "CATAT"))

    def test_known_other_site_does_not_conflict(self):
        other = dict(id="other", ref37="A", alts37=["T"], min={"T": ("A", "T")})
        rows = [("A", "T", "0/1", 20), ("A", "G", "0/1", 20)]
        self.assertEqual(self.resolve(rows, others=[other]).genotype, ("A", "G"))

    def test_reference_mismatch_is_reported_once_and_never_resolved(self):
        with patch.object(pgx, "_REF_MISMATCH_LOGGED", set()), patch.object(pgx._log, "error") as log:
            for _ in range(2):
                out = self.resolve([("T", "G", "0/1", 20)])
                self.assertEqual(out.call, "ref_mismatch")
            log.assert_called_once()

    def test_coverage_provenance(self):
        for source, status, expected in (("provided", "callable", "measured"),
                                         ("provided", "no_coverage", "not_covered"),
                                         ("provided", "filtered", "no_call"),
                                         ("estimated", "callable", "assumed_reference")):
            out = self.resolve([], coverage=(source, status))
            self.assertEqual(out.call, expected)


class DosageTests(unittest.TestCase):
    def test_strand_kind_and_palindromes(self):
        dose = scoring.effect_dosage
        self.assertEqual(dose(["G", "A"], "G", "A", ("A", "G")), (1, False))
        self.assertEqual(dose(["T", "C"], "G", "A"), (1, False))
        self.assertEqual(dose(["A", "T"], "T", "A"), (1, True))
        self.assertEqual(dose(["G", "C"], "T", None), (0, False))
        self.assertEqual(dose(["A", "A"], "T", None), (None, False))
        self.assertEqual(dose(["A", "G"], "G", None, ("A", "G")), (1, False))
        self.assertEqual(dose(["A", "AG"], "G", None), (None, False))
        self.assertEqual(dose(["G", "G"], "G", "GC", ("C", "G")), (None, False))
        self.assertEqual(dose(["A", "*"], "A", "*"), (None, False))
        self.assertEqual(dose(["C", "G"], "G", "A"), (None, False))


class SplitTests(unittest.TestCase):
    def test_selected_placeholder_cannot_hide_as_an_unrelated_indel(self):
        used = ("A", "G", ("A", "G"))
        for extra, expected in [(("A", "AT", ("A", "AT")), 1),
                                (("A", "<*>", ("A", "A")), 1),
                                (("A", "G,AT", ("A", "A")), None),
                                (("A", "T,AT", ("A", "A")), 1),
                                (("A", "<NON_REF>", ("A", "<NON_REF>")), None)]:
            with self.subTest(extra=extra):
                self.assertEqual(scoring.split_dosage([used, extra], "G", "A")[0], expected)
        mixed = ("A", "G,AT", ("A", "G"))
        unused = ("A", "T", ("A", "A"))
        self.assertIsNone(scoring.split_dosage([mixed, unused], "G", "A")[0])

    def test_unused_alt_and_competing_calls(self):
        def dose(*rows):
            return scoring.split_dosage(rows, "G", "A")[0]
        used = ("A", "G", ("A", "G"))
        unused = ("A", "T", ("A", "A"))
        self.assertEqual(dose(used, unused), 1)
        self.assertEqual(dose(unused), 0)
        self.assertIsNone(dose(used, ("A", "T", ("T", "T"))))
        self.assertIsNone(dose(used, ("A", "G", ("A", "A"))))
        self.assertIsNone(dose(used, ("A", "T", ("A",))))
        self.assertIsNone(dose(used, ("T", "G", ("T", "T"))))
        self.assertEqual(scoring.split_dosage([used, unused], "G", None), (1, False))


class ScoreTests(unittest.TestCase):
    def test_observed_split_and_imputed_dosages(self):
        rows = [_model(1, "A", "G", "A", w=-2), _model(2, "G", "A", "A", w=3),
                _model(3, "G", "A", "A", w=4, freq=0.25)]
        genotypes = {("1", 1): [_rec("A", "G", "0/1")],
                     ("1", 2): [_rec("A", "T", "0/0"), _rec("A", "G", "1/1")]}
        callable_at = Mock(return_value=False)
        self.assertEqual(scoring.score_models(rows, genotypes, "beta", callable_at),
                         (6, 2, 3, False, 1/3, 10))
        callable_at.assert_called_once_with("1", 3)
        self.assertAlmostEqual(scoring.score_models([_model(2, "G", "A", "A", w=2)],
                                                    genotypes, "OR")[0], 2 * math.log(2))

    def test_scalar_and_panel_agree_on_multiallelic_split_and_reference_calls(self):
        rows = [_model(1, "C", "A/G", "A", freq=0.25),
                _model(2, "G", "A", "A", freq=0.25),
                _model(3, "A", "G", "A", freq=0.25)]
        # Sample 2 has a missing call, competing split calls and another missing
        # call. Each contributes the imputed dosage of 0.5.
        calls = [(1, "G,C", ["1|2", ".|.", "2|2"]),
                 (2, "G",   ["0|1", "0|1", "0|0"]),
                 (2, "T",   ["0|0", "0|1", "0|0"]),
                 (3, "G",   ["0|0", "./.", "1|1"])]
        sites = {}
        genomes = [{}, {}, {}]
        for pos, alt, genotypes in calls:
            fields = ["1", str(pos), ".", "A", alt, ".", ".", ".", "GT", *genotypes]
            panel._add_site(sites, panel._parse_site(fields, {("1", pos)}))
            for genome, gt in zip(genomes, genotypes, strict=True):
                genome.setdefault(("1", pos), []).append(_rec("A", alt, gt))

        variants = ((m["chrom"], m["pos"], m["effect_allele"], m["other_allele"],
                     m["weight"], m["effect_allele_freq"]) for m in rows)
        scores = panel._accumulate(variants, "beta", np.zeros(len(genomes)), sites)
        self.assertEqual(scores.tolist(), [4.0, 1.5, 2.0])
        for genome, expected, used in zip(genomes, scores, [3, 0, 3], strict=True):
            self.assertEqual(scoring.score_models(rows, genome, "beta")[:2], (expected, used))


class PercentileTests(unittest.TestCase):
    def test_endpoints_exclude_tied_extremes(self):
        rank = scoring.prs_percentile
        self.assertEqual([rank(x, [1, 2], abs(x)) for x in (0, 1, 2, 3)], [0, 25, 75, 100])
        self.assertEqual(rank(0.1 + 0.2 - 0.3, [0.0], 0.6), 50)
