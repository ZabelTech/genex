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
    def resolve(self, rows, *, site=None, others=(), coverage=None, row_pos=1):
        site = site or dict(id="one", chrom="1", pos37=1, ref37="A", type="snv",
                            alts37=["G"], min={"G": ("A", "G")})
        bundle = SimpleNamespace(pos_index={("1", 1): [site, *others]})
        with closing(sqlite3.connect(":memory:")) as db:
            db.row_factory = sqlite3.Row
            db.execute("CREATE TABLE variants(chrom,pos,ref,alt,gt,filter,dp,gq)")
            db.executemany("INSERT INTO variants VALUES ('1',?,?,?,?,'PASS',?,40)",
                           [(row_pos, *row) for row in rows])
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
        for source, status, expected in (("provided", "callable", "supplied_reference"),
                                         ("provided", "no_coverage", "not_covered"),
                                         ("provided", "filtered", "no_call"),
                                         ("estimated", "callable", "assumed_reference")):
            out = self.resolve([], coverage=(source, status))
            self.assertEqual(out.call, expected)

    def test_a_deletion_from_upstream_outranks_callable_depth(self):
        for source in ("provided", "estimated"):
            out = self.resolve([("TA", "T", "1/1", 20)], coverage=(source, "callable"), row_pos=0)
            self.assertEqual((out.call, out.origin, out.genotype), ("unexpected_allele", "deleted", None))


class DosageTests(unittest.TestCase):
    def test_comma_separated_other_alleles_preserve_dosage_and_palindromic_flag(self):
        self.assertEqual(scoring.effect_dosage(["T", "C"], "T", "C,A"), (1, True))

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
        callable_at = Mock(return_value="no_coverage")
        counts = scoring.EvidenceCounts(observed=2, imputed=1, no_coverage=1)
        self.assertEqual(scoring.score_evidence(rows, genotypes, "beta", callable_at),
                         scoring.GenomeScore(6, counts, 3, False, 1/3, 10,
                                             scoring.Bounds(4, 12, 8, 16, [(4, 8), (8, 12), (12, 16)])))
        callable_at.assert_called_once_with("1", 3)
        self.assertAlmostEqual(scoring.score_evidence([_model(2, "G", "A", "A", w=2)],
                                                    genotypes, "OR").raw, 2 * math.log(2))

    def test_missing_site_is_never_an_observation_even_in_a_variant_only_genome(self):
        # The old scorer turned an absent site into the same second percentile
        # as an explicit A/A. More rows elsewhere cannot establish this call.
        m = dict(_model(5, "G", "A", "A", freq=0.8), chrom="chr3")
        calls = {("1", 10): [_rec("G", "A", "1/1")]}
        score = scoring.score_evidence([m], calls, "beta")
        self.assertEqual(score.counts.used, 0)
        self.assertEqual(score.counts, scoring.EvidenceCounts(assumed=1))
        decision = scoring.rank_eligibility(score.counts, score.mapped, 1)
        self.assertEqual(decision.reason, "no_support")
        self.assertIsNone(decision.percentile(score.raw, [0] + [1]*8 + [2]*16, score.abs_sum))

    def test_single_site_evidence_preserves_the_reason_for_an_unresolved_dosage(self):
        m = dict(_model(5, "G", "A", "A", freq=0.8), chrom="chr3")
        counts = scoring.EvidenceCounts
        ref = _rec("A", "G", "0/0")
        het = _rec("A", "G", "0/1")
        supplied = "homozygous_reference"
        # Half of one tie at zero, or one lower plus half of eight ties at one.
        panel = [0] + [1]*8 + [2]*16
        for recs, status, raw, expected, reason, pct in [
            ([], None, 0, counts(assumed=1), "no_support", None),
            ([], "estimated_coverage", 0, counts(assumed=1, estimated=1), "estimated_coverage", None),
            ([], "filtered", 1.6, counts(imputed=1, filtered=1), "filtered", None),
            ([], "deleted", 1.6, counts(imputed=1), "no_support", None),
            ([], "no_coverage", 1.6, counts(imputed=1, no_coverage=1), "no_coverage", None),
            ([], supplied, 0, counts(supplied_reference=1), None, 2),
            ([ref], None, 0, counts(observed=1), None, 2),
            ([het], None, 1, counts(observed=1), None, 20),
            ([het._replace(unknown_filter=True)], supplied, 1,
             counts(observed=1, unknown_filter=1), None, 20),
            ([het], "no_coverage", 1, counts(observed=1), None, 20),
            ([ref, het], supplied, 1.6, counts(imputed=1, unresolved_split=1),
             "unresolved_split", None),
            ([het, _rec("A", "T", "0/0")], supplied, 1, counts(observed=1), None, 20),
            ([_rec("A", "G", "./.")], supplied, 1.6, counts(imputed=1), "no_support", None),
            ([_rec("A", "G", "1")], supplied, 1.6, counts(imputed=1), "no_support", None),
        ]:
            with self.subTest(recs=recs, status=status):
                track = Mock(return_value=status) if status else None
                calls = {("1", 10): [_rec("G", "A", "1/1")]}
                if recs:
                    calls["3", 5] = recs
                score = scoring.score_evidence([m], calls, "beta", track)
                self.assertEqual((score.raw, score.counts), (raw, expected))
                decision = scoring.rank_eligibility(score.counts, score.mapped, 1)
                self.assertEqual(decision.reason, reason)
                self.assertTrue(decision.passes_filter(0))
                self.assertEqual(decision.passes_filter(1), pct is not None)
                self.assertEqual(decision.percentile(score.raw, panel, score.abs_sum), pct)
                if track and recs:
                    track.assert_not_called()

    def test_coverage_cannot_resolve_an_unknown_or_ambiguous_panel_reference(self):
        # Without the other allele an A/A could be T/T on the other strand.
        for ref in (None, "A"):
            with self.subTest(reference=ref):
                row = _model(5, "T", None, ref, freq=0.25)
                site = scoring.site_evidence(row, [], "homozygous_reference")
                self.assertEqual(site, scoring.SiteEvidence("imputed", 0.5))

    def test_unusable_rows_and_zero_frequency_have_separate_counts(self):
        rows = [_model(1, "G", "A", None, freq=None),
                _model(2, "G", "A", None, freq=0),
                _model(3, "G", "A", "A", w=0),
                _model(4, "T", "A", "A", w=2)]
        calls = {("1", 4): [_rec("A", "T", "1/1")]}
        # A nonpositive HR cannot be logged. The two missing panel sites
        # also add zero, but only the second has an actual imputation mean.
        result = scoring.score_evidence(rows, calls, "HR", lambda *_: "estimated_coverage")
        self.assertEqual(result.counts,
                         scoring.EvidenceCounts(observed=1, imputed=1, unusable=2, estimated=2))
        self.assertEqual((result.mapped, result.palindromic, result.ref_frac), (4, True, 0.0))
        self.assertAlmostEqual(result.raw, 2 * math.log(2))
        self.assertTrue(scoring.consistent_counts(result.counts, result.mapped))

    def test_rows_of_one_model_score_together_as_they_do_alone(self):
        # A settled call is looked up once per model. A row must not borrow the result of
        # another row that differs in its frequency, second record, alleles or FILTER.
        het, hom, unread = (_rec("A", "G", gt) for gt in ("0/1", "1/1", "./."))
        sites = [([unread], "G", "A", 0.1, 0.2), ([unread], "G", "A", 0.4, 0.8),
                 ([het, _rec("A", "T", "0/0")], "G", "A", 0.3, 1), ([het, hom], "G", "A", 0.3, 0.6),
                 ([hom], "G", "A", 0.3, 2), ([hom], "A", "G", 0.3, 0),
                 ([hom._replace(unknown_filter=True)], "G", "A", 0.3, 2)]
        rows = [_model(i, *site[1:3], None, site[3]) for i, site in enumerate(sites)]
        calls = {("1", i): site[0] for i, site in enumerate(sites)}
        alone = [scoring.score_evidence([row], calls, "beta") for row in rows]
        self.assertEqual([score.raw for score in alone], [site[4] for site in sites])
        together = scoring.score_evidence(rows, calls, "beta")
        self.assertAlmostEqual(together.raw, 6.6)
        self.assertEqual(together.counts, scoring.EvidenceCounts(
            observed=4, imputed=3, unresolved_split=1, unknown_filter=1))

    def test_a_row_that_the_panel_lacks_adds_nothing_for_any_genotype(self):
        # Every panel member adds zero there. The person's copies would shift only the person.
        rows = [_model(1, "G", "A", "A"), _model(2, "G", "A", None, freq=None)]
        het, hom = [_rec("A", "G", "0/1")], [_rec("A", "G", "1/1")]
        for calls, detail in (({("1", 1): het, ("1", 2): hom}, {}),
                              ({("1", 1): het}, {"no_coverage": 1})):
            with self.subTest(detail=detail):
                score = scoring.score_evidence(rows, calls, "beta", lambda *_: "no_coverage", True)
                self.assertEqual((score.raw, score.counts),
                                 (1, scoring.EvidenceCounts(observed=1, unusable=1, **detail)))

    def test_invalid_denominators_and_impossible_partitions_never_rank(self):
        counts = scoring.EvidenceCounts
        for total in (None, 0, -1, True, 1.0, "1"):
            with self.subTest(total=total):
                decision = scoring.rank_eligibility(counts(observed=1), 1, total)
                self.assertEqual(decision, (None, "invalid_denominator"))
                self.assertTrue(decision.passes_filter(0))
                self.assertFalse(decision.passes_filter(0.1))
                self.assertIsNone(decision.percentile(1, [1], 1))
        for evidence, mapped in [
            (counts(observed=2), 2),  # more mapped than published
            (counts(observed=1, assumed=1), 1),
            (counts(observed=2, imputed=-1), 1),
            (counts(observed=1.0), 1),
            (counts(observed=1), True),
            (counts(observed=1, estimated=1), 1),
            (counts(assumed=1, unknown_filter=1), 1),
            (counts(assumed=1, filtered=1), 1),
            (counts(imputed=1, filtered=1, no_coverage=1), 1),
            (counts(unusable=1, estimated=1, unresolved_split=1), 1),
        ]:
            with self.subTest(counts=evidence, mapped=mapped):
                decision = scoring.rank_eligibility(evidence, mapped, 1)
                self.assertEqual(decision, (None, "inconsistent_counts"))
                self.assertIsNone(decision.percentile(1, [1], 1))

    def test_ranked_mixed_score_retains_the_weight_of_an_assumed_reference(self):
        rows = [_model(i, "G", "A", "A") for i in range(1, 10)]
        rows.append(_model(10, "A", "G", "A", freq=0.25, w=-4))
        calls = {("1", i): [_rec("A", "G", "0/1")] for i in range(1, 10)}
        # Exactly 90% supported. The unmeasured reference has two copies
        # of the effect allele and adds -8, moving the raw sum from 9 to 1.
        result = scoring.score_evidence(rows, calls, "beta")
        self.assertEqual(result.counts, scoring.EvidenceCounts(observed=9, assumed=1))
        self.assertEqual((result.raw, result.abs_sum), (1, 17))
        decision = scoring.rank_eligibility(result.counts, result.mapped, 10)
        self.assertEqual(decision.coverage, 0.9)
        self.assertEqual(decision.percentile(result.raw, [0, 1, 2], result.abs_sum), 50)
        self.assertFalse(decision.passes_filter(1))

    def test_rank_gate_uses_unrounded_published_fraction_before_filtering(self):
        # A single missing catalog row can change the decision. All three
        # fractions display as 0.9000. The independent panel midrank is 25.
        for used, reason in [(89_999, "insufficient_support"), (90_000, None), (90_001, None)]:
            with self.subTest(used=used):
                counts = scoring.EvidenceCounts(observed=used - 1, supplied_reference=1)
                decision = scoring.rank_eligibility(counts, used, 100_000)
                self.assertEqual(decision.coverage, used / 100_000)
                self.assertEqual(round(decision.coverage, 4), 0.9)
                self.assertEqual(decision.reason, reason)
                self.assertTrue(decision.passes_filter(0))
                self.assertEqual(decision.passes_filter(0.9), reason is None)
                self.assertFalse(decision.passes_filter(1))
                self.assertEqual(decision.percentile(2, [1, 3, 4, 5], 2),
                                 None if reason else 25)
        empty = scoring.rank_eligibility(scoring.EvidenceCounts(), 0, 5)
        self.assertEqual(empty, (0.0, "no_support"))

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
            score = scoring.score_evidence(rows, genome, "beta")
            self.assertEqual((score.raw, score.counts.used), (expected, used))


class PercentileTests(unittest.TestCase):
    def test_endpoints_exclude_tied_extremes(self):
        rank = scoring.prs_percentile
        self.assertEqual([rank(x, [1, 2], abs(x)) for x in (0, 1, 2, 3)], [0, 25, 75, 100])
        self.assertEqual(rank(0.1 + 0.2 - 0.3, [0.0], 0.6), 50)
