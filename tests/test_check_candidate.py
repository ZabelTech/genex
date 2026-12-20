"""Validate deliberate fault detection and the changed decision boundaries."""

import io
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest.mock import patch

from tests import check_candidate


class RatioChecks(unittest.TestCase):
    def test_nonpositive_ratio_is_unusable_before_taking_logs(self):
        from mcp_server import scoring
        from tests.test_prs import _model, _rec

        math = scoring.math

        def checked_log(ratio):
            self.assertGreater(ratio, 0, "A nonpositive ratio reached the logarithm")
            return math.log(ratio)

        observed_math = self.enterContext(patch.object(scoring, "math", wraps=math))
        observed_math.log.side_effect = checked_log
        calls = {("1", 1): [_rec("A", "G", "0/1")]}
        for unit in ("OR", "HR"):
            for weight in (-1, 0, 1):
                with self.subTest(unit=unit, weight=weight):
                    model = [_model(1, "G", "A", "A", w=weight)]
                    score = scoring.score_evidence(model, calls, unit)
                    expected = (scoring.EvidenceCounts(observed=1) if weight == 1
                                else scoring.EvidenceCounts(unusable=1))
                    self.assertEqual((score.raw, score.counts), (0, expected))
                    self.assertEqual(score.bounds is None, weight <= 0)


class SelectionChecks(unittest.TestCase):
    def test_both_tail_boundaries_are_inclusive(self):
        from mcp_server.score_stability import rank_class

        self.assertEqual([rank_class(n) for n in (5, 5.1, 94.9, 95)],
                         ["lower", "central", "central", "upper"])

    def test_only_supported_stable_completions_qualify(self):
        from mcp_server.score_stability import Bounds, exclusion
        from mcp_server.scoring import window_rank

        fixed = Bounds(4, 5, 4, 5, [])
        crossing = Bounds(4, 7, 4, 7, [])
        replay = Bounds(2, 7, 2, 7, [(2, 2), (4.5, 4.5), (7, 7)])
        wide = Bounds(2, 7, 2, 7, [])
        for bounds, flags, total, expected in (
            (fixed, [], 20, None), (fixed, ["known"], 20, None),
            (fixed, ["other"], 20, "unknown_caveat"),
            (fixed, ["homref_sensitive"], 20, "homref_sensitive"),
            (fixed, [], 21, "unmapped_weights"), (None, [], 20, "unknown_bounds"),
            (crossing, [], 20, "unstable_class"), (replay, [], 20, "unstable_class"),
            (wide, [], 20, "stability_unproved"),
        ):
            with self.subTest(bounds=bounds, flags=flags, total=total):
                result = exclusion(0, flags, ["known"], 20, total, bounds,
                                   lambda lo, hi: window_rank([6, 8, 10], lo, hi))
                self.assertEqual(result, expected)

    def test_pgx_support_requires_consistent_origin_counts(self):
        from mcp_server.pgx_evidence import SiteCounts

        counts = SiteCounts(sites_total=4, sites_measured=1, sites_supplied_reference=1,
                            sites_supplied_depth=1, sites_assumed=1, sites_estimated=1,
                            sites_undetermined=1, sites_filtered=1)
        self.assertEqual(counts.discovery_support(), "direct")
        for delta, expected in (
            (dict(sites_total=3, sites_measured=0), "inferred"),
            (dict(sites_total=5), None), (dict(sites_supplied_depth=0), None),
            (dict(sites_estimated=2), None), (dict(sites_not_covered=1), None),
            (dict(sites_filtered=-1), None), (dict(sites_measured=True), None),
        ):
            with self.subTest(delta=delta):
                self.assertEqual(counts.model_copy(update=delta).discovery_support(), expected)


class CandidateChecks(unittest.TestCase):
    def trial(self, case):
        suite = unittest.TestSuite([case("test_result")])
        with patch.object(unittest.defaultTestLoader, "loadTestsFromNames", return_value=suite), \
                redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
            check_candidate.run_tests("Probe.test_result", "self.assertEqual(value, 2)")

    def test_setup_failure_cannot_detect_a_fault(self):
        class Probe(unittest.TestCase):
            def setUp(self):
                self.fail("unavailable fixture")

            def test_result(self):
                value = 2
                self.assertEqual(value, 2)

        with self.assertRaisesRegex(SystemExit, "Failure outside"):
            self.trial(Probe)

    def test_teardown_failure_invalidates_a_real_detection(self):
        class Probe(unittest.TestCase):
            def test_result(self):
                value = 1
                self.assertEqual(value, 2)

            def tearDown(self):
                self.fail("cleanup failed")

        with self.assertRaisesRegex(SystemExit, "Failure outside"):
            self.trial(Probe)

    def test_passing_test_means_fault_survived(self):
        class Probe(unittest.TestCase):
            def test_result(self):
                value = 2
                self.assertEqual(value, 2)

        with self.assertRaisesRegex(SystemExit, "Fault survived"):
            self.trial(Probe)

    def test_unrelated_assertion_in_the_same_test_cannot_detect_a_fault(self):
        class Probe(unittest.TestCase):
            def test_result(self):
                self.assertTrue(False, "unrelated check")
                value = 2
                self.assertEqual(value, 2)

        with self.assertRaisesRegex(SystemExit, "Wrong failure"):
            self.trial(Probe)

    def test_subtest_must_reach_the_designated_assertion(self):
        class Probe(unittest.TestCase):
            def test_result(self):
                for value in (1, 2):
                    with self.subTest(value=value):
                        self.assertEqual(value, 2)

        self.trial(Probe)
