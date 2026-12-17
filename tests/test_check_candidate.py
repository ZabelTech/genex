"""A broken fixture must never count as evidence that a regression caught a fault."""

import io
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest.mock import patch

from tests import check_candidate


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
