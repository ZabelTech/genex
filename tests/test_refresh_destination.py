"""Verify startup updates the selected database and leaves its neighbors alone."""

import unittest
from pathlib import Path

from tests.engineering_changes import DATA, run_probe, startup_expected


class RefreshDestinationTests(unittest.TestCase):
    def test_selected_or_direct_result_uses_configured_catalog(self):
        tree = Path(__file__).resolve().parents[1]
        cases = {case[0]: case for case in DATA["startup"]["cases"]}
        for case_id in DATA["startup"]["deterministic"]:
            with self.subTest(case=case_id):
                result = run_probe(tree, case_id, DATA["config"]["timeouts"]["startup_operation"])
                self.assertEqual(result["status"], "observed", result.get("receipt"))
                expected = startup_expected(cases[case_id])
                self.assertEqual({key: result["data"][key] for key in expected}, expected)


if __name__ == "__main__":
    unittest.main()
