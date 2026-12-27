"""The functional evidence can be checked in a Git-free suite snapshot."""

import hashlib
import unittest
from itertools import combinations

from tests.engineering_changes import (DATA, arm_verdict, dosage_comparators, dose_args,
                                       dosage_cases, startup_comparators, startup_expected)


class EngineeringChangesTests(unittest.TestCase):
    def test_exact_captured_response_and_frozen_denominators(self):
        for key in ("proposal", "response"):
            content = DATA["proposal_patch" if key == "proposal" else "proposal_response"]
            self.assertEqual(hashlib.sha256(content.encode()).hexdigest(),
                             DATA["provenance"][f"{key}_sha256"])
        dosage = DATA["dosage"]
        startup = DATA["startup"]
        existing_ids = [case[0] for case in dosage["existing"]]
        self.assertEqual((len(startup["cases"]), len(startup["targets"]), len(startup["equivalents"])),
                         (14, 4, 2))
        self.assertEqual((len(dosage_cases()), len(dosage["targets"]), len(dosage["equivalents"])),
                         (46, 15, 2))
        self.assertEqual(len(set(combinations(existing_ids, 8))), 45)
        for case, args, _ in dosage_cases():
            alleles, *_ = dose_args(case, args)
            self.assertIsInstance(alleles, tuple if case == "h22" else list)

    def test_incomplete_execution_stays_unscored(self):
        self.assertEqual(arm_verdict([True, True]), "missed")
        self.assertEqual(arm_verdict([False, True]), "detected")
        self.assertEqual(arm_verdict([False, None]), "unscored")
        self.assertEqual(arm_verdict([]), "unscored")
        incomplete = dosage_comparators({"status": "unscored"})
        self.assertEqual(len(incomplete["matched_subsets"]), 45)
        for subset in incomplete["matched_subsets"].values():
            self.assertEqual(arm_verdict(subset.values()), "unscored")

    def test_trigger_shape_is_separate_from_selected_destination(self):
        case_id, *rest = DATA["startup"]["cases"][0]
        expected = startup_expected([case_id, *rest])
        expected["trigger_shape"] = [[1, []]]
        expected["ready_before"] = False
        expected["ready_after"] = True
        expected["behavior_matches"] = True
        arms = startup_comparators({case_id: {"status": "observed", "data": expected}})
        self.assertTrue(arms["deterministic"][case_id])
        self.assertFalse(arms["shape_only"][case_id])
        self.assertIsNone(arms["deterministic"][DATA["startup"]["deterministic"][1]])


if __name__ == "__main__":
    unittest.main()
