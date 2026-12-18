"""One strict genotype decoder for the tools consuming VCF allele indices."""

import tempfile
import unittest
from unittest.mock import patch

from mcp_server import findings
from mcp_server import coordinates
from mcp_server.errors import NotFound
from mcp_server.genotypes import gt_alleles


class IndexTests(unittest.TestCase):
    def test_invalid_indices_cannot_select_an_allele(self):
        for gt in ["-1/-1", "0/-2", "+1/0", "0/ 1", "１/１", "0/.", "0|3", "0/1_0", ""]:
            with self.subTest(gt=gt):
                self.assertIsNone(gt_alleles(gt, "G", "A,T"))

    def test_valid_indices_and_phase_keep_their_meaning(self):
        for gt, pair in [("1", ["A"]), ("2|0", ["T", "G"]), ("1/2", ["A", "T"])]:
            self.assertEqual(gt_alleles(gt, "G", "A,T"), pair)

    def test_liftover_requires_a_unique_target_and_resolves_mt(self):
        with tempfile.NamedTemporaryFile() as chain, patch.object(
                coordinates.config, "liftover_chain_path", return_value=chain.name), patch(
                "pyliftover.LiftOver") as load, patch.dict(coordinates._LIFTOVER, {}):
            lift = load.return_value.convert_coordinate
            lift.return_value = [("chr1", 11, "+", 8), ("chr1", 90, "+", 7)]
            with self.assertRaises(NotFound):
                coordinates.lift_to_grch37("1", 6)
            lift.return_value = [("chrM", 11, "+", 9)]
            self.assertEqual(coordinates.lift_to_grch37("MT", 6), ("M", 12))
            lift.assert_called_with("chrM", 5)
            load.assert_called_once_with(chain.name)

    def test_genoset_id_rejects_nonascii_and_oversized_input(self):
        for value in ("gs１２", "gs" + "1" * 5000):
            self.assertIsNone(findings._norm_genoset(value))
        self.assertEqual(findings._norm_genoset("Gs00012"), "gs12")
