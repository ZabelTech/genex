"""Direct checks for shared rsID, build and liftover operations."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from mcp_server import coordinates
from mcp_server.errors import GenoscopeError, NotFound


class RsidTests(unittest.TestCase):
    def test_internal_rsid_accepts_trailing_digits(self):
        self.assertEqual(coordinates.norm_rsid("gs1"), "rs1")
        self.assertEqual(coordinates.norm_rsid(" Rs00012 "), "rs12")
        self.assertIsNone(coordinates.norm_rsid("rs12 suffix"))
        self.assertIsNone(coordinates.norm_rsid(None))

    def test_exact_rsid_requires_the_entire_ascii_id(self):
        for value in (" RS00012 ", "12", 12):
            with self.subTest(value=value):
                self.assertEqual(coordinates.exact_rsid(value), "rs12")
        for value in ("gs12", "prefix rs12", "rs12 suffix", "rs１２", "rs+12", "", None):
            with self.subTest(value=value):
                self.assertIsNone(coordinates.exact_rsid(value))
        self.assertIsNone(coordinates.exact_rsid("rs" + "1" * 5000))

    def test_public_rsid_reports_invalid_values(self):
        self.assertEqual(coordinates.public_rsid(" RS00012 "), "rs12")
        with self.assertRaises(GenoscopeError) as error:
            coordinates.public_rsid("gs12")
        self.assertEqual(error.exception.message,
                         "invalid rsid 'gs12'; expected digits with an optional 'rs' prefix")
        self.assertEqual(error.exception.suggestion,
                         "Use rsid='rs123', query_findings(genoset='gs123') for a rule, "
                         "or query_variant(chrom='1', pos=123) for a coordinate.")


class BuildTests(unittest.TestCase):
    def test_normalize_build_accepts_aliases(self):
        for build, aliases in (("GRCh37", ("GRCh37", " hg19 ", "B37", 37)),
                               ("GRCh38", ("GRCh38", " hg38 ", "B38", 38))):
            for alias in aliases:
                with self.subTest(alias=alias):
                    self.assertEqual(coordinates.normalize_build(alias), build)

    def test_unknown_build_reports_supported_builds(self):
        with self.assertRaises(GenoscopeError) as error:
            coordinates.normalize_build("hg99")
        self.assertEqual(error.exception.message, "unknown build 'hg99'; use GRCh37 or GRCh38")
        self.assertEqual(error.exception.suggestion, "GRCh37 (hg19) is this genome's build")


class PositionTests(unittest.TestCase):
    def test_inclusive_bounds_for_tool_integers_and_uri_strings(self):
        for value in (1, 2**31 - 1):
            with self.subTest(value=value):
                self.assertEqual(coordinates.public_position(value), value)
                self.assertEqual(coordinates.public_position(str(value)), value)

    def test_invalid_positions_are_structured_coordinate_errors(self):
        for value in (0, -1, 2**31, str(10**20), "1.5", "1" * 5000, True, 1.5):
            with self.subTest(value=value), self.assertRaises(GenoscopeError) as error:
                coordinates.public_position(value)
            self.assertEqual(error.exception.entity, "coordinate")


class LiftoverTests(unittest.TestCase):
    def test_missing_chain_reports_not_found_before_loading(self):
        with tempfile.TemporaryDirectory() as tmp:
            chain = str(Path(tmp) / "missing.chain.gz")
            with patch.object(coordinates.config, "liftover_chain_path", return_value=chain), patch(
                    "pyliftover.LiftOver") as load:
                with self.assertRaises(NotFound) as error:
                    coordinates.lift_to_grch37("1", 6)
                load.assert_not_called()
        self.assertEqual(error.exception.entity, "liftover_chain")
        self.assertEqual(error.exception.message, f"liftover chain not found: {chain}")
        self.assertEqual(error.exception.suggestion,
                         "place ref/hg38ToHg19.over.chain.gz or set $LIFTOVER_CHAIN")
