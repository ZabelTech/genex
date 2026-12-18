"""Public MCP interface checks. Compare complete captures with tests.interface_contract."""

import json
from pathlib import Path
import tempfile
import unittest

from tests import interface_contract as contract


def registrations(doc):
    """Small reviewable subset of the original 96b6e7e wire documents."""
    result = {"tools": []}
    for tool in doc["tools"]["tools"]:
        schema = tool["inputSchema"]
        defaults = {k: v["default"] for k, v in schema["properties"].items() if "default" in v}
        result["tools"].append([tool["name"], schema.get("required", []), defaults])
    for key, field in (("resources", "uri"), ("resourceTemplates", "uriTemplate"),
                       ("prompts", "arguments")):
        result[key] = [[item["name"], item[field]] for item in doc[key][key]]
    return result


class InterfaceContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            contract.capture(directory)
            cls.docs = {(mode, flag): contract.read(directory, mode, flag)
                        for mode in ("http", "stdio") for flag in (True, False)}

    def test_complete_wire_results_match_across_transports(self):
        for flag in (True, False):
            with self.subTest(running=flag):
                self.assertEqual(list(contract.differences(self.docs["stdio", flag],
                                                           self.docs["http", flag])), [])

    def test_registrations_and_defaults(self):
        path = Path(__file__).parent / "data/interface/registrations.json"
        expected = json.loads(path.read_text())
        for key, doc in self.docs.items():
            with self.subTest(capture=key):
                instructions = doc["initialize"]["instructions"]
                self.assertNotIn("Fixture", instructions)
                self.assertNotIn("age 41", instructions)
                self.assertIn("reconnect_required", instructions)
                self.assertEqual(list(contract.differences(expected, registrations(doc))), [])
                for tool in doc["tools"]["tools"]:
                    self.assertTrue(tool["description"])
                    self.assertTrue(tool["inputSchema"])
                    self.assertTrue(tool["outputSchema"])

    def test_paging_truncation_and_error_entities(self):
        for key, doc in self.docs.items():
            with self.subTest(capture=key):
                end, page, capped, error, stale = [
                    doc[name]["structuredContent"]["result"]
                    for name in ("success", "page", "truncated", "error", "stale")
                ]
                self.assertEqual(end["total_matches"], 12)
                self.assertIsNone(end["more_results"])
                self.assertFalse(end["truncated"])
                self.assertIn("offset=3", page["more_results"])
                self.assertTrue(capped["truncated"])
                self.assertIn("offset=2", capped["truncation"])
                for result, start in ((end, 10), (page, 1), (capped, 0)):
                    self.assertEqual([entry["name"] for entry in result["entries"]],
                                     [f"Topic {i:02d} " + "x" * 300 for i in (start, start + 1)])
                for result, entity in ((error, "kind"), (stale, "prs_precomputed")):
                    self.assertTrue(result["error"])
                    self.assertEqual(result["entity"], entity)

    def test_refresh_outcome_changes_suggestion(self):
        for mode in ("stdio", "http"):
            suggestions = [self.docs[mode, running]["stale"]["structuredContent"]["result"]["suggestion"]
                           for running in (True, False)]
            self.assertNotEqual(*suggestions)


class ComparisonTests(unittest.TestCase):
    def test_order_types_missing_and_new_fields(self):
        before = {"ordered": [1, 2], "removed": None, "flag": True}
        after = {"ordered": [2, 1], "added": None, "flag": 1}
        self.assertEqual(list(contract.differences(before, after)), [
            "$.removed: removed None", "$.added: added None", "$.flag: True -> 1",
            "$.ordered[0]: 1 -> 2", "$.ordered[1]: 2 -> 1",
        ])
