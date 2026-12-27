"""Tests for usage logging (usage-logging.spec.md). Maps to the spec's numbered
acceptance criteria — each test names the criterion it covers."""

import json
import os
import secrets
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from mcp_server import config, usage
from mcp_server.schemas import (AncestryOut, Article, ErrorOut, Finding,
                                FindingsOut, LiteratureOut, VariantsOut)


def _read(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def _variants(n=0):
    return VariantsOut(total_matches=n, variants=[])


def _findings(total, n):
    return FindingsOut(total_matches=total,
                       findings=[Finding(type="snpedia", id=f"rs{i}") for i in range(n)])


class UsageTestCase(unittest.TestCase):
    def setUp(self):
        self.enterContext(mock.patch.dict(os.environ))
        os.environ.pop("GENOSCOPE_USAGE_LOG_ARGS", None)


class EventBuildingTest(UsageTestCase):
    """Pure event construction — no IO."""

    def test_error_event(self):  # crit 2 (error outcome)
        ev = usage.event("query_variant", {"rsid": "rs1"},
                         ErrorOut(error_type="not_found", message="x"), 1.2)
        self.assertEqual((ev["v"], ev["tool"], ev["outcome"], ev["error_type"]),
                         (2, "query_variant", "error", "not_found"))
        self.assertIsNone(ev["result"])
        self.assertNotIn("args", ev)

    def test_args_require_explicit_opt_in(self):  # crit 3
        for flag in ("", "off", "0", "typo"):
            with mock.patch.dict(os.environ, GENOSCOPE_USAGE_LOG_ARGS=flag):
                ev = usage.event("query_variant", {"rsid": "rs1"}, _variants(), 0.5)
                self.assertNotIn("args", ev)
        os.environ["GENOSCOPE_USAGE_LOG_ARGS"] = "1"
        ev = usage.event("query_variant",
                         {"rsid": "rs1815739", "chrom": None, "build": "GRCh38"},
                         _variants(0), 0.5)
        self.assertEqual(ev["args"], {"rsid": "rs1815739", "build": "GRCh38"})

    def test_argless_non_capped_success(self):  # crit 3 + 5 (non-Capped -> result null)
        ev = usage.event("infer_ancestry", {},
                         AncestryOut(superpopulation="EUR", confidence=0.9,
                                     markers_used=10), 0.1)
        self.assertNotIn("args", ev)
        self.assertEqual(ev["outcome"], "ok")
        self.assertIsNone(ev["result"])

    def test_capped_result_shape(self):  # crit 5
        out = _findings(total=240, n=100)
        out.truncated = True
        ev = usage.event("query_findings", {"gene": "APOE"}, out, 8.3)
        self.assertEqual(ev["result"],
                         {"total_matches": 240, "returned": 100, "truncated": True})

    def test_capexempt_logs_normally(self):  # crit 9
        out = LiteratureOut(query="", total_matches=1, returned=1,
                            articles=[Article(pmid="123", authors=[], has_fulltext=False)])
        out._cap_exempt = True
        ev = usage.event("search_literature", {"pmid": "123"}, out, 1.0)
        self.assertEqual(ev["outcome"], "ok")
        self.assertFalse(ev["result"]["truncated"])

    def test_resource_event_ok(self):  # crit 6 (region payload)
        ev = usage.resource_event("genome://region", {"chrom": "1"},
                                  {"count": 5, "truncated": False}, 2.0)
        self.assertEqual(ev["tool"], "genome://region")
        self.assertEqual(ev["result"], {"count": 5, "truncated": False})

    def test_resource_event_error(self):  # crit 6 (error payload)
        ev = usage.resource_event("genome://region", {},
                                  {"error": True, "error_type": "bad_request"}, 1.0)
        self.assertEqual(ev["outcome"], "error")
        self.assertEqual(ev["error_type"], "bad_request")
        self.assertIsNone(ev["result"])


class WriteTest(UsageTestCase):
    def setUp(self):
        super().setUp()
        usage._reset_for_tests()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(usage._reset_for_tests)
        self.path = os.path.join(self.tmp.name, "logs", "usage.jsonl")  # missing dir

    def test_writes_one_line_and_makes_dir(self):  # crit 1
        with mock.patch.dict(os.environ, {"GENOSCOPE_USAGE_LOG": self.path}):
            usage.record("query_findings", {"gene": "APOE"}, _variants(0), 1.0)
            usage.record("query_findings", {"gene": "TP53"}, _variants(0), 1.0)
        rows = _read(self.path)
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["tool"], "query_findings")

    def test_value_free_events_on_success_and_failure(self):
        value, token = secrets.token_hex(16), secrets.token_hex(16)
        args = {"keyword": value, "continuation": token}
        page = _findings(2, 1)
        page.more_results = f"{value} {token}"
        failure = ErrorOut(error_type="not_found", message=value, suggestion=token)
        with mock.patch.object(config, "SCRIPT_DIR", Path(self.tmp.name)):
            os.environ.pop("GENOSCOPE_USAGE_LOG", None)
            path = Path(config.usage_log_path())
            usage.record("query_findings", args, page, 1.0)
            usage.record("query_findings", args, failure, 1.0)
            usage.record_resource("genome://region", args, {"count": 1, "rows": [value]}, 1.0)
            usage.record_resource("genome://region", args, failure.model_dump(), 1.0)
        raw = path.read_text()
        self.assertFalse(any(marker in raw for marker in (value, token, "continuation")))
        rows = _read(path)
        self.assertEqual([row["outcome"] for row in rows], ["ok", "error"] * 2)
        for row in rows:
            self.assertEqual(set(row), {"v", "ts", "tool", "outcome", "error_type",
                                        "duration_ms", "result"})
            self.assertEqual(row["v"], 2)

    def test_opt_in_still_excludes_continuations(self):
        token = secrets.token_hex(16)
        args = {"keyword": "example", "continuation": token}
        with mock.patch.dict(os.environ, GENOSCOPE_USAGE_LOG=self.path, GENOSCOPE_USAGE_LOG_ARGS="1"):
            usage.record("query_findings", args, _findings(1, 1), 1.0)
            usage.record("query_findings", args, ErrorOut(error_type="error", message=token), 1.0)
        self.assertFalse(token in Path(self.path).read_text())
        ok, error = _read(self.path)
        for row in (ok, error):
            self.assertEqual(row["args"], {"keyword": "example"})

    def test_default_path_is_on(self):  # crit 1
        env = dict(os.environ)
        env.pop("GENOSCOPE_USAGE_LOG", None)
        with mock.patch.dict(os.environ, env, clear=True):
            self.assertTrue(config.usage_log_path().endswith(
                os.path.join("data", "usage.jsonl")))

    def test_disable_switch(self):  # crit 4
        for val in ("off", "0", "false", "no", ""):
            usage._reset_for_tests()
            with mock.patch.dict(os.environ, {"GENOSCOPE_USAGE_LOG": val}):
                self.assertIsNone(config.usage_log_path())
                usage.record("query_findings", {}, _variants(0), 1.0)
            self.assertFalse(os.path.exists(self.path))

    def test_failure_disables_without_raising(self):  # crit 7
        blocker = os.path.join(self.tmp.name, "afile")
        open(blocker, "w").close()
        bad = os.path.join(blocker, "usage.jsonl")  # parent is a file -> makedirs fails
        with mock.patch.dict(os.environ, {"GENOSCOPE_USAGE_LOG": bad}):
            usage.record("query_findings", {}, _variants(0), 1.0)  # must not raise
            self.assertTrue(usage._disabled)
            usage.record("query_findings", {}, _variants(0), 1.0)  # no-op, still no raise
        self.assertFalse(os.path.exists(bad))


class IntegrationTest(UsageTestCase, unittest.IsolatedAsyncioTestCase):
    """Through the real tool_guard / resource edges (no genome -> structured error)."""

    def setUp(self):
        super().setUp()
        usage._reset_for_tests()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(usage._reset_for_tests)
        self.path = os.path.join(self.tmp.name, "usage.jsonl")
        self.env = {"GENOSCOPE_USAGE_LOG": self.path,
                    "GENOME_DB": os.path.join(self.tmp.name, "nope.sqlite"),
                    "PUBMED_DB": os.path.join(self.tmp.name, "nope_pm.sqlite")}

    async def test_tool_call_logged_via_guard(self):  # crit 2, 3, 8
        from mcp_server.tools import query_variant
        with mock.patch.dict(os.environ, self.env):
            out = await query_variant(rsid="rs1815739")
        self.assertIsInstance(out, ErrorOut)
        (row,) = _read(self.path)
        self.assertEqual(row["tool"], "query_variant")
        self.assertEqual(row["outcome"], "error")
        self.assertEqual(row["error_type"], "not_found")
        self.assertNotIn("args", row)
        self.assertGreaterEqual(row["duration_ms"], 0)

    async def test_region_resource_logged(self):  # crit 6
        from mcp_server.resources import region_resource
        with mock.patch.dict(os.environ, self.env):
            await region_resource("1", "100", "200")
        (row,) = _read(self.path)
        self.assertEqual(row["tool"], "genome://region")
        self.assertNotIn("args", row)

    async def test_mesh_resource_logged(self):  # crit 6
        from mcp_server.resources import mesh_vocabulary_resource
        with mock.patch.dict(os.environ, self.env):
            await mesh_vocabulary_resource()
        (row,) = _read(self.path)
        self.assertEqual(row["tool"], "genome://mesh")
        self.assertNotIn("args", row)


if __name__ == "__main__":
    unittest.main()
