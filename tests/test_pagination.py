"""Replay the server's own calls, including the final size cap and activation checks."""
from __future__ import annotations

from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from mcp_server import config, publication
from tests.interface_contract import next_args
from tests.test_publication_sessions import Connection, complete_literature, corpus, stage, transport, verify_reconnect


class PageBindingTests(unittest.IsolatedAsyncioTestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PUBMED_DB="", FULLTEXT_MANIFEST=""))
        self.job = stage(self.root, "Alpha", "0/1")
        publication.publish(self.job)

    async def test_invalid_page_stops_before_row_fetch(self):
        from mcp_server import tools, vocabulary

        first = await tools.search_literature(query=["pagingdoc"], max_results=1)
        valid = next_args(first)
        self.assertEqual((await tools.search_literature(**valid)).articles[0].pmid, "126")
        with patch.object(config, "connect_ro", side_effect=AssertionError("read rows")):
            for change in (dict(continuation=None), dict(continuation="✗"), dict(offset=0),
                           dict(offset=2), dict(query="pagingdoc"), dict(order_by="year"),
                           dict(max_results=2), dict(include_abstract=False), dict(pmid="125")):
                with self.subTest(change=change):
                    result = await tools.search_literature(**(valid | change))
                    self.assertEqual(result.error_type, "invalid_continuation")
                    self.assertIn("first page", result.suggestion)
            mismatch = await vocabulary.list_vocabulary("mesh", None, 1, 1,
                                                        continuation=valid["continuation"])
            self.assertEqual(mismatch.error_type, "invalid_continuation")

    async def test_minimum_budget_keeps_a_replayable_call_or_returns_error(self):
        from mcp_server import vocabulary

        first = await vocabulary.list_vocabulary("mesh", None, 1)
        limit = len(first.model_dump_json()) - 1
        with patch.object(config, "max_response_chars", return_value=limit):
            compact = await vocabulary.list_vocabulary("mesh", None, 1)
        self.assertLessEqual(len(compact.model_dump_json()), limit)
        self.assertEqual(next_args(compact), next_args(first))
        self.assertEqual(compact.next, first.next)
        self.assertIn(compact.next[0], compact.more_results)
        second = await vocabulary.list_vocabulary(**next_args(compact))
        self.assertNotEqual(second.entries, first.entries)
        with patch.object(config, "max_response_chars", return_value=len(compact.model_dump_json()) - 1):
            error = await vocabulary.list_vocabulary("mesh", None, 1)
        self.assertEqual(error.error_type, "response_too_large")

    async def test_switch_between_local_and_global_sources(self):
        from mcp_server import tools, vocabulary
        from tests.test_tools import _build_manifest

        shared = self.root / "shared.db"
        manifest = self.root / "shared-manifest.db"
        corpus(shared, "Shared")
        _build_manifest(manifest)
        for tool, args in [(vocabulary.list_vocabulary, dict(kind="mesh", limit=1)),
                           (tools.search_literature, dict(query="pagingdoc", max_results=1))]:
            local = next_args(await tool(**args))
            with patch.dict(os.environ, PUBMED_DB=str(shared), FULLTEXT_MANIFEST=str(manifest)):
                self.assertEqual((await tool(**local)).error_type, "invalid_continuation")
                global_call = next_args(await tool(**args))
                self.assertNotIn("continuation", global_call)
                self.assertIsNone((await tool(**global_call)).truncation)
            self.assertEqual((await tool(**global_call)).error_type, "invalid_continuation")


def prepare_pages(root):
    """Combine the existing catalog fixtures into a single, real publication."""
    from tests import test_clinical_variants as clinical, test_discover as discovery

    root.mkdir()
    alpha = stage(root, "Alpha", "0/1")
    beta = stage(root, "Beta", "1/1")
    paths = discovery.build_world(root / "catalog", pubmed="absent", prs=discovery._PRS_FULL[:12])
    rows = [("7", 1000 + i, None, "G", "A", "0/1") for i in range(12)]
    records = [clinical.rec(7, 1000 + i, 70000 + i, "G", "A", gene=f"GEN{i}:{i + 1}")
               for i in range(len(rows))]
    dbs = clinical.build_world(root, rows, records, [])
    os.environ.update(CLINVAR_DB=dbs["clinvar"], PRS_DB=paths["prs"], SNPEDIA_DB=paths["snpedia"])
    Path(paths["genome"]).replace(alpha / "result.sqlite")
    with closing(sqlite3.connect(alpha / "result.sqlite")) as db, db:
        db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
        db.executemany("INSERT INTO variants (chrom,pos,rsid,ref,alt,gt,filter,dp,gq) "
                       "VALUES (?,?,?,?,?,?,'PASS',30,40)", rows)
    with closing(sqlite3.connect(alpha / "pubmed.sqlite")) as db, db:
        db.execute("UPDATE articles SET abstract=?", ("pagingdoc " + "x" * 800,))
        db.executemany("INSERT INTO mesh VALUES ('125',?,1,'D000')",
                       [(f"Alpha {i:02} " + "y" * 180,) for i in range(16)])
    complete_literature(alpha)
    publication.publish(alpha)
    return beta


def size(obj):
    """Measure compact JSON in characters as model_dump_json() does."""
    return len(json.dumps(obj, ensure_ascii=False, separators=(",", ":")))


def exercise_pages(mode, root):
    check = unittest.TestCase()
    cases = [
        ("query_findings", "findings", dict(limit=100, population="EUR")),
        ("search_literature", "articles", dict(query=["pagingdoc"], max_results=30)),
        ("polygenic_scores", "factors", dict(limit=30, population="EUR")),
        ("discover", "insights", dict(lens="good_news", limit=20)),
        ("clinical_variants", "findings", dict(limit=25, include_sensitive=False)),
        ("list_vocabulary", "entries", dict(kind="mesh", contains="Alpha", limit=30)),
    ]
    beta = prepare_pages(root)
    cap = root / "page-budget"
    cap.write_text("100000")
    saved = {}
    with transport(mode, root) as connect:
        with connect() as send:
            session = Connection(send)
            session.initialize()
            for name, field, args in cases:
                cap.write_text("100000")
                full = session.tool(name, **args)
                check.assertIn(field, full, name)
                check.assertIsNone(full["more_results"])
                check.assertGreater(len(full[field]), 3)
                # Retain fixed fields and roughly half the items.
                budget = size(full) - size(full[field]) // 2
                cap.write_text(str(budget))
                seen = []
                request = args
                while True:
                    page = session.tool(name, **request)
                    check.assertIn(field, page, name)
                    check.assertLessEqual(size(page), budget, name)
                    check.assertTrue(page[field])
                    seen.extend(page[field])
                    check.assertLessEqual(len(seen), len(full[field]))
                    check.assertEqual(len(full[field]), page["total_matches"])
                    if not page["more_results"]:
                        break
                    check.assertTrue(page["truncated"], name)
                    request = next_args(page)
                    check.assertIn(f"Next page: {name}(", page["more_results"])
                    check.assertEqual(request["offset"], len(seen))
                    check.assertIn(f"offset={len(seen)}", page["truncation"])
                    check.assertIn(request["continuation"], page["truncation"])
                    if name in ("clinical_variants", "list_vocabulary"):
                        hooks = [s for s in page["next"] if "offset=" in s]
                        check.assertEqual(len(hooks), 1)
                        check.assertIn(hooks[0], page["more_results"])
                    saved.setdefault(name, request)
                check.assertIn(name, saved)
                check.assertEqual(seen, full[field], name)
                limit_name = "max_results" if name == "search_literature" else "limit"
                for change in (dict(continuation=None), dict(offset=1 + saved[name]["offset"]),
                               dict(continuation="wrong"), {limit_name: 1}):
                    invalid = session.tool(name, **(saved[name] | change))
                    check.assertEqual(invalid["error_type"], "invalid_continuation", name)

            cap.write_text("100000")
            # Reconnecting to an unchanged managed activation still works,
            # even in a fresh stdio process.
            with connect() as fresh_send:
                fresh_session = Connection(fresh_send)
                fresh_session.initialize()
                for name, field, _ in cases:
                    check.assertIn(field, fresh_session.tool(name, **saved[name]))
            publication.publish(beta)
            for name, request in saved.items():
                verify_reconnect(session.tool(name, **request))
        for job in ("Beta", "Alpha"):
            if job == "Alpha":
                publication.activate(root / "uploads", job)
            with connect() as send:
                current = Connection(send)
                current.initialize()
                for name, request in saved.items():
                    invalid = current.tool(name, **request)
                    check.assertEqual(invalid["error_type"], "invalid_continuation", name)
                fresh = current.tool("list_vocabulary", kind="mesh", limit=1)
                check.assertTrue(fresh["entries"][0]["name"].startswith(job))
