"""Replay the server's own calls, including the final size cap and activation checks."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import time
from typing import Any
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

    async def test_empty_wal_is_stable_but_uncheckpointed_mesh_write_invalidates(self) -> None:
        from mcp_server import vocabulary

        # A direct genome can have a mutable sibling corpus, unlike a sealed upload.
        direct = self.root / "direct.db"
        direct.write_bytes((self.job / "result.sqlite").read_bytes())
        os.environ["GENOME_DB"] = str(direct)
        path = self.root / "pubmed.sqlite"
        corpus(path, "Direct")
        with closing(sqlite3.connect(path)) as db:
            self.assertEqual(db.execute("PRAGMA journal_mode=WAL").fetchone()[0], "wal")
        wal = Path(f"{path}-wal")
        self.assertFalse(wal.exists())
        session = self.enterContext(config.session_scope())
        session.initialize()
        first = await vocabulary.list_vocabulary(kind="mesh", limit=1)
        replay = next_args(first)
        self.assertEqual(wal.stat().st_size, 0)
        with closing(sqlite3.connect(path)) as db:
            db.execute("SELECT COUNT(*) FROM mesh").fetchone()
        self.assertFalse(wal.exists())
        self.assertIn("entries", (await vocabulary.list_vocabulary(**replay)).model_dump())
        initial = config.catalog_sig(str(path))
        with closing(sqlite3.connect(path)) as db:
            db.execute("PRAGMA wal_autocheckpoint=0")
            with db:
                db.execute("UPDATE mesh SET descriptor='A ' || descriptor")
            self.assertGreater(wal.stat().st_size, 0)
            self.assertEqual(config.catalog_sig(str(path)), initial)
            _restart((await vocabulary.list_vocabulary(**replay)).model_dump())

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


class PageRefreshTests(unittest.IsolatedAsyncioTestCase):
    async def test_highlights_reject_replay_after_first_refresh(self) -> None:
        from mcp_server import prs_refresh, tools
        from mcp_server.schemas import DiscoverOut
        from tests.test_discover import _PRS_MINI, build_world, use

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        paths = build_world(root, prs=_PRS_MINI, precompute=False)
        self.enterContext(use(paths))
        self.enterContext(patch.dict(os.environ, PRS_PERF_DB=str(root / "absent"),
                                     GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""))
        with patch.object(prs_refresh, "refresh_prs_precompute", return_value=False):
            first = await tools.discover(lens="highlights", population="EUR", limit=4)
        assert isinstance(first, DiscoverOut)
        self.assertEqual(first.total_matches, 14)
        prs_refresh._run_precompute(paths["genome"], paths["prs"])
        fresh = await tools.discover(lens="highlights", population="EUR", limit=25)
        assert isinstance(fresh, DiscoverOut)
        self.assertEqual(fresh.total_matches, 16)
        replay = await tools.discover(**next_args(first))
        self.assertEqual(getattr(replay, "error_type", None), "invalid_continuation")

    async def test_new_revision_invalidates_identical_scores(self) -> None:
        import build_prs_precomputed
        from mcp_server import prs_store, tools
        from tests.test_discover import _PRS_MINI, build_world, use

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        paths = build_world(root, prs=_PRS_MINI)
        self.enterContext(use(paths))
        self.enterContext(patch.dict(os.environ, PRS_PERF_DB=str(root / "absent")))
        first = await tools.polygenic_scores(limit=1)
        request = next_args(first)
        self.assertIn("factors", (await tools.polygenic_scores(**request)).model_dump())
        previous = prs_store.current_revision()
        self.assertTrue(previous)
        self.assertEqual(build_prs_precomputed.main(
            ["--genome", paths["genome"], "--prs", paths["prs"]]), 0)
        self.assertNotEqual(prs_store.current_revision(), previous)
        replay = await tools.polygenic_scores(**request)
        self.assertEqual(getattr(replay, "error_type", None), "invalid_continuation")

    async def test_policy_change_invalidates_only_score_consumers_with_identical_order(self):
        from mcp_server import page_sources, tools
        from tests.test_discover import _PRS_MINI, build_world, use

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(use(build_world(root, prs=_PRS_MINI)))
        for tool, args in ((tools.polygenic_scores, {}), (tools.polygenic_scores, {"best_per_trait": True}),
                           (tools.discover, {"lens": "highlights"}),
                           (tools.discover, {"lens": "polygenic_extremes"}),
                           (tools.discover, {"lens": "good_news"})):
            with self.subTest(args=args):
                # Both the older coverage rule and the version that trusted a
                # bare full-length panel array can leave this row order intact.
                for previous in (1, 3):
                    with patch.object(page_sources, "PRS_POLICY_VERSION", previous):
                        replay = next_args(await tool(limit=1, **args))
                    result = await tool(**replay)
                    if args.get("lens") == "good_news":
                        self.assertTrue(result.insights)
                    else:
                        self.assertEqual(getattr(result, "error_type", None), "invalid_continuation")

    async def test_pgx_policy_changes_only_decks_even_without_prs(self):
        from mcp_server import page_sources, tools
        from tests.test_claim_evidence import pgene, pdrug, pgx_genes
        from tests.test_discover import build_world, use

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(use(build_world(root)))
        self.enterContext(pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")]),
                                    pgene("TPMT", "Poor Metabolizer", [pdrug("y", "A")])))
        current = page_sources._catalogs

        def previous(*args):
            return tuple(stamp for stamp in current(*args)
                         if stamp != ("pgx_policy", page_sources.PGX_POLICY_VERSION))

        for lens in ("actionable", "highlights", "good_news"):
            with self.subTest(lens=lens):
                args = dict(lens=lens, population="EUR", limit=1)
                first = await tools.discover(**args)
                replay = next_args(first)
                self.assertTrue((await tools.discover(**replay)).insights)
                with patch.object(page_sources, "_catalogs", side_effect=previous):
                    legacy = next_args(await tools.discover(**args))
                after_upgrade = await tools.discover(**legacy)
                with patch.object(page_sources, "PGX_POLICY_VERSION",
                                  page_sources.PGX_POLICY_VERSION + 1):
                    self.assertEqual((await tools.discover(**args)).insights, first.insights)
                    after_bump = await tools.discover(**replay)
                for result in (after_upgrade, after_bump):
                    if lens == "good_news":
                        self.assertTrue(result.insights)
                    else:
                        self.assertEqual(getattr(result, "error_type", None), "invalid_continuation")

    async def test_snapshot_actually_read_must_match_both_revision_probes(self) -> None:
        from mcp_server import prs_store, tools
        from tests.test_discover import _PRS_MINI, build_world, use

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(use(build_world(root, prs=_PRS_MINI)))
        self.enterContext(patch.dict(os.environ, PRS_PERF_DB=str(root / "absent")))
        with patch.object(prs_store, "current_revision", return_value="other"):
            _restart((await tools.polygenic_scores(limit=1)).model_dump())
            for lens in ("highlights", "polygenic_extremes"):
                _restart((await tools.discover(lens=lens, limit=1)).model_dump())

    async def test_unrelated_pages_ignore_score_only_commits(self) -> None:
        from mcp_server import prs_store, tools
        from tests.test_discover import _PRS_MINI, build_world, use
        import build_prs_precomputed

        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        paths = build_world(root, prs=_PRS_MINI, precompute=False)
        self.enterContext(use(paths))
        with patch.object(prs_store, "current_revision", side_effect=AssertionError("PRS probe")):
            good = next_args(await tools.discover(lens="good_news", limit=1))
            findings = next_args(await tools.query_findings(limit=1))
            self.assertEqual(build_prs_precomputed.main(
                ["--genome", paths["genome"], "--prs", paths["prs"]]), 0)
            self.assertTrue((await tools.discover(**good)).model_dump()["insights"])
            self.assertTrue((await tools.query_findings(**findings)).model_dump()["findings"])
            with closing(sqlite3.connect(paths["snpedia"])) as db, db:
                db.execute("UPDATE genotype_attrs SET magnitude=10 WHERE rsid='rs107'")
            _restart((await tools.discover(**good)).model_dump())
            _restart((await tools.query_findings(**findings)).model_dump())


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
            _changed_inputs(session, root, saved)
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


def _changed_inputs(session: Connection, root: Path, saved: dict[str, dict[str, Any]]) -> None:
    """Coverage of ordered findings, clinical ties and upload-local proof checks."""
    check = unittest.TestCase()
    genome = root / "uploads/Alpha/result.sqlite"
    clinical = session.tool("clinical_variants", limit=25, include_sensitive=False)
    initial = [f["id"] for f in clinical["findings"]]
    with closing(sqlite3.connect(genome)) as db, db:
        db.execute("UPDATE variants SET dp=1 WHERE chrom='7' AND pos=1000")
        db.execute("UPDATE variants SET gt='0/0' WHERE rsid='rs102'")
    current = session.tool("clinical_variants", limit=25, include_sensitive=False)
    changed = [f["id"] for f in current["findings"]]
    check.assertCountEqual(changed, initial)
    check.assertNotEqual(changed, initial)
    for name in ("clinical_variants", "query_findings"):
        _restart(session.tool(name, **saved[name]))
    # Removing the proof changes access without replacing either literature file.
    with closing(sqlite3.connect(genome)) as db:
        proof = db.execute("SELECT value FROM meta WHERE key='literature_v1'").fetchone()[0]
        with db:
            db.execute("DELETE FROM meta WHERE key='literature_v1'")
        for name in ("search_literature", "list_vocabulary"):
            _restart(session.tool(name, **saved[name]))
        with db:
            db.execute("INSERT INTO meta VALUES ('literature_v1',?)", (proof,))
    for name, field in (("search_literature", "articles"), ("list_vocabulary", "entries")):
        check.assertIn(field, session.tool(name, **saved[name]))


def _restart(page: dict[str, Any]) -> None:
    check = unittest.TestCase()
    check.assertEqual(page.get("error_type"), "invalid_continuation", page)
    check.assertEqual(page["entity"], "continuation")
    check.assertIn("first page", page["suggestion"])


def _walk(session: Connection, name: str, args: dict[str, Any], cap: Path,
          *, truncate: bool = False) -> dict[str, Any]:
    """Start over, then compare every row in wire order against one complete response."""
    check = unittest.TestCase()
    field = "insights" if name == "discover" else "factors"
    full = session.tool(name, **(args | {"limit": 25}))
    check.assertIsNone(full["more_results"])
    if truncate:
        cap.write_text(str(size(full) - size(full[field]) // 2))
    page = session.tool(name, **args)
    if truncate:
        check.assertTrue(page["truncated"])
    resume = next_args(page)
    seen = []
    while True:
        check.assertEqual(page["total_matches"], len(full[field]))
        check.assertTrue(page[field])
        seen.extend(page[field])
        check.assertLessEqual(len(seen), len(full[field]))
        if not page["more_results"]:
            break
        request = next_args(page)
        check.assertEqual(request["offset"], len(seen))
        page = session.tool(name, **request)
    cap.write_text("100000")
    check.assertEqual(seen, full[field])
    return resume


def _during_read(session: Connection, name: str, args: dict[str, Any],
                 root: Path, paths: dict[str, str], *, replacement: Path | None = None) -> None:
    """Replace the cache or genome after reading it, before the page can escape."""
    import build_prs_precomputed
    from mcp_server import prs_store

    check = unittest.TestCase()
    previous = prs_store.current_revision()
    with ThreadPoolExecutor(max_workers=1) as pool:
        (root / "ready").unlink(missing_ok=True)
        (root / "pause").touch()
        future = pool.submit(session.tool, name, **args)
        try:
            deadline = time.monotonic() + 30
            while not (root / "ready").exists():
                if future.done():
                    raise AssertionError(future.result())
                if time.monotonic() >= deadline:
                    raise TimeoutError("no PRS snapshot read")
                time.sleep(0.01)
            check.assertEqual((root / "ready").read_text(), "scores")
            if replacement:
                replacement.replace(paths["genome"])
            else:
                check.assertEqual(build_prs_precomputed.main(
                    ["--genome", paths["genome"], "--prs", paths["prs"]]), 0)
                revision = prs_store.current_revision()
                check.assertTrue(revision)
                check.assertNotEqual(revision, previous)
        finally:
            (root / "pause").unlink()
        result = future.result(timeout=30)
        if replacement:
            verify_reconnect(result)
        else:
            _restart(result)


def _equal_totals(session: Connection, paths: dict[str, str], cap: Path) -> None:
    """Same catalog, same revision, same IDs and total. Only the order changes."""
    from mcp_server import prs_store

    check = unittest.TestCase()
    cases = [
        ("polygenic_scores", "factors", "score_id", {"population": "EUR"}),
        ("discover", "insights", "id", {"lens": "polygenic_extremes", "population": "EUR"}),
        ("discover", "insights", "id", {"lens": "highlights", "population": "EUR"}),
    ]
    previous = prs_store.current_revision()
    saved = []
    for name, field, key, query in cases:
        full = session.tool(name, **query, limit=25)
        first = session.tool(name, **query, limit=1)
        saved.append(([item[key] for item in full[field]], next_args(first)))
    with closing(sqlite3.connect(paths["genome"])) as db, db:
        from mcp_server.score_stability import Bounds

        # Fabricate complete fixed scores in the same generation. A torn
        # row without matching stability evidence must now fail freshness.
        for sid, value in (("PGS030", 970.0), ("PGS031", 2000.0)):
            db.execute("UPDATE prs_precomputed SET raw_score=?,abs_sum=? WHERE score_id=?",
                       (value, value, sid))
            row = db.execute(prs_store.PRECOMPUTED_SQL + " WHERE score_id=?", (sid,)).fetchone()
            proof = Bounds(value, value, value, value, [])
            db.execute("UPDATE prs_precomputed SET stability=? WHERE score_id=?",
                       (prs_store.stability_payload(row[:-1], proof), sid))
    check.assertEqual(prs_store.current_revision(), previous)
    for (name, field, key, query), (before, replay) in zip(cases, saved, strict=True):
        fresh = session.tool(name, **query, limit=25)
        after = [item[key] for item in fresh[field]]
        check.assertCountEqual(before, after)
        check.assertNotEqual(before, after)
        _restart(session.tool(name, **replay))
        _walk(session, name, query | {"limit": 1}, cap)


def exercise_refresh(mode: str, root: Path) -> None:
    """Hold only automatic scheduling so each real refresh has a deterministic boundary."""
    import webapp
    from mcp_server import prs_refresh, prs_store
    from tests.test_discover import _PRS_MINI, build_world, use

    check = unittest.TestCase()
    paths = build_world(root, prs=_PRS_MINI, precompute=False)
    (root / "score-pages").touch()
    cap = root / "page-budget"
    cap.write_text("100000")
    query: dict[str, Any] = dict(lens="highlights", population="EUR", limit=4)
    with (use(paths), patch.object(webapp, "refresh_prs_precompute", return_value=False),
          patch.object(prs_refresh, "refresh_prs_precompute", return_value=False),
          transport(mode, root) as connect, connect() as send):
        session = Connection(send)
        session.initialize()
        first = session.tool("discover", **query)
        check.assertEqual(first["total_matches"], 14)
        stale = next_args(first)
        # A failed attempt does not publish a revision. The original deck still works.
        lock = Path(paths["genome"] + ".prs-precompute.lock")
        lock.mkdir()  # the real worker cannot open its lock for writing
        prs_refresh._run_precompute(paths["genome"], paths["prs"])
        lock.rmdir()
        check.assertIn("failed (exit 1)", (root / "prs_refresh.log").read_text())
        check.assertIsNone(prs_store.current_revision())
        check.assertEqual(session.tool("discover", **stale)["total_matches"], 14)
        _walk(session, "discover", query, cap)
        prs_refresh._run_precompute(paths["genome"], paths["prs"])
        check.assertTrue(prs_store.current_revision())
        _restart(session.tool("discover", **stale))
        full = session.tool("discover", population="EUR", limit=25)
        check.assertEqual(full["total_matches"], 16)
        ids = [row["id"] for row in full["insights"]]
        check.assertEqual((ids.count("rs107"), ids.count("PGS030")), (1, 1))
        _walk(session, "discover", query, cap)
        _equal_totals(session, paths, cap)
        # Even a rebuild of identical scores under the same catalog has a new revision.
        for name, args in [
            ("polygenic_scores", {"limit": 1, "population": "EUR"}),
            ("discover", {"limit": 1, "lens": "polygenic_extremes", "population": "EUR"}),
            ("discover", query),
        ]:
            resume = _walk(session, name, args, cap)
            _during_read(session, name, resume, root, paths)
            _restart(session.tool(name, **resume))
            _walk(session, name, args, cap)
        capped = _walk(session, "discover", query | {"limit": 25}, cap, truncate=True)
        with closing(sqlite3.connect(paths["genome"])) as db, db:
            db.execute("DELETE FROM prs_precomputed WHERE score_id='PGS030'")
        check.assertIsNone(prs_store.current_revision())
        _restart(session.tool("discover", **capped))
        missing = session.tool("polygenic_scores", population="EUR")
        check.assertEqual(missing["entity"], "prs_precomputed")
        _during_read(session, "discover", query, root, paths)
        _walk(session, "discover", query, cap)
        swap = build_world(root / "replacement")
        _during_read(session, "discover", query, root, paths, replacement=Path(swap["genome"]))
        verify_reconnect(session.tool("discover", **stale))
