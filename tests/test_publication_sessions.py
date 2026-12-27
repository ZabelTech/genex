"""Synthetic sessions across real HTTP and stdio transport boundaries."""
from __future__ import annotations

import asyncio
import json
import logging
import os
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager
from pathlib import Path
from typing import Any
from unittest.mock import patch

from mcp_server import artifacts, config, publication
from tests.test_variant_identity import CATALOG_META
from tests import interface_contract


def corpus(path, label):
    from tests.test_tools import _build_pubmed

    _build_pubmed(path)
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("UPDATE articles SET title=? || title", (label + " ",))
        db.execute("UPDATE mesh SET descriptor=? || descriptor", (label + " ",))
        if label == "Beta":
            db.execute("DELETE FROM articles WHERE pmid='124'")


def complete_literature(job):
    import tarfile

    with tarfile.open(job / "fulltext.tgz", "w:gz") as archive:
        archive.add(job / "fulltext", arcname="fulltext")
    with closing(sqlite3.connect(job / "pubmed.sqlite")) as db:
        count = db.execute("SELECT count(*) FROM articles").fetchone()[0]
    artifacts.save(job, {
        "metadata": artifacts.Stage.verified(job, "metadata", artifacts.Counts(count, count, 0, 0)),
        "fulltext": artifacts.Stage.verified(job, "fulltext", artifacts.Counts(8, 6, 2, 0)),
    })


def stage(root, label, gt):
    from tests.test_tools import _build_manifest
    import webapp

    uploads = root / "uploads"
    with publication.writer(uploads):
        publication.reserve(uploads, label)
    job = uploads / label
    job.mkdir()
    with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
        db.executescript(webapp.DDL + CATALOG_META)
        db.executemany("INSERT INTO meta VALUES (?,?)", [
            ("published_ns", "pending"), ("subject_name", label), ("build", "GRCh37")])
        db.execute("INSERT INTO variants (chrom,pos,rsid,ref,alt,gt,filter,dp,gq,rsid_status) "
                   "VALUES ('1',100,'rs2','A','T',?,'PASS',30,40,'matched')", (gt,))
    corpus(job / "pubmed.sqlite", label)
    (job / "fulltext").mkdir()
    _build_manifest(job / "fulltext/manifest.sqlite")
    complete_literature(job)
    return job


def configure(root):
    """Test-only barrier after the first summary connection read."""
    from mcp_server import genome_summary

    config.SCRIPT_DIR = root
    if (root / "page-budget").exists():
        config.max_response_chars = lambda: int((root / "page-budget").read_text())
    metadata = genome_summary.meta_values

    def barrier(label: str) -> None:
        if (root / "pause").exists():
            ready = root / "ready.tmp"
            ready.write_text(label)
            ready.replace(root / "ready")
            deadline = time.monotonic() + 30
            while (root / "pause").exists():
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"{label} barrier")
                time.sleep(0.01)

    def pause(conn: sqlite3.Connection) -> dict[str, str | None]:
        result = metadata(conn)
        barrier(str(result.get("subject_name")))
        return result

    genome_summary.meta_values = pause

    if (root / "score-pages").exists():
        from mcp_server import polygenic_scores
        from mcp_server.schemas import PrsOut

        read = polygenic_scores.read_scores

        def pause_scores(*args: Any, **kwargs: Any) -> PrsOut:
            # Release all SQLite read transactions before the test runs the writer.
            try:
                return read(*args, **kwargs)
            finally:
                barrier("scores")

        polygenic_scores.read_scores = pause_scores


def checked_tool_result(result):
    if result.get("isError"):
        raise AssertionError(result)
    blocks = result["content"]
    if len(blocks) != 1 or blocks[0].get("type") != "text":
        raise AssertionError("expected exactly one text result")
    value = result["structuredContent"]["result"]
    text = json.loads(blocks[0]["text"])
    # Python equality equates true with 1. Compare their JSON representations.
    if json.dumps(text, sort_keys=True, allow_nan=False) != json.dumps(value, sort_keys=True, allow_nan=False):
        raise AssertionError("text and structured result disagree")
    return value


class Connection:
    def __init__(self, send):
        self.send = send
        self.sequence = 0

    def initialize(self):
        init = self.request("initialize", protocolVersion="2025-06-18", capabilities={},
                            clientInfo={"name": "local-check", "version": "1"})
        if any(name in init["instructions"] for name in ("Alpha", "Beta")):
            raise AssertionError("subject in instructions")
        self.send(dict(jsonrpc="2.0", method="notifications/initialized", params={}))

    def request(self, method, **params):
        self.sequence += 1
        response = self.send(dict(jsonrpc="2.0", id=self.sequence, method=method, params=params))
        if response.get("id") != self.sequence or "result" not in response:
            raise AssertionError(response)
        return response["result"]

    def tool(self, name, **kwargs):
        result = self.request("tools/call", name=name, arguments=kwargs)
        value = checked_tool_result(result)
        _observations.append(("tool", value.get("error_type", "success")))
        return value

    def resource(self, uri):
        result = self.request("resources/read", uri="genome://" + uri)
        value = json.loads(result["contents"][0]["text"])
        _observations.append(("resource", value.get("error_type", "success")))
        return value


@contextmanager
def transport(mode, root):
    if mode == "http":
        import webapp
        from fastapi.testclient import TestClient

        configure(root)
        webapp.UPLOADS = root / "uploads"
        with TestClient(webapp.app, base_url="http://127.0.0.1:8000") as client:
            yield lambda: interface_contract.http_connection(client)
    else:
        setup = ("from tests.test_publication_sessions import configure, Path\n"
                 f"configure(Path({str(root)!r}))")
        yield lambda: interface_contract.stdio_connection(setup=setup)


def verify_reconnect(payload):
    if not (payload.get("error") and payload.get("entity") == "genome"
            and payload.get("error_type") == "reconnect_required"
            and "new MCP session" in payload["suggestion"]):
        raise AssertionError(f"Expected structured reconnect, received {payload!r}")


def exercise(mode, root, *, restarted=False):
    check = unittest.TestCase()
    search = dict(query="pagingdoc", max_results=1, order_by="year")
    with transport(mode, root) as connect:
        if restarted:
            with connect() as send:
                current = Connection(send)
                current.initialize()
                check.assertEqual(current.tool("genome_summary")["subject"]["name"], "Alpha")
            from tests.test_coverage_recovery import corrupt, seed

            genome = seed(root, "callable\t30")
            with connect() as send:
                current = Connection(send)
                current.initialize()
                check.assertEqual(current.resource("variants/rs1")["region_mean_dp"], 30)
                scores = current.tool("polygenic_scores", population="EUR")
                check.assertEqual(scores["factors"][0]["variants_used"], 9)
                corrupt(genome)
                verify_reconnect(current.tool("genome_summary"))
            return "restart"

        alpha = stage(root, "Alpha", "0/1")
        beta = stage(root, "Beta", "1/1")
        with connect() as send:
            empty = Connection(send)
            empty.initialize()
            check.assertEqual(empty.tool("query_variant", rsid="rs2")["error_type"], "not_found")
            check.assertEqual(empty.resource("prs/topics")["entity"], "prs")
            publication.publish(alpha)
            verify_reconnect(empty.tool("query_variant", rsid="rs2"))
            check.assertEqual(empty.tool("list_vocabulary", kind="prs_topics")["entity"], "prs")

        with connect() as send1, connect() as send2:
            first, second = Connection(send1), Connection(send2)
            first.initialize()
            check.assertEqual(first.tool("query_variant", rsid="rs2")["variants"][0]["gt"], "0/1")
            check.assertEqual(first.resource("variants/rs2")["variants"][0]["gt"], "0/1")
            check.assertEqual(first.resource("region/1/100/100")["variants"][0]["gt"], "0/1")
            check.assertEqual(first.tool("search_literature", **search)["articles"][0]["title"],
                              "Alpha pagingdoc one")
            check.assertEqual(first.resource("mesh")["descriptors"][0]["descriptor"], "Alpha Humans")
            second.initialize()
            # Publish before second's very first call and during first's read.
            with ThreadPoolExecutor(max_workers=1) as pool:
                (root / "pause").touch()
                future = pool.submit(first.tool, "genome_summary")
                try:
                    deadline = time.monotonic() + 30
                    while not (root / "ready").exists():
                        if future.done():
                            raise AssertionError(future.result())
                        if time.monotonic() > deadline:
                            raise TimeoutError("summary never reached the metadata read")
                        time.sleep(0.01)
                    check.assertEqual((root / "ready").read_text(), "Alpha")
                    publication.publish(beta)
                    verify_reconnect(second.tool("query_variant", rsid="rs2"))
                finally:
                    (root / "pause").unlink()
                result = future.result(timeout=30)
                check.assertEqual(result["subject"]["name"], "Alpha")
                check.assertEqual(result["annotation"]["literature_articles"], 8)
            verify_reconnect(first.tool("query_variant", rsid="rs2"))
            verify_reconnect(first.tool("search_literature", offset=1, **search))
            verify_reconnect(first.tool("list_vocabulary", kind="mesh"))
            for uri in ("variants/rs2", "region/1/100/100", "region/GRCh37/1/100/100",
                        "literature/125", "mesh", "findings/rs2"):
                verify_reconnect(first.resource(uri))
            check.assertEqual(first.resource("prs/topics")["entity"], "prs")
            with connect() as send3:
                third = Connection(send3)
                if mode == "stdio":
                    # Prove the server has already started before activating
                    # the generation that must be bound at initialize.
                    third.request("ping")
                    publication.activate(root / "uploads", "Beta")
                third.initialize()
                check.assertEqual(third.tool("query_variant", rsid="rs2")["variants"][0]["gt"], "1/1")
                check.assertEqual(third.tool("search_literature", **search)["articles"][0]["title"],
                                  "Beta pagingdoc one")
                subprocess.run([sys.executable, "-m", "mcp_server.publication", "rollback",
                                "Alpha", "--uploads", str(root / "uploads"), "--live"],
                               check=True, timeout=35)
                verify_reconnect(first.tool("query_variant", rsid="rs2"))
                verify_reconnect(third.resource("variants/rs2"))
        if mode == "http":
            # The HTTP transport no longer accepts requests using a disposed session.
            import httpx

            with check.assertRaises(httpx.HTTPStatusError) as gone:
                first.resource("variants/rs2")
            check.assertEqual(gone.exception.response.status_code, 404)

    return "start"


def exercise_direct_build(mode, root):
    import build_genome_summary
    import build_prs_precomputed
    from tests.test_prs import _build_genome, _build_prs

    check = unittest.TestCase()
    genome = root / "direct.sqlite"
    prs = root / "prs.db"
    _build_genome(genome)
    _build_prs(prs)

    def set_build(value):
        with closing(sqlite3.connect(genome)) as db, db:
            db.execute("DELETE FROM meta WHERE key='build'")
            if value is not None:
                db.execute("INSERT INTO meta VALUES ('build', ?)", (value,))

    set_build(None)
    with patch.dict(os.environ, GENOME_DB=str(genome), PRS_DB=str(prs)):
        # Offline callers can build either cache on a database still being staged.
        check.assertEqual(build_genome_summary.main([]), 0)
        check.assertEqual(build_prs_precomputed.main(["--genome", str(genome), "--prs", str(prs)]), 0)
        set_build("GRCh37")
        with transport(mode, root) as connect, connect() as send:
            client = Connection(send)
            client.initialize()
            for value in ("GRCh37", " hg19 ", "b37", "37"):
                set_build(value)
                result = client.tool("query_variant", chrom="chr1", pos=100)
                check.assertIsNone(result["variants"][0]["rsid"])
                check.assertEqual(result["variants"][0]["submitted_id"], "rs1")
            check.assertIsNone(client.resource("region/1/100/100")["variants"][0]["rsid"])
            check.assertEqual(client.tool("genome_summary")["variants"]["total"], 4)
            cached = client.tool("polygenic_scores", score_id="PGS_BETA")
            check.assertEqual(cached["factors"][0]["score_id"], "PGS_BETA")
            # The same initialized session and inode must recheck the metadata.
            for value in (None, "", "unknown", "GRCh38"):
                set_build(value)
                results = [client.tool("query_variant", chrom="1", pos=100),
                           client.resource("variants/rs1"), client.resource("region/1/100/100"),
                           client.tool("genome_summary"),
                           client.tool("polygenic_scores", score_id="PGS_BETA")]
                for result in results:
                    check.assertEqual((result.get("error_type"), result.get("entity")),
                                      ("error", "genome"), (value, result))
                    check.assertIn("meta.build", result["message"])
                    check.assertIn("original VCF", result["suggestion"])
                    check.assertIn("GRCh37", result["suggestion"])
            set_build("GRCh37")
            check.assertEqual(client.tool("query_variant", rsid="rs1")["error_type"], "not_found")


def exercise_held(mode, root):
    """Cold start on the persisted contradiction, then recover a verified neighbor."""
    check = unittest.TestCase()
    with transport(mode, root) as connect, connect() as send:
        client = Connection(send)
        client.initialize()
        for result in (client.tool("query_variant", chrom="1", pos=100),
                       client.tool("query_variant", chrom="1", pos=1),
                       client.resource("variants/rs1"), client.resource("region/1/1/1"),
                       client.resource("region/GRCh37/1/100/100"),
                       client.tool("genome_summary"), client.tool("polygenic_scores"),
                       client.tool("pharmacogenomics", gene="TPMT"),
                       client.tool("discover", lens="fun")):
            check.assertEqual((result.get("error"), result.get("entity")), (True, "genome"))
        if not os.getenv("GENOME_DB"):
            publication.activate(root / "uploads", "Clean")
            verify_reconnect(client.tool("genome_summary"))
            with connect() as again:
                fresh = Connection(again)
                fresh.initialize()
                check.assertEqual(fresh.tool("genome_summary")["subject"]["name"], "Clean")


_observations: list[tuple[str, str]] = []
_COMPLETION = "GENOSCOPE_SCENARIO "


def exercise_gwas(mode, root):
    from tests.test_claim_evidence import _CARCINOMA, _HEIGHT
    from tests.test_discover import build_gwas_mirror, build_world, use

    check = unittest.TestCase()
    paths = build_world(root, gwas=[_HEIGHT])
    with closing(sqlite3.connect(paths["snpedia"])) as db, db:
        db.execute("UPDATE genotype_attrs SET summary='needle umber', magnitude=6 WHERE rsid='rs102'")
        db.executemany("INSERT INTO genotype_attrs VALUES ('rs102',?,?,?,'Bad',?,'plus')",
                       [("C", "T", 5, "teal sibling"), ("T", "T", 4, "ivory non-carried")])
    (root / "page-budget").write_text("100000")
    args = dict(lens="good_news", min_evidence="D", limit=3)
    with use(paths), transport(mode, root) as connect, connect() as send:
        client = Connection(send)
        client.initialize()
        full = client.tool("query_findings", rsid="rs102")["findings"]
        check.assertEqual([f["summary"] for f in full], ["needle umber", "teal sibling"])
        for keyword, expected in (("needle", full[:1]), ("ivory", []), ("page of rs102", full)):
            page = client.tool("query_findings", rsid="rs102", keyword=keyword, limit=1)
            check.assertEqual(page["total_matches"], len(expected))
            rows = page["findings"]
            if len(expected) == 2:
                resume = interface_contract.next_args(page)
                check.assertEqual(resume["offset"], 1)
                page = client.tool("query_findings", **resume)
                rows = rows + page["findings"]
            check.assertFalse(page["more_results"])
            check.assertEqual(rows, expected)
        news = interface_contract.next_args(client.tool("discover", **args))
        fun = interface_contract.next_args(client.tool("discover", lens="fun", limit=3))
        old_fun = client.tool("discover", **fun)
        previous = client.tool("discover", **news)["insights"][0]
        check.assertEqual((previous["id"], previous["sensitivity"]), ("rs107", "health"))
        replacement = root / "updated.db"
        build_gwas_mirror(replacement, [_CARCINOMA])
        replacement.replace(paths["gwas"])
        check.assertEqual(client.tool("discover", **news)["error_type"], "invalid_continuation")
        check.assertEqual(client.tool("discover", **fun), old_fun)
        fresh = interface_contract.next_args(client.tool("discover", **args))
        changed = client.tool("discover", **fresh)["insights"][0]
        check.assertEqual((changed["id"], changed["sensitivity"]), ("rs107", "serious"))
        check.assertEqual(changed["evidence"]["associations"][0]["trait"], _CARCINOMA[2])


def checked_completion(stdout, mode, step):
    records = [json.loads(line[len(_COMPLETION):]) for line in stdout.splitlines()
               if line.startswith(_COMPLETION)]
    if len(records) != 1:
        raise AssertionError("missing or duplicate transport completion")
    record, = records
    if (record["transport"], record["scenario"]) != (mode, step):
        raise AssertionError("incorrect transport or scenario")
    if type(record["tools"]) is not int or record["tools"] < 1:
        raise AssertionError("scenario had no checked tool results")
    if step in ("start", "restart", "direct", "held", "held-direct") and record["resources"] < 1:
        raise AssertionError("scenario had no checked resource results")
    if step in ("start", "restart", "held") and not record["reconnects"]:
        raise AssertionError("scenario did not observe a reconnect")


class SessionTransportTests(unittest.TestCase):
    def isolated(self, mode):
        # The SDK's HTTP session manager runs once per process. Isolate that
        # lifetime, then start a separate server on the same synthetic volume.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(__file__).resolve().parents[1]
            env = dict(PATH=os.environ["PATH"], HOME=tmp, TMPDIR=tmp, PYTHONHASHSEED="37",
                       PYTHONNOUSERSITE="1", GENOSCOPE_USAGE_LOG="off", GENOSCOPE_REQUIRE_AUTH="0",
                       PYTHONPATH=os.pathsep.join([str(root / "tests/isolated"), str(root)]))
            if "COVERAGE_PROCESS_START" in os.environ:
                env["COVERAGE_PROCESS_START"] = os.environ["COVERAGE_PROCESS_START"]
            for step in ("start", "restart", "held", "held-direct", "pages", "direct", "refresh", "gwas"):
                result = subprocess.run(
                    [sys.executable, "-m", "tests.test_publication_sessions", mode, step],
                    env=env, cwd=root, text=True, capture_output=True, timeout=180)
                self.assertEqual(result.returncode, 0, result.stderr[-3000:])
                checked_completion(result.stdout, mode, step)

    def test_rejects_missing_mislabeled_or_duplicate_completions(self):
        record = {"transport": "http", "scenario": "start", "tools": 1, "resources": 1, "reconnects": 1}
        line = _COMPLETION + json.dumps(record)
        checked_completion(line, "http", "start")
        for invalid in ("", line + "\n" + line, line.replace("http", "stdio"),
                        line.replace("start", "restart"), _COMPLETION + json.dumps(dict(record, tools=0))):
            with self.assertRaises(AssertionError):
                checked_completion(invalid, "http", "start")

    def test_rejects_extra_text_and_boolean_integer_substitution(self):
        value = {"error": True, "entity": "genome"}
        text = {"type": "text", "text": json.dumps(value)}
        envelope = {"structuredContent": {"result": value}, "content": [text]}
        self.assertEqual(checked_tool_result(envelope), value)
        for blocks in ([], [text, text], [dict(text, text=json.dumps(dict(value, error=1)))]):
            with self.assertRaises(AssertionError):
                checked_tool_result(dict(envelope, content=blocks))

    def test_http_sessions(self):
        self.isolated("http")

    def test_stdio_sessions(self):
        self.isolated("stdio")


class SessionScopeTests(unittest.IsolatedAsyncioTestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PUBMED_DB="", FULLTEXT_MANIFEST="",
                                     GENOSCOPE_USAGE_LOG="off", PRS_DB="", SNPEDIA_DB=""))
        self.alpha = stage(self.root, "Alpha", "0/1")
        self.beta = stage(self.root, "Beta", "1/1")
        self.search = dict(query="pagingdoc", max_results=1, order_by="year")

    def initialize(self):
        session = self.enterContext(config.session_scope())
        session.initialize()
        return session

    def stale(self, result):
        verify_reconnect(result.model_dump())

    async def test_nested_workers_keep_all_pinned_inputs_until_exit(self):
        from mcp_server import resources, tools
        from mcp_server.tool_guard import tool_guard

        publication.publish(self.alpha)
        session = self.initialize()

        @tool_guard
        async def nested():
            await asyncio.to_thread(publication.publish, self.beta)
            os.environ["PUBMED_DB"] = str(self.beta / "pubmed.sqlite")
            os.environ["FULLTEXT_MANIFEST"] = str(self.beta / "fulltext/manifest.sqlite")
            source, manifest = await asyncio.gather(asyncio.to_thread(config.pubmed_db_path),
                                                     asyncio.to_thread(config.manifest_db_path))
            self.assertEqual(source, str(self.alpha / "pubmed.sqlite"))
            self.assertEqual(manifest, str(self.alpha / "fulltext/manifest.sqlite"))
            region = json.loads(await resources.region_resource("1", "100", "100"))
            self.assertEqual(region["variants"][0]["gt"], "0/1")
            return await tools.search_literature(**self.search)

        result = await nested()
        self.assertEqual(result.articles[0].title, "Alpha pagingdoc one")
        session.initialize()
        self.stale(await tools.query_variant(rsid="rs2"))

    async def test_shared_corpus_independent_of_selected_fulltext_manifest(self):
        from mcp_server import resources, tools, vocabulary

        (self.root / "data").mkdir()
        corpus(self.root / "data/pubmed.sqlite", "Shared")
        publication.publish(self.alpha)
        self.initialize()
        self.assertEqual((await tools.search_literature(**self.search)).total_matches, 2)
        publication.publish(self.beta)
        self.stale(await tools.search_literature(**self.search))
        self.assertEqual((await tools.search_literature(pmid="125")).articles[0].title,
                         "Shared pagingdoc one")
        entries = await vocabulary.list_vocabulary(kind="mesh")
        self.assertEqual(entries.entries[0].name, "Shared Humans")
        self.assertEqual(json.loads(await resources.mesh_vocabulary_resource())
                         ["descriptors"][0]["descriptor"], "Shared Humans")
        self.stale(await tools.query_variant(rsid="rs2"))

    async def test_shared_articles_serve_every_upload(self):
        """An upload brings no articles. Without the shared full-text list a keyword
        search finds nothing, although the prepared articles are on the server."""
        from mcp_server import tools
        from tests.test_tools import _build_manifest

        (self.root / "data/fulltext").mkdir(parents=True)
        corpus(self.root / "data/pubmed.sqlite", "Shared")
        _build_manifest(self.root / "data/fulltext/manifest.sqlite")
        for job in (self.alpha, self.beta):
            for name in ("pubmed.sqlite", "fulltext/manifest.sqlite"):
                (job / name).unlink()
        publication.publish(self.alpha)
        self.initialize()
        initial = await tools.search_literature(**self.search)
        self.assertEqual(initial.total_matches, 2)
        self.assertEqual(initial.articles[0].title, "Shared pagingdoc one")
        publication.publish(self.beta)
        self.assertEqual(await tools.search_literature(**self.search), initial)

    async def test_explicit_corpus_and_manifest_are_usable_without_genome(self):
        from mcp_server import resources, tools
        from tests.test_tools import _build_manifest

        shared = self.root / "shared.db"
        manifest = self.root / "shared-manifest.db"
        corpus(shared, "Shared")
        _build_manifest(manifest)
        with closing(sqlite3.connect(manifest)) as db, db:
            db.execute("DELETE FROM fulltext WHERE pmid='125'")
        os.environ.update(PUBMED_DB=str(shared), FULLTEXT_MANIFEST=str(manifest))
        self.initialize()
        initial = await tools.search_literature(**self.search)
        self.assertEqual(initial.total_matches, 1)
        self.assertEqual(initial.articles[0].title, "Shared pagingdoc two")
        publication.publish(self.alpha)
        self.stale(await tools.query_variant(rsid="rs2"))
        self.assertEqual(await tools.search_literature(**self.search), initial)
        self.assertEqual(json.loads(await resources.article_resource("125"))
                         ["articles"][0]["title"], "Shared pagingdoc one")

    async def test_local_override_cannot_mix_jobs_or_bypass_generation_check(self):
        from mcp_server import tools
        from tests.test_tools import _build_manifest

        manifest = self.root / "shared-manifest.db"
        _build_manifest(manifest)
        os.environ.update(PUBMED_DB=str(self.alpha / "pubmed.sqlite"),
                          FULLTEXT_MANIFEST=str(manifest))
        publication.publish(self.alpha)
        self.initialize()
        self.assertEqual((await tools.search_literature(**self.search)).total_matches, 2)
        publication.publish(self.beta)
        self.stale(await tools.search_literature(**self.search))
        with config.session_scope() as new:
            new.initialize()
            self.stale(await tools.search_literature(pmid="125"))
        os.environ.update(PUBMED_DB=str(self.beta / "pubmed.sqlite"),
                          FULLTEXT_MANIFEST=str(self.alpha / "fulltext/manifest.sqlite"))
        with config.session_scope() as new:
            new.initialize()
            self.stale(await tools.search_literature(**self.search))
            self.assertEqual((await tools.search_literature(pmid="125")).articles[0].title,
                             "Beta pagingdoc one")

    async def test_lost_inputs_stop_in_flight_reads_even_for_optional_features(self):
        from mcp_server import genome_summary, tools

        publication.publish(self.alpha)
        self.initialize()
        original = genome_summary.meta_values
        source = self.alpha / "pubmed.sqlite"

        def remove_after_first_read(db):
            result = original(db)
            publication.publish(self.beta)
            source.unlink()
            (self.root / "data").mkdir()
            corpus(self.root / "data/pubmed.sqlite", "Shared")
            return result

        with patch.object(genome_summary, "meta_values", side_effect=remove_after_first_read):
            self.stale(await tools.genome_summary())

    async def test_proof_loss_discards_in_flight_literature(self):
        from mcp_server import tools
        from mcp_server.tool_guard import tool_guard

        publication.publish(self.alpha)
        self.initialize()

        @tool_guard
        async def nested():
            result = await tools.search_literature(**self.search)
            self.assertEqual(result.total_matches, 2)
            with closing(sqlite3.connect(self.alpha / "result.sqlite")) as db, db:
                db.execute("DELETE FROM meta WHERE key='literature_v1'")
            return result

        self.stale(await nested())
        with config.session_scope() as restarted:
            restarted.initialize()
            self.assertTrue((await tools.search_literature(pmid="125")).error)
            self.assertIsNone((await tools.genome_summary()).annotation.literature_articles)

    async def test_removal_before_return_discards_an_in_flight_result(self):
        from mcp_server import tools
        from mcp_server.tool_guard import tool_guard

        publication.publish(self.alpha)
        self.initialize()

        @tool_guard
        async def nested():
            result = await tools.query_variant(rsid="rs2")
            self.assertEqual(result.variants[0].gt, "0/1")
            (self.alpha / "result.sqlite").unlink()
            return result

        error = await nested()
        self.assertTrue(error.error)
        self.assertEqual(error.entity, "genome")
        self.assertIn("unavailable", error.message)

    async def test_removed_genome_or_manifest_cannot_be_silently_substituted(self):
        from mcp_server import tools

        publication.publish(self.alpha)
        self.initialize()
        (self.alpha / "fulltext/manifest.sqlite").unlink()
        self.stale(await tools.search_literature(**self.search))
        self.assertEqual((await tools.search_literature(pmid="125")).articles[0].title,
                         "Alpha pagingdoc one")
        (self.alpha / "result.sqlite").unlink()
        self.stale(await tools.search_literature(pmid="125"))

    async def test_busy_retries_original_job_and_session_disposal_releases_pin(self):
        from mcp_server import tools

        publication.publish(self.alpha)
        with config.session_scope() as session:
            session.initialize()
            with closing(sqlite3.connect(self.alpha / "result.sqlite")) as db:
                db.execute("BEGIN EXCLUSIVE")
                failure = await tools.search_literature(pmid="125")
                self.assertIn("busy", failure.message)
                self.assertEqual(failure.entity, "genome")
            self.assertEqual((await tools.search_literature(pmid="125")).articles[0].title,
                             "Alpha pagingdoc one")
        self.assertIsNone(session.inputs)
        publication.publish(self.beta)
        self.assertEqual((await tools.query_variant(rsid="rs2")).variants[0].gt, "1/1")

    async def test_direct_score_refresh_preserves_session_and_atomic_swap_invalidates_it(self):
        import build_prs_precomputed
        from mcp_server import tools
        from tests.test_prs import _build_prs

        genome = self.root / "direct.db"
        replacement = self.root / "replacement.db"
        (self.alpha / "result.sqlite").replace(genome)
        (self.beta / "result.sqlite").replace(replacement)
        os.environ["GENOME_DB"] = str(genome)
        self.initialize()
        catalog = self.root / "scores.db"
        _build_prs(catalog)
        self.assertEqual(build_prs_precomputed.main(
            ["--genome", str(genome), "--prs", str(catalog)]), 0)
        self.assertEqual((await tools.query_variant(rsid="rs2")).variants[0].gt, "0/1")
        replacement.replace(genome)
        self.stale(await tools.query_variant(rsid="rs2"))
        with config.session_scope() as new:
            new.initialize()
            self.assertEqual((await tools.query_variant(rsid="rs2")).variants[0].gt, "1/1")
            genome.unlink()
            self.stale(await tools.query_variant(rsid="rs2"))


def run_scenario(mode, step):
    logging.disable(logging.INFO)
    volume = Path(os.environ["TMPDIR"])
    _observations.clear()
    if step in ("held", "held-direct"):
        if step == "held-direct":
            os.environ["GENOME_DB"] = str(volume / "uploads/Old/result.sqlite")
        exercise_held(mode, volume)
        observed = "held-direct" if os.environ.get("GENOME_DB") else "held"
    elif step == "pages":
        from tests.test_pagination import exercise_pages

        exercise_pages(mode, volume / "pages")
        observed = "pages"
    elif step == "refresh":
        from tests.test_pagination import exercise_refresh

        exercise_refresh(mode, volume / "refresh")
        observed = "refresh"
    elif step == "gwas":
        exercise_gwas(mode, volume / "gwas")
        observed = "gwas"
    elif step == "direct":
        exercise_direct_build(mode, volume)
        observed = "direct"
    elif step in ("start", "restart"):
        observed = exercise(mode, volume, restarted=step == "restart")
    else:
        raise ValueError(f"unknown transport scenario {step}")
    print(_COMPLETION + json.dumps(dict(
        transport=mode, scenario=observed, tools=sum(kind == "tool" for kind, _ in _observations),
        resources=sum(kind == "resource" for kind, _ in _observations),
        reconnects=sum(outcome == "reconnect_required" for _, outcome in _observations))))


if __name__ == "__main__":
    # Use one module instance for Connection, including calls from test_pagination.
    from tests.test_publication_sessions import run_scenario as run

    run(*sys.argv[1:])
