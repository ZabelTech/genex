"""Authenticated upload downloads on synthetic SQLite volumes."""
import asyncio
import hashlib
import os
import sqlite3
import subprocess
import sys
import threading
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, nullcontext
from pathlib import Path
from unittest.mock import patch

from fastapi.testclient import TestClient

import build_prs_precomputed
import sqlite_export
import webapp
from mcp_server import publication
from mcp_server.errors import GenoscopeError


class SQLiteDownloadTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="0", GENOME_DB=""))
        self.http = TestClient(webapp.app)
        self.addCleanup(self.http.close)
        self.url = "/download/Alpha/sqlite"
        self.path = self.publish("Alpha")

    def publish(self, job):
        directory = self.uploads / job
        directory.mkdir(parents=True)
        path = directory / "result.sqlite"
        with closing(sqlite3.connect(path)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns', 'pending')")
            db.execute("INSERT INTO meta VALUES ('subject_name', ?)", (job,))
        publication.publish(directory)
        return path

    def isolated(self, response):
        self.assertEqual(response.status_code, 200)
        directory = Path(self.enterContext(tempfile.TemporaryDirectory(dir=self.root)))
        path = directory / "download.sqlite"
        path.write_bytes(response.content)
        db = self.enterContext(closing(sqlite3.connect(path.as_uri() + "?immutable=1", uri=True)))
        self.assertEqual(db.execute("PRAGMA integrity_check").fetchall(), [("ok",)])
        meta = dict(db.execute("SELECT key,value FROM meta"))
        self.assertEqual((meta["subject_name"], meta["publication_job"]), ("Alpha", "Alpha"))
        self.assertEqual(list(directory.iterdir()), [path])
        return db

    def wal_writer(self):
        writer = self.enterContext(closing(sqlite3.connect(self.path)))
        self.assertEqual(writer.execute("PRAGMA journal_mode=WAL").fetchone()[0], "wal")
        writer.execute("PRAGMA wal_autocheckpoint=0")
        writer.execute("CREATE TABLE committed(value)")
        writer.execute("INSERT INTO committed VALUES ('first')")
        writer.commit()
        self.assertGreater(Path(str(self.path) + "-wal").stat().st_size, 0)
        return writer

    def test_committed_wal_is_part_of_standalone_download(self):
        writer = self.wal_writer()
        writer.execute("INSERT INTO committed VALUES ('uncommitted')")
        db = self.isolated(self.http.get(self.url))
        self.assertEqual(db.execute("SELECT * FROM committed").fetchall(), [("first",)])
        self.assertEqual(db.execute("PRAGMA journal_mode").fetchone(), ("delete",))

    def test_same_size_wal_change_invalidates_resume(self):
        writer = self.wal_writer()
        first = self.http.get(self.url)
        etag = first.headers["etag"]
        self.publish("Beta")
        headers = {"Range": "bytes=123-", "If-Range": etag}
        rest = self.http.get(self.url, headers=headers)
        self.assertEqual(rest.status_code, 206)
        self.assertEqual(rest.headers["etag"], etag)
        self.assertEqual(first.content[:123] + rest.content, first.content)
        with writer:
            writer.execute("UPDATE committed SET value='later'")
        fresh = self.http.get(self.url, headers=headers)
        self.assertEqual(fresh.status_code, 200)
        self.assertNotEqual(fresh.headers["etag"], etag)
        self.assertEqual(len(fresh.content), len(first.content))
        self.assertEqual(fresh.headers["etag"], f'"{hashlib.sha256(fresh.content).hexdigest()}"')
        self.assertEqual(self.isolated(fresh).execute("SELECT * FROM committed").fetchone(), ("later",))

    def test_only_exact_if_range_gets_partial_response(self):
        webapp._set("Alpha", state="done", source_filename="my sample.vcf.gz")
        first = self.http.get(self.url)
        tag = first.headers["etag"]
        self.assertEqual(first.headers["content-type"], "application/x-sqlite3")
        self.assertIn("my%20sample.sqlite", first.headers["content-disposition"])
        self.assertIn("no-store", first.headers["cache-control"])
        self.assertEqual(first.headers["accept-ranges"], "bytes")
        for validator in (None, 'W/' + tag, '"wrong"', "Mon, 14 Dec 2026 01:02:03 GMT"):
            with self.subTest(validator=validator):
                headers = {"Range": "bytes=17-42"}
                if validator:
                    headers["If-Range"] = validator
                response = self.http.get(self.url, headers=headers)
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.content, first.content)
                self.assertNotIn("content-range", response.headers)
        for span, start, end in (("17-42", 17, 43), ("-7", len(first.content) - 7, len(first.content))):
            response = self.http.get(self.url, headers={"Range": "bytes=" + span, "If-Range": tag})
            self.assertEqual(response.status_code, 206)
            self.assertEqual(response.content, first.content[start:end])
            self.assertEqual(response.headers["content-range"],
                             f"bytes {start}-{end - 1}/{len(first.content)}")
        bad = self.http.get(self.url, headers={"Range": "bytes=9999999-", "If-Range": tag})
        self.assertEqual(bad.status_code, 416)
        self.assertEqual(bad.headers["content-range"], f"bytes */{len(first.content)}")

    def test_authorization_and_publication_before_scratch(self):
        with patch.object(sqlite_export.SQLiteDownload, "_prepare") as prepare:
            with patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="1"):
                self.assertEqual(self.http.get(self.url).status_code, 401)
            self.assertEqual(self.http.get("/download/Alpha/pubmed").status_code, 404)
            with closing(sqlite3.connect(self.path)) as db:
                for key, value in (("publication_id", "a" * 32), ("publication_job", "wrong")):
                    with self.subTest(key=key):
                        original, = db.execute("SELECT value FROM meta WHERE key=?", (key,)).fetchone()
                        with db:
                            db.execute("UPDATE meta SET value=? WHERE key=?", (value, key))
                        self.assertEqual(self.http.get(self.url).status_code, 404)
                        with db:
                            db.execute("UPDATE meta SET value=? WHERE key=?", (original, key))
            prepare.assert_not_called()

    def test_build_changed_after_download_approval_blocks_backup(self):
        response = webapp.download("Alpha", "sqlite")
        # A publication ID still matches after an in-place metadata edit.
        with closing(sqlite3.connect(self.path)) as db, db:
            db.execute("UPDATE meta SET value='GRCh38' WHERE key='build'")
        with patch.object(sqlite_export, "_backup", side_effect=AssertionError("Invalid source reached backup")):
            with self.assertRaisesRegex(GenoscopeError, "meta.build"):
                response._prepare(threading.Event())
        self.assert_clean()

    def test_explicit_legacy_download_never_activates_it(self):
        before = publication.resolve(self.uploads)
        legacy = self.uploads / "legacy"
        legacy.mkdir()
        with closing(sqlite3.connect(legacy / "result.sqlite")) as db:
            db.executescript(webapp.DDL)
            with db:
                db.execute("INSERT INTO meta VALUES ('published_ns', '17')")
            self.assertEqual(self.http.get("/download/legacy/sqlite").status_code, 404)
            with db:
                db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            response = self.http.get("/download/legacy/sqlite")
            self.assertEqual(response.status_code, 200)
            path = self.root / "isolated.sqlite"
            path.write_bytes(response.content)
            with closing(sqlite3.connect(path.as_uri() + "?immutable=1", uri=True)) as copy:
                self.assertEqual(dict(copy.execute("SELECT * FROM meta")),
                                 {"published_ns": "17", "build": "GRCh37"})
            with db:
                db.execute("INSERT INTO meta VALUES ('publication_job','legacy')")
            self.assertEqual(self.http.get("/download/legacy/sqlite").status_code, 404)
        self.assertEqual(publication.resolve(self.uploads), before)

    def test_prs_refresh_commits_between_backup_steps(self):
        writer = self.wal_writer()
        writer.executescript("""
            INSERT INTO variants(chrom,pos,ref,alt,gt) VALUES ('1',100,'A','G','1/1');
            CREATE TABLE padding(data);
            INSERT INTO padding VALUES (zeroblob(2097152));
        """)
        prs = self.root / "prs.db"
        with closing(sqlite3.connect(prs)) as db:
            db.executescript("""
                CREATE TABLE prs_scores(score_id,weight_type);
                CREATE TABLE prs_models(score_id,chrom,pos,effect_allele,other_allele,
                                         weight,effect_allele_freq,ref_allele);
                INSERT INTO prs_scores VALUES ('one','beta'),('two','beta');
                INSERT INTO prs_models VALUES ('one','1',100,'G','A',1,0.2,'A'),
                                              ('two','1',100,'G','A',2,0.2,'A');
            """)
        args = ["--genome", str(self.path), "--prs", str(prs)]
        self.assertEqual(build_prs_precomputed.main(args), 0)
        query = "SELECT score_id,raw_score,catalog_sig FROM prs_precomputed ORDER BY score_id"
        before = writer.execute(query).fetchall()
        with closing(sqlite3.connect(prs)) as db, db:
            db.execute("UPDATE prs_models SET weight=weight+10")

        halfway, resume = threading.Event(), threading.Event()

        class PausingBackup(sqlite3.Connection):
            def backup(self, target, *, progress, **kwargs):
                def pause(status, remaining, total):
                    if 0 < remaining < total and not halfway.is_set():
                        halfway.set()
                        if not resume.wait(10):
                            raise TimeoutError("refresh did not complete")
                    progress(status, remaining, total)

                super().backup(target, progress=pause, **kwargs)

        connect = sqlite3.connect
        with ThreadPoolExecutor(max_workers=1) as pool, patch.object(
                sqlite3, "connect", lambda *a, **kw: connect(*a, factory=PausingBackup, **kw)):
            future = pool.submit(self.http.get, self.url)
            try:
                self.assertTrue(halfway.wait(10))
                sqlite_export.recover(self.uploads)
                self.assertTrue(list(self.path.parent.glob(".sqlite-export-*/snapshot.sqlite")))
                self.assertEqual(build_prs_precomputed.main(args), 0)
                after = writer.execute(query).fetchall()
            finally:
                resume.set()
            snapshot = self.isolated(future.result(timeout=10))
        self.assertEqual([row[1] for row in before], [2, 4])
        self.assertEqual([row[1] for row in after], [22, 24])
        self.assertEqual(snapshot.execute(query).fetchall(), before)
        self.assertEqual(snapshot.execute("SELECT * FROM committed").fetchone(), ("first",))
        self.assertEqual(self.isolated(self.http.get(self.url)).execute(query).fetchall(), after)

    def assert_clean(self):
        self.assertFalse(list(self.path.parent.glob(".sqlite-export-*")))
        self.assertEqual(publication.resolve(self.uploads).job_id, "Alpha")

    def test_low_space_and_sqlite_full_never_fall_back_to_live_file(self):
        with patch.object(sqlite_export.shutil, "disk_usage") as usage:
            usage.return_value.free = self.path.stat().st_size - 1
            self.assertEqual(self.http.get(self.url).status_code, 507)
        self.assert_clean()
        connect = sqlite3.connect

        def limited(path, *args, **kwargs):
            db = connect(path, *args, **kwargs)
            if isinstance(path, Path) and path.name == "snapshot.sqlite":
                db.execute("PRAGMA max_page_count=2")
            return db

        with patch.object(sqlite3, "connect", limited):
            self.assertEqual(self.http.get(self.url).status_code, 507)
        self.assert_clean()
        self.isolated(self.http.get(self.url))

    def test_wrong_publication_or_corrupt_snapshot_rejected_before_stream(self):
        backup = sqlite_export._backup
        for change in ("publication_id", "published_ns", "build", "index", "replace"):
            def damage(source, path, stop):
                backup(source, path, stop)
                if change == "index":
                    with closing(sqlite3.connect(path)) as db:
                        page, = db.execute("SELECT rootpage FROM sqlite_master "
                                           "WHERE name='idx_variants_pos'").fetchone()
                        size, = db.execute("PRAGMA page_size").fetchone()
                    with path.open("r+b") as out:
                        out.seek((page - 1) * size)
                        out.write(bytes(10))
                elif change == "replace":
                    self.path.rename(self.path.with_suffix(".before"))
                    self.path.write_bytes(path.read_bytes())
                else:
                    with closing(sqlite3.connect(path)) as db, db:
                        db.execute("UPDATE meta SET value='1' WHERE key=?", (change,))

            with self.subTest(change=change), patch.object(sqlite_export, "_backup", damage):
                rejected = self.http.get(self.url)
                self.assertEqual(rejected.status_code, 503)
                self.assertNotIn("etag", rejected.headers)
                self.assertNotIn(str(self.root), rejected.text)
                if change == "replace":
                    self.path.with_suffix(".before").replace(self.path)
                self.assert_clean()

    def scope(self):
        return {"type": "http", "method": "GET", "path": self.url, "headers": [],
                "query_string": b"", "scheme": "http", "server": ("testserver", 80)}

    def test_disconnect_during_integrity_check_releases_scratch(self):
        checking = threading.Event()
        interrupted = threading.Event()

        class SlowCheck(sqlite3.Connection):
            def set_progress_handler(self, handler, steps):
                def pause():
                    checking.set()
                    if handler.__self__.wait(5) and handler():
                        interrupted.set()
                        return 1
                    return 0

                super().set_progress_handler(pause, 1)

        async def receive():
            self.assertTrue(await asyncio.to_thread(checking.wait, 5))
            return {"type": "http.disconnect"}

        async def send(message):
            self.fail("Response began before verification")

        connect = sqlite3.connect
        with patch.object(sqlite3, "connect", lambda *a, **kw: connect(*a, factory=SlowCheck, **kw)):
            asyncio.run(webapp.app(self.scope(), receive, send))
        self.assertTrue(interrupted.is_set())
        self.assert_clean()

    def test_interrupted_response_closes_unlinked_file(self):
        with closing(sqlite3.connect(self.path)) as db:
            db.executescript("CREATE TABLE padding(data); INSERT INTO padding VALUES (zeroblob(2097152));")
        streams = []
        prepare = sqlite_export.SQLiteDownload._prepare

        def track(response, stop):
            result = prepare(response, stop)
            streams.append(result[0])
            return result

        async def receive():
            await asyncio.Event().wait()

        for error in (OSError, asyncio.CancelledError):
            async def send(message):
                if message["type"] == "http.response.body":
                    self.assertTrue(message["more_body"])
                    self.assertEqual(os.fstat(streams[-1].fileno()).st_nlink, 0)
                    raise error()

            with self.subTest(error=error), patch.object(sqlite_export.SQLiteDownload, "_prepare", track):
                with self.assertRaises(error):
                    asyncio.run(webapp.app(self.scope(), receive, send))
                self.assertTrue(streams[-1].closed)
                self.assert_clean()

    def test_startup_cleans_crashed_build_and_preserves_unrelated_files(self):
        result = subprocess.run([sys.executable, "-c", """
import os, sys
from pathlib import Path
import sqlite_export
backup = sqlite_export._backup
def crash(*args):
    backup(*args)
    os._exit(73)
sqlite_export._backup = crash
response = sqlite_export.SQLiteDownload(Path(sys.argv[1]), "application/x-sqlite3", "x.sqlite")
response._prepare(sqlite_export.Event())
""", str(self.path)], timeout=15)
        self.assertEqual(result.returncode, 73)
        scratch, = self.path.parent.glob(".sqlite-export-*")
        self.assertTrue((scratch / "snapshot.sqlite").is_file())
        unrelated = self.path.parent / ".literature-state"
        unrelated.mkdir()
        with patch.object(webapp, "refresh_prs_precompute"), patch.object(
                webapp.genoscope_mcp.session_manager, "run", return_value=nullcontext()):
            with TestClient(webapp.app) as client:
                self.assert_clean()
                self.assertTrue(unrelated.is_dir())
                self.isolated(client.get(self.url))
