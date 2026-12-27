"""Durable selection and crash recovery on disposable synthetic volumes."""

import asyncio
import io
import json
import os
import shutil
import subprocess
import sys
import threading
import sqlite3
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from fastapi import HTTPException, UploadFile

import webapp
from mcp_server import config, coordinates, publication, tools
from mcp_server.errors import GenoscopeError


INVALID_BUILDS = ((), (None,), ("   ",), ("GRCh37", "GRCh37"), ("unknown",), ("GRCh38",))


def set_build(path, values):
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("DELETE FROM meta WHERE key='build'")
        if len(values) > 1:
            # Old files can lack the uploader's primary key constraint.
            db.execute("ALTER TABLE meta RENAME TO old_meta")
            db.execute("CREATE TABLE meta AS SELECT * FROM old_meta")
            db.execute("DROP TABLE old_meta")
        db.executemany("INSERT INTO meta VALUES ('build', ?)", [(value,) for value in values])


def in_child(*args, expected=0):
    child = subprocess.run([sys.executable, *args], capture_output=True, text=True, timeout=30)
    if child.returncode != expected:
        raise AssertionError((child.returncode, child.stderr))
    return child.stdout.strip()


class ActivePublicationTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.uploads.mkdir()
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOME_DB=""))

    def stage(self, name, stamp="pending"):
        job = self.uploads / name
        job.mkdir()
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns', ?)", (stamp,))
            db.execute("INSERT INTO meta VALUES ('subject_name', ?)", (name,))
        return job

    def publish(self, name):
        job = self.stage(name)
        webapp._publish_result(job)
        return job / "result.sqlite"

    def test_direct_build_is_checked_on_the_connection_returned_to_the_reader(self):
        path = self.stage("direct") / "result.sqlite"
        selection = webapp.publication.direct(str(path))
        with closing(selection.connect()) as db:
            self.assertEqual(db.execute("SELECT value FROM meta WHERE key='build'").fetchone()[0],
                             "GRCh37")
        wrong = self.stage("wrong") / "result.sqlite"
        set_build(wrong, ("GRCh38",))
        with closing(sqlite3.connect(wrong)) as db, patch.object(
                webapp.publication, "_open", return_value=db):
            with self.assertRaisesRegex(GenoscopeError, "meta.build") as err:
                selection.connect()
            self.assertEqual(err.exception.entity, "genome")
            with self.assertRaises(sqlite3.ProgrammingError):
                db.execute("SELECT 1")

    def test_bad_build_cannot_initialize_the_registry(self):
        job = self.stage("first")
        path = job / "result.sqlite"
        set_build(path, ("GRCh38",))
        before = path.read_bytes()
        with self.assertRaisesRegex(GenoscopeError, "meta.build"):
            publication.publish(job)
        self.assertEqual(path.read_bytes(), before)
        self.assertCountEqual(self.uploads.iterdir(), [job, self.uploads / publication.PUBLICATION_LOCK])

    def test_bad_build_rejected_before_publication_or_legacy_adoption(self):
        # A marked GRCh38 job previously exposed 1:100 as GRCh37 after adoption,
        # even though the direct reader refused the very same database.
        self.publish("current")
        registry = self.uploads / publication.REGISTRY
        previous = registry.read_bytes()
        selected = self.after_restart()
        for i, values in enumerate(INVALID_BUILDS):
            for stamp in ("pending", "17"):
                with self.subTest(builds=values, stamp=stamp):
                    job = self.stage(f"candidate-{i}-{stamp}", stamp)
                    path = job / "result.sqlite"
                    with closing(sqlite3.connect(path)) as db, db:
                        db.execute("INSERT INTO variants (chrom,pos,ref,alt) VALUES ('1',100,'A','G')")
                        db.execute("INSERT INTO meta VALUES ('literature_v1','proof')")
                    set_build(path, values)
                    before = path.read_bytes()
                    with self.assertRaisesRegex(GenoscopeError, "Direct genome database.*meta.build"):
                        publication.direct(str(path)).connect().close()
                    with self.assertRaisesRegex(GenoscopeError, "meta.build"):
                        if stamp == "pending":
                            publication.publish(job)
                        else:
                            publication.activate(self.uploads, job.name, adopt_legacy=True)
                    self.assertEqual(path.read_bytes(), before)
                    self.assertEqual(registry.read_bytes(), previous)
                    self.assertEqual(self.after_restart(), selected)
                    self.assertFalse(webapp._is_done(job.name))

    def test_bad_build_blocks_rollback_and_explicit_job_access(self):
        path = self.publish("Alpha")
        self.publish("Beta")
        registry = self.uploads / publication.REGISTRY
        previous = registry.read_bytes()
        selected = self.after_restart()
        for values in INVALID_BUILDS:
            with self.subTest(builds=values):
                set_build(path, values)
                before = path.read_bytes()
                self.cli("rollback", "Alpha", expected=2)
                self.assertEqual(path.read_bytes(), before)
                self.assertEqual(registry.read_bytes(), previous)
                self.assertEqual(self.after_restart(), selected)
                self.assertIsNone(config.upload_published_ns(path))
                with self.assertRaisesRegex(GenoscopeError, "meta.build"):
                    publication.upload_identity(path)
                with self.assertRaises(HTTPException) as error:
                    webapp.download("Alpha", "sqlite")
                self.assertEqual(error.exception.status_code, 404)

    def test_corrupt_selected_build_stays_unavailable_after_restart(self):
        self.publish("Alpha")
        path = self.publish("Beta")
        selected = config.resolve_selection()
        for values in INVALID_BUILDS:
            with self.subTest(builds=values):
                set_build(path, values)
                with self.assertRaisesRegex(GenoscopeError, "meta.build"):
                    selected.connect().close()
                self.assertEqual(self.after_restart(), ["unavailable", "Beta", selected.generation, None])
                self.assertEqual(webapp.current(), {"job_id": "Beta", "active_job_id": None,
                                                    "selection_state": "unavailable"})
                status = json.loads(webapp.status("Beta").body)
                self.assertEqual((status["state"], status["downloads"]), ("error", []))
                self.assertIn("meta.build", status["message"])
                with self.assertRaises(HTTPException) as error:
                    webapp.download("Beta", "sqlite")
                self.assertEqual(error.exception.status_code, 404)

    def test_adopted_grch37_accepts_grch38_query_coordinates(self):
        job = self.stage("legacy", "17")
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.execute("INSERT INTO variants (chrom,pos,ref,alt,gt) VALUES ('1',100,'A','G','0/1')")
        self.cli("activate", "legacy", "--adopt-legacy")
        chain = self.root / "synthetic.chain"
        chain.write_text("chain 1 chr1 1000 + 200 300 chr1 1000 + 99 199 1\n100\n")
        with patch.dict(os.environ, LIFTOVER_CHAIN=str(chain)), patch.dict(coordinates._LIFTOVER):
            native = asyncio.run(tools.query_variant(chrom="1", pos=100))
            lifted = asyncio.run(tools.query_variant(chrom="1", pos=201, build="GRCh38"))
        self.assertEqual((native.variants[0].pos, native.variants[0].gt), (100, "0/1"))
        self.assertEqual(lifted.variants, native.variants)
        self.assertEqual((lifted.query_build, lifted.lifted_from), ("GRCh38", "GRCh38 1:201"))

    def test_corrupt_selected_database_never_reactivates_an_older_job(self):
        alpha = self.publish("Alpha")
        beta = self.publish("Beta")
        self.assertEqual(config.genome_db_path(), str(beta))
        beta.write_bytes(b"not sqlite")
        webapp._jobs.clear()
        with self.subTest("MCP"):
            self.assertIsNone(config.genome_db_path())
        with self.subTest("UI"):
            self.assertNotEqual(webapp.current()["job_id"], "Alpha")
        self.assertEqual(webapp.download("Alpha", "sqlite").identity, webapp.publication.upload_identity(alpha))

    def after_restart(self):
        return json.loads(in_child("-c", """
import json, sys
from pathlib import Path
from mcp_server import config

config.SCRIPT_DIR = Path(sys.argv[1])
s = config.resolve_selection()
print(json.dumps([s.state, s.job_id, s.generation, s.path]))
""", str(self.root)))

    def test_worker_exit_at_either_side_of_registry_commit(self):
        self.publish("Alpha")
        before = self.after_restart()
        script = """
import os, sys
from pathlib import Path
from mcp_server import publication

original = publication._advance
def interrupt(uploads, selected):
    if sys.argv[2] == "after":
        original(uploads, selected)
    os._exit(71)

publication._advance = interrupt
publication.publish(Path(sys.argv[1]))
"""
        beta = self.stage("Beta")
        in_child("-c", script, str(beta), "before", expected=71)
        self.assertEqual(self.after_restart(), before)
        self.assertTrue(webapp._is_done("Beta"))
        self.assertEqual(webapp.current()["active_job_id"], "Alpha")
        gamma = self.stage("Gamma")
        in_child("-c", script, str(gamma), "after", expected=71)
        state, job, generation, path = self.after_restart()
        self.assertEqual((state, job, path), ("active", "Gamma", str(gamma / "result.sqlite")))
        self.assertNotEqual(generation, before[2])
        self.assertTrue(webapp._is_done("Gamma"))
        self.assertEqual(webapp.current()["active_job_id"], "Gamma")

    def test_worker_can_lose_return_value_after_committing_activation(self):
        from tests.test_review_ingest import VCF, synthetic_annotation

        job = self.uploads / "Alpha"
        job.mkdir()
        source = job / "input.vcf"
        source.write_text(VCF)
        publish = webapp._publish_result

        def lost_reply(directory):
            publish(directory)
            raise OSError("no reply")

        with synthetic_annotation(job), patch.object(webapp, "_run_step", return_value=2), \
                patch.object(webapp, "_publish_result", side_effect=lost_reply):
            webapp._run_job_body("Alpha", source)
        self.assertTrue(webapp._is_done("Alpha"))
        self.assertEqual(self.after_restart()[:2], ["active", "Alpha"])

    def test_registry_loss_and_corruption_require_deliberate_recovery(self):
        self.publish("Alpha")
        self.publish("Beta")
        registry = self.uploads / webapp.publication.REGISTRY
        damaged = json.loads(registry.read_bytes())
        damaged["generation"] = "0" * 32
        for data in (None, b"not-json", b"[]", (json.dumps(damaged, sort_keys=True) + "\n").encode()):
            with self.subTest(data=data):
                if data is None:
                    registry.unlink()
                else:
                    registry.write_bytes(data)
                self.assertEqual(self.after_restart(), ["unavailable", None, None, None])
                self.assertIsNone(webapp.current()["active_job_id"])
                with self.assertRaisesRegex(GenoscopeError, "unavailable"):
                    config.connect_ro("genome")
                with self.assertRaises(HTTPException) as error:
                    asyncio.run(webapp.upload(UploadFile(io.BytesIO(b"data"), filename="x.vcf"),
                                              None, None, None, None))
                self.assertEqual(error.exception.status_code, 503)
                self.assertTrue(webapp._is_done("Alpha"))
        webapp.publication.activate(self.uploads, "Beta")
        self.assertEqual(self.after_restart()[:2], ["active", "Beta"])

    def test_missing_replaced_and_mismatched_results_rejected_on_every_open(self):
        alpha = self.publish("Alpha")
        beta = self.publish("Beta")
        selected = config.resolve_selection()
        self.assertEqual(selected.state, "active")
        with config.genome_scope(selected):
            with closing(config.connect_ro("genome")) as db:
                self.assertEqual(dict(db.execute("SELECT * FROM meta"))["subject_name"], "Beta")
            with closing(sqlite3.connect(beta)) as db, db:
                db.execute("UPDATE meta SET value=? WHERE key='publication_id'", ("0" * 32,))
            for action in ("mismatch", "missing", "replacement"):
                if action == "missing":
                    beta.unlink()
                if action == "replacement":
                    shutil.copyfile(alpha, beta)
                with self.subTest(action=action):
                    with self.assertRaises(GenoscopeError):
                        config.connect_ro("genome")
                    self.assertEqual(self.after_restart()[:2], ["unavailable", "Beta"])
                    self.assertIsNone(webapp.current()["active_job_id"])
                    self.assertFalse(webapp._is_done("Beta"))
                    self.assertTrue(webapp._is_done("Alpha"))
                    with self.assertRaises(GenoscopeError):
                        webapp.publication.activate(self.uploads, "Beta")
        self.assertEqual(self.after_restart()[:2], ["unavailable", "Beta"])

    def test_busy_retries_same_selection_and_unrelated_jobs_are_never_opened(self):
        older = self.publish("Alpha")
        selected = self.publish("Beta")
        before = config.resolve_selection()
        stray = self.uploads / "stray"
        stray.mkdir()
        (stray / "result.sqlite").write_bytes(b"broken")
        with closing(sqlite3.connect(older)) as writer:
            writer.execute("BEGIN EXCLUSIVE")
            with patch.object(sqlite3, "connect", wraps=sqlite3.connect) as connections:
                self.assertEqual(config.resolve_selection(), before)
                self.assertEqual(webapp.current()["active_job_id"], "Beta")
                self.assertTrue(all(call.args[0].startswith(selected.as_uri())
                                    for call in connections.call_args_list))
        with ThreadPoolExecutor(max_workers=4) as pool, closing(sqlite3.connect(selected)) as writer:
            writer.execute("BEGIN EXCLUSIVE")
            resolving = pool.submit(config.resolve_selection)
            reading = pool.submit(config.connect_ro, "genome")
            pinned = pool.submit(before.connect)
            with self.assertRaises(HTTPException) as error:
                pool.submit(webapp.current).result(timeout=1.5)
            self.assertEqual(error.exception.status_code, 503)
            self.assertEqual(resolving.result(timeout=5).state, "busy")
            with self.assertRaisesRegex(GenoscopeError, "busy"):
                reading.result(timeout=5)
            with self.assertRaisesRegex(GenoscopeError, "busy") as blocked:
                pinned.result(timeout=5)
            self.assertEqual(blocked.exception.__cause__.sqlite_errorcode, sqlite3.SQLITE_BUSY)
        self.assertEqual(config.resolve_selection(), before)
        with closing(config.connect_ro("genome")) as db:
            self.assertEqual(dict(db.execute("SELECT * FROM meta"))["publication_id"],
                             before.publication_id)

    def cli(self, action, job, *options, expected=0):
        return in_child("-m", "mcp_server.publication", "--uploads", str(self.uploads),
                        action, job, *options, expected=expected)

    def test_legacy_migration_requires_explicit_target_and_intent(self):
        self.assertEqual(config.resolve_selection().state, "empty")
        marked = self.stage("legacy", "17")
        self.stage("pending")
        self.stage("unmarked", None)
        self.assertEqual(self.after_restart(), ["migration_required", None, None, None])
        with self.assertRaisesRegex(GenoscopeError, "migration"):
            config.connect_ro("genome")
        self.cli("activate", "legacy", expected=2)
        for job in ("pending", "unmarked", "../legacy", "missing"):
            with self.subTest(job=job):
                self.cli("activate", job, "--adopt-legacy", expected=2)
                self.assertEqual(config.resolve_selection().state, "migration_required")
        self.cli("activate", "legacy", "--adopt-legacy")
        selected = config.resolve_selection()
        self.assertEqual(selected.path, str(marked / "result.sqlite"))
        self.assertRegex(selected.publication_id, r"^[0-9a-f]{32}$")
        self.assertNotEqual(selected.publication_id, selected.generation)
        self.assertEqual(webapp.clean()["removed"], 3)
        cleared = config.resolve_selection()
        self.assertEqual(cleared.state, "cleared")
        self.assertEqual(self.after_restart(), ["cleared", None, cleared.generation, None])
        (self.uploads / webapp.publication.REGISTRY).unlink()
        self.assertEqual(config.resolve_selection().state, "unavailable")

    def test_rollback_creates_a_fresh_generation_and_validates_before_switching(self):
        alpha = self.publish("Alpha")
        first = config.resolve_selection()
        beta = self.publish("Beta")
        second = config.resolve_selection()
        self.cli("rollback", "Alpha")
        third = config.resolve_selection()
        self.assertEqual(first.publication_id, third.publication_id)
        self.assertNotEqual(first.publication_id, second.publication_id)
        self.assertEqual(len({first.generation, second.generation, third.generation}), 3)
        self.assertEqual(config.genome_db_path(), str(alpha))
        self.assertTrue(webapp._is_done("Beta"))
        with closing(sqlite3.connect(beta)) as db:
            db.execute("ALTER TABLE variants DROP COLUMN gq")
        self.cli("rollback", "Beta", expected=2)
        self.assertEqual(config.resolve_selection(), third)
        copied = self.root / "copy"
        shutil.copytree(self.uploads, copied)
        self.assertEqual(webapp.publication.resolve(copied).state, "unavailable")
        restored = webapp.publication.activate(copied, "Alpha")
        self.assertEqual(restored.publication_id, first.publication_id)
        self.assertNotEqual(restored.generation, third.generation)
        self.assertEqual(webapp.publication.resolve(copied), restored)

    def test_atomic_replace_failure_preserves_previous_selection(self):
        self.publish("Alpha")
        beta = self.stage("Beta")
        first = config.resolve_selection()
        with patch.object(os, "replace", side_effect=OSError("disk full")), self.assertRaises(OSError):
            webapp._publish_result(beta)
        self.assertEqual(config.resolve_selection(), first)
        self.assertTrue(webapp._is_done("Beta"))
        self.assertFalse(list(self.uploads.glob(".new-*")))
        self.cli("activate", "Beta")
        self.assertEqual(config.resolve_selection().job_id, "Beta")

    def test_cleanup_racing_new_upload_keeps_new_files_and_activation(self):
        self.publish("Alpha")
        removing, resume = threading.Event(), threading.Event()
        remove = shutil.rmtree

        def pause(path):
            removing.set()
            if not resume.wait(10):
                raise TimeoutError("cleanup not released")
            remove(path)

        async def run():
            cleanup = asyncio.create_task(asyncio.to_thread(webapp.clean))
            try:
                self.assertTrue(await asyncio.to_thread(removing.wait, 10))
                self.assertEqual(config.resolve_selection().state, "cleared")
                source = UploadFile(io.BytesIO(b"synthetic"), filename="test.vcf")
                submit = asyncio.create_task(webapp.upload(source, None, None, None, None))
                await asyncio.sleep(0)
                self.assertFalse(submit.done())
            finally:
                resume.set()
            self.assertEqual((await cleanup)["removed"], 1)
            return (await submit)["job_id"]

        with patch.object(shutil, "rmtree", side_effect=pause), patch.object(webapp._executor, "submit"):
            job = asyncio.run(run())
        self.assertEqual(webapp._get(job)["state"], "queued")
        path = self.uploads / job
        self.assertEqual((path / "input.vcf").read_bytes(), b"synthetic")
        with closing(sqlite3.connect(path / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns', 'pending')")
        webapp._publish_result(path)
        self.assertEqual(config.resolve_selection().job_id, job)

    def test_cancellation_during_reservation_does_not_leave_a_queued_job(self):
        reserving, resume = threading.Event(), threading.Event()

        def pause(*args):
            reserving.set()
            if not resume.wait(10):
                raise TimeoutError("reservation not released")

        async def run():
            source = UploadFile(io.BytesIO(b"synthetic"), filename="test.vcf")
            submit = asyncio.create_task(webapp.upload(source, None, None, None, None))
            try:
                self.assertTrue(await asyncio.to_thread(reserving.wait, 10))
                submit.cancel()
                with self.assertRaises(asyncio.CancelledError):
                    await submit
            finally:
                resume.set()

        with patch.object(webapp.publication, "reserve", side_effect=pause):
            asyncio.run(run())
        self.assertFalse(webapp._jobs)
        self.assertEqual(list(self.uploads.iterdir()), [self.uploads / publication.PUBLICATION_LOCK])
