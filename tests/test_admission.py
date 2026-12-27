"""Finite, synthetic fault probes for request and disk limits."""
import asyncio
import errno
import fcntl
import gzip
import io
import signal
import subprocess
import sys
from dataclasses import replace
import os
import sqlite3
import tempfile
import threading
import unittest
from concurrent.futures import Future
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import httpx
from fastapi.testclient import TestClient
from starlette.requests import ClientDisconnect

import webapp
from mcp_server import admission, publication

BOUNDARY = "synthetic"
TYPE = f"multipart/form-data; boundary={BOUNDARY}"


def body(*parts):
    result = []
    for field, value in parts:
        name = f'; filename="{field}.vcf"' if field in ("file", "coverage") else ""
        result.append(f'--{BOUNDARY}\r\nContent-Disposition: form-data; name="{field}"{name}\r\n\r\n'.encode()
                      + value + b"\r\n")
    return b"".join(result) + f"--{BOUNDARY}--\r\n".encode()


class AdmissionTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="0", GENOME_DB=""))
        self.future = Future()
        self.enterContext(patch.object(webapp._executor, "submit", return_value=self.future))
        self.addCleanup(lambda: self.future.cancel())
        self.http = TestClient(webapp.app)
        self.addCleanup(self.http.close)
        job = self.uploads / "old"
        job.mkdir(parents=True)
        self.path = job / "result.sqlite"
        with closing(sqlite3.connect(self.path)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('published_ns','pending')")
        self.old = publication.publish(job)

    def post(self, payload):
        return self.http.post("/upload", content=payload, headers={"content-type": TYPE})

    async def stream(self, data, headers=()):
        received, sent = [], []
        scope = {"type": "http", "method": "POST", "path": "/upload", "query_string": b"",
                 "scheme": "http", "server": ("testserver", 80),
                 "headers": [(b"content-type", TYPE.encode()), *headers]}

        async def receive():
            received.append(True)
            index = len(received) - 1
            if index >= len(data):
                return {"type": "http.disconnect"}
            return {"type": "http.request", "body": data[index], "more_body": index + 1 < len(data)}

        async def send(message):
            sent.append(message)

        await webapp.app(scope, receive, send)
        return sent[0]["status"], len(received)

    def test_one_upload_before_parser_even_chunked(self):
        data = body(("file", b"first"))
        self.assertEqual(self.post(data).status_code, 202)
        self.assertEqual(asyncio.run(self.stream([data])), (409, 0))
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_one_unlinked_snapshot_through_last_close(self):
        response = webapp.download("old", "sqlite")
        stream, _ = response._prepare(threading.Event())
        with stream:
            self.assertEqual(os.fstat(stream.fileno()).st_nlink, 0)
            self.assertEqual(self.http.get("/download/old/sqlite").status_code, 409)
            self.assertEqual(self.http.post("/clean").status_code, 409)
        self.assertEqual(self.http.get("/download/old/sqlite").status_code, 200)
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_unknown_and_duplicate_parts_are_not_spooled(self):
        for field in ("file", "unknown"):
            with self.subTest(field=field):
                self.assertEqual(self.post(body(("file", b"one"), (field, b"two"))).status_code, 400)
        self.assertFalse(webapp._jobs)

    def test_missing_primary_file_releases_coverage_spool_and_allows_retry(self):
        track = b"private-CANARY"
        data = body(("name", track), ("coverage", track)).replace(b"coverage.vcf", b"private-CANARY.bed")
        expected = {"detail": [{"type": "missing", "loc": ["body", "file"],
                                "msg": "Field required", "input": None}]}
        create = tempfile.TemporaryFile
        handles = []

        def spool(**kwargs):
            handles.append(create(**kwargs))
            return handles[-1]

        with patch.object(tempfile, "TemporaryFile", side_effect=spool):
            for form in (body(), body(("name", track)), data):
                with self.subTest(size=len(form)):
                    response = self.post(form)
                    self.assertEqual(response.status_code, 422)
                    self.assertEqual(response.json(), expected)
        self.assertEqual(len(handles), 1)
        self.assertTrue(handles[0].closed)
        webapp._executor.submit.assert_not_called()
        self.assertFalse(webapp._jobs)
        self.assertEqual(publication.resolve(self.uploads), self.old)
        self.assertEqual(self.post(body(("file", b"sample"))).status_code, 202)
        webapp._executor.submit.assert_called_once()

    def test_missing_file_does_not_mask_invalid_framing_or_overhead(self):
        track = b"sample"
        data = body(("coverage", track))
        wrong = [(b"content-length", str(len(data) + 1).encode())]
        chunked = [(b"transfer-encoding", b"chunked")]
        chunks = [bytes([byte]) for byte in data]
        self.assertEqual(asyncio.run(self.stream([data], wrong))[0], 400)
        self.assertEqual(self.post(data[:-3]).status_code, 400)
        self.assertEqual(self.post(data[:-2] + b"xx").status_code, 400)
        overhead = len(data) - len(track)
        for limit, expected in ((overhead - 1, 413), (overhead, 422)):
            with patch.object(admission, "limits", replace(admission.limits, framing=limit)):
                self.assertEqual(asyncio.run(self.stream(chunks, chunked)), (expected, len(chunks)))
        webapp._executor.submit.assert_not_called()
        self.assertFalse(webapp._jobs)
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_block_rounded_pair_and_fixed_files_must_fit_before_job_creation(self):
        unit = os.statvfs(self.uploads).f_frsize
        # Directory, two input blocks and one coverage block.
        payload = body(("file", b"x" * unit + b"\n"), ("coverage", b"y"))
        exact = 16 * admission.MiB + (32 + 4) * unit
        for job, files in ((unit, 35), (exact - 1, 35), (exact, 34)):
            with self.subTest(job=job, files=files), \
                    patch.object(admission, "limits", replace(admission.limits, job=job, files=files)), \
                    patch.object(publication, "reserve", wraps=publication.reserve) as reserve:
                response = self.post(payload)
                reserve.assert_not_called()
                self.assertEqual(response.status_code, 507)
                self.assertEqual(publication.resolve(self.uploads), self.old)
                self.assertEqual([x for x in self.uploads.iterdir() if x.is_dir()], [self.path.parent])
        webapp._executor.submit.assert_not_called()
        with patch.object(admission, "limits", replace(admission.limits, job=exact, files=35)):
            self.assertEqual(self.post(payload).status_code, 202)

    def test_rejected_replay_preserves_interrupted_bookmark_even_with_residue(self):
        with publication.writer(self.uploads):
            publication.reserve(self.uploads, "interrupted")
        interrupted = self.uploads / "interrupted"
        interrupted.mkdir()
        expected = {"job_id": "interrupted", "active_job_id": "old", "selection_state": "active"}
        self.assertEqual(webapp.current(), expected)
        for payload in (b"", b"\x1f\x8b", b""):
            self.assertEqual(self.post(body(("file", payload))).status_code, 400)
            self.assertEqual(webapp.current(), expected)
        with patch.object(webapp, "_save_upload", side_effect=asyncio.CancelledError), \
                self.assertRaises(asyncio.CancelledError):
            asyncio.run(webapp.upload(webapp.UploadFile(io.BytesIO(b"data"), filename="retry.vcf")))
        self.assertEqual(webapp.current(), expected)
        valid = body(("file", b"accepted"))
        with patch.object(webapp._executor, "submit", side_effect=RuntimeError), \
                patch.object(webapp.shutil, "rmtree", return_value=None):
            self.assertEqual(self.post(valid).status_code, 503)
        self.assertEqual(webapp.current(), expected)
        reply = self.post(valid)
        self.assertEqual(reply.status_code, 202)
        self.assertEqual(webapp.current(), dict(expected, job_id=reply.json()["job_id"]))
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def _store(self, during_sync):
        """Upload 100 kB in this loop and call during_sync while its file is synced."""
        data = b"x" * 100_000
        real = os.fsync

        async def run():
            loop, task = asyncio.get_running_loop(), asyncio.current_task()

            def fsync(fd):
                if os.fstat(fd).st_size == len(data):
                    during_sync(loop, task)
                return real(fd)

            with patch.object(os, "fsync", fsync):
                return await webapp.upload(webapp.UploadFile(io.BytesIO(data), filename="large.vcf"))

        return asyncio.run(run())

    def test_storing_a_file_does_not_hold_up_other_requests(self):
        """Syncing 500 MB can take seconds. The health check and other pages must go on."""
        served = []

        def other_request(loop, _):
            answered = threading.Event()
            loop.call_soon_threadsafe(answered.set)
            served.append(answered.wait(5))

        self.assertIn(self._store(other_request)["job_id"], webapp._jobs)
        self.assertEqual(served, [True])

    def test_cancelling_while_a_file_is_stored_leaves_nothing_behind(self):
        gone = threading.Event()
        self.addCleanup(gone.set)

        def cancel(loop, task):
            loop.call_soon_threadsafe(task.cancel)
            gone.wait(5)

        discard = webapp._discard_upload

        def discarded(*args):
            discard(*args)
            gone.set()  # the sync ends only after its job was removed

        with patch.object(webapp, "_discard_upload", discarded), self.assertRaises(asyncio.CancelledError):
            self._store(cancel)
        self.assertTrue(gone.is_set())
        self.assertFalse(webapp._jobs)
        self.assertEqual([x for x in self.uploads.iterdir() if x.is_dir()], [self.path.parent])
        self.assertEqual(publication.resolve(self.uploads), self.old)
        self.assertEqual(self.post(body(("file", b"retry"))).status_code, 202)

    def test_shared_job_flock_alone_blocks_cleanup_before_clear(self):
        fd = os.open(self.path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
            with admission.hold(self.uploads, "clean"):
                pass  # No other reservation could explain the following conflict.
            self.assertEqual(self.http.post("/clean").status_code, 409)
            self.assertEqual(publication.resolve(self.uploads), self.old)
            self.assertTrue(self.path.is_file())
        finally:
            os.close(fd)
        self.assertEqual(self.http.post("/clean").json(), {"ok": True, "removed": 1})
        self.assertEqual(publication.resolve(self.uploads).state, "cleared")

    def test_unknown_direct_stream_cannot_write_past_remaining_blocks(self):
        unit = os.statvfs(self.uploads).f_frsize
        cap = 16 * admission.MiB + (32 + 2) * unit
        upload = webapp.UploadFile(io.BytesIO(b"x" * (unit + 1)), filename="unknown.vcf")
        with patch.object(admission, "limits", replace(admission.limits, job=cap)), \
                patch.object(webapp.shutil, "rmtree", return_value=None), \
                self.assertRaises(webapp.HTTPException) as error:
            asyncio.run(webapp.upload(upload))
        self.assertEqual(error.exception.status_code, 507)
        saved, = self.uploads.glob("*/input.vcf")
        self.assertEqual(saved.stat().st_size, 0)
        self.assertEqual(webapp.current()["job_id"], "old")
        webapp._executor.submit.assert_not_called()
        self.assertEqual(self.post(body(("file", b"sample"))).status_code, 202)

    def test_marker_failure_cannot_release_an_enqueued_worker(self):
        from concurrent.futures import ThreadPoolExecutor

        with publication.writer(self.uploads):
            publication.reserve(self.uploads, "interrupted")
        (self.uploads / "interrupted").mkdir()
        replace_file = os.replace

        def no_promotion(source, destination):
            if destination == self.uploads / publication.LAST_UPLOAD:
                raise OSError(errno.ENOSPC, "injected marker failure")
            return replace_file(source, destination)

        payload = body(("file", b"sample"))
        with ThreadPoolExecutor(max_workers=1) as pool, patch.object(webapp, "_executor", pool), \
                patch.object(os, "replace", side_effect=no_promotion), \
                patch.object(webapp, "_run_job_body") as worker:
            self.assertEqual(self.post(payload).status_code, 507)
            pool.submit(lambda: None).result(timeout=5)
            worker.assert_not_called()
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        self.assertEqual(publication.resolve(self.uploads), self.old)
        self.assertFalse(webapp._jobs)
        self.assertEqual(self.post(payload).status_code, 202)

    def test_invalid_or_stale_receiving_marker_cannot_replace_progress(self):
        with publication.writer(self.uploads):
            publication.reserve(self.uploads, "interrupted")
        (self.uploads / "interrupted").mkdir()
        marker = self.uploads / ".receiving-upload"
        pending = self.uploads / ("a" * 32)
        for data in (b"\x00", b"../old", b"a" * 32, b"a" * 129):
            marker.write_bytes(data)
            self.assertEqual(webapp.current()["job_id"], "interrupted")
        marker.write_text(pending.name)
        pending.symlink_to(self.path.parent)
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        pending.unlink()
        # An empty target isolates the link check from the completed-result check.
        empty = self.root / "isolated-empty"
        empty.mkdir()
        pending.symlink_to(empty)
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        pending.unlink()
        pending.mkdir()
        self.assertEqual(webapp.current()["job_id"], pending.name)
        (pending / "result.sqlite").touch()
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        (pending / "result.sqlite").unlink()
        marker.unlink()
        target = self.root / "elsewhere"
        target.write_text(pending.name)
        marker.symlink_to(target)
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        self.assertEqual(self.post(body(("file", b"sample"))).status_code, 503)
        self.assertEqual(publication.resolve(self.uploads), self.old)
        webapp._executor.submit.assert_not_called()

    def test_interrupted_intake_survives_two_restarts_and_rejected_replay(self):
        script = """
import asyncio, io, os, signal, sys
from pathlib import Path
import webapp
webapp.UPLOADS = Path(sys.argv[1])
async def interrupt(path, compressed):
    if path.name == "callable.bed":
        os.kill(os.getpid(), signal.SIGKILL)
webapp._decoded = interrupt
def source():
    return webapp.UploadFile(io.BytesIO(b'sample'), filename='test.vcf')
asyncio.run(webapp.upload(source(), source()))
"""
        killed = subprocess.run([sys.executable, "-c", script, str(self.uploads)], timeout=20)
        self.assertEqual(killed.returncode, -signal.SIGKILL)
        interrupted = publication.last_upload(self.uploads)
        self.assertRegex(interrupted, r"^[0-9a-f]{32}$")
        expected = {"job_id": interrupted, "active_job_id": "old", "selection_state": "active"}
        for _ in range(2):
            webapp.sqlite_export.recover(self.uploads)
            self.assertEqual(webapp.current(), expected)
            self.assertEqual(self.http.get("/status/" + interrupted).json()["state"], "error")
            self.assertEqual(self.http.get("/download/" + interrupted + "/sqlite").status_code, 404)
            self.assertEqual(self.post(body(("file", b""))).status_code, 400)
            self.assertEqual(webapp.current(), expected)
        self.assertEqual(self.post(body(("file", b"accepted"))).status_code, 202)
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_auth_then_busy_then_cancel_cleans_unnamed_spool(self):
        partial = body(("file", b"x" * 77777))[:-18]
        data = body(("file", b"sample"))
        with patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="1"):
            self.assertEqual(asyncio.run(self.stream([data])), (401, 0))

        async def race():
            started = asyncio.Event()
            blocked = asyncio.Event()
            scope = {"type": "http", "method": "POST", "path": "/upload", "query_string": b"",
                     "headers": [(b"content-type", TYPE.encode()), (b"transfer-encoding", b"chunked")]}

            async def receive():
                if not started.is_set():
                    started.set()
                    return {"type": "http.request", "body": partial, "more_body": True}
                await blocked.wait()

            async def send(message):
                self.fail(message)

            winner = asyncio.create_task(webapp.app(scope, receive, send))
            try:
                await asyncio.wait_for(started.wait(), 2)
                self.assertEqual(await self.stream([data]), (409, 0))
                with self.assertRaises(webapp.HTTPException) as busy:
                    webapp.clean()
                self.assertEqual(busy.exception.status_code, 409)
            finally:
                winner.cancel()
                with self.assertRaises(asyncio.CancelledError):
                    await winner

        handles = []
        create = tempfile.TemporaryFile

        def spool(**kwargs):
            self.assertEqual(kwargs["dir"], self.uploads)
            handles.append(create(**kwargs))
            return handles[-1]

        with patch.object(tempfile, "TemporaryFile", side_effect=spool):
            asyncio.run(race())
        self.assertEqual(len(handles), 1)
        self.assertTrue(handles[0].closed)
        self.assertFalse(webapp._jobs)
        self.assertEqual(self.post(data).status_code, 202)

    def test_wire_limits_and_chunk_boundaries(self):
        data = body(("file", b"1234"), ("coverage", b"1234"))
        cap = len(data) - 8
        with patch.object(admission, "limits", replace(admission.limits, file=4, framing=cap)):
            self.assertEqual(self.post(body(("file", b"12345"))).status_code, 413)
            for size, expected in ((len(data) + 1, 413), (1, 400), (-1, 400)):
                headers = [(b"content-length", str(size).encode())]
                self.assertEqual(asyncio.run(self.stream([data], headers))[0], expected)
            headers = [(b"content-length", b"1"), (b"transfer-encoding", b"chunked")]
            self.assertEqual(asyncio.run(self.stream([data], headers)), (400, 0))
            short = body(("file", b"x"))
            wrong = [(b"content-length", str(len(short) + 1).encode())]
            self.assertEqual(asyncio.run(self.stream([short], wrong))[0], 400)
            self.assertEqual(asyncio.run(self.stream([data + b"x"]))[0], 413)
            self.assertEqual(asyncio.run(self.stream([data[:-3]]))[0], 400)
            self.assertFalse(webapp._jobs)
            self.assertEqual(asyncio.run(self.stream([bytes([b]) for b in data]))[0], 202)

    def test_expanding_inputs_and_fields(self):
        member = gzip.compress(b"x\n" * 4)
        for key in ("file", "coverage"):
            for payload, expected in [(member + member[:-1], 400), (member + b"bad", 400),
                                      (member + gzip.compress(b"z" * 9), 413),
                                      (member + member + member, 413)]:
                with self.subTest(key=key, expected=expected):
                    parts = [("file", b"ok")] if key == "coverage" else []
                    with patch.object(admission, "limits", replace(admission.limits, decoded=16, line=8)):
                        self.assertEqual(self.post(body(*parts, (key, payload))).status_code, expected)
        self.assertFalse(webapp._jobs)
        self.assertEqual(self.post(body(("file", b"x"), ("age", b"2" * 4097))).status_code, 413)
        self.assertEqual(self.post(body(("file", b"x"), ("age", b"20"), ("age", b"30"))).status_code, 400)
        self.assertEqual(self.post(body(("file", b"x")).replace(b"file.vcf", b"x" * 20000)).status_code, 413)
        with patch.object(admission, "limits", replace(admission.limits, decoded=16)):
            self.assertEqual(self.post(body(("file", member + member))).status_code, 202)

    def test_disk_inode_retention_and_stale_release(self):
        payload = body(("file", b"ok"))
        limits = admission.limits
        cost, count = admission.Lease(self.uploads, "upload")._cost()
        size = limits.headroom + 16 * admission.MiB + cost + count * 4096
        inodes = limits.spare + 128 + count
        for space, files in ((size - 1, inodes), (size, inodes - 1)):
            with patch.object(admission, "probe", return_value=(space, files, 4096)):
                self.assertEqual(asyncio.run(self.stream([payload])), (507, 0))
        with patch.object(admission, "probe", side_effect=OSError):
            self.assertEqual(asyncio.run(self.stream([payload])), (503, 0))
        for budget in (replace(limits, jobs=1), replace(limits, retained=limits.job),
                       replace(limits, inodes=limits.files)):
            with patch.object(admission, "limits", budget):
                self.assertEqual(asyncio.run(self.stream([payload])), (507, 0))
        self.assertEqual(publication.resolve(self.uploads), self.old)
        with patch.object(admission, "probe", return_value=(size, inodes, 4096)):
            with admission.hold(self.uploads, "upload") as first:
                with self.assertRaises(admission.Full):
                    with admission.hold(self.uploads, "export", image=4096):
                        self.fail("overcommitted shared device")
            with admission.hold(self.uploads, "upload"):
                first.release()
                self.assertEqual(asyncio.run(self.stream([payload])), (409, 0))
            self.assertEqual(self.post(payload).status_code, 202)

    def test_pressure_drop_or_quota_error_before_submit(self):
        data = body(("file", b"ok"))
        enough = (64 * admission.GiB, 100000, 4096)
        with patch.object(admission, "probe", side_effect=[enough, enough, (0, 0, 4096)]):
            self.assertEqual(self.post(data).status_code, 507)
        with patch.object(webapp, "_save_upload", side_effect=OSError(errno.EDQUOT, "quota")):
            self.assertEqual(self.post(data).status_code, 507)
        self.assertFalse(webapp._jobs)
        self.assertEqual([p for p in self.uploads.iterdir() if p.is_dir()], [self.path.parent])
        self.assertEqual(publication.resolve(self.uploads), self.old)
        self.assertEqual(self.post(data).status_code, 202)

    def test_snapshot_limit_and_readers(self):
        with patch.object(admission, "limits", replace(admission.limits, database=4096)):
            self.assertEqual(self.http.get("/download/old/sqlite").status_code, 507)
        path = self.path.parent / "input.rsid.vcf.gz"
        path.write_bytes(b"synthetic")
        download = webapp.download("old", "vcf")
        messages = []

        async def send(message):
            with self.assertRaises(webapp.HTTPException) as busy:
                webapp.clean()
            self.assertEqual(busy.exception.status_code, 409)
            messages.append(message)

        async def connected():
            await asyncio.Event().wait()  # the reader stays until the last byte

        asyncio.run(download({"type": "http", "method": "GET", "headers": []}, connected, send))
        self.assertEqual(messages[-1]["body"], b"synthetic")
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_child_enforced_file_size_and_no_catalog_derivation(self):
        directory = self.uploads / "work"
        directory.mkdir()
        (directory / "result.sqlite").touch()
        script = self.root / "writer.py"
        script.write_text("import tempfile, pathlib\n"
                          "assert pathlib.Path(tempfile.gettempdir()) == pathlib.Path.cwd()\n"
                          "try: pathlib.Path('large').write_bytes(b'x' * 8193)\n"
                          "except OSError: pass\n")
        with patch.object(admission, "limits", replace(admission.limits, database=8192)):
            with self.assertRaises(admission.Full):
                webapp._safe_step("work", "pmids", directory / "run.log", directory,
                                  lambda *_: None, str(script))
        self.assertLessEqual((directory / "large").stat().st_size, 8192)
        command = admission.prefix(directory, "annotate")
        result = subprocess.run([*command, "bash", "-c", 'echo "$(nproc):$TMPDIR"'],
                                capture_output=True, text=True, timeout=10, check=True)
        self.assertEqual(result.stdout.strip(), f"1:{directory}")
        catalog = self.root / "catalog.db"
        with closing(sqlite3.connect(catalog)) as db, db:
            db.execute("CREATE TABLE snpedia_pages(k TEXT)")
        before = catalog.read_bytes()
        with patch.dict(os.environ, SNPEDIA_DB=str(catalog)):
            status = webapp._run_step("work", "catalogs", directory / "run.log", directory,
                                      "prepare_catalogs.py", "--skip-sites")
        self.assertEqual(status, 1)
        self.assertEqual(catalog.read_bytes(), before)
        self.assertFalse((self.root / "catalog.db.genosets.tmp").exists())

    def test_steps_can_extend_a_result_of_the_promised_size(self):
        """A file limit counts from the start of the file. A limit below the size of the finished
        database stops every upload of a whole genome after hours of work, and every later refresh."""
        from mcp_server import prs_refresh

        limits = admission.limits
        directory = self.uploads / "work"
        directory.mkdir()
        for name, size in (("input.vcf.gz", limits.file), ("coverage.bed.gz", limits.file),
                           ("input.rsid.vcf.gz", limits.scratch // 6), ("result.sqlite", limits.database)):
            with (directory / name).open("wb") as file:
                file.truncate(size)  # sparse, but charged in full
        script = self.root / "writer.py"
        script.write_text("with open('result.sqlite', 'r+b') as db:\n"
                          "    db.seek(-1, 2)\n"
                          "    db.write(b'x')\n")
        for phase in ("callable", "prs_precompute", "allele_freq", "genome_summary"):
            with self.subTest(phase=phase):
                self.assertEqual(webapp._run_step("work", phase, directory / "run.log", directory, str(script)), 0)
        with self.path.open("r+b") as db:
            db.truncate(limits.database)
        with publication.refresh_writer(self.path):
            self.assertEqual(int(prs_refresh.command_prefix.get()[5]), limits.database)

    def test_annotation_of_the_largest_accepted_file_has_room_for_its_output(self):
        """The annotated copy is about as large as the upload. A smaller limit would accept
        a file, let its owner wait for the transfer and then fail it."""
        limits = admission.limits
        directory = self.uploads / "work"
        directory.mkdir()
        for name in ("input.vcf.gz", "callable.bed.gz"):
            with (directory / name).open("wb") as file:
                file.truncate(limits.file)
        self.assertGreaterEqual(int(admission.prefix(directory, "annotate")[-1]), limits.file)

    def test_killed_worker_recounts_retained_job_without_replay(self):
        script = """
import asyncio, io, os, signal, sys, threading
from pathlib import Path
import webapp
webapp.UPLOADS = Path(sys.argv[1])
def halt(job, source):
    print(job, flush=True)
    signal.pause()
webapp._run_job_body = halt
asyncio.run(webapp.upload(webapp.UploadFile(io.BytesIO(b'sample'), filename='test.vcf')))
threading.Event().wait()
"""
        child = subprocess.Popen([sys.executable, "-c", script, str(self.uploads)], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True)
        try:
            import select
            self.assertTrue(select.select([child.stdout], [], [], 20)[0])
            job = child.stdout.readline().strip()
            self.assertRegex(job, r"^[0-9a-f]{32}$")
        finally:
            child.kill()
            child.wait(10)
            child.stdout.close()
        self.assertEqual(child.returncode, -signal.SIGKILL)
        for _ in range(2):
            webapp.sqlite_export.recover(self.uploads)
            self.assertEqual(publication.resolve(self.uploads), self.old)
            self.assertEqual(webapp.current()["job_id"], job)
            status = self.http.get("/status/" + job).json()
            self.assertEqual((status["state"], status["downloads"]), ("error", []))
        with patch.object(admission, "limits", replace(admission.limits, jobs=2)):
            self.assertEqual(self.post(body(("file", b"retry"))).status_code, 507)
        self.assertEqual(self.post(body(("file", b"retry"))).status_code, 202)

    def test_idle_upload_times_out_and_never_queues(self):
        async def stalled():
            scope = {"type": "http", "method": "POST", "path": "/upload", "query_string": b"",
                     "headers": [(b"content-type", TYPE.encode())]}
            messages = []

            async def receive():
                await asyncio.Event().wait()

            async def send(message):
                messages.append(message)

            await asyncio.wait_for(webapp.app(scope, receive, send), 5)
            self.assertEqual(messages[0]["status"], 408)

        with patch.object(admission, "limits", replace(admission.limits, idle=1)):
            asyncio.run(stalled())
        self.assertFalse(webapp._jobs)
        self.assertEqual(self.post(body(("file", b"retry"))).status_code, 202)

    def in_parts(self, exchange):
        """Run one conversation of the upload page with the app."""
        async def run():
            async with httpx.AsyncClient(transport=httpx.ASGITransport(webapp.app),
                                         base_url="http://testserver") as http:
                await exchange(http)
            if webapp._transfer and webapp._transfer.result is None:
                webapp._transfer.close()  # its reservation would count against the next test

        with patch.object(webapp, "_transfer", None):
            asyncio.run(run())

    @staticmethod
    async def begin(http, size, **subject):
        reply = await http.post("/upload/parts", json={"filename": "big.vcf", "size": size, **subject})
        assert reply.status_code == 201, reply.text
        return "/upload/parts/" + reply.json()["transfer_id"]

    def test_lost_repeated_and_broken_parts_still_give_the_exact_file_once(self):
        # A line that drops long uploads must cost one part, never the file. Browsers
        # also repeat a request on their own, so a part can arrive twice.
        data = bytes(range(256)) * 40
        async def exchange(http):
            url = await self.begin(http, len(data), name="Synthetic")

            async def put(offset, part, received):
                reply = await http.put(url, params={"offset": offset}, content=part)
                self.assertEqual(reply.json(), {"received": received})

            async def broken():
                yield data[4000:5000]
                raise ClientDisconnect

            await put(0, data[:4000], 4000)
            await put(0, data[:4000], 4000)
            reply = await http.put(url, params={"offset": 4000}, content=broken())
            self.assertEqual(reply.status_code, 400)
            await put(6000, data[6000:], 4000)
            self.assertEqual((await http.post(url)).status_code, 400)
            await asyncio.gather(put(4000, data[4000:], len(data)), put(4000, data[4000:], len(data)))
            # The reply to the last request can be lost as well.
            replies = [await http.post(url) for _ in range(2)]
            self.assertEqual([r.status_code for r in replies], [202, 202])
            self.assertEqual(replies[0].json(), replies[1].json())
            job = replies[0].json()["job_id"]
            self.assertEqual((self.uploads / job / "input.vcf").read_bytes(), data)
            self.assertEqual(webapp._jobs[job]["subject_name"], "Synthetic")
            self.assertEqual((await http.post("/upload/parts", json={"filename": "b", "size": 1})).status_code, 409)

        self.in_parts(exchange)
        webapp._executor.submit.assert_called_once()

    def test_a_reloaded_page_starts_over_and_an_abandoned_upload_ends(self):
        # The page forgets its upload on reload. The old one must not block the owner.
        async def exchange(http):
            old = await self.begin(http, 6)
            self.assertEqual((await asyncio.to_thread(self.http.post, "/clean")).status_code, 409)
            url = await self.begin(http, 6)
            self.assertEqual((await http.put(old, params={"offset": 0}, content=b"old")).status_code, 404)
            with patch.object(webapp, "TRANSFER_IDLE", 0.05):
                await http.put(url, params={"offset": 0}, content=b"new")
                await asyncio.sleep(0.2)
            self.assertEqual((await http.post(url)).status_code, 404)
            with admission.hold(self.uploads, "upload"):
                pass

        self.in_parts(exchange)
        webapp._executor.submit.assert_not_called()

    def test_a_transfer_is_refused_before_its_bytes_are_sent(self):
        async def exchange(http):
            for status, change in ((400, {"size": 0}), (400, {"age": "1e2"}), (413, {"size": webapp.MAX_UPLOAD_BYTES + 1})):
                reply = await http.post("/upload/parts", json={"filename": "big.vcf", "size": 5, **change})
                self.assertEqual(reply.status_code, status)
            with patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="1"):
                self.assertEqual((await http.post("/upload/parts", json={"filename": "a", "size": 5})).status_code, 401)
            url = await self.begin(http, 5)
            with patch.object(webapp, "PART_BYTES", 5):
                self.assertEqual((await http.put(url, params={"offset": 0}, content=b"x" * 6)).status_code, 413)
            self.assertEqual((await http.put(url, params={"offset": 0}, content=b"x" * 6)).status_code, 413)
            await http.put(url, params={"offset": 0}, content=b"\x1f\x8b123")
            # A file that fails its check gives the reservation back and keeps its answer.
            self.assertEqual([(await http.post(url)).status_code for _ in range(2)], [400, 400])
            await self.begin(http, 5)

        self.in_parts(exchange)
        self.assertFalse(webapp._jobs)

    def test_a_long_check_answers_before_a_proxy_gives_up(self):
        release = threading.Event()
        save = webapp._save_upload

        async def slow(*args):
            await asyncio.to_thread(release.wait, 5)
            return await save(*args)

        async def exchange(http):
            url = await self.begin(http, 3)
            await http.put(url, params={"offset": 0}, content=b"abc")
            with patch.object(webapp, "FINISH_WAIT", 0.05):
                self.assertEqual((await http.post(url)).json(), {"job_id": None})
            release.set()
            self.assertIn((await http.post(url)).json()["job_id"], webapp._jobs)

        with patch.object(webapp, "_save_upload", slow):
            self.in_parts(exchange)

    def test_running_worker_keeps_slot_even_during_registry_reset(self):
        from concurrent.futures import ThreadPoolExecutor

        entered = threading.Event()
        release = threading.Event()

        def run(job, path):
            entered.set()
            release.wait(10)
            webapp._set(job, state="error")

        data = body(("file", b"data"))
        with ThreadPoolExecutor(max_workers=1) as pool, patch.object(webapp, "_executor", pool), \
                patch.object(webapp, "_run_job_body", run):
            try:
                self.assertEqual(self.post(data).status_code, 202)
                self.assertTrue(entered.wait(5))
                with webapp._jobs_lock:
                    webapp._jobs.clear()
                self.assertEqual(asyncio.run(self.stream([data])), (409, 0))
            finally:
                release.set()
        self.assertEqual(self.post(data).status_code, 202)

    def test_storage_loss_inside_optional_work_aborts_pending_publication(self):
        from tests.test_review_ingest import VCF, synthetic_annotation

        job = self.uploads / "pending"
        job.mkdir()
        source = job / "input.vcf"
        source.write_text(VCF)

        def step(job_id, phase, *args):
            if phase == "allele_freq":
                raise OSError(errno.ENOSPC, "injected")
            return 0

        with admission.hold(self.uploads, "upload", directory=job), synthetic_annotation(job), \
                patch.object(webapp, "_run_step", step):
            webapp._run_job_body(job.name, source)
        status = self.http.get("/status/pending").json()
        self.assertEqual((status["state"], status["downloads"]), ("error", []))
        self.assertIn("Storage", status["message"])
        self.assertEqual(publication.resolve(self.uploads), self.old)

    def test_refresh_accounts_for_growth_and_releases_after_failure(self):
        from mcp_server import prs_refresh

        with patch.object(admission, "limits", replace(admission.limits, retained=admission.limits.refresh)):
            with self.assertRaises(admission.Full):
                with publication.refresh_writer(self.path):
                    self.fail("overcommitted permanent refresh growth")
        with patch.object(admission, "probe", return_value=(0, 0, 4096)):
            with self.assertRaises(admission.Full):
                with publication.refresh_writer(self.root / "direct.db"):
                    self.fail("overcommitted direct genome")
        with self.assertRaisesRegex(RuntimeError, "injected"):
            with publication.refresh_writer(self.path):
                self.assertTrue(prs_refresh.command_prefix.get())
                with self.assertRaises(BlockingIOError):
                    with publication.refresh_writer(self.path):
                        self.fail("overlapping refresh")
                raise RuntimeError("injected")
        self.assertFalse(prs_refresh.command_prefix.get())
        with publication.refresh_writer(self.path):
            self.assertTrue(prs_refresh.command_prefix.get())

    def test_reject_changed_or_unknown_storage_without_following_links(self):
        with self.assertRaises(ValueError):
            replace(admission.limits, jobs=0)
        data = body(("file", b"data"))
        link = self.uploads / "old" / "link"
        link.symlink_to(self.root)
        self.assertEqual(asyncio.run(self.stream([data])), (503, 0))
        link.unlink()
        with admission.hold(self.uploads, "upload") as lease:
            alias = self.root / "alias"
            alias.symlink_to(self.uploads)
            with self.assertRaises(BlockingIOError):
                with admission.hold(alias, "upload"):
                    self.fail("aliased uploads bypassed slot")
            with patch.object(admission, "identity", return_value=(-1, -1)):
                with self.assertRaises(OSError):
                    lease.check()
        self.assertEqual(self.post(data).status_code, 202)

    def test_browser_empty_optional_file_does_not_authorize_payload(self):
        def form(value):
            return body(("file", b"sample"), ("coverage", value)).replace(b"coverage.vcf", b"")

        self.assertEqual(self.post(form(b"unexpected")).status_code, 400)
        response = self.post(form(b""))
        self.assertEqual(response.status_code, 202)
        self.assertIsNone(webapp._coverage_track(self.uploads / response.json()["job_id"]))
