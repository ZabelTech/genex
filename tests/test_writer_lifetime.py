"""Cross-process ownership checks on disposable uploads only."""

import fcntl
import os
import select
import signal
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from mcp_server import prs_lock, prs_store, publication
from tests.test_prs import _build_genome, _build_prs

WAIT = 30

_COMMON = """
import asyncio, io, os, sys, time
from pathlib import Path
import webapp
from mcp_server import config, publication
uploads = webapp.UPLOADS = Path(sys.argv[1])
root = config.SCRIPT_DIR = uploads.parent
os.environ["GENOME_DB"] = ""
os.environ["PRS_DB"] = str(root / "absent")
"""

_OWNER = _COMMON + """
async def main():
    print("ready", flush=True)
    if not sys.stdin.readline():
        return
    if sys.argv[2] == "refresh":
        webapp.prs_refresh.SCRIPT_DIR = root
        os.environ["PRS_DB"] = str(root / "prs.db")
    try:
        async with webapp.lifespan(webapp.app):
            if sys.argv[2] == "work":
                def body(job, source):
                    webapp._set(job, state="running")
                    webapp._run_step(job, "pmids", source.parent / "run.log",
                                     source.parent, str(root / "worker.py"), str(root))
                    webapp._set(job, state="done")
                webapp._run_job_body = body
                source = webapp.UploadFile(io.BytesIO(b"synthetic"), filename="test.vcf")
                job = (await webapp.upload(source, None, None, None, None))["job_id"]
                try:
                    webapp.clean()
                except webapp.HTTPException as exc:
                    assert exc.status_code == 409
                else:
                    raise AssertionError("owner cleanup succeeded during upload")
            else:
                job = "-"
            print("started", job, flush=True)
            sys.stdin.readline()
    except BlockingIOError:
        print("busy", flush=True)
asyncio.run(main())
"""

_WORKER = """
import os, sys, time
from pathlib import Path
root = Path(__file__).parent
(root / "worker.pid").write_text(str(os.getpid()))
(root / "ready").touch()
deadline = time.monotonic() + 60
while not (root / "release").exists():
    if time.monotonic() > deadline:
        raise TimeoutError("barrier expired")
    time.sleep(.02)
(root / "done").touch()
"""


class WriterLifetimeTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.uploads.mkdir()
        (self.root / "worker.py").write_text('from pathlib import Path\nPath("marker").touch()\n' + _WORKER)
        self.addCleanup((self.root / "release").touch)

    def launch(self, directory=None, mode="idle"):
        proc = subprocess.Popen(
            [sys.executable, "-c", _OWNER, str(directory or self.uploads), mode],
            text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE)

        def stop():
            (self.root / "release").touch()
            if proc.poll() is None:
                proc.kill()
            proc.wait(WAIT)
            proc.stdout.close()
            proc.stdin.close()

        self.addCleanup(stop)
        self.assertEqual(self.line(proc), "ready")
        return proc

    def line(self, proc):
        self.assertTrue(select.select([proc.stdout], [], [], WAIT)[0], "service barrier expired")
        return proc.stdout.readline().strip()

    def start(self, proc):
        proc.stdin.write("go\n")
        proc.stdin.flush()

    def wait_for(self, path):
        deadline = time.monotonic() + WAIT
        while not path.exists():
            self.assertLess(time.monotonic(), deadline, f"missing {path.name}")
            time.sleep(.02)

    def probe(self, code, directory=None):
        output = subprocess.check_output(
            [sys.executable, "-c", _COMMON + code, str(directory or self.uploads)],
            text=True, timeout=WAIT)
        return output.strip()

    def test_running_upload_refuses_foreign_cleanup(self):
        owner = self.launch(mode="work")
        self.start(owner)
        status, job = self.line(owner).split()
        self.assertEqual(status, "started")
        marker = self.uploads / job / "marker"
        self.wait_for(marker)
        result = self.probe("""
try:
    webapp.clean()
except webapp.HTTPException as exc:
    print(exc.status_code)
else:
    print("deleted")
""")
        self.assertEqual((result, marker.exists()), ("409", True))
        (self.root / "release").touch()
        self.wait_for(self.root / "done")
        self.start(owner)
        self.assertEqual(owner.wait(WAIT), 0)

    def test_startup_race_alias_foreign_recovery_and_clean_exit(self):
        alias = self.root / "alias"
        alias.symlink_to(self.uploads, target_is_directory=True)
        first, second = self.launch(), self.launch(alias)
        for proc in (first, second):
            self.start(proc)
        results = {self.line(proc): proc for proc in (first, second)}
        self.assertEqual(set(results), {"started -", "busy"})
        self.assertEqual(results["busy"].wait(WAIT), 0)
        scratch = self.uploads / "job" / ".sqlite-export-crashed"
        scratch.mkdir(parents=True)
        loser = self.launch(alias)
        self.start(loser)
        self.assertEqual(self.line(loser), "busy")
        self.assertTrue(scratch.exists())
        separate = self.launch(self.root / "other")
        self.start(separate)
        self.assertEqual(self.line(separate), "started -")
        self.start(results["started -"])
        self.assertEqual(results["started -"].wait(WAIT), 0)
        successor = self.launch()
        self.start(successor)
        self.assertEqual(self.line(successor), "started -")
        self.assertFalse(scratch.exists())

    def seed(self, name):
        job = self.uploads / name
        job.mkdir()
        target = job / "result.sqlite"
        _build_genome(target)
        with closing(sqlite3.connect(target)) as db, db:
            db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
        publication.publish(job)
        return target

    def wait_free(self):
        deadline = time.monotonic() + WAIT
        while True:
            try:
                with prs_lock.volume(self.uploads):
                    return
            except BlockingIOError:
                self.assertLess(time.monotonic(), deadline, "orphan still owns volume")
                time.sleep(.02)

    def test_owner_kill_does_not_release_upload_child(self):
        owner = self.launch(mode="work")
        self.start(owner)
        status, job = self.line(owner).split()
        self.assertEqual(status, "started")
        self.wait_for(self.root / "ready")
        owner.kill()
        self.assertEqual(owner.wait(WAIT), -signal.SIGKILL)
        with self.assertRaises(BlockingIOError):
            with publication.writer(self.uploads):
                self.fail("overlapped worker")
        self.assertTrue((self.uploads / job / "marker").exists())
        os.kill(int((self.root / "worker.pid").read_text()), signal.SIGKILL)
        self.wait_free()
        self.assertEqual(self.probe('print(webapp.clean()["removed"])'), "1")

    def test_orphan_refresh_finishes_before_restart(self):
        genome = self.seed("A")
        prs = self.root / "prs.db"
        _build_prs(prs)
        builder = Path(__file__).resolve().parents[1] / "build_prs_precomputed.py"
        # run_path keeps the temporary wrapper's import path. A direct builder
        # invocation puts the builder's directory first, even under isolated tests.
        (self.root / builder.name).write_text(
            _WORKER + f'\nimport runpy\nsys.path.insert(0, {str(builder.parent)!r})\n'
            f'runpy.run_path({str(builder)!r}, run_name="__main__")\n')
        owner = self.launch(mode="refresh")
        self.start(owner)
        self.assertEqual(self.line(owner), "started -")
        self.wait_for(self.root / "ready")
        owner.kill()
        self.assertEqual(owner.wait(WAIT), -signal.SIGKILL)
        loser = self.launch()
        self.start(loser)
        self.assertEqual(self.line(loser), "busy")
        self.assertFalse(prs_store.precompute_fresh(str(genome), str(prs)))
        (self.root / "release").touch()
        self.wait_free()
        self.assertTrue(prs_store.precompute_fresh(str(genome), str(prs)))
        first, second = self.launch(), self.launch()
        self.start(first)
        self.start(second)
        self.assertCountEqual([self.line(first), self.line(second)], ["started -", "busy"])

    def test_cli_writes_refused_reads_and_live_switch_retained(self):
        target = self.seed("A")
        self.seed("B")
        old = publication.resolve(self.uploads)
        before = target.read_bytes()
        prs = self.root / "prs.db"
        _build_prs(prs)
        bed = self.root / "coverage.bed"
        bed.write_text("1\t1\t2\t30\n")
        alias = self.root / "alias.sqlite"
        alias.symlink_to(target)
        owner = self.launch()
        self.start(owner)
        self.assertEqual(self.line(owner), "started -")

        def cli(args, expected):
            proc = subprocess.run([sys.executable, *args], capture_output=True, timeout=WAIT)
            self.assertEqual(proc.returncode, expected, proc.stderr[-500:])

        publish = ["-m", "mcp_server.publication", "--uploads", str(self.uploads)]
        cli([*publish, "activate", "A"], 2)
        cli([*publish, "rollback", "A"], 2)
        cli([*publish, "activate", "A", "--live", "--adopt-legacy"], 2)
        cli(["build_prs_precomputed.py", "--genome", str(alias), "--prs", str(prs)], 1)
        cli(["build_callable_regions.py", str(bed), "--genome", str(alias)], 1)
        vcf = self.root / "input.vcf"
        from tests.test_review_ingest import VCF
        vcf.write_text(VCF)
        cli(["estimate_callable_regions.py", str(vcf), "--genome", str(target)], 1)
        self.assertFalse(target.with_name("callable.estimated.bed").exists())
        self.assertEqual(self.probe("""
try:
    file = webapp.UploadFile(io.BytesIO(b"data"), filename="x")
    asyncio.run(webapp.upload(file, None, None, None, None))
except webapp.HTTPException as exc:
    print(exc.status_code, webapp.current()["active_job_id"])
"""), "409 B")
        for action in (publication.clear, lambda p: publication.reserve(p, "discard"),
                       lambda p: publication.publish(p / "A")):
            with self.assertRaises(BlockingIOError):
                action(self.uploads)
        self.assertEqual(publication.resolve(self.uploads), old)
        cli([*publish, "activate", "A", "--live"], 0)
        self.assertEqual(publication.resolve(self.uploads).job_id, "A")
        cli([*publish, "rollback", "B", "--live"], 0)
        new = publication.resolve(self.uploads)
        self.assertEqual(new.job_id, "B")
        self.assertNotEqual(new.generation, old.generation)
        self.assertEqual(target.read_bytes(), before)
        self.assertFalse(Path(str(target) + ".prs-precompute.lock").exists())
        self.start(owner)
        self.assertEqual(owner.wait(WAIT), 0)
        cli(["estimate_callable_regions.py", str(vcf), "--genome", str(target)], 0)
        self.assertTrue(target.with_name("callable.estimated.bed").exists())
        cli(["build_callable_regions.py", str(bed), "--genome", str(alias)], 0)
        cli(["build_prs_precomputed.py", "--genome", str(alias), "--prs", str(prs)], 0)
        self.assertTrue(prs_store.precompute_fresh(str(target), str(prs)))

    def test_fork_cannot_use_parent_authority(self):
        self.assertEqual(self.probe("""
from mcp_server import prs_lock
fd = prs_lock.service_owner(uploads)
assert not os.get_inheritable(fd)
pid = os.fork()
if pid == 0:
    try:
        webapp.clean()
    except webapp.HTTPException as exc:
        os._exit(0 if exc.status_code == 409 else 2)
    os._exit(1)
print(os.waitpid(pid, 0)[1])
"""), "0")

    def test_job_locks_prevent_refresh_or_export_deletion_and_wait_is_bounded(self):
        genome = self.seed("A")
        old = publication.resolve(self.uploads)
        with publication.refresh_writer(genome):
            self.assertEqual(self.probe("""
try:
    webapp.clean()
except webapp.HTTPException as exc:
    print(exc.status_code)
"""), "409")
        with patch.object(prs_lock, "LOCK_TIMEOUT", 0):
            with (self.uploads / publication.PUBLICATION_LOCK).open() as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                with self.assertRaises(BlockingIOError):
                    publication.activate(self.uploads, "A")
            with prs_lock.prs_writer_lock(genome) as acquired:
                self.assertTrue(acquired)
                with prs_lock.prs_writer_lock(genome) as nested:
                    self.assertFalse(nested)
        self.assertEqual(publication.resolve(self.uploads), old)

    def test_entrypoint_holds_through_exec_before_permission_repair(self):
        # Substitute only disposable paths and stand-ins for privileged tools.
        # Both lock acquisition and the command's exec into Python are real.
        script = (Path(__file__).resolve().parents[1] / "entrypoint.sh").read_text()
        entrypoint = self.root / "entrypoint.sh"
        entrypoint.write_text(script.replace("/data/", str(self.root) + "/"))
        probe = self.root / "repairs"
        for name, body in (
            ("find", f'echo repair >> "{probe}"'),
            ("gosu", 'shift\nexec "$@"'),
            ("uvicorn", 'exec python -c \'from pathlib import Path\n'
                        'from mcp_server import prs_lock\n'
                        'import sys\n'
                        'assert prs_lock.service_owner(Path(sys.argv[1])) == 9\n'
                        'print("started", flush=True)\ninput()\' "$1"'),
        ):
            command = self.root / name
            command.write_text("#!/bin/bash\n" + body + "\n")
            command.chmod(0o700)
        env = dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ["PATH"])
        args = ["bash", entrypoint, "uvicorn", self.uploads]
        proc = subprocess.Popen(args, text=True, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        try:
            self.assertEqual(self.line(proc), "started")
            self.assertEqual(probe.read_text(), "repair\nrepair\n")
            loser = subprocess.run(args, env=env, capture_output=True, timeout=WAIT)
            self.assertNotEqual(loser.returncode, 0)
            self.assertIn(b"BlockingIOError", loser.stderr)
            self.assertEqual(probe.read_text(), "repair\nrepair\n")
            self.start(proc)
            self.assertEqual(proc.wait(WAIT), 0)
        finally:
            if proc.poll() is None:
                proc.kill()
            proc.wait(WAIT)
            proc.stdin.close()
            proc.stdout.close()

    def test_descriptor_number_or_wrong_root_cannot_authorize_child(self):
        self.seed("A")
        proc = self.launch()
        self.start(proc)
        self.assertEqual(self.line(proc), "started -")
        for root in (self.root, self.uploads):
            fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
            try:
                env = dict(os.environ, GENOSCOPE_JOB_FD=str(fd))
                writer = subprocess.run([sys.executable, "-c", """
from pathlib import Path
import sys
from mcp_server import prs_lock
with prs_lock.genome_writer(Path(sys.argv[1])):
    raise AssertionError("unexpected child authority")
""", self.uploads / "A/result.sqlite"], env=env, pass_fds=(fd,), capture_output=True, timeout=WAIT)
                self.assertNotEqual(writer.returncode, 0)
                self.assertIn(b"BlockingIOError", writer.stderr)
            finally:
                os.close(fd)

    def test_cleanup_refuses_open_export_or_refresh(self):
        import webapp

        genome = self.seed("A")
        old = publication.resolve(self.uploads)
        with patch.object(webapp, "UPLOADS", self.uploads), patch.object(webapp, "_jobs", {}):
            prs_lock.service_owner(self.uploads)
            with publication.refresh_writer(genome), self.assertRaises(webapp.HTTPException) as busy:
                webapp.clean()
            self.assertEqual(busy.exception.status_code, 409)
            self.assertEqual(publication.resolve(self.uploads), old)
            self.assertEqual(webapp.clean()["removed"], 1)

    def test_direct_reservation_fences_synthetic_running_job_without_startup(self):
        # Original incident recipe. The process has not entered ASGI lifespan.
        import webapp

        with patch.object(webapp, "UPLOADS", self.uploads), patch.object(webapp, "_jobs", {}):
            with publication.writer(self.uploads):
                publication.reserve(self.uploads, "synthetic")
                job = self.uploads / "synthetic"
                job.mkdir()
                marker = job / "marker"
                marker.touch()
                webapp._set("synthetic", state="running")
            self.assertEqual(self.probe("""
try:
    webapp.clean()
except webapp.HTTPException as exc:
    print(exc.status_code)
else:
    print("deleted")
"""), "409")
            self.assertTrue(marker.exists())
            self.assertEqual(webapp._get("synthetic")["state"], "running")
