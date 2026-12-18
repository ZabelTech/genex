"""One PRS publisher per genome, including upload vs. background refresh."""
import fcntl
import io
import multiprocessing
import signal
import sqlite3
import tempfile
import unittest
from contextlib import closing, redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import build_prs_precomputed as builder
from tests.test_prs import _build_genome, _build_prs

WAIT = 30


def _worker(args, channel, first):
    """Run the real builder. Pause the first publisher just before commit."""
    connect, flock = sqlite3.connect, fcntl.flock

    def wait_for_parent():
        if not channel.poll(WAIT) or channel.recv() != "continue":
            raise RuntimeError("parent did not release barrier")

    def acquire(lock, operation):
        if not first:
            # Prove actual contention before allowing the parent to release writer one.
            try:
                flock(lock, operation | fcntl.LOCK_NB)
            except BlockingIOError:
                channel.send("contended")
            else:
                raise AssertionError("first process did not hold the lock")
        flock(lock, operation)
        if not first:
            channel.send("acquired")
            wait_for_parent()  # parent inspects the last committed rows

    class Publication(sqlite3.Connection):
        def executemany(self, sql, rows):
            result = super().executemany(sql, rows)
            if "INSERT INTO prs_precomputed" in sql:
                if not self.in_transaction:
                    raise AssertionError("publication outside transaction")
                channel.send("staged")
                if first:
                    wait_for_parent()
            return result

    def observe(*args, **kwargs):
        return connect(*args, factory=Publication, **kwargs)

    with channel, patch.object(fcntl, "flock", acquire), \
            patch.object(sqlite3, "connect", observe), redirect_stdout(io.StringIO()), \
            patch.object(builder, "_precompute", wraps=builder._precompute) as calculate:
        result = builder.main(args)
        channel.send(("done", calculate.call_count))
    raise SystemExit(result)


class PrsLockTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.genome, self.prs = str(root / "genome.db"), str(root / "prs.db")
        self.sidecar = Path(self.genome + ".prs-precompute.lock")
        self.args = ["--genome", self.genome, "--prs", self.prs]
        self.enterContext(redirect_stdout(io.StringIO()))
        _build_genome(self.genome)
        _build_prs(self.prs)
        self.assertEqual(builder.main(self.args), 0)
        self.fresh = self.rows()
        self.assertEqual(len(self.fresh), 4)

    def rows(self):
        with closing(sqlite3.connect(self.genome)) as db:
            return db.execute("SELECT * FROM prs_precomputed ORDER BY score_id").fetchall()

    def make_stale(self):
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET catalog_sig='old', raw_score=-42")
        self.assertFalse(builder.precompute_fresh(self.genome, self.prs))

    def check_run(self, expected, *, failure=None, conditional=True, writes=0, message=""):
        before = Path(self.genome).read_bytes()
        rows = self.rows()
        opened = []

        def open_lock(*args, **kwargs):
            if failure == "open":
                raise PermissionError
            opened.append(open(*args, **kwargs))
            return opened[-1]

        args = self.args + (["--if-stale"] if conditional else [])
        with patch.object(builder, "open", open_lock, create=True), \
                patch.object(fcntl, "flock", wraps=fcntl.flock,
                             side_effect=OSError if failure == "flock" else None) as lock, \
                patch.object(builder, "_precompute", wraps=builder._precompute) as calculate, \
                patch.object(builder, "_score_models", wraps=builder._score_models) as score, \
                redirect_stderr(io.StringIO()) as err:
            result = builder.main(args)
        self.assertEqual(calculate.call_count, writes)
        self.assertEqual(score.call_count, writes * len(self.fresh))
        self.assertEqual(result, expected)
        self.assertIn(message, err.getvalue())
        if failure == "flock":
            lock.assert_called_once_with(opened[0], fcntl.LOCK_EX)
        self.assertTrue(all(handle.closed for handle in opened))
        self.assertEqual(self.rows(), self.fresh if writes else rows)
        if not writes:
            self.assertEqual(Path(self.genome).read_bytes(), before)

    def test_missing_catalog_skips(self):
        Path(self.prs).unlink()
        self.check_run(2, conditional=False)

    def test_failed_lock_blocks_required_write(self):
        for failure in ("open", "flock"):
            with self.subTest(failure=failure, cache="fresh"):
                self.check_run(1, failure=failure, conditional=False, message="lock")
        for failure in ("open", "flock"):
            with self.subTest(failure=failure, cache="stale"):
                self.make_stale()
                self.check_run(1, failure=failure, message="lock")

    def test_fresh_validates_schema_with_or_without_lock(self):
        for failure in (None, "open", "flock"):
            with self.subTest(failure=failure, compatible=True):
                self.check_run(0, failure=failure)
        with closing(sqlite3.connect(self.genome)) as db:
            db.execute("ALTER TABLE variants DROP COLUMN gq")
        self.assertTrue(builder.precompute_fresh(self.genome, self.prs))
        for failure in (None, "open", "flock"):
            with self.subTest(failure=failure, compatible=False):
                self.check_run(1, failure=failure, message="incompatible genome")

    def test_stale_rebuilt_once(self):
        self.make_stale()
        self.check_run(0, writes=1)
        self.check_run(0)

    def test_scoring_io_error_is_not_a_lock_failure(self):
        self.make_stale()
        old = self.rows()
        with patch.object(builder, "_score_models", side_effect=OSError("read failure")), \
                self.assertRaisesRegex(OSError, "read failure"):
            builder.main(self.args)
        self.assertEqual(self.rows(), old)

    def start_worker(self, first):
        context = multiprocessing.get_context("spawn")
        parent, child = context.Pipe()
        self.addCleanup(parent.close)
        args = self.args if first else self.args + ["--if-stale"]
        process = context.Process(target=_worker, args=(args, child, first))

        def stop():
            if process.is_alive():
                process.kill()
            process.join(WAIT)
            process.close()

        with child:
            process.start()
        self.addCleanup(stop)
        return process, parent

    def expect(self, channel, event):
        self.assertTrue(channel.poll(WAIT), f"timed out waiting for {event!r}")
        self.assertEqual(channel.recv(), event)

    def contend(self, interrupt):
        self.make_stale()
        previous = self.rows()
        lock = self.sidecar.stat()
        first, publisher = self.start_worker(first=True)
        self.expect(publisher, "staged")
        second, waiter = self.start_worker(first=False)
        self.expect(waiter, "contended")
        if interrupt:
            first.kill()
        else:
            publisher.send("continue")
            self.expect(publisher, ("done", 1))
        first.join(WAIT)
        self.assertEqual(first.exitcode, -signal.SIGKILL if interrupt else 0)

        self.expect(waiter, "acquired")
        self.assertEqual(self.rows(), previous if interrupt else self.fresh)
        waiter.send("continue")
        if interrupt:
            self.expect(waiter, "staged")
        self.expect(waiter, ("done", int(interrupt)))
        second.join(WAIT)
        self.assertEqual(second.exitcode, 0)
        self.assertEqual(self.rows(), self.fresh)
        self.assertTrue(builder.precompute_fresh(self.genome, self.prs))
        self.assertEqual(self.sidecar.stat().st_ino, lock.st_ino)

    def test_waiter_rechecks_after_commit(self):
        self.contend(interrupt=False)

    def test_waiter_recovers_after_interrupted_publication(self):
        self.contend(interrupt=True)
