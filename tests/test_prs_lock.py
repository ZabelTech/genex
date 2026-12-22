"""One PRS publisher per genome, including upload vs. background refresh."""
import asyncio
import fcntl
import io
import multiprocessing
import os
import signal
import sqlite3
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor, wait
from contextlib import closing, redirect_stderr, redirect_stdout
from contextvars import copy_context
from pathlib import Path
from unittest.mock import patch

import build_prs_precomputed as builder
from mcp_server import config, prs_lock, publication, tools
from mcp_server.errors import GenoscopeError, NotFound
from mcp_server.schemas import VariantsOut
from tests.test_prs import _build_genome, _build_prs

WAIT = 30


def _worker(args, channel, first):
    """Run the real builder. Pause the first publisher just before commit."""
    connect, flock = sqlite3.connect, fcntl.flock
    contended = False

    def wait_for_parent():
        if not channel.poll(WAIT) or channel.recv() != "continue":
            raise RuntimeError("parent did not release barrier")

    def acquire(lock, operation):
        nonlocal contended
        try:
            flock(lock, operation)
        except BlockingIOError:
            if not first and not contended:
                channel.send("contended")
                contended = True
            raise
        if not first:
            if not contended:
                raise AssertionError("first process did not hold the lock")
            channel.send("acquired")
            wait_for_parent()  # parent probes the journal before recovery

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
        db = connect(*args, factory=Publication, **kwargs)
        if first and args[0].endswith("?mode=rw"):
            # Spill pages before commit even with a small synthetic catalog.
            db.execute("PRAGMA cache_size=2")
            db.execute("PRAGMA cache_spill=ON")
        return db

    precompute = builder._precompute

    def calculate_scores(*args):
        if not first:
            channel.send("recovered")
            wait_for_parent()  # inspect the previous cache before replacement
        return precompute(*args)

    with channel, patch.object(fcntl, "flock", acquire), \
            patch.object(sqlite3, "connect", observe), redirect_stdout(io.StringIO()), \
            patch.object(builder, "_precompute", wraps=calculate_scores) as calculate:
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
        with closing(sqlite3.connect(Path(self.genome).as_uri() + "?mode=ro", uri=True)) as db:
            db.row_factory = sqlite3.Row
            rows = db.execute("SELECT * FROM prs_precomputed ORDER BY score_id").fetchall()
            revision, = db.execute("SELECT revision FROM prs_precompute_meta").fetchone()
            self.assertTrue(all(r["refresh_revision"] == revision for r in rows))
            return [{k: row[k] for k in row.keys() if k != "refresh_revision"} for row in rows]

    def revision(self):
        with closing(sqlite3.connect(self.genome)) as db:
            return db.execute("SELECT revision FROM prs_precompute_meta").fetchone()[0]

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
        with patch.object(prs_lock, "open", open_lock, create=True), \
                patch.object(fcntl, "flock", wraps=fcntl.flock,
                             side_effect=OSError if failure == "flock" else None) as lock, \
                patch.object(builder, "_precompute", wraps=builder._precompute) as calculate, \
                patch.object(builder, "score_evidence", wraps=builder.score_evidence) as score, \
                redirect_stderr(io.StringIO()) as err:
            result = builder.main(args)
        self.assertEqual(calculate.call_count, writes)
        self.assertEqual(score.call_count, writes * len(self.fresh))
        self.assertEqual(result, expected)
        self.assertIn(message, err.getvalue())
        if failure == "flock":
            lock.assert_called_once_with(opened[0], fcntl.LOCK_EX | fcntl.LOCK_NB)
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
        with patch.object(builder, "score_evidence", side_effect=OSError("read failure")), \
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

    def expand_cache(self):
        with closing(sqlite3.connect(self.prs)) as db, db:
            db.executemany("INSERT INTO prs_scores VALUES (?, 'Synthetic', 'EFO_8', "
                           "'beta', 1, 'GRCh37', NULL)", ((f"PGS_{i}",) for i in range(500)))
            db.executemany("INSERT INTO prs_models VALUES (?, '1', 100, 'G','A',1.0,0.2,'A')",
                           ((f"PGS_{i}",) for i in range(500)))
        self.assertEqual(builder.main(self.args), 0)
        self.fresh = self.rows()

    def assert_hot_journal(self):
        with self.assertRaises(sqlite3.OperationalError) as error:
            self.rows()
        self.assertEqual(error.exception.sqlite_errorname, "SQLITE_READONLY_ROLLBACK")

    def contend(self, interrupt):
        if interrupt:
            self.expand_cache()
        self.make_stale()
        previous, revision = self.rows(), self.revision()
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
        if interrupt:
            self.assert_hot_journal()
        else:
            self.assertEqual(self.rows(), self.fresh)
        waiter.send("continue")
        if interrupt:
            self.expect(waiter, "recovered")
            self.assertEqual(self.rows(), previous)
            self.assertEqual(self.revision(), revision)
            waiter.send("continue")
            self.expect(waiter, "staged")
        self.expect(waiter, ("done", int(interrupt)))
        second.join(WAIT)
        self.assertEqual(second.exitcode, 0)
        self.assertEqual(self.rows(), self.fresh)
        self.assertTrue(builder.precompute_fresh(self.genome, self.prs))
        self.assertNotEqual(self.revision(), revision)
        self.assertEqual(self.sidecar.stat().st_ino, lock.st_ino)

    def test_lookup_waits_for_spilled_prs_publication_on_the_same_genome(self):
        root = Path(self.genome).parent
        target = root / "uploads" / "Alpha" / "result.sqlite"
        target.parent.mkdir(parents=True)
        Path(self.genome).rename(target)
        self.genome = self.args[1] = str(target)
        with closing(sqlite3.connect(target)) as db, db:
            db.execute("INSERT INTO meta VALUES ('published_ns', 'pending')")
            db.execute("INSERT INTO variants(chrom,pos,ref,alt,gt,filter,dp,gq) "
                       "VALUES ('chr1',5,'A','G','0/1','PASS',30,99)")
        selected = publication.publish(target.parent)
        self.enterContext(patch.object(config, "SCRIPT_DIR", root))
        self.enterContext(patch.dict(os.environ, GENOME_DB=""))
        self.expand_cache()
        self.make_stale()
        revision = self.revision()
        session = self.enterContext(config.session_scope())
        session.initialize()

        def lookup():
            return asyncio.run(tools.query_variant(chrom="1", pos=5))

        def pinned(selection):
            with config.genome_scope(selection):
                return lookup()

        expected = lookup()
        row, = expected.variants
        self.assertEqual((row.chrom, row.pos, row.ref, row.alt, row.gt, row.dp, row.gq),
                         ("chr1", 5, "A", "G", "0/1", 30, 99))
        worker, publisher = self.start_worker(first=True)
        self.expect(publisher, "staged")
        # Confirm actual contention before starting the readers.
        with closing(sqlite3.connect(target, timeout=0)) as probe:
            with self.assertRaises(sqlite3.OperationalError) as error:
                probe.execute("SELECT * FROM meta")
            self.assertEqual(error.exception.sqlite_errorcode, sqlite3.SQLITE_BUSY)

        verifying = threading.Semaphore(0)
        verify = publication.require_genome_schema

        def observe(db):
            verifying.release()
            verify(db)

        # Wait until each reader is verifying its own SQLite connection.
        # Keep the transaction open beyond the old 250 ms busy timeout.
        with (ThreadPoolExecutor(max_workers=4) as pool,
              patch.object(publication, "require_genome_schema", observe)):
            reads = {
                "session": pool.submit(copy_context().run, lookup),
                "unscoped": pool.submit(lookup),
                "pinned": pool.submit(pinned, selected),
                "direct": pool.submit(pinned, publication.direct(str(target))),
            }
            try:
                for _ in reads:
                    self.assertTrue(verifying.acquire(timeout=WAIT))
                finished, _ = wait(reads.values(), timeout=0.4)
            finally:
                publisher.send("continue")
            for mode, future in reads.items():
                with self.subTest(mode=mode):
                    result = future.result(timeout=WAIT)
                    self.assertIsInstance(result, VariantsOut)
                    self.assertEqual(result, expected)
                    self.assertNotIn(future, finished)

        self.expect(publisher, ("done", 1))
        worker.join(WAIT)
        self.assertEqual(worker.exitcode, 0)
        self.assertEqual(config.resolve_selection(), selected)
        self.assertEqual(lookup(), expected)
        self.assertNotEqual(self.revision(), revision)
        self.assertEqual(self.rows(), self.fresh)

    def test_waiter_rechecks_after_commit(self):
        self.contend(interrupt=False)

    def test_waiter_recovers_after_interrupted_publication(self):
        self.contend(interrupt=True)

    def kill_writer(self):
        first, publisher = self.start_worker(first=True)
        self.expect(publisher, "staged")
        first.kill()
        first.join(WAIT)
        self.assertEqual(first.exitcode, -signal.SIGKILL)
        self.assert_hot_journal()

    def test_direct_generation_survives_refresh_but_rejects_replaced_or_missing_input(self):
        path = Path(self.genome)
        self.enterContext(patch.dict(os.environ, GENOME_DB=self.genome))
        self.enterContext(patch.object(config, "SCRIPT_DIR", path.parent))
        first = config.resolve_selection()
        self.assertEqual(first.state, "direct")
        self.make_stale()
        self.check_run(0, writes=1)
        self.assertEqual(config.resolve_selection(), first)
        with config.genome_scope(first):
            with closing(config.connect_ro("genome")) as db:
                self.assertEqual(len(db.execute("SELECT * FROM prs_precomputed").fetchall()), 4)
            replacement = path.with_suffix(".new")
            _build_genome(replacement)
            replacement.replace(path)
            with self.assertRaises(GenoscopeError):
                config.connect_ro("genome")
        second = config.resolve_selection()
        self.assertNotEqual(first.generation, second.generation)
        path.unlink()
        self.assertEqual(config.resolve_selection().state, "unavailable")
        with self.assertRaises(NotFound):
            config.connect_ro("genome")
        _build_genome(path)
        self.assertNotEqual(config.resolve_selection().generation, second.generation)
        self.assertFalse((path.parent / "uploads").exists())

    def test_default_cli_recovers_before_automatic_selection(self):
        root = Path(self.genome).parent
        latest = root / "uploads" / "new" / "result.sqlite"
        older = root / "uploads" / "old" / "result.sqlite"
        # The unselected job has a larger stamp. Recovery must honor the
        # registry even when activation order differs from completion order.
        for path, stamp in ((latest, "2"), (older, "3")):
            path.parent.mkdir(parents=True)
            _build_genome(path)
            with closing(sqlite3.connect(path)) as db, db:
                db.execute("INSERT INTO meta VALUES ('published_ns', ?)", (stamp,))
        publication.activate(root / "uploads", "new", adopt_legacy=True)
        self.genome = self.args[1] = str(latest)
        self.expand_cache()
        self.make_stale()
        self.kill_writer()
        previous = older.read_bytes()
        args = ["--prs", self.prs, "--if-stale"]
        with patch.object(config, "SCRIPT_DIR", root), patch.dict(os.environ):
            os.environ["GENOME_DB"] = str(root / "absent")
            with redirect_stderr(io.StringIO()):
                self.assertEqual(builder.main(args), 1)
            self.assert_hot_journal()
            del os.environ["GENOME_DB"]
            self.assertIsNone(config.genome_db_path())
            self.assertEqual(builder.main(args), 0)
            self.assertEqual(config.genome_db_path(), str(latest))
        self.assertEqual(self.rows(), self.fresh)
        self.assertEqual(older.read_bytes(), previous)
        self.assertFalse(Path(str(older) + ".prs-precompute.lock").exists())

    def test_recovery_requires_an_existing_genome_and_idle_writer(self):
        missing = Path(self.genome + ".missing")
        Path(str(missing) + "-journal").touch()
        self.assertFalse(prs_lock.recover_prs_journal(missing))
        self.assertFalse(missing.exists())
        self.assertFalse(Path(str(missing) + ".prs-precompute.lock").exists())

        self.expand_cache()
        self.kill_writer()

        with self.sidecar.open("a") as owner:
            fcntl.flock(owner, fcntl.LOCK_EX)
            flock = fcntl.flock

            def nonblocking(lock, operation):
                self.assertEqual(operation, fcntl.LOCK_EX | fcntl.LOCK_NB)
                flock(lock, operation)

            with patch.object(fcntl, "flock", nonblocking):
                self.assertFalse(prs_lock.recover_prs_journal(self.genome))
            self.assert_hot_journal()
            with patch.object(fcntl, "flock", side_effect=OSError), redirect_stderr(io.StringIO()):
                self.assertEqual(builder.main(self.args + ["--if-stale"]), 1)
            self.assert_hot_journal()

        self.assertTrue(prs_lock.recover_prs_journal(self.genome))
        self.assertEqual(self.rows(), self.fresh)
        with patch.object(sqlite3, "connect", wraps=sqlite3.connect) as connect:
            self.assertTrue(prs_lock.recover_prs_journal(self.genome))
            connect.assert_not_called()

    def test_literal_paths_select_the_locked_genome_and_requested_catalog(self):
        original = Path(self.genome).read_bytes()
        flock = fcntl.flock

        def nonblocking(lock, operation):
            # A regression that locks the alias must fail instead of hanging.
            flock(lock, operation | fcntl.LOCK_NB)

        self.enterContext(patch.object(fcntl, "flock", nonblocking))
        for suffix in (".db#2", ".db?2", "%2Edb"):
            with self.subTest(suffix=suffix), self.sidecar.open("a") as owner:
                fcntl.flock(owner, fcntl.LOCK_EX)
                genome = Path(self.genome).with_name("genome" + suffix)
                prs = Path(self.prs).with_name("prs" + suffix)
                _build_genome(genome)
                _build_prs(prs)
                with closing(sqlite3.connect(genome)) as db, db:
                    db.execute("UPDATE variants SET gt='0/0'")
                with closing(sqlite3.connect(prs)) as db, db:
                    db.execute("DELETE FROM prs_models WHERE score_id='PGS_OR'")
                    db.execute("DELETE FROM prs_scores WHERE score_id='PGS_OR'")

                # The original is fresh for the original catalog. The requested
                # genome is empty and a failed lock must not report a fresh hit.
                sidecar = Path(str(genome) + ".prs-precompute.lock")
                sidecar.mkdir()
                args = ["--genome", str(genome), "--prs", self.prs, "--if-stale"]
                with redirect_stderr(io.StringIO()):
                    self.assertEqual(builder.main(args), 1)
                sidecar.rmdir()

                args = ["--genome", str(genome), "--prs", str(prs), "--if-stale"]
                self.assertEqual(builder.main(args), 0)
                self.assertTrue(sidecar.is_file())
                self.assertEqual(Path(self.genome).read_bytes(), original)
                with closing(sqlite3.connect(genome)) as db:
                    scores = dict(db.execute("SELECT score_id, raw_score FROM prs_precomputed"))
                self.assertEqual(set(scores), {"PGS_BETA", "PGS_PAL", "PGS_FLIP"})
                self.assertAlmostEqual(scores["PGS_BETA"], 0.4)
                self.assertTrue(builder.precompute_fresh(str(genome), str(prs)))
                with closing(sqlite3.connect(genome)) as db:
                    db.execute("ALTER TABLE variants DROP COLUMN gq")
                with patch.object(fcntl, "flock", side_effect=OSError), redirect_stderr(io.StringIO()):
                    self.assertEqual(builder.main(args), 1)
