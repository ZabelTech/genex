"""Publication edge cases. Run python -m unittest tests.test_publication_decisions."""
import json
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from fastapi import HTTPException

import webapp
from mcp_server import config


class PublicationDecisionTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.dict(os.environ, GENOME_DB=""))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root))
        self.enterContext(patch.object(webapp, "_jobs", {}))

    def pending(self, name):
        job = self.root / name
        job.mkdir()
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns', 'pending')")
        return job

    def test_second_publication_cannot_move_an_old_result_to_the_front(self):
        first = self.pending("first")
        with patch.object(webapp.time, "time_ns", side_effect=[11, 22, 33]):
            webapp._publish_result(first)
            webapp._publish_result(self.pending("second"))
            with self.assertRaisesRegex(RuntimeError, "pending"):
                webapp._publish_result(first)
        self.assertEqual(config.upload_published_ns(first / "result.sqlite"), 11)
        self.assertEqual(webapp.current(), {"job_id": "second", "active_job_id": "second",
                                            "selection_state": "active"})

    def test_live_job_takes_precedence_over_recovery(self):
        self.pending("active")
        webapp._set("active", state="running", phase="build_db")
        self.assertEqual(webapp._job_status("active"), {"state": "running", "phase": "build_db"})

    def test_unknown_job_returns_404(self):
        with self.assertRaises(HTTPException) as error:
            webapp._job_status("missing")
        self.assertEqual(error.exception.status_code, 404)

    def test_timed_snapshots_keep_progress_and_terminal_status(self):
        webapp._set("job", state="queued", message="queued")
        self.assertEqual(json.loads(webapp.status("job").body)["phases"], [])
        webapp._set("job", state="running", started=1, total_variants=20, parsed_variants=5)
        with patch.object(webapp.time, "time", return_value=2):
            webapp._enter_phase("job", "normalize")
            webapp._finish_phase("job", "normalize", "done")
            webapp._enter_phase("job", "annotate")
        with patch.object(webapp.time, "time", return_value=4):
            webapp._enter_phase("job", "build_db")
        snapshot = webapp._get("job")
        with patch.object(webapp.time, "time", return_value=6):
            status = json.loads(webapp.status("job").body)
            self.assertEqual(status["elapsed_total"], 5)
            rows = status["phases"]
            self.assertEqual([r["status"] for r in rows], ["done", "done", "active"] + ["pending"] * 6)
            self.assertEqual(rows[2]["progress"], {"total": 20, "parsed": 5, "eta": 6})
            webapp._set("job", state="error", ended_at=0)
            failed = json.loads(webapp.status("job").body)["phases"][2]
            self.assertEqual((failed["status"], failed["elapsed"]), ("failed", 2))
            self.assertIsNone(failed["progress"]["eta"])

        # A concurrent transition must not mutate a snapshot the UI is rendering.
        webapp._finish_phase("job", "build_db", "failed")
        webapp._enter_phase("job", "callable")
        self.assertEqual(snapshot["phase_log"][-1], ("build_db", 4))
        self.assertEqual(snapshot["phase_outcomes"], {"normalize": ("done", 2)})

    def test_recovery_has_no_invented_timing_or_upload_metadata(self):
        directory = self.pending("job")
        for state in ("error", "done"):
            if state == "done":
                webapp._publish_result(directory)
            recovered = webapp._job_status("job")
            self.assertEqual(set(recovered), {"state", "message"})
            status = json.loads(webapp.status("job").body)
            self.assertEqual(status, {
                "job_id": "job", "state": state, "message": recovered["message"],
                "log_tail": "", "phase": "", "phases": [], "elapsed_total": None,
                "downloads": ["sqlite"] if state == "done" else [],
            })
            self.assertIsNone(webapp._get("job"))

    def test_current_ignores_stray_files_and_jobs_without_submission_time(self):
        (self.root / "stray").write_text("unrelated")
        self.pending("orphan")
        self.assertEqual(webapp.current(), {"job_id": None, "active_job_id": None,
                                            "selection_state": "migration_required"})

    def test_schema_check_propagates_a_busy_database(self):
        # A concurrent write is transient. Telling the user to reprocess a
        # perfectly compatible genome would lose the distinction.
        path = self.pending("locked") / "result.sqlite"
        with (closing(sqlite3.connect(path)) as writer,
              closing(sqlite3.connect(path, timeout=0)) as reader):
            writer.execute("BEGIN EXCLUSIVE")
            with self.assertRaises(sqlite3.OperationalError) as error:
                config.require_genome_schema(reader)
            self.assertEqual(error.exception.sqlite_errorcode, sqlite3.SQLITE_BUSY)
            writer.rollback()
            config.require_genome_schema(reader)
