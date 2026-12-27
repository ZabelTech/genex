"""Publication edge cases. Run python -m unittest tests.test_publication_decisions."""
import json
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from fastapi import HTTPException

import webapp
from mcp_server import admission, config
from tests import image_service
from upload_jobs import DISPLAY, Phase, read_outcomes, save_outcomes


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
                "log_tail": "", "phase": "", "elapsed_total": None,
                "phases": [dict(key=key, label=label, status="unknown", elapsed=None)
                           for key, label in DISPLAY],
                "downloads": ["sqlite"] if state == "done" else [],
            })
            self.assertIsNone(webapp._get("job"))

    def test_phase_record_obeys_database_page_cap(self):
        job = self.pending("job")
        with patch.object(admission, "current", return_value=True), \
                patch.object(admission, "recheck") as recheck, \
                patch.object(admission, "limits", admission.Limits(database=4096)):
            with self.assertRaises(admission.Full):
                save_outcomes(job, {"state": "running", "phase_outcomes": dict.fromkeys(Phase, ("done", 0.0))})
            recheck.assert_called_once_with(job)
        with closing(sqlite3.connect(job / "result.sqlite")) as db:
            self.assertIsNone(db.execute("SELECT value FROM meta WHERE key='upload_phases_v1'").fetchone())
            self.assertEqual(db.execute("SELECT value FROM meta WHERE key='published_ns'").fetchone(), ("pending",))

    def test_exact_live_and_recovered_image_projections(self):
        job = self.pending("job")
        image_service.check_projection(json.loads(webapp.status("job").body), recovered=True, unknown=True)
        outcomes = {p: ("skipped" if p in ("catalogs", "prs_precompute") else "done", 1.0) for p in Phase}
        save_outcomes(job, {"state": "running", "phase_outcomes": outcomes})
        webapp._publish_result(job)
        recovered = json.loads(webapp.status("job").body)
        image_service.check_projection(recovered, recovered=True)
        image_service.check_projection(dict(recovered, phases=[]), layout="legacy-9", recovered=True)
        webapp._set("job", state="done", phase="done", phase_outcomes=outcomes, started=1.0, ended_at=2.0)
        live = json.loads(webapp.status("job").body)
        image_service.check_projection(live)
        rows = live["phases"]
        articles = [dict(rows[-1], key=key, label=label, status="skipped")
                    for key, label in (("metadata", "PubMed metadata"), ("fulltext", "Full text"))]
        historical = dict(live, phases=rows[:6] + rows[8:] + articles)
        image_service.check_projection(historical, layout="legacy-9")
        for broken in (historical, dict(live, phases=rows + articles), dict(live, phases=rows[:6] + rows[7:]),
                       dict(live, phases=rows[::-1]), dict(live, log_tail="private")):
            with self.assertRaises(AssertionError):
                image_service.check_projection(broken)
        with self.assertRaises(AssertionError):
            image_service.check_projection(live, layout="legacy-9")
        with self.assertRaises(AssertionError):
            image_service.check_projection(dict(recovered, phases=[]), recovered=True)

    def test_restored_database_with_changed_inode_has_unknown_outcomes(self):
        job = self.pending("job")
        save_outcomes(job, {"state": "running", "phase_outcomes": dict.fromkeys(Phase, ("done", 0.0))})
        webapp._publish_result(job)
        self.assertEqual(read_outcomes(job), dict.fromkeys(Phase, "done"))
        restored = self.root / "backup" / "job"
        restored.mkdir(parents=True)
        shutil.copyfile(job / "result.sqlite", restored / "result.sqlite")
        self.assertEqual(read_outcomes(restored), {})

    def test_result_from_before_the_article_steps_were_removed_keeps_its_steps(self):
        """An update must not turn the record of a finished upload into "unknown" steps.
        That looks like an incomplete result, and processing a genome again takes hours."""
        job = self.pending("job")
        outcomes = dict.fromkeys(Phase, ("done", 0.0)) | {Phase.PRS_PRECOMPUTE: ("failed", 0.0)}
        save_outcomes(job, {"state": "running", "phase_outcomes": outcomes})
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.execute("UPDATE meta SET value=json_set(value, '$.outcomes.metadata', 'skipped', "
                       "'$.outcomes.fulltext', 'done') WHERE key='upload_phases_v1'")
        webapp._publish_result(job)
        rows = json.loads(webapp.status("job").body)["phases"]
        self.assertEqual([(row["key"], row["status"]) for row in rows],
                         [(phase, status) for phase, (status, _) in outcomes.items()])

    def test_unverified_phase_record_never_supplies_a_success_or_leaks_diagnostics(self):
        job = self.pending("job")
        outcomes = dict.fromkeys(Phase, ("done", 0.0))
        outcomes[Phase.ALLELE_FREQ] = ("timeout", 0.0)
        save_outcomes(job, {"state": "running", "phase_outcomes": outcomes})
        (job / "run.log").write_text("private-worker-CANARY")
        fields = json.loads(webapp.status("job").body)
        self.assertEqual(fields["downloads"], [])
        self.assertTrue(all(row["status"] == "unknown" for row in fields["phases"]))
        webapp._publish_result(job)
        fresh = json.loads(webapp.status("job").body)
        self.assertEqual([row["key"] for row in fresh["phases"]], [p.value for p in Phase])
        self.assertEqual([row["status"] for row in fresh["phases"]],
                         [outcomes[p][0] for p in Phase])
        self.assertNotIn("CANARY", json.dumps(fresh))
        self.assertTrue(all(row["elapsed"] is None for row in fresh["phases"]))
        self.assertEqual(fresh["downloads"], ["sqlite"])
        with closing(sqlite3.connect(job / "result.sqlite")) as db:
            raw = db.execute("SELECT value FROM meta WHERE key='upload_phases_v1'").fetchone()[0]
            other = self.pending("other")
            with closing(sqlite3.connect(other / "result.sqlite")) as second, second:
                second.execute("INSERT INTO meta VALUES ('upload_phases_v1',?)", (raw,))
            webapp._publish_result(other)
            copied = json.loads(webapp.status("other").body)
            self.assertTrue(all(row["status"] == "unknown" for row in copied["phases"]))
            partial = json.loads(raw)
            del partial["outcomes"]["genome_summary"]
            for broken in ("{", "null", json.dumps(partial), raw.replace("timeout", "CANARY"),
                           raw.replace('"binding":', '"binding":"CANARY","binding":'),
                           raw.replace('"normalize": "done"', '"normalize": "skipped"'),
                           raw + " " * 2048):
                with self.subTest(broken=broken[:30]):
                    self.assertNotEqual(broken, raw)
                    with db:
                        db.execute("UPDATE meta SET value=? WHERE key='upload_phases_v1'", (broken,))
                    view = json.loads(webapp.status("job").body)
                    self.assertTrue(all(r["status"] == "unknown" for r in view["phases"]))
                    self.assertEqual(view["downloads"], ["sqlite"])
                    self.assertNotIn("CANARY", json.dumps(view))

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
