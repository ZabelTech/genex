"""Contain pre-upgrade coverage across readers, refresh, downloads and recovery.

Run as a script against the pre-fix checkout's PYTHONPATH with a new directory
argument to build a disposable historical volume. Never use an existing volume.
"""

from contextlib import closing
import asyncio
import json
import os
from pathlib import Path
import shutil
import sqlite3
import sys
import tempfile
import threading
import subprocess
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

import build_callable_regions as builder
import build_prs_models
import build_prs_precomputed
import webapp
from mcp_server import config, coverage, genome_context, prs_refresh, prs_store, publication, tools
from mcp_server.errors import GenoscopeError
from tests.interface_contract import next_args
from tests.rehearse_migration import inventory, manifest, sources
from tests.test_fun_traits import _entry, _panel_obj, with_panel
from tests.test_pharmacogenomics import RAW
from tests.test_prs import _stamp_current
from tests.test_publication_sessions import stage
from tests.test_traits_v2 import model_entry


def seed(root, tail):
    """Two model IDs allow checking continuations even when ordering is unchanged."""
    from mcp_server.scoring import SCORING_VERSION

    data = root / "data"
    data.mkdir()
    with closing(sqlite3.connect(data / "prs.db")) as db, db:
        build_prs_models.create_schema(db)
        for sid in ("PGS001", "PGS002"):
            db.execute("INSERT INTO prs_scores VALUES (?,?,NULL,'beta',10,'GRCh37',NULL)", (sid, sid))
            db.executemany("INSERT INTO prs_models VALUES (?,'1',?,'C','T',1,0.25,'C')",
                           [(sid, p) for p in (*range(1, 10), 11)])
            values = [10, 15, 17, 18, 19]
            payload = {"lattice": values, "complete": True} if SCORING_VERSION >= 5 else values
            db.execute("INSERT INTO prs_distributions VALUES (?,'EUR',?,'1000G',5)",
                       (sid, json.dumps(payload)))
        _stamp_current(db)
    with closing(sqlite3.connect(data / "snpedia.db")) as db:
        db.executescript("CREATE TABLE snpedia_loci(rsid,chrom,pos,ref,alt);"
                         "INSERT INTO snpedia_loci VALUES ('rs1','1',1,'C','T')")
    publication.publish(stage(root, "Clean", "0/1"))
    job = stage(root, "Old", "1/1")
    genome = job / "result.sqlite"
    sites = [(s["chrom"], s["pos37"]) for s in RAW["genes"]["TPMT"]["sites"]]
    sites.extend([("1", 1), ("7", 5000), ("11", 50000), ("11", 50050)])
    bed = job / "callable.bed"
    bed.write_text("chr1\t1\t9\t30\n" + "".join(
        f"{ch}\t{pos-1}\t{pos}\t{tail}\n" for ch, pos in sites))
    builder.build(bed, genome)
    if build_prs_precomputed.main(["--genome", str(genome), "--prs", str(data / "prs.db")]):
        raise RuntimeError("Cannot build synthetic scores")
    publication.publish(job)
    return genome


def corrupt(genome):
    """Simulate a historical track while retaining all stamps and matching cached scores."""
    with closing(sqlite3.connect(genome)) as db, db:
        db.execute("UPDATE callable_regions SET mean_dp=0 WHERE start=end")


class CoverageRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.uploads = self.root / "uploads"
        self.prs = self.root / "data/prs.db"
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PRS_DB="", SNPEDIA_DB="",
                                     GENOSCOPE_REQUIRE_AUTH="0"))
        self.http = TestClient(webapp.app)
        self.addCleanup(self.http.close)
        self.genome = seed(self.root, "callable\t0.5")
        self.args = ["--genome", str(self.genome), "--prs", str(self.prs)]
        self.enterContext(with_panel(_panel_obj([_entry()], models=[model_entry()])))

    def test_correct_stamps_do_not_rescue_zero_depth(self):
        self.assertTrue(prs_store.current_revision())
        corrupt(self.genome)
        self.assertFalse(prs_store.precompute_fresh(str(self.genome), str(self.prs)))
        self.assertIsNone(prs_store.current_revision())
        before = self.genome.read_bytes()
        for flags in ([], ["--if-stale"]):
            self.assertEqual(build_prs_precomputed.main(self.args + flags), 1)
        self.assertEqual(before, self.genome.read_bytes())
        self.assertEqual(webapp.current()["selection_state"], "unavailable")
        (self.genome.parent / "run.log").write_text("stale 18.5")
        status = self.http.get("/status/Old").json()
        self.assertEqual((status["downloads"], status["log_tail"]), ([], ""))
        self.assertFalse(prs_refresh.refresh_prs_precompute(str(self.genome), str(self.prs)))
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        self.assertEqual(self.http.get("/download/Old/pubmed").status_code, 404)
        self.assertEqual(publication.direct(str(self.genome)).verified().state, "unavailable")
        publication.activate(self.uploads, "Clean")
        selected = publication.resolve(self.uploads)
        with self.assertRaises(GenoscopeError):
            publication.activate(self.uploads, "Old")
        self.assertEqual(publication.resolve(self.uploads), selected)
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        self.assertEqual(self.http.get("/download/Clean/sqlite").status_code, 200)

    def test_legacy_and_wal_changes_after_approval(self):
        approved = webapp.download("Old", "sqlite")
        with closing(sqlite3.connect(self.genome)) as writer:
            self.assertEqual(writer.execute("PRAGMA journal_mode=WAL").fetchone()[0], "wal")
            writer.execute("PRAGMA wal_autocheckpoint=0")
            with writer:
                writer.execute("UPDATE callable_regions SET mean_dp=0 WHERE chrom='1' AND start=1")
            with self.assertRaises(GenoscopeError):
                approved._prepare(threading.Event())
            self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        publication.activate(self.uploads, "Clean")
        with closing(sqlite3.connect(self.genome)) as db, db:
            # The legacy fixture is a stopped, standalone copy. A WAL reader
            # can legitimately create a shared-memory file on a writable mount.
            db.execute("PRAGMA journal_mode=DELETE")
            db.execute("DELETE FROM meta WHERE key IN ('publication_job','publication_id')")
            self.legacy_track(db)
            db.execute("DROP TABLE prs_precomputed")
            db.execute("DROP TABLE prs_precompute_meta")
        before = manifest(self.root)
        with self.assertRaises(GenoscopeError):
            publication.activate(self.uploads, "Old", adopt_legacy=True)
        self.assertEqual(publication.resolve(self.uploads).job_id, "Clean")
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        self.assertEqual(before, manifest(self.root))

    def test_no_exports_of_unverified_cache_bytes(self):
        url = "/download/Old/sqlite"
        original = self.genome.read_bytes()
        for change in (
                "DROP TABLE callable_regions",
                "DROP TABLE callable_regions; DROP TABLE callable_regions_meta",
                "DROP TABLE prs_precompute_meta",
                "UPDATE prs_precomputed SET catalog_sig='old'",
                "ALTER TABLE prs_precomputed RENAME TO temp_scores;"
                "ALTER TABLE temp_scores RENAME TO PRS_PRECOMPUTED",
                "DROP TABLE prs_precomputed; CREATE VIEW prs_precomputed AS SELECT 1"):
            with self.subTest(change=change):
                self.genome.write_bytes(original)
                with closing(sqlite3.connect(self.genome)) as db:
                    db.executescript(change)
                self.assertEqual(self.http.get(url).status_code, 404)
                if change.startswith("DROP TABLE callable_regions"):
                    self.assertFalse(prs_refresh.refresh_prs_precompute(str(self.genome), str(self.prs)))
                    self.assertEqual(build_prs_precomputed.main(self.args), 1)
        self.genome.write_bytes(original)
        with patch.object(prs_store, "COVERAGE_VERSION", 2):
            self.assertEqual(build_prs_precomputed.main(self.args), 0)
        self.assertIsNone(prs_store.current_revision())
        self.assertNotIn("sqlite", self.http.get("/status/Old").json()["downloads"])
        self.assertEqual(self.http.get(url).status_code, 404)
        self.assertEqual(build_prs_precomputed.main(self.args + ["--if-stale"]), 0)
        self.assertEqual(self.http.get(url).status_code, 200)

    def test_orphaned_scores_cannot_erase_the_prior_track(self):
        original = self.genome.read_bytes()
        for change in (
                "DELETE FROM prs_precomputed; UPDATE prs_precompute_meta SET coverage_source=NULL",
                "DELETE FROM prs_precomputed; UPDATE prs_precompute_meta SET coverage_revision=NULL",
                "UPDATE prs_precompute_meta SET coverage_source=NULL,coverage_revision=NULL",
                "DROP TABLE prs_precompute_meta"):
            with self.subTest(change=change):
                self.genome.write_bytes(original)
                with closing(sqlite3.connect(self.genome)) as db:
                    self.assertGreater(db.execute(
                        "SELECT sum(supplied_reference) FROM prs_precomputed").fetchone()[0], 0)
                    db.executescript("DROP TABLE callable_regions; DROP TABLE callable_regions_meta;"
                                     "DROP TABLE coverage_witness;" + change)
                    for read in (coverage.verified_track, coverage.build_coverage_lookup,
                                 lambda c: coverage.callable_status(c, [("1", 1)])):
                        with self.assertRaises(GenoscopeError):
                            read(db)
                before = self.genome.read_bytes()
                self.assertEqual(publication.resolve(self.uploads).state, "unavailable")
                self.assertEqual(publication.direct(str(self.genome)).verified().state, "unavailable")
                self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
                self.assertEqual(inventory(self.root)["jobs"]["Old"]["decision"], "unknown")
                self.assertEqual(build_prs_precomputed.main(self.args + ["--if-stale"]), 1)
                self.assertEqual(before, self.genome.read_bytes())

    def test_trackless_legacy_cache_refresh_and_current_cache_check(self):
        clean = self.uploads / "Clean" / "result.sqlite"
        with closing(sqlite3.connect(clean)) as db:
            db.executescript("CREATE TABLE prs_precomputed(score_id,raw_score);"
                             "INSERT INTO prs_precomputed VALUES ('legacy', 3)")
            self.assertEqual(coverage.verified_track(db), (None, None))
        publication.activate(self.uploads, "Clean")
        args = ["--genome", str(clean), "--prs", str(self.prs), "--if-stale"]
        self.assertEqual(build_prs_precomputed.main(args), 0)
        self.assertTrue(prs_store.current_revision())
        self.assertEqual(self.http.get("/download/Clean/sqlite").status_code, 200)
        with closing(sqlite3.connect(clean)) as db:
            plan = db.execute("EXPLAIN QUERY PLAN SELECT 1 FROM prs_precomputed WHERE "
                              + coverage._TRACK_COUNTS + " LIMIT 1").fetchone()
            self.assertIn("ix_track_counts", plan[-1])
            self.assertEqual(coverage.verified_track(db), (None, None))
            db.execute("DROP INDEX ix_track_counts")
            self.assertEqual(coverage.verified_track(db), (None, None))
            db.execute("UPDATE prs_precomputed SET estimated=1")
            with self.assertRaises(GenoscopeError):
                coverage.verified_track(db)

    def test_incomplete_or_changed_rows_cannot_keep_a_cached_result(self):
        page = next_args(asyncio.run(tools.polygenic_scores(limit=1, population="EUR")))
        saved = self.genome.read_bytes()
        for change in (
                "DELETE FROM callable_regions WHERE chrom='1' AND start=1",
                "DELETE FROM callable_regions",
                "UPDATE callable_regions SET status='low_coverage' WHERE chrom='1' AND start=1",
                "UPDATE callable_regions SET chrom='2' WHERE chrom='1' AND start=1",
                "INSERT INTO callable_regions VALUES ('1',11,11,'callable',18)",
                "CREATE TABLE restored AS SELECT * FROM callable_regions WHERE start!=1;"
                "DROP TABLE callable_regions; ALTER TABLE restored RENAME TO callable_regions"):
            with self.subTest(change=change):
                self.genome.write_bytes(saved)
                with closing(sqlite3.connect(self.genome)) as db:
                    stamps = "SELECT key,value FROM callable_regions_meta ORDER BY key"
                    before = db.execute(stamps).fetchall()
                    db.executescript(change)
                    self.assertEqual(db.execute(stamps).fetchall(), before)
                self.assertFalse(prs_store.precompute_fresh(str(self.genome), str(self.prs)))
                self.assertIsNone(prs_store.current_revision())
                self.assertEqual(inventory(self.root)["jobs"]["Old"]["decision"], "unknown")
                self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
                self.assertEqual(publication.direct(str(self.genome)).verified().state, "unavailable")
                self.assertEqual(publication.resolve(self.uploads).state, "unavailable")
                for call in (tools.polygenic_scores(population="EUR"), tools.polygenic_scores(**page),
                             tools.query_variant(chrom="1", pos=1), tools.genome_summary()):
                    self.assertIsNotNone(getattr(asyncio.run(call), "error_type", None))
                damaged = self.genome.read_bytes()
                self.assertEqual(build_prs_precomputed.main(self.args + ["--if-stale"]), 1)
                self.assertEqual(self.genome.read_bytes(), damaged)
        self.genome.write_bytes(saved)
        factor = asyncio.run(tools.polygenic_scores(**page)).factors[0]
        self.assertEqual((factor.variants_used, factor.raw_score, factor.percentile), (9, 18.5, 80))

    @staticmethod
    def legacy_track(db):
        """Restore only the two pre-witness coverage tables on a disposable copy."""
        db.executescript("""
            CREATE TABLE legacy AS SELECT * FROM callable_regions;
            DROP TABLE callable_regions;
            ALTER TABLE legacy RENAME TO callable_regions;
            DROP TABLE coverage_witness;
            UPDATE callable_regions_meta SET value='legacy' WHERE key='revision';
        """)

    def test_backup_keeps_the_witness_and_missing_guards_are_not_legacy(self):
        download = self.http.get("/download/Old/sqlite")
        self.assertEqual(download.status_code, 200)
        copy = self.root / "backup.sqlite"
        copy.write_bytes(download.content)
        with closing(sqlite3.connect(copy)) as db:
            prs_store.require_exportable_scores(db)
            name, = db.execute("SELECT name FROM sqlite_master WHERE type='trigger' "
                               "AND name GLOB 'coverage_changed_delete_*'").fetchone()
            for change in (
                    "DELETE FROM coverage_witness",
                    "DROP TABLE coverage_witness",
                    "UPDATE coverage_witness SET revision='other'",
                    "UPDATE callable_regions_meta SET value='estimated' WHERE key='source'",
                    f"DROP TRIGGER {name}",
                    f"DROP TRIGGER {name}; CREATE TRIGGER {name} AFTER DELETE ON callable_regions "
                    "BEGIN SELECT 1; END",
                    "INSERT OR REPLACE INTO callable_regions VALUES ('1',1,1,'no_coverage',0)"):
                with self.subTest(change=change):
                    db.executescript("BEGIN;" + change)
                    for read in (coverage.verified_track, coverage.build_coverage_lookup,
                                 lambda c: coverage.callable_status(c, [("1", 1)]),
                                 prs_store.require_exportable_scores):
                        with self.assertRaises(GenoscopeError):
                            read(db)
                    db.rollback()
                    self.assertEqual(coverage.verified_track(db)[0], "provided")
                    prs_store.require_exportable_scores(db)
            self.legacy_track(db)
            # Old track accompanied by a newer score generation from another copy.
            with self.assertRaises(GenoscopeError):
                coverage.verified_track(db)
            with self.assertRaises(GenoscopeError):
                prs_store.require_exportable_scores(db)
        self.assertEqual(inventory(self.root, Path(copy.name))["direct"]["decision"], "unknown")
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 200)

    def test_only_a_successful_unchanged_legacy_rescore_installs_the_guard(self):
        with closing(sqlite3.connect(self.genome)) as db, db:
            self.legacy_track(db)
            # Simulate matching stamps on an unguarded cache. Even a current
            # catalog signature cannot prove the rows still match the track.
            db.execute("UPDATE prs_precompute_meta SET coverage_revision='legacy'")
            self.assertEqual(coverage.verified_track(db), ("provided", "legacy"))
            with self.assertRaises(GenoscopeError):
                prs_store.require_exportable_scores(db)
        original = self.genome.read_bytes()
        self.assertFalse(prs_store.precompute_fresh(str(self.genome), str(self.prs)))
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        score = build_prs_precomputed.score_evidence

        def change_during_score(*args):
            with closing(sqlite3.connect(self.genome)) as db, db:
                db.execute("DELETE FROM callable_regions WHERE chrom='1' AND start=1")
            return score(*args)

        with patch.object(build_prs_precomputed, "score_evidence", side_effect=change_during_score):
            self.assertEqual(build_prs_precomputed.main(self.args), 1)
        with closing(sqlite3.connect(self.genome)) as db:
            self.assertEqual(coverage.verified_track(db), ("provided", "legacy"))
        self.genome.write_bytes(original)
        self.assertEqual(build_prs_precomputed.main(self.args + ["--if-stale"]), 0)
        self.assertTrue(prs_store.precompute_fresh(str(self.genome), str(self.prs)))
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 200)
        with closing(sqlite3.connect(self.genome)) as db, db:
            current = coverage.verified_track(db)
            self.assertNotEqual(current, ("provided", "legacy"))
            self.assertEqual(current, db.execute(
                "SELECT coverage_source,coverage_revision FROM prs_precompute_meta").fetchone())
            db.execute("DELETE FROM callable_regions")
        self.assertFalse(prs_store.precompute_fresh(str(self.genome), str(self.prs)))
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        self.assertEqual(build_prs_precomputed.main(self.args), 1)

    def test_unverified_mask_cannot_be_reused_during_replacement(self):
        bed = self.genome.parent / "callable.bed"
        raw = self.root / "input.vcf"
        raw.write_text("##fileformat=VCFv4.2\n"
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                       "1\t1\t.\tC\tT\t.\tLowQual\t.\tGT:DP:GQ\t0/1:3:4\n"
                       "1\t100\trs2\tA\tT\t.\tPASS\t.\tGT:DP:GQ\t1/1:30:40\n")
        builder.build(bed, self.genome, vcf_path=raw)
        self.assertEqual(build_prs_precomputed.main(self.args), 0)
        with closing(sqlite3.connect(self.genome)) as db:
            self.assertEqual(coverage.callable_status(db, [("1", 1)]), ("filtered", None))
        saved = self.genome.read_bytes()
        for change in (
                "DELETE FROM callable_regions WHERE status='filtered'",
                "DROP TABLE callable_regions",
                "DROP TABLE callable_regions; DROP TABLE callable_regions_meta",
                "DROP TABLE callable_regions; DROP TABLE callable_regions_meta; DROP TABLE coverage_witness"):
            with self.subTest(change=change):
                self.genome.write_bytes(saved)
                with closing(sqlite3.connect(self.genome)) as db:
                    db.executescript(change)
                damaged = self.genome.read_bytes()
                with self.assertRaises(GenoscopeError):
                    builder.build(bed, self.genome)
                self.assertEqual(self.genome.read_bytes(), damaged)
                self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        builder.build(bed, self.genome, vcf_path=raw)
        self.assertIsNone(prs_store.current_revision())
        self.assertEqual(build_prs_precomputed.main(self.args), 0)
        f = asyncio.run(tools.polygenic_scores(population="EUR")).factors[0]
        self.assertEqual((f.variants_used, f.raw_score, f.percentile), (8, 17, None))
        self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 200)

    def test_invalid_layout_legacy_scan_and_indexed_control(self):
        with closing(sqlite3.connect(self.genome)) as db:
            plan = db.execute("EXPLAIN QUERY PLAN SELECT 1 FROM callable_regions WHERE "
                              + coverage._INVALID + " LIMIT 1").fetchone()
            self.assertIn("ix_invalid_coverage", plan[-1])
            self.legacy_track(db)
            db.execute("DROP TABLE prs_precomputed")
            db.execute("DROP TABLE prs_precompute_meta")
            self.assertEqual(coverage.verified_track(db)[0], "provided")
            for change in (
                    "UPDATE callable_regions SET mean_dp='unknown'",
                    "UPDATE callable_regions SET mean_dp=-1",
                    "UPDATE callable_regions SET mean_dp=1e999",
                    "UPDATE callable_regions SET status=NULL",
                    "UPDATE callable_regions SET status='unknown'",
                    "ALTER TABLE callable_regions DROP COLUMN mean_dp",
                    "DROP TABLE callable_regions_meta",
                    "DROP TABLE callable_regions"):
                with self.subTest(change=change):
                    db.execute("BEGIN")
                    db.execute(change)
                    for read in (coverage.verified_track, coverage.build_coverage_lookup,
                                 lambda c: coverage.callable_status(c, [("1", 1)])):
                        with self.assertRaises(GenoscopeError):
                            read(db)
                    db.rollback()
            db.execute("UPDATE callable_regions_meta SET value='estimated' WHERE key='source'")
            db.execute("UPDATE callable_regions SET mean_dp=0")
            with self.assertRaises(GenoscopeError):
                coverage.verified_track(db)

    def test_private_inventory_and_missing_original(self):
        corrupt(self.genome)
        (self.uploads / "interrupted").mkdir()
        copy = self.root / "private.sqlite"
        shutil.copyfile(self.genome, copy)
        before = manifest(self.root)
        report = inventory(self.root, Path(copy.name))
        self.assertEqual(report["counts"], dict(affected=2, unknown=1, clean=1))
        self.assertEqual(report["registry"], "unavailable")
        self.assertEqual(report["direct"]["decision"], "affected")
        self.assertEqual(report["jobs"]["Old"]["decision"], "affected")
        with self.assertRaises(ValueError):
            sources(self.root, report["direct"], provided=True)

        def run(dest, *extra):
            return subprocess.run([sys.executable, "-B", "-m", "tests.rehearse_migration",
                                   "inventory", str(self.root), "--direct", copy.name,
                                   "--destination", str(self.root), "--scratch-bytes", "0",
                                   "--transfers", "1", "--private-report", str(dest), *extra],
                                  text=True, capture_output=True, timeout=30)

        reports = Path(self.enterContext(tempfile.TemporaryDirectory()))
        for name in ("first", "second"):
            result = run(reports / name)
            self.assertEqual((result.returncode, result.stderr), (0, ""))
            self.assertEqual(json.loads(result.stdout), report["counts"])
            self.assertEqual((reports / name).stat().st_mode & 0o777, 0o600)
        prior = (reports / "first").read_bytes()
        self.assertEqual(json.loads(prior)["manifest"], before)
        self.assertEqual((reports / "second").read_bytes(), prior)
        for dest, args in ((reports / "first", ()), (self.root / "forbidden", ()),
                           (reports / "third", ("--reprocess", "Old", "provided"))):
            result = run(dest, *args)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            for private in [str(self.root), str(reports), "Old", copy.name]:
                self.assertNotIn(private, result.stderr)
        self.assertEqual((reports / "first").read_bytes(), prior)
        self.assertEqual(manifest(self.root), before)

    def test_interrupted_repair_and_rollback_on_copies(self):
        previous = prs_store.current_revision()
        with closing(sqlite3.connect(self.genome)) as db:
            track = coverage.coverage_metadata(db)
        corrupt(self.genome)
        before = manifest(self.root)
        for attempt in ("repair", "rollback"):
            root = Path(self.enterContext(tempfile.TemporaryDirectory()))
            uploads = shutil.copytree(self.uploads, root / "uploads")
            (uploads / "Old").rename(root / "held")
            clean = publication.activate(uploads, "Clean")
            with patch.object(config, "SCRIPT_DIR", root), patch.object(webapp, "UPLOADS", uploads):
                self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
                self.assertEqual(self.http.get("/download/Clean/sqlite").status_code, 200)
                self.assertEqual(asyncio.run(tools.query_variant(chrom="1", pos=100)).variants[0].gt,
                                 "0/1")
                if attempt == "repair":
                    job = stage(root, "Fresh", "1/1")
                    genome = job / "result.sqlite"
                    bed = job / "callable.bed"
                    bed.write_text("1\t0\t1\t0\n1\t1\t9\t30\n")
                    builder.build(bed, genome)
                    with patch.object(build_prs_precomputed, "score_evidence",
                                      side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
                        build_prs_precomputed.main(["--genome", str(genome), *self.args[2:]])
                    self.assertEqual(publication.resolve(uploads), clean)
                    self.assertEqual(self.http.get("/download/Fresh/sqlite").status_code, 404)
                    with closing(sqlite3.connect(genome)) as db:
                        self.assertNotEqual(track, coverage.coverage_metadata(db))
                    self.assertEqual(build_prs_precomputed.main(
                        ["--genome", str(genome), *self.args[2:]]), 0)
                    fresh = publication.publish(job)
                    self.assertNotEqual(clean.generation, fresh.generation)
                    with patch.dict(os.environ, PRS_DB=str(self.prs)):
                        self.assertTrue(prs_store.current_revision())
                        self.assertNotEqual(previous, prs_store.current_revision())
                        f = asyncio.run(tools.polygenic_scores(population="EUR")).factors[0]
                        self.assertEqual((f.variants_used, f.raw_score, f.percentile), (8, 17, None))
                    self.assertEqual(self.http.get("/download/Fresh/sqlite").status_code, 200)
                    publication.activate(uploads, "Clean")
                self.assertEqual(publication.resolve(uploads).job_id, "Clean")
                self.assertEqual(self.http.get("/download/Old/sqlite").status_code, 404)
        self.assertEqual(manifest(self.root), before)

    def test_missing_row_consumers_and_raw_lookups(self):
        with closing(sqlite3.connect(self.genome)) as db:
            db.row_factory = sqlite3.Row
            corrupt(self.genome)
            for read in (lambda: coverage.callable_status(db, [("chr1", 1)]),
                         lambda: coverage.build_coverage_lookup(db),
                         lambda: coverage.build_callable_lookup(db),
                         lambda: genome_context.determine_genotype(
                             db, _entry(), genome_context.GenotypeContext()),
                         lambda: genome_context.missing_row_geno(
                             db, model_entry()["sites"][0], genome_context.GenotypeContext())):
                with self.subTest(read=read), self.assertRaisesRegex(GenoscopeError, "coverage"):
                    read()
        for call in (tools.query_variant(chrom="1", pos=100), tools.query_variant(rsid="rs1"),
                     tools.discover(lens="fun"), tools.polygenic_scores(), tools.genome_summary()):
            with self.subTest(call=call):
                self.assertEqual(getattr(asyncio.run(call), "entity", None), "genome")

    def test_track_changes_invalidate_fun_and_score_pages_even_in_identical_order(self):
        def pages():
            return [next_args(asyncio.run(tool(limit=1, **args))) for tool, args in (
                (tools.discover, dict(lens="fun", population="EUR")),
                (tools.polygenic_scores, dict(population="EUR")))]
        fun, scores = pages()
        self.assertIn("confirmed_reference_by_coverage",
                      asyncio.run(tools.discover(**fun)).insights[0].caveats)
        self.assertEqual(asyncio.run(tools.polygenic_scores(**scores)).factors[0].raw_score, 18.5)
        builder.build(self.genome.parent / "callable.bed", self.genome)
        self.assertIsNone(prs_store.current_revision())
        self.assertEqual(build_prs_precomputed.main(self.args), 0)
        for tool, args in ((tools.discover, fun), (tools.polygenic_scores, scores)):
            self.assertEqual(getattr(asyncio.run(tool(**args)), "error_type", None),
                             "invalid_continuation")
        self.assertNotEqual(pages(), [fun, scores])


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    directory.mkdir()
    seed(directory, "callable\t0")
