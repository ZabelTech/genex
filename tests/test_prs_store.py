"""Storage contracts shared by the PRS builders and readers."""

import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import build_prs_models as catalog
import build_prs_precomputed as builder
from mcp_server import config, prs_store, scoring
from tests.test_prs import _build_genome


class PrsCatalogStorageTests(unittest.TestCase):
    def test_frequency_supports_old_catalogs_and_prefers_catalog_values(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE prs_models (effect_allele_freq REAL)")
            db.executemany("INSERT INTO prs_models VALUES (?)", [(0.25,), (None,)])
            for factory in (None, sqlite3.Row):
                with self.subTest(factory=factory):
                    db.row_factory = factory
                    self.assertEqual(prs_store.freq_expr(db), "effect_allele_freq")
                    self.assertIs(db.row_factory, factory)

            db.execute("ALTER TABLE prs_models ADD COLUMN panel_eaf REAL")
            db.execute("UPDATE prs_models SET panel_eaf=0.75")
            for factory in (None, sqlite3.Row):
                with self.subTest(factory=factory):
                    db.row_factory = factory
                    freq = prs_store.freq_expr(db)
                    rows = db.execute(f"SELECT {freq} FROM prs_models ORDER BY rowid")
                    self.assertEqual([row[0] for row in rows], [0.25, 0.75])
                    self.assertIs(db.row_factory, factory)

    def test_distribution_version_tracks_scoring_only(self):
        with closing(sqlite3.connect(":memory:")) as db:
            self.assertFalse(prs_store.distributions_current(db))
            db.execute("CREATE TABLE prs_meta (key TEXT, value TEXT)")
            self.assertFalse(prs_store.distributions_current(db))
            db.execute("INSERT INTO prs_meta VALUES ('distributions_version', '3')")
            self.assertFalse(prs_store.distributions_current(db))
            db.execute("UPDATE prs_meta SET value='6'")
            self.assertTrue(prs_store.distributions_current(db))
            with patch.object(prs_store, "COVERAGE_VERSION", 1):
                self.assertTrue(prs_store.distributions_current(db))
            with patch.object(scoring, "SCORING_VERSION", 3):
                self.assertFalse(prs_store.distributions_current(db))


class PrsPrecomputeFreshnessTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.genome = str(Path(directory.name) / "genome #?%.db")
        self.catalog = str(Path(directory.name) / "catalog #?%.db")
        self.enterContext(patch.dict(os.environ, GENOME_DB=self.genome, PRS_DB=self.catalog))
        with closing(sqlite3.connect(self.catalog)) as db, db:
            catalog.create_schema(db)
            db.executemany("INSERT INTO prs_scores VALUES (?, ?, NULL, 'beta', 1, 'GRCh37', NULL)",
                           [("one", "First"), ("two", "Second")])
            db.executemany("INSERT INTO prs_models VALUES (?, '1', 100, 'G','A',1,0.2,'A')",
                           [("one",), ("two",)])

    def refresh(self):
        self.assertEqual(builder.main(["--genome", self.genome, "--prs", self.catalog]), 0)

    def test_freshness_requires_a_complete_projection_and_all_catalog_scores(self):
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        self.assertFalse(Path(self.genome).exists())
        _build_genome(self.genome)
        self.refresh()
        self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("DELETE FROM prs_precomputed WHERE score_id='two'")
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        self.refresh()
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("ALTER TABLE prs_precomputed DROP COLUMN abs_sum")
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))

    def test_completion_and_every_row_are_validated_even_for_a_single_score_query(self):
        from mcp_server import polygenic_scores
        from mcp_server.errors import GenoscopeError

        _build_genome(self.genome)
        self.refresh()
        revision = prs_store.current_revision()
        self.assertTrue(revision)
        row_faults = ("refresh_revision='different'", "catalog_sig='old'", "variants_used=0",
                      "variants_mapped=2", "observed=-1", "unknown_filter=2",
                      "abs_sum=1", "ref_frac=2", "palindromic=2", "raw_score=1e999",
                      "stability='[]'", "stability=x'00'", "raw_score=0",
                      "stability=(SELECT stability FROM prs_precomputed WHERE score_id='one')")
        mutations = ["UPDATE prs_precomputed SET " + fault + " WHERE score_id='two'"
                     for fault in row_faults]
        mutations += ["UPDATE prs_precompute_meta SET score_count=1",
                      "INSERT INTO prs_precompute_meta SELECT 'also', catalog_sig, NULL, NULL, 2 "
                      "FROM prs_precompute_meta",
                      "DELETE FROM prs_precomputed WHERE score_id='two'",
                      "DROP TABLE prs_precompute_meta"]
        orphan_faults = ("observed=0,supplied_reference=1", "variants_used=0,observed=0,estimated=1,assumed=1",
                         "variants_used=0,observed=0,imputed=1,no_coverage=1")
        orphans = ["UPDATE prs_precomputed SET " + fault + " WHERE score_id='two'"
                   for fault in orphan_faults]
        orphans.append("UPDATE prs_precompute_meta SET coverage_revision='unexpected'")
        for sql in mutations + orphans:
            orphan = sql in orphans
            with self.subTest(sql=sql):
                clean = Path(self.genome).read_bytes()
                with closing(sqlite3.connect(self.genome)) as db, db:
                    db.execute(sql)
                self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
                self.assertIsNone(prs_store.current_revision())
                error = "unverifiable coverage" if orphan else "not precomputed"
                with patch("mcp_server.prs_refresh.refresh_prs_precompute", return_value=True), \
                        self.assertRaisesRegex(GenoscopeError, error):
                    polygenic_scores.read_scores(None, "one", None, 0, "EUR", "coverage_desc", 1, 0)
                if orphan:
                    # Do not let an automatic refresh erase the only evidence
                    # of a lost track. Restore the verified synthetic copy.
                    self.assertEqual(builder.main(["--genome", self.genome, "--prs", self.catalog]), 1)
                    Path(self.genome).write_bytes(clean)
                    self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))
                self.refresh()
                current = prs_store.current_revision()
                self.assertTrue(current)
                self.assertNotEqual(current, revision)
                revision = current

    def test_interrupted_reads_are_not_treated_as_missing_tables(self):
        _build_genome(self.genome)
        self.refresh()
        sig = prs_store.precompute_sig(self.catalog)
        with closing(sqlite3.connect(self.genome)) as db:
            db.execute("BEGIN")
            # Abort SQLite after the coverage lookup. Busy or interrupted reads
            # must propagate instead of prompting needless cache replacement.
            with patch.object(prs_store, "coverage_stamp", return_value=(None, None)):
                db.set_progress_handler(lambda: 1, 1)
                with self.assertRaisesRegex(sqlite3.OperationalError, "interrupted"):
                    prs_store.read_snapshot(db, sig, {"one", "two"})
        self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))

    def test_scoring_and_coverage_versions_invalidate_precompute(self):
        _build_genome(self.genome)
        self.refresh()
        self.assertEqual(prs_store.precompute_sig(self.catalog),
                         f"{config.catalog_sig(self.catalog)}:v6:coverage6")
        self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))
        with patch.object(prs_store, "COVERAGE_VERSION", 1):
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        with patch.object(scoring, "SCORING_VERSION", 3):
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))

    def test_freshness_rejects_catalog_replaced_after_initial_signature(self):
        _build_genome(self.genome)
        self.refresh()
        catalog = Path(self.catalog)
        replacement = catalog.with_name("replacement.db")
        shutil.copy2(catalog, replacement)
        original_stat = catalog.stat()
        original_sig = prs_store.precompute_sig(self.catalog)
        read_signature = prs_store.precompute_sig

        def signature_then_replace(path):
            sig = read_signature(path)
            if replacement.exists():
                replacement.replace(catalog)
            return sig

        with patch.object(prs_store, "precompute_sig", side_effect=signature_then_replace) as sig:
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
            self.assertEqual(sig.call_count, 2)
        self.assertFalse(replacement.exists())
        self.assertEqual(catalog.stat().st_size, original_stat.st_size)
        self.assertEqual(catalog.stat().st_mtime_ns, original_stat.st_mtime_ns)
        self.assertNotEqual(prs_store.precompute_sig(self.catalog), original_sig)
