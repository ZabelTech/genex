"""Storage contracts shared by the PRS builders and readers."""

import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from mcp_server import config, prs_store, scoring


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
            db.execute("UPDATE prs_meta SET value='4'")
            self.assertTrue(prs_store.distributions_current(db))
            with patch.object(prs_store, "COVERAGE_VERSION", 2):
                self.assertTrue(prs_store.distributions_current(db))
            with patch.object(scoring, "SCORING_VERSION", 3):
                self.assertFalse(prs_store.distributions_current(db))


class PrsPrecomputeFreshnessTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.genome = str(Path(directory.name) / "genome #?%.db")
        self.catalog = str(Path(directory.name) / "catalog #?%.db")
        with closing(sqlite3.connect(self.catalog)) as db, db:
            db.execute("CREATE TABLE prs_scores (score_id TEXT)")
            db.execute("INSERT INTO prs_scores VALUES ('one'), ('two')")

    def _create_precomputed(self, *scores):
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("CREATE TABLE prs_precomputed (score_id TEXT, raw_score REAL, "
                       "variants_used INT, variants_mapped INT, palindromic INT, "
                       "ref_frac REAL, abs_sum REAL, catalog_sig TEXT)")
            sig = prs_store.precompute_sig(self.catalog)
            db.executemany("INSERT INTO prs_precomputed VALUES (?, 0.25, 1, 1, 0, 0, 0.25, ?)",
                           [(score, sig) for score in scores])

    def test_freshness_requires_a_complete_projection_and_all_catalog_scores(self):
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        self.assertFalse(Path(self.genome).exists())
        self._create_precomputed("one")
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("INSERT INTO prs_precomputed SELECT 'two', raw_score, variants_used, "
                       "variants_mapped, palindromic, ref_frac, abs_sum, catalog_sig "
                       "FROM prs_precomputed WHERE score_id='one'")
        self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("ALTER TABLE prs_precomputed DROP COLUMN abs_sum")
        self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))

    def test_scoring_and_coverage_versions_invalidate_precompute(self):
        self._create_precomputed("one", "two")
        self.assertEqual(prs_store.precompute_sig(self.catalog),
                         f"{config.catalog_sig(self.catalog)}:v4:coverage1")
        self.assertTrue(prs_store.precompute_fresh(self.genome, self.catalog))
        with patch.object(prs_store, "COVERAGE_VERSION", 2):
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))
        with patch.object(scoring, "SCORING_VERSION", 3):
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))

    def test_freshness_rejects_catalog_replaced_after_initial_signature(self):
        self._create_precomputed("one", "two")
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
