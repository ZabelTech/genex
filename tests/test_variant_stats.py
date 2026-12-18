"""Version 3 storage and bounded validation on a synthetic, two-row upload."""

import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import build_genome_summary
from mcp_server.variant_stats import (
    fold_stats, int_or_none, meta_values, row_count_matches, stored_stats,
    upload_count, variant_stats,
)


class VariantStatsTests(unittest.TestCase):
    def setUp(self):
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.path = str(Path(tmp) / "genome.db")
        self.conn = sqlite3.connect(self.path)
        self.addCleanup(self.conn.close)
        self.conn.row_factory = sqlite3.Row
        self.conn.executescript("""
            CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom, pos, rsid, ref, alt,
                                   qual, filter, gt, dp, gq, info);
            CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
            INSERT INTO meta VALUES ('total_variants', '2');
            INSERT INTO variants (chrom, pos, rsid, ref, alt, gt, dp, gq) VALUES
                ('chrX', 60001, 'rs1', 'A', 'G', '1|0', 0, NULL),
                ('chrX', 60000, '.',   'C', 'G', '1', NULL, 42);
        """)

    def test_version_three_storage_and_live_fold(self):
        expected = {
            "stats_version": 3, "row_count": 2,
            "chroms": [{
                "n": 2, "snv": 2, "ti": 1, "het": 1, "homalt": 0, "homref": 0,
                "hap": 1, "norsid": 1, "dp_sum": 0, "dp_n": 1, "gq_sum": 42, "gq_n": 1,
                "chrom": "chrX", "par": {"n": 1, "het": 1, "homalt": 0, "hap": 0},
            }],
            "frequency": None, "freq_built_at": None,
        }
        self.conn.execute("PRAGMA query_only=ON")
        live = variant_stats(self.conn)
        self.assertEqual(build_genome_summary.main(["--genome", self.path]), 0)
        raw = meta_values(self.conn)["genome_summary_stats"]
        self.assertEqual(raw, json.dumps(expected))
        cached = stored_stats(self.conn, raw)
        self.assertEqual(cached, live)
        counts, sx, quality = fold_stats(cached, no_rsid_note="caller")
        self.assertEqual((counts.no_rsid_note, sx["x_het"], sx["x_hap"]), ("caller", 0, 1))
        self.assertEqual((quality.mean_dp, quality.mean_gq), (0, 42))

    def test_sparse_ids_count_at_most_one_extra_row(self):
        self.conn.execute("UPDATE variants SET id=100 WHERE id=2")
        seen = []
        self.conn.set_trace_callback(seen.append)
        self.assertTrue(row_count_matches(self.conn, 2))
        counts = [sql.upper() for sql in seen if "COUNT(" in sql.upper()]
        self.assertEqual(len(counts), 1, seen)
        self.assertRegex(counts[0], r"\bLIMIT\s+3\b")
        self.conn.execute("INSERT INTO variants (id) VALUES (101)")
        self.assertFalse(row_count_matches(self.conn, 2))

    def test_upload_count_requires_decimal_digits(self):
        self.conn.execute("UPDATE meta SET value=' 2 ' WHERE key='total_variants'")
        self.assertEqual(int_or_none(meta_values(self.conn)["total_variants"]), 2)
        self.assertIsNone(upload_count(self.conn))
        self.assertFalse(row_count_matches(self.conn, 2))

    def test_frequency_stamp_invalidates_cached_bands(self):
        self.conn.executescript("""
            CREATE TABLE variant_freq (variant_id, ac, an, af, afr_af, amr_af,
                                       eas_af, eur_af, sas_af);
            INSERT INTO meta VALUES ('variant_freq_contigs', '["X"]'),
                ('variant_freq_samples', '100'), ('variant_freq_source', 'synthetic'),
                ('variant_freq_built_at', 'first');
        """)
        self.assertEqual(build_genome_summary.main(["--genome", self.path]), 0)
        raw = meta_values(self.conn)["genome_summary_stats"]
        cached = stored_stats(self.conn, raw)
        self.assertEqual(cached["freq_built_at"], "first")
        self.assertEqual(cached["frequency"]["overall"]["snv"]["not_seen"], 2)
        self.conn.execute("INSERT INTO variant_freq (variant_id, ac, an, af) "
                          "VALUES (1, 20, 200, 0.1)")
        self.conn.execute("UPDATE meta SET value='second' WHERE key='variant_freq_built_at'")
        self.assertIsNone(stored_stats(self.conn, raw))
        live = variant_stats(self.conn)
        self.assertEqual(live["freq_built_at"], "second")
        self.assertEqual(live["frequency"]["overall"]["snv"]["common"], 1)
