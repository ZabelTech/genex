"""Version 4 storage and bounded validation on a synthetic, two-row upload."""

import json
import sqlite3
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from tests.test_variant_identity import CATALOG_SCHEMA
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
                ('chrX', 60000, NULL,  'C', 'G', '1', NULL, 42);
        """)

    def test_version_four_storage_and_live_fold(self):
        expected = {
            "stats_version": 4, "row_count": 2,
            "chroms": [{
                "n": 2, "snv": 2, "ti": 1, "het": 1, "homalt": 0, "homref": 0,
                "hap": 1, "norsid": 1, "dp_sum": 0, "dp_n": 1, "gq_sum": 42, "gq_n": 1,
                "chrom": "chrX", "par": {"n": 1, "het": 1, "homalt": 0, "hap": 0},
            }],
            "frequency": None, "freq_built_at": None,
        }
        self.conn.executescript(CATALOG_SCHEMA)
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

    def test_rejects_malformed_or_impossible_contig_counts(self):
        good = variant_stats(self.conn)
        contig = good["chroms"][0]
        cases = {
            "non-object": [None],
            "non-string contig name": [{**contig, "chrom": 1}],
            "missing count": [{k: v for k, v in contig.items() if k != "gq_n"}],
            "boolean count": [{**contig, "snv": True}],
            "float count": [{**contig, "dp_n": 1.0}],
            "negative sum": [{**contig, "gq_sum": -1}],
            "sum without observations": [{**contig, "gq_n": 0}],
            "impossible count": [{**contig, "dp_n": 3}],
            "overlapping genotypes": [{**contig, "homref": 1}],
            "wrong total": [{**contig, "n": 3}],
            "duplicated contig": [
                {**contig, "n": 1, "snv": 1, "hap": 0, "norsid": 0, "gq_n": 0, "gq_sum": 0},
                {**contig, "n": 1, "snv": 1, "hap": 0, "norsid": 0, "gq_n": 0, "gq_sum": 0},
            ],
            "missing sex contig PAR": [{**contig, "par": None}],
            "non-object PAR": [{**contig, "par": []}],
            "missing PAR count": [{**contig, "par": {"n": 1, "het": 1, "hap": 0}}],
            "PAR on autosome": [{**contig, "chrom": "1"}],
            "PAR rows exceed contig": [{**contig, "par": {**contig["par"], "n": 3}}],
            "PAR subgroup exceeds contig": [{**contig, "par": {**contig["par"], "homalt": 1}}],
            "PAR subgroups exceed PAR rows": [{**contig, "par": {**contig["par"], "hap": 1}}],
            "remaining subgroups exceed non-PAR rows": [
                {**contig, "par": {**contig["par"], "het": 0}},
            ],
        }
        for label, chroms in cases.items():
            with self.subTest(label=label):
                self.assertIsNone(stored_stats(self.conn, json.dumps({**good, "chroms": chroms})))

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
        for label, replacement in {
            "missing population": None,
            "non-object population": [],
            "missing band": {"not_seen": 2},
            "negative band": {**cached["frequency"]["EUR"]["snv"], "common": -1},
            "wrong sum": {**cached["frequency"]["EUR"]["snv"], "common": 1},
            "AC zero outside very rare": {**cached["frequency"]["EUR"]["snv"], "ac_zero": 1},
            "string count": {**cached["frequency"]["EUR"]["snv"], "not_seen": "2"},
        }.items():
            with self.subTest(label=label):
                damaged = deepcopy(cached)
                if replacement is None:
                    del damaged["frequency"]["EUR"]
                elif isinstance(replacement, list):
                    damaged["frequency"]["EUR"] = replacement
                else:
                    damaged["frequency"]["EUR"]["snv"] = replacement
                self.assertIsNone(stored_stats(self.conn, json.dumps(damaged)))
        self.conn.execute("INSERT INTO variant_freq (variant_id, ac, an, af) "
                          "VALUES (1, 20, 200, 0.1)")
        self.conn.execute("UPDATE meta SET value='second' WHERE key='variant_freq_built_at'")
        self.assertIsNone(stored_stats(self.conn, raw))
        live = variant_stats(self.conn)
        self.assertEqual(live["freq_built_at"], "second")
        self.assertEqual(live["frequency"]["overall"]["snv"]["common"], 1)
