"""Atomicity and interval consistency of the coverage import."""
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import call, patch

import build_callable_regions as coverage
import estimate_callable_regions as estimator

from mcp_server import variant_lookup
from mcp_server.sqlite_checks import has_table
from mcp_server.coverage import build_callable_lookup, callable_status, coverage_source
from mcp_server.errors import GenoscopeError, NotFound
from webapp import DDL


class CoverageReview(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.bed, self.db = root / "in.bed", root / "genome.db"

    def load(self, text):
        self.bed.write_text(text)
        return coverage.build(self.bed, self.db)

    def test_duplicate_depth_at_segment_boundary_uses_lower_depth_on_both_sides(self):
        for depths in ((30, 2), (2, 30)):
            sites = [("1", 10, 30), ("1", 20, depths[0]),
                     ("1", 20, depths[1]), ("1", 30, 30)]
            with self.subTest(depths=depths), patch.object(estimator, "_sites", return_value=sites):
                self.assertEqual(list(estimator.estimate("sample")),
                                 [("1", 9, 30, "low_coverage", 16.7)])

    def test_estimation_cannot_replace_a_different_genomes_track(self):
        self.load("1\t0\t5\t30\n")
        raw = self.raw_without_depth()
        other = self.db.with_name("new.sqlite")
        self.bed.write_text("1\t0\t9\t0\n")
        coverage.build(self.bed, other)
        def swap(*args):
            os.replace(other, self.db)
            yield "1", 0, 5, "callable", 30
        with patch.object(estimator, "estimate", side_effect=swap):
            with self.assertRaisesRegex(RuntimeError, "changed"):
                estimator.main([str(raw), "--genome", str(self.db)])
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(callable_status(db, [("1", 4)]), ("no_coverage", 0))
            self.assertEqual(coverage_source(db), "provided")
        self.assertFalse(self.db.with_name("callable.estimated.bed").exists())

    def test_estimated_bed_retains_provenance_after_rename(self):
        raw = self.raw_without_depth()
        self.db.touch()
        with patch.object(estimator, "estimate", return_value=[("1", 0, 10, "callable", 20)]):
            self.assertEqual(estimator.main([str(raw), "--genome", str(self.db)]), 0)
        self.db.with_name("callable.estimated.bed").rename(self.bed)
        with self.assertRaisesRegex(ValueError, "raw VCF"):
            coverage.build(self.bed, self.db)
        coverage.build(self.bed, self.db, vcf_path=raw)
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(callable_status(db, [("1", 4)]), ("estimated_coverage", 20))
            self.assertEqual(callable_status(db, [("1", 3)]), ("filtered", None))

    def test_bed_aliases_normalize_case_for_direct_and_indexed_lookups(self):
        self.load("CHR1\t0\t5\t30\nchrm\t0\t8\t12\n")
        with closing(sqlite3.connect(self.db)) as db:
            lookup = build_callable_lookup(db)
            for key in ("1", "MT"):
                self.assertTrue(lookup(key, 1))
                self.assertEqual(callable_status(db, [(key, 1)])[0], "homozygous_reference")

    def test_r19_invalid_replacement_preserves_old_track(self):
        self.load("1\t0\t50\tcallable\n")
        with self.assertRaises(ValueError):
            self.load("1\t0\t10\tno_coverage\ninvalid\n")
        with closing(sqlite3.connect(self.db)) as con:
            rows = con.execute("SELECT start,end,status FROM callable_regions").fetchall()
        self.assertEqual(rows, [(1, 50, "callable")])

    def test_r19_nested_intervals_cannot_disagree_across_tools(self):
        with self.assertRaisesRegex(ValueError, "overlap"):
            self.load("1\t0\t100\tcallable\n1\t20\t30\tcallable\n")

    def test_r19_invalid_replacement_keeps_cache_and_revision(self):
        self.load("1\t0\t3\t40\n")
        db = self.enterContext(closing(sqlite3.connect(self.db)))
        revision = "SELECT value FROM callable_regions_meta WHERE key='revision'"
        old = db.execute(revision).fetchone()
        db.execute("CREATE TABLE prs_precomputed(score)")
        with db:
            db.execute("INSERT INTO prs_precomputed VALUES (42)")
        for bad in ("", "1\t0\t3\tNaN\n", "1\t0\t3\t-1\n", "1\t-1\t1\t3\n",
                    "1\t0\t0\t3\n", "1\t0\t8\t0\nchr1\t2\t3\t4\n",
                    "MT\t0\t2\t30\nchrM\t0\t2\t30\n",
                    "1\t0\t3\t30\nCHR1\t3\t4\tcallable\t-0e2\n",
                    "1\t0\t3\tcallable\tinf\n", "1\t0\t3\tlow_coverage\tNaN\n"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.load(bad)
            self.assertEqual(db.execute(revision).fetchone(), old)
            self.assertEqual(db.execute("SELECT score FROM prs_precomputed").fetchone(), (42,))
            self.assertEqual(callable_status(db, [("chr1", 1)])[1], 40)
        self.load("chr1\t0\t3\t0\n")
        self.assertNotEqual(db.execute(revision).fetchone(), old)
        self.assertFalse(has_table(db, "prs_precomputed"))

    def raw_without_depth(self):
        raw = self.db.with_suffix(".vcf")
        calls = [(1, "LowQual", "0/1"), (2, "PASS", "./."), (3, "PASS", "0|."),
                 (4, "RefCall", "0/0"), (5, "PASS", "0/1"), (8, "LowQual", "1/1")]
        raw.write_text("##fileformat=VCFv4.2\n"
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                       + "".join(f"chr1\t{p}\t.\tA\tG\t.\t{f}\t.\tGT\t{g}\n"
                                 for p, f, g in calls))
        return raw

    def test_unusable_raw_vcf_cannot_erase_a_prior_mask(self):
        raw = self.raw_without_depth()
        self.bed.write_text("1\t0\t10\t30\n")
        coverage.build(self.bed, self.db, vcf_path=raw)
        lines = raw.read_text().splitlines(keepends=True)
        for text in ("", "".join(lines[:2]), lines[2],
                     "".join(lines[:2]) + lines[2].replace("chr1\t1", "chr1\t0")):
            raw.write_text(text)
            with self.subTest(data=text), self.assertRaises(ValueError):
                coverage.build(self.bed, self.db, vcf_path=raw)
            with closing(sqlite3.connect(self.db)) as db:
                self.assertEqual(callable_status(db, [("1", 1)]), ("filtered", None))

    def test_r01_masks_survive_depthless_input_gaps_and_bed_refresh(self):
        raw = self.raw_without_depth()
        self.db.touch()
        self.assertEqual(estimator.main([str(raw), "--genome", str(self.db)]), 0)
        db = self.enterContext(closing(sqlite3.connect(self.db)))
        self.assertEqual(coverage_source(db), "estimated")
        self.assertIsNone(callable_status(db, [("1", 4)]))
        self.bed.write_text("1\t0\t6\t30\n")
        for source in (raw, None):
            coverage.build(self.bed, self.db, vcf_path=source)
            self.assertEqual(coverage_source(db), "provided")
            lookup = build_callable_lookup(db)
            for p in (1, 2, 3, 8):
                self.assertEqual(callable_status(db, [("chr1", p)]), ("filtered", None))
                self.assertFalse(lookup("1", p))
            self.assertEqual(callable_status(db, [("1", 4)]), ("homozygous_reference", 30))
            self.assertTrue(lookup("1", 4))
            self.assertIsNone(callable_status(db, [("1", 7)]))

    def test_unstamped_track_cannot_be_recovered_from_a_sidecar(self):
        """A nearby file cannot confirm the source of a track with missing metadata."""
        self.db = self.db.with_name("result.sqlite")
        self.load("1\t0\t9\t30\n")
        sidecar = self.db.with_name("callable.estimated.bed")
        sidecar.write_text("1\t0\t9\t30\n")
        with self.assertRaisesRegex(ValueError, "header"):
            coverage.build(sidecar, self.db, vcf_path=self.raw_without_depth())
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(coverage_source(db), "provided")
            for change in (
                "UPDATE callable_regions_meta SET value='unknown' WHERE key='source'",
                "DELETE FROM callable_regions_meta WHERE key='source'",
                "DELETE FROM callable_regions_meta WHERE key='revision'",
                "UPDATE callable_regions_meta SET value='' WHERE key='revision'",
                "DROP TABLE callable_regions_meta",
            ):
                with self.subTest(change=change):
                    db.execute("BEGIN")
                    db.execute(change)
                    for probe in (coverage_source, build_callable_lookup,
                                  lambda conn: callable_status(conn, [("1", 4)])):
                        with self.assertRaisesRegex(GenoscopeError, "coverage"):
                            probe(db)
                    db.rollback()

    def test_r08_occupied_locus_never_inferred_reference(self):
        self.load("1\t0\t20\t30\n")
        with closing(sqlite3.connect(self.db)) as db:
            db.executescript(DDL + """
                INSERT INTO meta VALUES ('build', 'GRCh37');
                INSERT INTO meta VALUES ('total_variants', '1');
                INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,gq,dp,qual,filter)
                VALUES ('chr1',10,'rs10','A','T','0/1',40,30,99,'PASS');
            """)
        with patch.dict(os.environ, GENOME_DB=str(self.db)), patch.object(
                variant_lookup, "_snpedia_loci", return_value=[("1", 10, "A", "G")]) as loci:
            with self.assertRaises(NotFound):
                variant_lookup._query_variant("rs20", None, None)
            loci.return_value = [("1", 10, "A", "T")]
            observed = variant_lookup._query_variant("rs30", None, None)
            self.assertEqual(loci.call_args_list, [call("rs20"), call("rs30")])
            row = observed.variants[0]
            self.assertEqual((row.rsid, row.submitted_id, row.chrom), (None, "rs10", "chr1"))

    def test_r08_adjacent_mitochondrial_aliases(self):
        self.load("MT\t5\t10\t30\nchrM\t0\t5\t30\nM\t10\t20\t0\n")
        with closing(sqlite3.connect(self.db)) as db:
            lookup = build_callable_lookup(db)
            for pos in (1, 5, 6, 10, 11, 20):
                for name in ("M", "MT", "chrM", "chrMT"):
                    status, _ = callable_status(db, [(name, pos)])
                    self.assertEqual(status == "homozygous_reference", pos <= 10)
                    self.assertEqual(lookup("MT", pos), pos <= 10)


if __name__ == "__main__":
    unittest.main()
