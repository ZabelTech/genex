"""Coverage import boundaries. Rerun with python -m unittest tests.test_coverage_decisions."""

from contextlib import closing
from functools import partial
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import build_callable_regions as builder
import estimate_callable_regions as estimator
from mcp_server.coverage import (
    build_callable_lookup, build_coverage_lookup, callable_status, coverage_metadata,
)
from tests import stamp_coverage


HEADER = ("##fileformat=VCFv4.2\n"
          '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
FAILED = "chr1\t{}\t.\tA\tG\t.\tLowQual\t.\tGT:DP\t0/1:30\n"


class CoverageDecisions(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.db = self.root / "genome.sqlite"
        self.bed = self.root / "provided.bed"
        self.raw = self.root / "raw.vcf"
        self.sidecar = self.root / "callable.estimated.bed"
        self.raw.write_text(HEADER + FAILED.format(1) + FAILED.format(5))
        self.bed.write_text("1\t3\t5\t30\n")
        self.db.touch()

    def track(self, path):
        with closing(sqlite3.connect(path)) as db:
            return (coverage_metadata(db), db.execute(
                "SELECT chrom,start,end,status,mean_dp FROM callable_regions ORDER BY start"
            ).fetchall())

    def test_metadata_accepts_tuple_and_sqlite_rows(self):
        with closing(sqlite3.connect(self.db)) as db:
            db.execute("CREATE TABLE callable_regions_meta(key, value)")
            db.execute("INSERT INTO callable_regions_meta VALUES "
                       "('source', 'provided'), ('revision', 'example-revision')")
            for row_factory in (None, sqlite3.Row):
                with self.subTest(row_factory=row_factory):
                    db.row_factory = row_factory
                    self.assertEqual(coverage_metadata(db), ("provided", "example-revision"))

    def test_callable_lookup_distinguishes_absence_from_measured_noncallability(self):
        with closing(sqlite3.connect(self.db)) as db:
            self.assertIsNone(build_callable_lookup(db))
            db.execute("CREATE TABLE callable_regions(chrom, start, end, status)")
            stamp_coverage(db)
            empty = build_callable_lookup(db)
            self.assertIsNotNone(empty)
            self.assertFalse(empty("1", 10))

            rows = [("1", 20, 22, "callable"), ("chr1", 10, 12, "callable"),
                    ("chr1", 14, 14, "filtered"), ("chr1", 15, 15, "low_coverage"),
                    ("chr1", 16, 16, "no_coverage"), ("chrUn_KI", 10, 12, "callable")]
            db.executemany("INSERT INTO callable_regions VALUES (?,?,?,?)", rows)
            for row_factory in (None, sqlite3.Row):
                with self.subTest(row_factory=row_factory):
                    db.row_factory = row_factory
                    lookup = build_callable_lookup(db)
                    self.assertIsNotNone(lookup)
                    self.assertEqual([pos for pos in range(9, 24) if lookup("1", pos)],
                                     [10, 11, 12, 20, 21, 22])
                    self.assertTrue(lookup("Un_KI", 10))
                    self.assertFalse(lookup("Un_ki", 10))

    def test_scoring_snapshot_preserves_source_and_failed_calls_across_aliases(self):
        self.bed.write_text("1\t8\t11\tcallable\nchr1\t2\t6\tcallable\n1\t6\t7\tlow_coverage\n")
        with closing(sqlite3.connect(self.db)) as db:
            self.assertIsNone(build_coverage_lookup(db))
            for estimated, expected in [(False, "homozygous_reference"),
                                        (True, "estimated_coverage")]:
                with self.subTest(estimated=estimated):
                    builder.build(self.bed, self.db, vcf_path=self.raw, estimated=estimated)
                    lookup = build_coverage_lookup(db)
                    self.assertEqual([lookup("1", pos) for pos in range(1, 13)],
                                     ["filtered", "no_coverage", expected, expected,
                                      "filtered", expected, "no_coverage", "no_coverage",
                                      expected, expected, expected, "no_coverage"])
                    self.assertEqual(lookup("2", 5), "no_coverage")
                    for pos in (1, 3, 5, 6, 7, 9, 11):
                        self.assertEqual(lookup("1", pos), callable_status(db, [("chr1", pos)])[0])
                    if not estimated:
                        supplied = lookup
            # Replacing the track cannot alter the earlier scoring snapshot.
            self.assertEqual(supplied("1", 3), "homozygous_reference")

    def test_cli_masks_the_gap_before_the_bed_and_the_last_included_base(self):
        command = [sys.executable, "-m", "build_callable_regions", str(self.bed),
                   "--genome", str(self.db), "--vcf", str(self.raw)]
        subprocess.run(command, check=True, timeout=10)
        meta, rows = self.track(self.db)
        self.assertEqual(meta[0], "provided")
        self.assertEqual(rows, [("1", 1, 1, "filtered", None),
                                ("1", 4, 4, "callable", 30),
                                ("1", 5, 5, "filtered", None)])

    def test_bad_header_or_thresholds_preserve_the_existing_track(self):
        builder.build(self.bed, self.db)
        old = self.track(self.db)
        for header in (HEADER + HEADER, HEADER.rstrip() + "\tS2\n"):
            self.raw.write_text(header + FAILED.format(1))
            with self.subTest(header=header), self.assertRaisesRegex(ValueError, "one VCF sample"):
                builder.build(self.bed, self.db, vcf_path=self.raw)
            self.assertEqual(self.track(self.db), old)
        for low, high in ((-1, 10), (2, 1), (1, float("inf"))):
            with self.subTest(low=low, high=high), self.assertRaisesRegex(ValueError, "thresholds"):
                builder.build(self.bed, self.db, low_min=low, callable_min=high)
            self.assertEqual(self.track(self.db), old)

    def test_busy_database_remains_a_retryable_sqlite_error(self):
        builder.build(self.bed, self.db)
        with closing(sqlite3.connect(self.db)) as reader, closing(sqlite3.connect(self.db)) as writer:
            writer.execute("BEGIN EXCLUSIVE")
            reader.execute("PRAGMA busy_timeout=0")
            with self.assertRaises(sqlite3.OperationalError) as error:
                coverage_metadata(reader)
            self.assertEqual(error.exception.sqlite_errorcode, sqlite3.SQLITE_BUSY)
            writer.rollback()
            self.assertEqual(coverage_metadata(reader)[0], "provided")

    def replacement(self):
        other = self.root / "other.sqlite"
        track = self.root / "other.bed"
        track.write_text("1\t0\t9\t0\n")
        builder.build(track, other)
        return other

    def test_swap_at_write_lock_prevents_replacing_either_track(self):
        builder.build(self.bed, self.db)
        old = self.root / "old.sqlite"
        old.hardlink_to(self.db)
        other = self.replacement()
        before = self.track(old), self.track(other)
        target = self.db

        class SwapAtLock(sqlite3.Connection):
            def execute(self, sql, *args):
                result = super().execute(sql, *args)
                if sql == "BEGIN IMMEDIATE":
                    other.replace(target)
                return result

        with patch.object(sqlite3, "connect", partial(sqlite3.connect, factory=SwapAtLock)):
            with self.assertRaisesRegex(RuntimeError, "changed while waiting"):
                builder.build(self.bed, self.db, vcf_path=self.raw)
        self.assertEqual((self.track(old), self.track(target)), before)

    def test_swap_after_estimation_keeps_the_replacement_and_its_sidecar(self):
        other = self.replacement()
        expected = self.track(other)
        build = builder.build

        def publish_other(*args, **kwargs):
            count = build(*args, **kwargs)
            other.replace(self.db)
            self.sidecar.write_text("replacement")
            return count

        with patch.object(builder, "build", publish_other):
            with self.assertRaisesRegex(RuntimeError, "changed before publishing"):
                estimator.main([str(self.raw), "--genome", str(self.db)])
        self.assertEqual(self.track(self.db), expected)
        self.assertEqual(self.sidecar.read_text(), "replacement")

    def test_cli_requires_an_existing_upload_for_both_track_sources(self):
        missing = self.root / "missing.sqlite"
        for module, data in (("estimate_callable_regions", self.raw),
                             ("build_callable_regions", self.bed)):
            with self.subTest(module=module):
                run = subprocess.run([sys.executable, "-m", module, str(data), "--genome", str(missing)],
                                     capture_output=True, text=True, timeout=10)
                self.assertEqual(run.returncode, 1)
                self.assertIn(f"not found: {missing}", run.stderr)
                self.assertFalse(missing.exists())

    def test_missing_depth_and_malformed_inputs_cannot_replace_provided_coverage(self):
        builder.build(self.bed, self.db)
        old = self.track(self.db)
        self.bed.write_text("1\t1\t5\tunknown\t20\n")
        with self.assertRaisesRegex(ValueError, "unknown status"):
            builder.build(self.bed, self.db)
        args = [str(self.raw), "--genome", str(self.db)]
        self.raw.write_text(HEADER + "1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
                            "1\t2\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/1:.\n")
        self.assertEqual(estimator.main(args), 2)
        self.raw.write_text(HEADER + "1\t1\t.\tA\tG\t.\tPASS\t.\tGT:DP\n")
        with self.assertRaisesRegex(ValueError, "one VCF sample"):
            estimator.main(args)
        self.assertFalse(self.sidecar.exists())
        self.assertEqual(self.track(self.db), old)
