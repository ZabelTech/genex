"""Offline regression cases for the Genoscope PRS review.

Run from the repository root with its Python dependencies installed:
    GENOSCOPE_USAGE_LOG=off python -B -m unittest tests.test_review_prs

These tests exercise the production builders with synthetic temporary databases.
No network, reference downloads, existing catalogs or personal data are needed.
"""

import gzip
import importlib.util
import io
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing, redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import build_callable_regions as coverage
import build_prs_distributions as panel
import build_prs_models as catalog
import build_prs_precomputed as precompute
from mcp_server import tools
from mcp_server.prs_refresh import precompute_fresh


def model(score_id, target="100", effect="G", other="A"):
    """A GRCh38 source row and its optional GRCh37 mapping."""
    chrom = "1" if target else ""
    return (
        f"#pgs_id={score_id}\n#genome_build=GRCh38\n#HmPOS_build=GRCh37\n"
        "#trait_reported=Synthetic trait\n#weight_type=beta\n#variants_number=1\n"
        "chr_name\tchr_position\teffect_allele\tother_allele\t"
        "effect_weight\thm_chr\thm_pos\n"
        f"1\t123\t{effect}\t{other}\t1\t{chrom}\t{target}\n"
    )


class PrsRegressionTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.scores = self.root / "scores"
        self.scores.mkdir()
        self.prs = str(self.root / "prs.db")
        self.genome = str(self.root / "genome.db")
        self.enterContext(patch.dict(os.environ, {
            "GENOME_DB": self.genome,
            "PRS_DB": self.prs,
            "PRS_PERF_DB": str(self.root / "absent.db"),
            "GENOSCOPE_USAGE_LOG": "off",
            "PRS_ROOT": str(self.root),
            "PRS_MIN_FREE_GB": "0",
            "PRS_MAX_PENDING": "12",
            "PRS_VAR_BUDGET": "0",
        }))

    def build_catalog(self, pos="100", effect="G", other="A", genotypes=None):
        """Create a one-score catalog via the normal ingest and --fill-eaf paths."""
        (self.scores / "PGS1.txt").write_text(model("PGS1", pos, effect, other))
        catalog.ingest(str(self.scores), {}, self.prs)
        if genotypes is None:
            genotypes = ["1|1"] * 100 + ["1|0"] * 100
        names = [f"s{i}" for i in range(len(genotypes))]
        vcf, samples = self.root / "panel.vcf", self.root / "samples.panel"
        vcf.write_text(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(names)
            + f"\n1\t{pos}\t.\tA\tG\t.\t.\t.\tGT\t"
            + "\t".join(genotypes) + "\n"
        )
        samples.write_text("sample\tsuper_pop\n" + "".join(f"{n}\tEUR\n" for n in names))
        counts = panel.build(self.prs, str(vcf), str(samples), "synthetic",
                             min_n=100, force=True, fill_eaf=True)
        self.assertEqual(counts["written"], 1)

    def score_genome(self):
        with closing(sqlite3.connect(self.genome)) as db:
            db.executescript("""
                CREATE TABLE variants (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, gt TEXT);
                INSERT INTO variants VALUES ('1', 100, 'A', 'G', '1/1');
            """)
        self.assertEqual(self.refresh(), 0)
        self.assertTrue(precompute_fresh(self.genome, self.prs))

    def refresh(self):
        with redirect_stdout(io.StringIO()):
            return precompute.main(["--genome", self.genome, "--prs", self.prs])

    def factor(self):
        return tools._polygenic_scores(
            None, "PGS1", None, 0, "EUR", "coverage_desc", 1, 0
        ).factors[0]

    def test_r05_tied_maximum(self):
        """A score shared by 500 of 503 people cannot be an extreme outlier."""
        self.build_catalog(genotypes=["1|1"] * 500 + ["1|0"] * 3)
        self.score_genome()
        self.assertEqual(self.factor().percentile, 50.3)
        result = tools._discover_prs("EUR", "B", 10, 0)
        self.assertEqual(
            result.base_rate.traits_in_tails, 0,
            "Only 3/503 scores are lower. The other 500 tie the sample.",
        )
        self.assertEqual(result.insights, [])

    def test_r05_strict_range_and_ties(self):
        """Only scores strictly beyond either endpoint get the outside flag."""
        rank = tools._prs_percentile
        self.assertIsNone(rank(0, []))
        self.assertEqual(rank(2, [2] * 100), 50)
        self.assertEqual(rank(1, [1, 1, 2, 3]), 25)
        self.assertEqual(rank(1.5, [1, 1, 2, 3]), 50)
        large = list(range(1001))
        self.assertEqual(rank(-1, large), 0)
        self.assertGreater(rank(0, large), 0)
        self.assertLess(rank(1000, large), 100)
        self.assertEqual(rank(1001, large), 100)

    def test_r06_unmapped_coordinate(self):
        """An unmapped GRCh38 position must never enter a GRCh37 model."""
        source = self.scores / "PGS1.txt"
        source.write_text(model("PGS1", target=""))
        _, variants = catalog.parse_scorefile(str(source))
        self.assertEqual(variants, [], "Position 123 only exists in the source build.")

    def test_r06_partial_loss_remains_visible(self):
        source = self.scores / "PGS1.txt"
        mapped = model("PGS1").replace("#variants_number=1\n", "")
        source.write_text(mapped + "1\t999\tG\tA\t1\t\t\n")
        with redirect_stderr(io.StringIO()) as err:
            catalog.ingest(str(self.scores), {}, self.prs)
        self.assertIn("PGS1: dropped 1/2", err.getvalue())
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertEqual(db.execute(
                "SELECT genome_build,variants_number FROM prs_scores").fetchone(),
                ("GRCh37", 2))
            self.assertEqual(db.execute("SELECT pos FROM prs_models").fetchall(), [(100,)])

    def test_r06_coordinates_are_an_indivisible_pair(self):
        source = self.scores / "PGS1.txt"
        mapped = model("PGS1")
        for bad in (
            mapped.replace("\t1\t100\n", "\t\t100\n"),
            mapped.replace("\t1\t100\n", "\t2\t\n"),
            mapped.replace("HmPOS_build=GRCh37", "HmPOS_build=GRCh38"),
            model("PGS1", target="0"),
        ):
            with self.subTest(row=bad):
                source.write_text(bad)
                self.assertEqual(catalog.parse_scorefile(str(source))[1], [])
        native = ("#genome_build=GRCh37\n"
                  "chr_name\tchr_position\teffect_allele\teffect_weight\n1\t123\tA\t1\n")
        source.write_text(native)
        self.assertEqual(catalog.parse_scorefile(str(source))[1][0]["pos"], 123)
        source.write_text(native.replace("GRCh37", "GRCh38"))
        self.assertEqual(catalog.parse_scorefile(str(source))[1], [])

    def test_r11_incremental_after_fill_eaf(self):
        """Adding a score must still work after the panel adds its frequency column."""
        self.build_catalog()
        (self.scores / "PGS2.txt").write_text(model("PGS2"))
        try:
            catalog.ingest(str(self.scores), {}, self.prs, incremental=True)
        except sqlite3.OperationalError as exc:
            self.fail(f"Incremental ingest failed after --fill-eaf: {exc}")
        with closing(sqlite3.connect(self.prs)) as db:
            rows = db.execute(
                "SELECT score_id, panel_eaf FROM prs_models ORDER BY score_id").fetchall()
        self.assertEqual(rows, [("PGS1", 0.75), ("PGS2", None)])

    def stream(self):
        # Load fresh module state with this test's PRS_ROOT. Only the local
        # ingester runs. The downloader and main entry point are never started.
        (self.root / "done").mkdir()
        path = Path(catalog.__file__).with_name("prs_catalog_build.py")
        spec = importlib.util.spec_from_file_location("synthetic_stream", path)
        stream = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(stream)
        stream.CATS = None
        stream.done_downloading.set()
        return stream

    def test_r11_incremental_stream_retry(self):
        """A retry must never mark a score as complete with zero stored variants."""
        self.build_catalog()
        source = self.scores / "PGS2.txt.gz"
        source.write_bytes(gzip.compress(model("PGS2").encode()))
        stream = self.stream()
        done = self.root / "done"
        # Fail after metadata is written. Removing the trigger simulates a
        # successful retry without relying on a particular schema mismatch.
        with closing(sqlite3.connect(self.prs)) as db:
            db.executescript("""
                CREATE TRIGGER fail_write BEFORE INSERT ON prs_models
                BEGIN SELECT RAISE(ABORT, 'synthetic write failure'); END;
            """)
        stream.ingester()
        self.assertTrue(source.exists())
        self.assertFalse((done / "PGS2").exists())
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertIsNone(db.execute(
                "SELECT 1 FROM prs_scores WHERE score_id='PGS2'").fetchone())
            db.execute("DROP TRIGGER fail_write")
        stream.stop.clear()
        stream.ingester()
        with closing(sqlite3.connect(self.prs)) as db:
            counts = db.execute("""
                SELECT variants_number, COUNT(m.pos)
                FROM prs_scores LEFT JOIN prs_models m USING(score_id)
                WHERE score_id = 'PGS2' GROUP BY score_id
            """).fetchone()
        self.assertEqual(
            (counts, (done / "PGS2").exists()), ((1, 1), True),
            "PGS2 must have its one declared variant when the done marker is written.",
        )
        self.assertFalse(source.exists())

    def test_r11_recover_legacy_orphan(self):
        """Even a legacy done marker must not hide a metadata-only score."""
        self.build_catalog()
        stream = self.stream()
        with closing(sqlite3.connect(self.prs)) as db, db:
            db.execute("DELETE FROM prs_models WHERE score_id='PGS1'")
            self.assertEqual(catalog.complete_scores(db), set())
        (self.root / "done" / "PGS1").touch()
        self.assertNotIn("PGS1", stream._completed_markers())
        self.assertFalse((self.root / "done" / "PGS1").exists())
        catalog.ingest(str(self.scores), {}, self.prs, incremental=True)
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertEqual(catalog.complete_scores(db), {"PGS1"})
            self.assertIsNone(db.execute("SELECT 1 FROM prs_distributions").fetchone())

    def test_r01_interpolated_depth_caps_confidence(self):
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        bed = self.root / "depth.bed"
        bed.write_text("1\t3999\t4000\t25\n")
        coverage.build(bed, self.genome, estimated=True)
        self.assertEqual(self.refresh(), 0)
        f = self.factor()
        self.assertIn("estimated_coverage", f.caveats)
        self.assertEqual(tools._grade_prs(["estimated_coverage"], None), "C")
        self.assertIn("estimated", tools._prs_basis(f.coverage, f.caveats, None))

    def test_r12_coverage_cache(self):
        """An added no-coverage interval changes the score and invalidates the cache."""
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        self.assertEqual(self.factor().raw_score, 2)
        bed = self.root / "coverage.bed"
        bed.write_text("1\t3999\t4000\tno_coverage\n")
        coverage.build(str(bed), self.genome)
        self.assertFalse(
            precompute_fresh(self.genome, self.prs),
            "This site changed from assumed reference (2) to mean-imputed (0.5).",
        )
        self.assertEqual(self.refresh(), 0)
        f = self.factor()
        self.assertEqual((f.raw_score, f.coverage, f.percentile), (0.5, 0, 50))

    def test_r12_coverage_changes_while_scoring(self):
        """Replace an existing track after reading it, before publishing the score."""
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("1\t3999\t4000\tcallable\n")
        coverage.build(str(bed), self.genome)

        def score_then_replace(*args):
            scores = tools._score_models(*args)
            bed.write_text("1\t3999\t4000\tno_coverage\n")
            coverage.build(str(bed), self.genome)
            return scores

        with patch.object(precompute, "_score_models", score_then_replace), \
                redirect_stderr(io.StringIO()) as err:
            self.assertEqual(self.refresh(), 1)
            self.assertIn("Coverage changed", err.getvalue())
        self.assertFalse(precompute_fresh(self.genome, self.prs))
        self.assertEqual(self.refresh(), 0)
        self.assertEqual(self.factor().raw_score, 0.5)

    def test_r12_coverage_upgrade_invalidates_genome_only(self):
        self.build_catalog()
        self.score_genome()
        with patch.object(tools, "_PRS_COVERAGE_VERSION", 999):
            self.assertFalse(precompute_fresh(self.genome, self.prs))
            with closing(sqlite3.connect(self.prs)) as db:
                self.assertTrue(tools._prs_distributions_current(db))

    def test_r12_mixed_chromosome_aliases_stay_sorted(self):
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("chr1\t9\t10\tcallable\n1\t3999\t4000\tcallable\n")
        coverage.build(str(bed), self.genome)
        self.assertEqual(self.refresh(), 0)
        self.assertEqual(self.factor().raw_score, 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
