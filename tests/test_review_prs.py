"""Offline regression cases for the Genoscope PRS review.

Run from the repository root with its Python dependencies installed:
    GENOSCOPE_USAGE_LOG=off python -B -m unittest tests.test_review_prs

These tests exercise the production builders with synthetic temporary databases.
No network, reference downloads, existing catalogs or personal data are needed.
"""

import asyncio
import gzip
import importlib.util
import io
import json
import os
import shutil
import subprocess
import sqlite3
import tempfile
import unittest
from contextlib import closing, redirect_stderr, redirect_stdout
from itertools import permutations
from pathlib import Path
from unittest.mock import patch

import numpy as np

import build_callable_regions as coverage
import build_prs_distributions as panel
import build_prs_models as catalog
import build_prs_precomputed as precompute
from mcp_server import polygenic_scores as prs_feature
from mcp_server import trait_rules
from mcp_server.coverage import build_coverage_lookup
from mcp_server.errors import GenoscopeError
from mcp_server import discovery, prs_store, scoring, tools
from mcp_server.genotypes import gt_alleles
from mcp_server.prs_store import precompute_fresh
from mcp_server.schemas import ErrorOut
from webapp import DDL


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
            db.executescript(DDL + """
                INSERT INTO meta VALUES ('build', 'GRCh37');
                INSERT INTO meta VALUES ('total_variants', '1');
                INSERT INTO variants(chrom,pos,ref,alt,gt) VALUES ('1', 100, 'A', 'G', '1/1');
            """)
        self.assertEqual(self.refresh(), 0)
        self.assertTrue(precompute_fresh(self.genome, self.prs))

    def refresh(self):
        with redirect_stdout(io.StringIO()):
            return precompute.main(["--genome", self.genome, "--prs", self.prs])

    def factor(self):
        return prs_feature.read_scores(
            None, "PGS1", None, 0, "EUR", "coverage_desc", 1, 0
        ).factors[0]

    def test_mixed_scores_count_missing_catalog_rows_against_the_published_model(self):
        # Positions 99 and 100 were lost in harmonisation. The 89 supported
        # sites would incorrectly pass the threshold if divided by 98.
        rows = [dict(chrom="1", pos=i, effect_allele="G", other_allele="A",
                     ref_allele="A", weight=1, effect_allele_freq=0.25)
                for i in range(1, 99)]
        bed = self.root / "supplied.bed"
        bed.write_text("chr1\t96\t98\tcallable\n")
        coverage.build(bed, self.genome)
        with closing(sqlite3.connect(self.genome)) as db:
            status = build_coverage_lookup(db)
        # Each observed A/G adds one, the two supported references add zero,
        # and a gap adds 0.5. Half of the tie contributes to each midrank.
        for n, gaps, raw, pct in [(87, 9, 91.5, None), (88, 8, 92, 50), (89, 7, 92.5, 70)]:
            with self.subTest(observed=n):
                calls = {("1", i): [scoring.GenomeCall("A", "G", "0/1")] for i in range(1, n+1)}
                result = scoring.score_evidence(rows, calls, "beta", status)
                self.assertEqual((result.mapped, result.raw, result.abs_sum), (98, raw, raw))
                self.assertEqual(result.counts, scoring.EvidenceCounts(
                    observed=n, supplied_reference=2, imputed=gaps, no_coverage=gaps))
                decision = scoring.rank_eligibility(result.counts, result.mapped, 100)
                self.assertEqual(decision.coverage, (n + 2) / 100)
                self.assertEqual(decision.percentile(result.raw, [90, 91.5, 92, 92.5, 94],
                                                     result.abs_sum), pct)

    def test_variant_only_whole_genome_loses_rank_without_callable_evidence(self):
        # A compact 22-autosome control. Each block of ten has one A/G,
        # one G/G and eight A/A calls. The effect allele alternates G, A.
        # Each block contributes 1 + 0 + 4*2 = 9 with or without explicit A/A.
        rows, explicit, variants = [], {}, {}
        bed = self.root / "autosomes.bed"
        bed.write_text("".join(f"chr{ch}\t0\t100\tcallable\n" for ch in range(1, 23)))
        coverage.build(bed, self.genome)
        with closing(sqlite3.connect(self.genome)) as db:
            status = build_coverage_lookup(db)
        for chrom in map(str, range(1, 23)):
            for pos in range(1, 101):
                effect, other = ("G", "A") if pos % 2 else ("A", "G")
                rows.append(dict(chrom=chrom, pos=pos, effect_allele=effect, other_allele=other,
                                 ref_allele="A", weight=1, effect_allele_freq=0.25))
                gt = {1: "0/1", 2: "1/1"}.get(pos % 10, "0/0")
                explicit[chrom, pos] = [scoring.GenomeCall("A", "G", gt)]
                if gt != "0/0":
                    variants[chrom, pos] = explicit[chrom, pos]
        counts = scoring.EvidenceCounts
        for calls, track, expected, pct in [
            (explicit, None, counts(observed=2200), 50),
            (variants, None, counts(observed=440, assumed=1760), None),
            (variants, status, counts(observed=440, supplied_reference=1760), 50),
        ]:
            with self.subTest(expected=expected):
                result = scoring.score_evidence(rows, calls, "beta", track)
                self.assertEqual((result.raw, result.abs_sum, result.ref_frac), (1980, 1980, 0.5))
                self.assertEqual(result.counts, expected)
                decision = scoring.rank_eligibility(result.counts, result.mapped, 2200)
                self.assertEqual(decision.percentile(result.raw, [1500, 1980, 2400],
                                                     result.abs_sum), pct)

    def test_empty_reference_lattice_preserves_raw_score_without_a_rank(self):
        self.build_catalog()
        self.score_genome()
        self.assertIsNotNone(self.factor().percentile)
        for lattice in ("[]", "{}", "bad JSON", None, '[0, "2"]', "[true]", "[1, 0]",
                        "[NaN]", "[1e400]", "[-Infinity]", "[null]"):
            with self.subTest(lattice=lattice):
                with closing(sqlite3.connect(self.prs)) as db, db:
                    db.execute("UPDATE prs_distributions SET stats_json=?", (lattice,))
                self.assertEqual(self.refresh(), 0)
                factor = self.factor()
                self.assertEqual(factor.raw_score, 2)
                self.assertIsNone(factor.percentile)
                self.assertEqual(factor.rank_withheld_reason, "no_reference_distribution")

    def test_category_labels_are_strings_before_replacing_a_catalog(self):
        cats = self.root / "categories.json"
        args = ["--scores-dir", str(self.scores), "--categories", str(cats),
                "--output", self.prs, "--force"]
        source = self.scores / "PGS1.txt"
        source.write_text("#trait_efo=A,B\n" + model("PGS1"))
        cats.write_text('{"A":"First","B":["Second","First"]}')
        self.assertEqual(catalog.main(args), 0)
        source.unlink()
        for bad in ([], {"A": 1}, {"A": [False]}, {"A": {"wrong": "shape"}}):
            with self.subTest(bad=bad):
                cats.write_text(json.dumps(bad))
                with self.assertRaisesRegex(ValueError, "categor"):
                    catalog.main(args)
                with closing(sqlite3.connect(self.prs)) as db:
                    self.assertEqual(db.execute(
                        "SELECT topic FROM prs_score_topics ORDER BY topic").fetchall(),
                        [("First",), ("Second",)])

    def test_r05_tied_maximum(self):
        """A score shared by 500 of 503 people cannot be an extreme outlier."""
        self.build_catalog(genotypes=["1|1"] * 500 + ["1|0"] * 3)
        self.score_genome()
        self.assertEqual(self.factor().percentile, 50.3)
        result = discovery._discover_prs("EUR", "B", 10, 0)
        self.assertEqual(
            result.base_rate.traits_in_tails, 0,
            "Only 3/503 scores are lower. The other 500 tie the sample.",
        )
        self.assertEqual(result.insights, [])

    def test_r05_strict_range_and_ties(self):
        """Only scores strictly beyond either endpoint get the outside flag."""
        rank = scoring.prs_percentile
        self.assertIsNone(rank(0, [], 0))
        self.assertEqual(rank(2, [2] * 100, 2), 50)
        self.assertEqual(rank(1, [1, 1, 2, 3], 1), 25)
        self.assertEqual(rank(1.5, [1, 1, 2, 3], 1.5), 50)
        large = list(range(1001))
        self.assertEqual(rank(-1, large, 1), 0)
        self.assertGreater(rank(0, large, 0), 0)
        self.assertLess(rank(1000, large, 1000), 100)
        self.assertEqual(rank(1001, large, 1001), 100)

    def test_catalog_ignores_trailing_fields_but_defers_a_short_row(self):
        source = self.scores / "PGS1.txt"
        header, row = model("PGS1").rstrip("\n").rsplit("\n", 1)
        source.write_text(f"{header}\n{row}\textra\n")
        _, variants = catalog.parse_scorefile(str(source), incremental=True)
        self.assertEqual(variants, [dict(chrom="1", pos=100, effect_allele="G",
                                         other_allele="A", weight=1.0, freq=None)])
        # A truncated mapping must be retried, even when source coordinates exist.
        short = row.rsplit("\t", 1)[0]
        source.write_text(f"{header}\n{short}\n")
        with self.assertRaisesRegex(EOFError, "incomplete row 1"):
            catalog.parse_scorefile(str(source), incremental=True)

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
        self.assertEqual(trait_rules.grade_prs(["estimated_coverage"], None), "C")
        self.assertIn("estimated", discovery._prs_basis(f.coverage, f.caveats, None))
        self.assertEqual(f.rank_withheld_reason, "estimated_coverage")
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET estimated=0")
        self.assert_stale_score_withheld()
        coverage.build(bed, self.genome)
        self.assertEqual(self.refresh(), 0)
        f = self.factor()
        self.assertEqual((f.evidence.supplied_reference, f.percentile), (1, 100))
        self.assertIn("supplied coverage 1", discovery._prs_support(f.evidence))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET supplied_reference=0,variants_used=0,assumed=1")
        self.assert_stale_score_withheld()

    def assert_stale_score_withheld(self):
        # Observe the public response while a rebuild cannot race the read.
        with patch("mcp_server.prs_refresh.refresh_prs_precompute", return_value=False):
            out = asyncio.run(tools.polygenic_scores(score_id="PGS1", population="EUR"))
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.entity, "prs_precomputed")

    def test_v3_scores_and_distributions_require_separate_refreshes(self):
        with patch.object(scoring, "SCORING_VERSION", 3):
            self.build_catalog()
            self.score_genome()
            self.assertIsNotNone(self.factor().percentile)
        self.assertFalse(precompute_fresh(self.genome, self.prs))
        self.assert_stale_score_withheld()
        self.assertEqual(self.refresh(), 0)
        current = self.factor()
        self.assertEqual(current.raw_score, 2)
        self.assertIsNone(current.percentile)
        self.assertIsNone(current.reference_population)
        self.assertIn("reference_distribution_outdated", current.caveats)

        panel.build(self.prs, str(self.root / "panel.vcf"), str(self.root / "samples.panel"),
                    "synthetic", 100, True, fill_eaf=True)
        self.assert_stale_score_withheld()
        self.assertEqual(self.refresh(), 0)
        self.assertEqual(self.factor().percentile, 75)

    def test_direct_unknown_and_failed_filters_with_and_without_supplied_coverage(self):
        self.build_catalog()
        self.score_genome()
        public = asyncio.run(tools.polygenic_scores(population="EUR"))
        self.assertIn("no recorded FILTER", " ".join(public.notes))
        self.assertIn("no FILTER metadata", discovery._prs_basis(1, public.factors[0].caveats, None))
        counts = scoring.EvidenceCounts
        observed = counts(observed=1)
        legacy = counts(observed=1, unknown_filter=1)
        filtered = counts(imputed=1, filtered=1)
        conflict = counts(imputed=1, unresolved_split=1)
        for supplied in (False, True):
            if supplied:
                bed = self.root / "track.bed"
                bed.write_text("1\t99\t100\tcallable\n")
                coverage.build(bed, self.genome)
            for marker in (None, ".", ""):
                for rows, expected, raw, pct, reason in [
                    ([("LowQual", "1/1")], filtered, 1.5, None, "filtered"),
                    ([(marker, "0/1")], legacy, 1, 25, None),
                    ([(marker, "./.")], counts(imputed=1), 1.5, None, "no_support"),
                    ([(marker, "0/1"), ("PASS", "1/1")], conflict, 1.5, None, "unresolved_split"),
                    ([(marker, "0/1"), ("LowQual", "1/1")], legacy, 1, 25, None),
                    ([("PASS", "0/1"), ("LowQual", "1/1")], observed, 1, 25, None),
                ]:
                    for order in permutations(rows):
                        with self.subTest(supplied=supplied, order=order):
                            with closing(sqlite3.connect(self.genome)) as db, db:
                                db.execute("DELETE FROM variants")
                                db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) "
                                               "VALUES ('1',100,'A','G',?,?)", order)
                                db.execute("UPDATE meta SET value=? WHERE key='total_variants'",
                                           (str(len(rows)),))
                            self.assertEqual(self.refresh(), 0)
                            f = self.factor()
                            self.assertEqual(f.evidence.model_dump(), expected._asdict())
                            self.assertEqual((f.raw_score, f.percentile, f.rank_withheld_reason),
                                             (raw, pct, reason))
                            self.assertEqual("unknown_filter" in f.caveats, expected == legacy)

    def test_a_second_record_at_one_site_never_reaches_a_site_with_the_same_call(self):
        # Sites with one equal call share a list. If a later record extended it, every other
        # site with this call would look like an unresolved split and lose its observation.
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE variants (chrom TEXT,pos INTEGER,ref TEXT,alt TEXT,gt TEXT,filter TEXT)")
            db.executemany("INSERT INTO variants VALUES ('chr1',?,'A',?,?,'PASS')", [
                (1, "G", "0/1"), (2, "G", "0/1"), (1, "T", "0/0"), (1, "C", "0/0"), (3, "G", "0/1")])
            calls = precompute._calls(db)
        het, no_t, no_c = (scoring.GenomeCall("A", alt, gt)
                           for alt, gt in (("G", "0/1"), ("T", "0/0"), ("C", "0/0")))
        self.assertEqual(calls, {("1", 1): [het, no_t, no_c], ("1", 2): [het], ("1", 3): [het]})

    def test_read_only_cache_keeps_current_rows_but_rejects_stale_until_retry(self):
        from mcp_server import prs_refresh

        self.build_catalog()
        self.score_genome()
        previous = prs_store.current_revision()
        self.assertTrue(previous)
        connect = sqlite3.connect

        def read_only(url, *args, **kwargs):
            # Force SQLite read-only mode even if the test runs as root.
            return connect(url.replace("?mode=rw", "?mode=ro"), *args, **kwargs)

        with patch.object(sqlite3, "connect", read_only), redirect_stdout(io.StringIO()):
            self.assertEqual(precompute.main(["--if-stale"]), 0)
            self.assertEqual(self.factor().percentile, 75)
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET catalog_sig='coverage1'")
        stale = Path(self.genome).read_bytes()
        with patch.object(sqlite3, "connect", read_only), redirect_stderr(io.StringIO()):
            self.assertEqual(self.refresh(), 1)
        self.assertEqual(Path(self.genome).read_bytes(), stale)
        self.assert_stale_score_withheld()
        self.assertIsNone(prs_store.current_revision())
        # Exercise the actual child process after a failed write and retry.
        with patch.dict(os.environ, GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""):
            prs_refresh._run_precompute(self.genome, self.prs)
        self.assertTrue(prs_store.current_revision())
        self.assertNotEqual(prs_store.current_revision(), previous)
        self.assertEqual(self.factor().percentile, 75)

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
        self.assert_stale_score_withheld()
        self.assertEqual(self.refresh(), 0)
        f = asyncio.run(tools.polygenic_scores(score_id="PGS1", population="EUR")).factors[0]
        self.assertEqual((f.raw_score, f.coverage, f.percentile), (0.5, 0, None))
        self.assertEqual(f.rank_withheld_reason, "no_coverage")

    def test_r12_coverage_changes_while_scoring(self):
        """Replace an existing track after reading it, before publishing the score."""
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("1\t3999\t4000\tcallable\n")
        coverage.build(str(bed), self.genome)

        def score_then_replace(*args):
            scores = scoring.score_evidence(*args)
            bed.write_text("1\t3999\t4000\tno_coverage\n")
            coverage.build(str(bed), self.genome)
            return scores

        with patch.object(precompute, "score_evidence", side_effect=score_then_replace) as score, \
                redirect_stderr(io.StringIO()) as err:
            self.assertEqual(self.refresh(), 1)
            score.assert_called_once()
            self.assertIn("Coverage changed", err.getvalue())
        self.assertFalse(precompute_fresh(self.genome, self.prs))
        self.assertEqual(self.refresh(), 0)
        self.assertEqual(self.factor().raw_score, 0.5)

    def test_unversioned_track_cannot_produce_a_score(self):
        """Without a revision we cannot detect coverage changes during scoring."""
        self.build_catalog()
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("1\t99\t100\tcallable\n")
        coverage.build(bed, self.genome)
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("DELETE FROM callable_regions_meta WHERE key='revision'")
        with redirect_stderr(io.StringIO()) as err:
            self.assertEqual(self.refresh(), 1)
            self.assertIn("coverage", err.getvalue())
        self.assertFalse(precompute_fresh(self.genome, self.prs))

    def test_fresh_score_cannot_bypass_upload_schema_check(self):
        """A matching catalog signature cannot replace the genome's evidence."""
        self.build_catalog()
        self.score_genome()
        with closing(sqlite3.connect(self.genome)) as db:
            db.execute("ALTER TABLE variants DROP COLUMN gq")
        with redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()):
            result = precompute.main(["--genome", self.genome, "--prs", self.prs, "--if-stale"])
            self.assertEqual(result, 1)
            self.assertIn("incompatible genome", err.getvalue())

    def test_polygenic_scores_rejects_incompatible_genome_with_fresh_cache(self):
        """A reader must validate the upload even if no refresh runs."""
        self.build_catalog()
        self.score_genome()
        query = {"score_id": "PGS1", "population": "EUR"}
        before = asyncio.run(tools.polygenic_scores(**query))
        self.assertEqual([f.raw_score for f in before.factors], [2])

        with closing(sqlite3.connect(self.genome)) as db:
            db.execute("ALTER TABLE variants DROP COLUMN gq")
        after = asyncio.run(tools.polygenic_scores(**query))
        self.assertIsInstance(after, ErrorOut)
        self.assertEqual(after.entity, "genome")
        self.assertIn("incompatible genome", after.message)

    def test_r12_coverage_upgrade_invalidates_genome_only(self):
        self.build_catalog()
        self.score_genome()
        with patch.object(prs_store, "COVERAGE_VERSION", 999):
            self.assertFalse(precompute_fresh(self.genome, self.prs))
            with closing(sqlite3.connect(self.prs)) as db:
                self.assertTrue(prs_store.distributions_current(db))

    def test_r12_mixed_chromosome_aliases_stay_sorted(self):
        self.build_catalog(pos="4000", effect="A", other="G")
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("chr1\t9\t10\tcallable\n1\t3999\t4000\tcallable\n")
        coverage.build(str(bed), self.genome)
        self.assertEqual(self.refresh(), 0)
        self.assertEqual(self.factor().raw_score, 2)

    def test_rank_allows_different_accumulation_order(self):
        # The panel and the genome sum sites in different orders.
        rank = scoring.prs_percentile
        a, b = 0.1 + 0.2 + 0.3, 0.3 + 0.2 + 0.1
        self.assertNotEqual(a, b)
        self.assertEqual(rank(a, [b] * 100, a), 50)
        self.assertEqual(rank(b, [a] * 100, b), 50)
        self.assertEqual(rank(a, [b - 1e-12, b, b + 1e-12], a), 50)
        self.assertEqual(rank(a + 1e-12, [b], a + 1e-12), 100)
        self.assertEqual(rank(a - 1e-12, [b], a + 1e-12), 0)
        self.assertEqual(rank(1e-20, [0], 1e-20), 100)
        self.assertEqual(rank(0.1 + 0.2 - 0.3, [0.0], 0.6), 50)
        self.assertEqual(rank(1e-12, [0.0], 0.6), 100)

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_subset_tracks_both_source_and_sample_changes(self):
        vcf, samples = self.root / "source.vcf", self.root / "source.panel"
        vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=1>\n"
                       '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
                       "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n")
        samples.write_text("sample\tsuper_pop\nS1\tEUR\nS2\tAFR\n")

        def subset():
            path = panel._subset_panel(str(vcf), str(samples), "EUR")
            return panel._panel_samples(path), panel.read_panel(path, {("1", 100)})[1][
                ("1", 100)][3].tolist()

        self.assertEqual(subset(), (["S1"], [1]))
        self.assertEqual(subset(), (["S1"], [1]))
        vcf.write_text(vcf.read_text().replace("0/1", "1/1"))
        self.assertEqual(subset(), (["S1"], [2]))
        samples.write_text("sample\tsuper_pop\nS1\tAFR\nS2\tEUR\n")
        self.assertEqual(subset(), (["S2"], [0]))

    def test_partial_and_haploid_panel_gt_are_imputed(self):
        cases = ["0/.", "1|.", ".", "./.", "0", "1", "0/2", "0/1/1", "1/0", "1|1"]
        fields = ["1", "100", ".", "A", "G", ".", ".", ".", "GT"]
        _, site = panel._parse_site(fields + cases, {("1", 100)})
        self.assertEqual(list(site[-1]), [-1] * 8 + [1, 2])
        # FORMAT/DP is never an allele index.
        _, site = panel._parse_site(fields[:-1] + ["DP", "11", "0"], {("1", 100)})
        self.assertEqual(list(site[-1]), [-1, -1])

    def test_split_calls_match_panel_independently_of_order(self):
        self.build_catalog()
        self.score_genome()
        vcf = self.root / "panel.vcf"
        header = vcf.read_text().splitlines()[0]
        for gt1, gt2, expected in (("0/0", "0/1", 1), ("0/1", "0/1", None),
                                   ("0/1", "0/0", None), ("./.", "0/1", None)):
            rows = [("T", gt1), ("G", gt2)]
            for order in (rows, rows[::-1]):
                with self.subTest(order=order):
                    # 100 known G/G calls fix the imputation value at two copies
                    # when the other 100 calls are ambiguous.
                    vcf.write_text(header + "\n" + "".join(
                        f"1\t100\t.\tA\t{alt}\t.\t.\t.\tGT" + f"\t{gt}" * 100
                        + ("\t1|1" if alt == "G" else "\t0|0") * 100 + "\n"
                        for alt, gt in order))
                    panel.build(self.prs, str(vcf), str(self.root / "samples.panel"),
                                "split", 100, True, fill_eaf=True)
                    with closing(sqlite3.connect(self.genome)) as db, db:
                        db.execute("DELETE FROM variants")
                        db.executemany("INSERT INTO variants(chrom,pos,ref,alt,gt) "
                                       "VALUES ('1',100,'A',?,?)", order)
                    self.assertEqual(self.refresh(), 0)
                    factor = self.factor()
                    self.assertEqual(factor.coverage, int(expected is not None))
                    self.assertEqual(factor.raw_score, 2 if expected is None else expected)
                    self.assertEqual(factor.percentile, None if expected is None else 25)

    def test_conflict_is_imputed_even_with_coverage_on_scalar_panel_and_cache(self):
        # A/A is 2 copies, A/G is 1, and an unresolved site imputes 0.5.
        self.build_catalog(effect="A", other="G")
        self.score_genome()
        bed = self.root / "coverage.bed"
        bed.write_text("1\t99\t100\tcallable\n")
        coverage.build(bed, self.genome)
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("DELETE FROM variants")
        self.assertEqual(self.refresh(), 0)
        absent = self.factor()
        self.assertEqual((absent.raw_score, absent.variants_used), (2, 1))

        model = dict(chrom="1", pos=100, effect_allele="A", other_allele="G",
                     ref_allele="A", weight=1, effect_allele_freq=0.25)
        for sibling, used in [(("G", "0/0"), 0), (("g", "0|0"), 0),
                              (("G", "1/1"), 0), (("T", "0/1"), 0),
                              (("G", "1|0"), 1), (("T", "0/0"), 1),
                              (("G,<NON_REF>", "0/0"), 0), (("G,AT", "0/0"), 0),
                              (("T,<NON_REF>", "0/0"), 1),
                              (("<NON_REF>", "0/0"), 1), (("<NON_REF>", "0/1"), 0),
                              (("<*>", "1/1"), 0), ((".", "0/1"), 0)]:
            for order in permutations([("G", "0/1"), sibling]):
                expected = 1 if used else 0.5
                calls = [scoring.GenomeCall("A", alt, gt) for alt, gt in order]
                with self.subTest(order=order, path="scalar"):
                    raw = scoring.score_evidence([model], {("1", 100): calls}, "beta",
                                                 coverage_at=lambda *_: "homozygous_reference")
                    self.assertEqual((raw.raw, raw.counts.used, raw.mapped), (expected, used, 1))
                with self.subTest(order=order, path="panel"):
                    sites = {}
                    for alt, gt in order:
                        fields = ["1", "100", ".", "A", alt, ".", ".", ".", "GT", gt]
                        panel._add_site(sites, panel._parse_site(fields, {("1", 100)}))
                    weights = [("1", 100, "A", "G", 1, 0.25)]
                    self.assertEqual(panel._accumulate(weights, "beta", np.zeros(1), sites)[0],
                                     expected)
                with self.subTest(order=order, path="cached"):
                    with closing(sqlite3.connect(self.genome)) as db, db:
                        db.execute("DELETE FROM variants")
                        db.executemany("INSERT INTO variants(chrom,pos,ref,alt,gt) "
                                       "VALUES ('1',100,'A',?,?)", order)
                    self.assertEqual(self.refresh(), 0)
                    factor = self.factor()
                    self.assertEqual((factor.raw_score, factor.variants_used), (expected, used))
                    self.assertEqual("low_coverage" in factor.caveats, not used)

    def test_failed_panel_preflight_preserves_last_good_distribution(self):
        self.build_catalog()
        samples = self.root / "samples.panel"
        samples.write_text("sample\tsuper_pop\nunknown\tEUR\n")
        for builder, kwargs in ((panel.build, {}), (panel.build_parallel, {"jobs": 2})):
            with self.subTest(builder=builder), patch.object(
                    panel, "_panel_samples", return_value=["s0", "s1"]):
                with self.assertRaisesRegex(ValueError, "population"):
                    builder(self.prs, str(self.root / "panel.vcf"), str(samples),
                            "bad", 100, True, fill_eaf=True, **kwargs)
                with closing(sqlite3.connect(self.prs)) as db:
                    self.assertTrue(prs_store.distributions_current(db))
                    self.assertEqual(db.execute("SELECT panel FROM prs_distributions").fetchone(),
                                     ("synthetic",))
                    self.assertEqual(db.execute("SELECT ref_allele,panel_eaf FROM prs_models")
                                     .fetchone(), ("A", 0.75))

    def test_plain_rebuild_cannot_inherit_a_previous_fill_stamp(self):
        self.build_catalog()
        args = (self.prs, str(self.root / "panel.vcf"), str(self.root / "samples.panel"))
        panel.build(*args, "synthetic", 100, False)
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertTrue(prs_store.distributions_current(db))  # nothing rewritten
        panel.build(*args, "other", 100, True)
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertFalse(prs_store.distributions_current(db))

    def test_panel_rebuild_clears_the_old_reference_allele(self):
        self.build_catalog(pos="4000", effect="A", other="G")
        vcf = self.root / "panel.vcf"
        vcf.write_text(vcf.read_text().replace("1\t4000\t", "1\t4001\t"))
        panel.build(self.prs, str(vcf), str(self.root / "samples.panel"),
                    "new-panel", 100, True, fill_eaf=True)
        self.score_genome()
        f = self.factor()
        self.assertEqual((f.coverage, f.raw_score, f.percentile), (0, 0, None))

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_panel_aliases_in_both_directions_and_builders(self):
        self.build_catalog()
        plain = self.root / "panel.vcf"
        source = plain.read_text()
        samples = str(self.root / "samples.panel")
        for model_chrom, panel_chrom in (("1", "chr1"), ("chr1", "1"), ("MT", "chrM")):
            with closing(sqlite3.connect(self.prs)) as db, db:
                db.execute("UPDATE prs_models SET chrom=?", (model_chrom,))
            plain.write_text("##fileformat=VCFv4.2\n" + source.replace(
                "\n1\t100", f"\n{panel_chrom}\t100"))
            vcf = str(self.root / (panel_chrom + ".vcf.gz"))
            subprocess.run(["bcftools", "view", "-Oz", "-o", vcf, str(plain)], check=True)
            subprocess.run(["bcftools", "index", "-t", vcf], check=True)
            for builder, kwargs in ((panel.build, {}), (panel.build_parallel, {"jobs": 2})):
                with self.subTest(model=model_chrom, panel=panel_chrom, builder=builder):
                    builder(self.prs, vcf, samples, "alias", 100, True, fill_eaf=True, **kwargs)
                    with closing(sqlite3.connect(self.prs)) as db:
                        self.assertEqual(db.execute(
                            "SELECT ref_allele,panel_eaf FROM prs_models").fetchone(), ("A", 0.75))
                        lat = db.execute("SELECT stats_json FROM prs_distributions").fetchone()[0]
                        self.assertEqual(json.loads(lat), {"lattice": [1] * 100 + [2] * 100,
                                                           "complete": True})

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_panel_reference_is_specific_to_model_and_record_kind(self):
        # Each site is observed in the panel. Only a record of the right kind
        # can make its reference allele usable in a variants-only genome.
        rows = [
            ("SNV", "1", 100, "A", "G", 1),
            ("INS", "1", 200, "A", "AG", 1),
            ("SPLIT_SNV", "1", 300, "A", "G", 1),
            ("SPLIT_DEL", "1", 300, "AT", "A", 1),
            ("ALIAS", "1", 300, "A", "G", 1), ("ALIAS", "chr1", 300, "A", "G", 2),
            ("TIE", "1", 400, "A", "G", 0.1), ("TIE", "1", 402, "A", "G", 0.2),
            ("TIE", "1", 401, "A", "G", -0.3),
        ]
        with closing(sqlite3.connect(self.prs)) as db, db:
            catalog.create_schema(db)
            db.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,NULL,NULL)", rows)
            db.execute("INSERT INTO prs_scores SELECT score_id,score_id,NULL,'beta',"
                       "count(*),'GRCh37',NULL FROM prs_models GROUP BY score_id")
        with closing(sqlite3.connect(self.genome)) as db:
            db.executescript(DDL + "INSERT INTO meta VALUES ('build', 'GRCh37'), ('total_variants', '0');")
        samples = self.root / "samples.panel"
        samples.write_text("sample\tsuper_pop\nS1\tEUR\nS2\tEUR\n")
        plain = self.root / "panel.vcf"
        plain.write_text("##fileformat=VCFv4.2\n##contig=<ID=1>\n"
                         '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
                         "1\t100\t.\tA\tAG\t.\t.\t.\tGT\t0/0\t1/1\n"
                         "1\t200\t.\tA\tG\t.\t.\t.\tGT\t0/0\t1/1\n"
                         "1\t300\t.\tA\tG\t.\t.\t.\tGT\t0/0\t1/1\n"
                         "1\t300\t.\tAT\tA\t.\t.\t.\tGT\t0/0\t1/1\n"
                         + "".join(f"1\t{i}\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/0\n"
                                   for i in [400, 401, 402]))
        vcf = str(plain) + ".gz"
        subprocess.run(["bcftools", "view", "-Oz", "-o", vcf, str(plain)], check=True)
        subprocess.run(["bcftools", "index", "-t", vcf], check=True)
        bed = self.root / "supplied.bed"
        bed.write_text("1\t0\t500\tcallable\n")
        coverage.build(bed, self.genome)
        for builder, kwargs in ((panel.build, {}), (panel.build_parallel, {"jobs": 2})):
            builder(self.prs, vcf, str(samples), "test", 1, True, fill_eaf=True, **kwargs)
            self.assertEqual(self.refresh(), 0)
            out = prs_feature.read_scores(None, None, None, 0, "EUR", "coverage_desc", 10, 0)
            actual = {f.score_id: (f.raw_score, f.coverage, f.percentile) for f in out.factors}
            for sid, expected in {
                "SNV": (0, 0, None), "INS": (0, 0, None),
                "SPLIT_SNV": (2, 1, 75), "SPLIT_DEL": (2, 1, 75),
                "ALIAS": (6, 1, 75), "TIE": (0, 1, 50),
            }.items():
                with self.subTest(builder=builder, sid=sid):
                    self.assertEqual(actual[sid], expected)

    def test_missing_other_does_not_make_symbolic_alleles_observed(self):
        for alt, gt in ((".", "1/1"), ("*", "0/1"), ("<NON_REF>", "1/1")):
            alleles = gt_alleles(gt, "A", alt)
            self.assertIsNone(scoring.effect_dosage(alleles, "A", None, ("A", alt))[0])
        self.assertEqual(scoring.effect_dosage(["A", "A"], "A", None, ("A", "."))[0], 2)

    def test_changed_model_holds_reference_after_genome_refresh_until_panel_rebuild(self):
        self.build_catalog()
        self.score_genome()
        with closing(sqlite3.connect(self.prs)) as db, db:
            db.execute("UPDATE prs_models SET weight=2")
        self.assertEqual(self.refresh(), 0)
        factor = self.factor()
        self.assertIsNone(factor.percentile)
        self.assertIn("reference_distribution_outdated", factor.caveats)
        panel.build(self.prs, str(self.root / "panel.vcf"), str(self.root / "samples.panel"),
                    "synthetic", 100, True, fill_eaf=True)
        self.assertEqual(self.refresh(), 0)
        self.assertIsNotNone(self.factor().percentile)

    def test_same_size_catalog_replacement_invalidates_scores(self):
        self.build_catalog()
        self.score_genome()
        stamp = os.stat(self.prs)
        with closing(sqlite3.connect(self.prs)) as db, db:
            db.execute("UPDATE prs_models SET weight=2")
        os.utime(self.prs, ns=(stamp.st_atime_ns, stamp.st_mtime_ns + 1))
        self.assertFalse(precompute_fresh(self.genome, self.prs))
        self.assert_stale_score_withheld()
        self.assertEqual(self.refresh(), 0)
        out = asyncio.run(tools.polygenic_scores(score_id="PGS1", population="EUR"))
        self.assertEqual([f.raw_score for f in out.factors], [4])
        other = self.prs + ".new"
        shutil.copy2(self.prs, other)
        os.replace(other, self.prs)
        self.assertFalse(precompute_fresh(self.genome, self.prs))
        self.assert_stale_score_withheld()

    def test_changed_input_cannot_publish_into_a_new_genome(self):
        self.build_catalog()
        self.score_genome()
        for path in (self.genome, self.prs):
            new = path + ".new"
            shutil.copy2(path, new)
            if path == self.genome:
                with closing(sqlite3.connect(new)) as db, db:
                    db.execute("UPDATE variants SET gt='0/0'")
                    db.execute("DROP TABLE prs_precomputed")

            def replace(*args, original=path, replacement=new):
                result = scoring.score_evidence(*args)
                os.replace(replacement, original)
                return result

            with self.subTest(path=path), patch.object(precompute, "score_evidence", side_effect=replace) as score, \
                    redirect_stderr(io.StringIO()):
                self.assertEqual(self.refresh(), 1)
                score.assert_called_once()
                self.assertFalse(Path(new).exists())
                self.assertFalse(precompute_fresh(self.genome, self.prs))
            self.assertEqual(self.refresh(), 0)
            self.assertEqual(self.factor().raw_score, 0)

    def test_freshness_requires_the_actual_score_ids(self):
        self.build_catalog()
        self.score_genome()
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE prs_precomputed SET score_id='wrong'")
        self.assertFalse(precompute_fresh(self.genome, self.prs))

    def test_catalog_swap_during_lookup_requires_retry(self):
        self.build_catalog()
        self.score_genome()
        new = self.prs + ".new"
        shutil.copy2(self.prs, new)

        def swap(conn):
            os.replace(new, self.prs)
            return True

        with patch.object(prs_store, "distributions_current", side_effect=swap) as changed, \
             patch("mcp_server.prs_refresh.refresh_prs_precompute", return_value=False):
            with self.assertRaisesRegex(GenoscopeError, "catalog changed"):
                self.factor()
            changed.assert_called_once()
            self.assertFalse(Path(new).exists())
        self.assertEqual(self.refresh(), 0)

        def remove(conn):
            os.unlink(self.prs)
            return True

        with patch.object(prs_store, "distributions_current", side_effect=remove):
            with self.assertRaisesRegex(GenoscopeError, "catalog changed"):
                self.factor()


if __name__ == "__main__":
    unittest.main(verbosity=2)
