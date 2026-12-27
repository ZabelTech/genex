"""Ranks under many unread weights, and model rows that the reference panel lacks."""
import asyncio
from contextlib import closing, redirect_stderr, redirect_stdout
import io
import json
import math
import os
from pathlib import Path
import random
import sqlite3
from statistics import NormalDist
import tempfile
import unittest
from unittest.mock import patch

import build_prs_distributions
import build_prs_models
import build_prs_precomputed
from mcp_server import polygenic_scores, prs_store, scoring, tools
from tests.prs_oracle import observed_panel


def model(weights, freqs=None):
    freqs = freqs or [0.5] * len(weights)
    return [dict(chrom="1", pos=i, effect_allele="G", other_allele="A", weight=w,
                 effect_allele_freq=f, ref_allele=None)
            for i, (w, f) in enumerate(zip(weights, freqs, strict=True), 1)]


def calls(dosages):
    """None marks a site that the genome could not read."""
    return {("1", i): [scoring.GenomeCall("A", "G", ("0/0", "0/1", "1/1")[d])]
            for i, d in enumerate(dosages, 1) if d is not None}


def select(rows, dosages, panel):
    """The rank and the reason why selection refuses it, as the tool determines them."""
    score = scoring.score_evidence(rows, calls(dosages), "beta")
    decoded = polygenic_scores._decode_distribution(observed_panel(panel), len(panel))
    rank = scoring.prs_percentile(score.raw, decoded.lattice, score.abs_sum)
    return rank, polygenic_scores._panel_exclusion(rank, decoded, score, len(rows), ())


class UnreadWeights(unittest.TestCase):
    def test_the_same_unread_share_decides_alike_at_every_model_size(self):
        # The range of all completions grows with the number of unread weights, the
        # spread of a score only with the root. That range refused every large model.
        for n in (200, 2_000, 20_000):
            sd = math.sqrt(n / 2)
            panel = [n + sd * NormalDist().inv_cdf((i + 0.5) / 503) for i in range(503)]
            for deviation, eligible in ((2.6, True), (1.9, False), (0, True)):
                with self.subTest(size=n, deviation=deviation):
                    extra = round(deviation * sd)
                    dosages = [None if i % 25 == 24 else 1 for i in range(n)]
                    for i in [i for i, d in enumerate(dosages) if d][:extra]:
                        dosages[i] = 2
                    rank, refused = select(model([1.0] * n), dosages, panel)
                    self.assertEqual(rank >= 95, deviation > 0)
                    self.assertEqual(refused is None, eligible, refused)

    def test_the_range_grows_with_linkage(self):
        # 100 blocks of 25 sites, each inherited as one piece. Ten blocks are unread.
        # Independent sites would vary five times less than these do.
        rng = random.Random(0)
        panel = sorted(25 * sum(rng.getrandbits(1) for _ in range(200)) for _ in range(503))
        dosages = [None] * 250 + [1] * 2_250
        score = scoring.score_evidence(model([1.0] * 2_500), calls(dosages), "beta")
        near = score.bounds.near(score.raw, panel)
        chance = sum(math.comb(20, copies) for copies in range(21)
                     if near.low <= 2_250 + 25 * copies <= near.high) / 2 ** 20
        self.assertGreater(chance, 0.997)
        self.assertLess(near.high, score.bounds.high)

    def test_a_carrier_of_one_rare_large_weight_stays_in_the_range(self):
        # The deviation of a rare allele is far below its weight, yet a carrier has it.
        rows = model([1.0] * 100 + [0.1] * 9 + [10.0], [0.5] * 109 + [0.0005])
        dosages = [1] * 100 + [None] * 10
        score = scoring.score_evidence(rows, calls(dosages), "beta")
        carrier = scoring.score_evidence(rows, calls(dosages[:-1] + [1]), "beta")
        near = score.bounds.near(score.raw, [100 + d for d in range(-14, 15)])
        self.assertLessEqual(near.low, score.raw)
        self.assertGreaterEqual(near.high, carrier.raw)
        self.assertLess(near.high, score.bounds.high)

    def test_the_range_holds_the_published_sum_and_the_population_mean(self):
        # Assumed references put the published sum far from the mean of the unread rows.
        for effect, other, raw in (("A", "G", 200.0), ("G", "A", 0.0)):
            rows = [dict(row, effect_allele=effect, other_allele=other, ref_allele="A")
                    for row in model([1.0] * 100)]
            score = scoring.score_evidence(rows, {}, "beta")
            self.assertEqual((score.raw, score.counts.assumed), (raw, 100))
            near = score.bounds.near(score.raw, [100.0] * 5)
            spread = 3 * math.sqrt(50) + 1
            self.assertEqual(near.low, min(raw, 100 - spread))
            self.assertEqual(near.high, max(raw, 100 + spread))

    def test_few_unread_weights_are_checked_in_every_completion(self):
        # Two copies of six alleles at 1 % are out of reach, two of five still count.
        # A likely range never exceeds the possible one, here at zero copies.
        for unread, reach in ((5, 10.0), (6, 0.12 + 3 * math.sqrt(6 * 0.0198) + 1)):
            for weight in (1.0, -1.0):
                rows = model([weight] * 100, [0.01] * 100)
                score = scoring.score_evidence(rows, calls([0] * (100 - unread) + [None] * unread), "beta")
                near = score.bounds.near(score.raw, [score.raw] * 5)
                low, high = sorted((0, weight * reach))
                self.assertAlmostEqual(near.low, low)
                self.assertAlmostEqual(near.high, high)

    def test_a_weight_without_frequency_varies_like_the_rest_of_the_score(self):
        # Neither catalog nor panel can say how common these alleles are.
        known = scoring.score_evidence(model([1.0] * 100, [0.2] * 100),
                                       calls([0] * 90 + [None] * 10), "beta").bounds
        unknown = scoring.score_evidence(model([1.0] * 100, [0.2] * 90 + [None] * 10),
                                         calls([0] * 90 + [None] * 10), "beta").bounds
        self.assertAlmostEqual(known.likely.sd, unknown.likely.sd)
        # Without any frequency only the range of all completions remains.
        blind = scoring.score_evidence(model([1.0] * 100, [None] * 100),
                                       calls([0] * 90 + [None] * 10), "beta").bounds
        self.assertEqual(blind.near(0.0, [0.0, 1.0]), blind)
        self.assertEqual((blind.low, blind.high), (0, 20))


class Served(unittest.TestCase):
    """A catalog and a genome behind the public tool."""

    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.prs, self.genome = str(self.root / "prs.db"), str(self.root / "genome.db")
        absent = str(self.root / "absent")
        self.enterContext(patch.dict(os.environ, GENOME_DB=self.genome, PRS_DB=self.prs, PRS_PERF_DB=absent,
                                     SNPEDIA_DB=absent, ALLELE_FREQ_SITES=absent, GENOSCOPE_USAGE_LOG="off"))
        self.enterContext(redirect_stdout(io.StringIO()))
        self.enterContext(redirect_stderr(io.StringIO()))

    def factor(self, sid, genotypes):
        from webapp import DDL

        Path(self.genome).unlink(missing_ok=True)
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executescript(DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('total_variants',?)", (len(genotypes),))
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) VALUES ('1',?,'A','G','PASS',?)",
                           genotypes)
        self.assertEqual(build_prs_precomputed.main([]), 0)
        found, = asyncio.run(tools.polygenic_scores(score_id=sid, population="EUR")).factors
        return found


class LargeModels(Served):
    def test_reference_alleles_with_effect_do_not_bring_the_full_range_back(self):
        # The check for artefacts asks for every possible rank as well. 80 of 2,000
        # unread weights would reach from 0 to 100 with all copies at once.
        with closing(sqlite3.connect(self.prs)) as db, db:
            build_prs_models.create_schema(db)
            db.execute("INSERT INTO prs_scores VALUES ('PGS1','Trait',NULL,'beta',2000,'GRCh37',NULL)")
            db.executemany("INSERT INTO prs_models VALUES ('PGS1','1',?,?,?,1,0.5,'A')",
                           [(i, *("AG" if i % 5 < 2 else "GA")) for i in range(1, 2_001)])
            panel = [NormalDist(2_000, math.sqrt(1_000)).inv_cdf((i + 0.5) / 503) for i in range(503)]
            db.execute("INSERT INTO prs_distributions VALUES ('PGS1','EUR',?,'synthetic',503)",
                       (observed_panel(panel),))
            db.execute("INSERT INTO prs_meta VALUES ('distributions_version',?)", (scoring.SCORING_VERSION,))
        f = self.factor("PGS1", [(i, "0/1" if i % 25 else "./.") for i in range(1, 2_001)])
        self.assertEqual((f.raw_score, f.percentile, f.coverage), (2_000, 50, 0.96))
        self.assertIsNone(f.selection_excluded_reason)


class RowsOutsideThePanel(Served):
    """The catalog names no frequency and the panel lacks three of forty sites."""

    def setUp(self):
        super().setUp()
        self.ingest("PGS1")
        names = [f"s{i}" for i in range(110)]
        (self.root / "samples.panel").write_text(
            "sample\tsuper_pop\n" + "".join(f"{n}\tEUR\n" for n in names))
        # Every sample has one copy at 27 sites. Its last ten sum to 5 up to 15.
        lines = [f"1\t{pos}\t.\tA\tG\t.\t.\t.\tGT\t" + "\t".join(
                     ("0|0", "0|1", "1|1")[1 if pos <= 27 else (i % 11 > pos - 33) + (i % 11 > pos - 23)]
                     for i in range(110)) for pos in range(1, 38)]
        (self.root / "panel.vcf").write_text(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n"
            + "\n".join(lines) + "\n")
        build_prs_distributions.build(self.prs, str(self.root / "panel.vcf"), str(self.root / "samples.panel"),
                                      "synthetic", 100, True, fill_eaf=True)

    def ingest(self, sid):
        source = self.root / "scores"
        source.mkdir(exist_ok=True)
        (source / f"{sid}.txt").write_text(
            f"#pgs_id={sid}\n#HmPOS_build=GRCh37\n#weight_type=beta\n#variants_number=40\n"
            "hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n"
            + "".join(f"1\t{pos}\tG\tA\t1\n" for pos in range(1, 41)))
        build_prs_models.ingest(str(source), {}, self.prs, incremental=True)

    def person(self, outside):
        """One copy at each panel site and `outside` at the other three."""
        return [(pos, "0/1" if pos <= 37 else outside) for pos in range(1, 41)]

    def test_the_persons_own_alleles_there_do_not_move_the_rank(self):
        # Every panel member counts zero at these sites. The person's six extra copies
        # moved a median score beyond the whole panel.
        for outside in ("0/0", "0/1", "1/1"):
            with self.subTest(outside=outside):
                f = self.factor("PGS1", self.person(outside))
                self.assertEqual((f.raw_score, f.percentile), (37, 50))
                self.assertEqual((f.evidence.observed, f.evidence.unusable, f.coverage), (37, 3, 0.925))
                # The full model could still rank this person at either end.
                self.assertFalse(f.selection_eligible)

    def test_a_score_imported_after_the_panel_build_keeps_its_observed_sum(self):
        # No panel has seen this model yet. Its rows are new, not missing.
        self.ingest("PGS2")
        f = self.factor("PGS2", self.person("1/1"))
        self.assertEqual((f.raw_score, f.evidence.observed), (43, 40))
        self.assertEqual(f.rank_withheld_reason, "no_reference_distribution")
        with closing(sqlite3.connect(self.prs)) as db:
            self.assertEqual(prs_store.compared_scores(db), {"PGS1"})
            db.execute("DELETE FROM prs_meta WHERE key='distributions_version'")
            self.assertEqual(prs_store.compared_scores(db), set())

    def test_the_range_opens_to_both_sides(self):
        # The copies of the panel members are as unknown as they are for the person.
        score = scoring.score_evidence(model([1.0, 2.0], [0.5, None]), calls([1, 2]), "beta", None, True)
        self.assertEqual((score.raw, score.bounds.low, score.bounds.high), (1, -3, 5))


class StoredRange(unittest.TestCase):
    def test_the_likely_range_survives_storage_and_rejects_damage(self):
        score = scoring.score_evidence(model([1.0] * 40), calls([1] * 30 + [None] * 10), "beta")
        row = tuple("identity") + (0,)
        stored = prs_store.stability_payload(row, score.bounds)
        self.assertEqual(prs_store._read_bounds(row, stored), score.bounds)
        *bounds, likely = json.loads(stored.partition(":")[2])
        for damaged in ([41.0 + 10, *likely[1:]], [likely[0], -1, *likely[2:]], likely[:3], [*likely, 1],
                        ["40", *likely[1:]], []):
            with self.subTest(likely=damaged), self.assertRaises((TypeError, ValueError)):
                prs_store._read_bounds(row, prs_store.stability_payload(row, (*bounds, damaged)))


if __name__ == "__main__":
    unittest.main()
