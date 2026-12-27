"""Independent completion oracle and public PRS selection controls on synthetic data."""
import asyncio
from contextlib import closing
from itertools import product
import json
import math
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from tests.prs_oracle import observed_panel
import build_prs_models
import build_prs_precomputed
from mcp_server import prs_store, scoring, tools
from tests.interface_contract import next_args


P = [12, 22, 31, 34, 41]
Q = [1, 4, 8, 11, 18]


def oracle(weights, dosages, panel):
    """No production helpers. Enumerate in model order with binary64 accumulation."""
    results = []
    for copies in product(*(range(3) if d is None else [d] for d in dosages)):
        value = scale = 0.0
        for weight, dose in zip(weights, copies, strict=True):
            term = weight * dose
            value += term
            scale += abs(term)
        t = 8 * math.ulp(max(abs(value), scale))
        left = sum(x < value - t for x in panel)
        right = sum(x <= value + t for x in panel)
        rank = max(0.1, min(99.9, round(50 * (left + right) / len(panel), 1)))
        if not right:
            rank = 0
        elif left == len(panel):
            rank = 100
        results.append((value, rank, "lower" if rank <= 5 else "upper" if rank >= 95 else "central"))
    return results


def mirror(panel, sign):
    return sorted(sign * value for value in panel)


class StabilityTests(unittest.TestCase):
    def setUp(self):
        from webapp import DDL

        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.genome = str(self.root / "genome.db")
        self.prs = str(self.root / "prs.db")
        missing = str(self.root / "absent")
        self.enterContext(patch.dict(os.environ, GENOME_DB=self.genome, PRS_DB=self.prs,
                                     PRS_PERF_DB=missing, SNPEDIA_DB=missing,
                                     ALLELE_FREQ_SITES=missing, GENOSCOPE_USAGE_LOG="off",
                                     GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executescript(DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('total_variants','19')")
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                           "VALUES ('1',?,'A','G','PASS','0/1',30,99)", [(i,) for i in range(1, 20)])
        self.catalog = self.enterContext(closing(sqlite3.connect(self.prs)))
        build_prs_models.create_schema(self.catalog)
        self.catalog.execute("INSERT INTO prs_meta VALUES ('distributions_version','6')")

    def add(self, sid, panel, weights=None, trait=None, kind="beta", published=20,
            positions=None, reverse_last=True):
        weights = weights or [1] * 19 + [12]
        positions = positions or range(1, len(weights) + 1)
        self.catalog.execute("INSERT INTO prs_scores VALUES (?, ?, ?, ?, ?, 'GRCh37', NULL)",
                             (sid, sid, trait or sid, kind, published))
        for i, (pos, w) in enumerate(zip(positions, weights, strict=True)):
            ea, other = ("A", "G") if reverse_last and i == len(weights)-1 else ("G", "A")
            self.catalog.execute("INSERT INTO prs_models VALUES (?, '1', ?, ?, ?, ?, 0.5, 'A')",
                                 (sid, pos, ea, other, w))
        self.panel(sid, panel, "EUR")

    def panel(self, sid, panel, population):
        self.catalog.execute("INSERT INTO prs_distributions VALUES (?,?,?,'synthetic',?)",
                             (sid, population, observed_panel(panel), len(panel)))

    def refresh(self):
        self.catalog.commit()
        self.assertEqual(build_prs_precomputed.main([]), 0)

    def competition(self):
        self.add("A", P, trait="same")
        self.add("B", Q, trait="same")
        self.add("C", [-17.75] + [0] * 9, [-1] * 18 + [-0.125, 0.125],
                 positions=[*range(1, 19), 20, 21], reverse_last=False)
        self.add("D", P, [1] * 18 + [13], published=19, reverse_last=False)
        self.refresh()

    def test_competition(self):
        self.competition()
        out = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual([x.id for x in out.insights], ["B", "C"])
        self.assertEqual((out.base_rate.traits_evaluated, out.base_rate.traits_in_tails,
                          out.base_rate.expected_in_tails), (3, 2, 0.3))
        self.assertEqual([x.evidence.grade for x in out.insights], ["B", "C"])
        self.assertTrue(all("outside_reference_range" in x.caveats for x in out.insights))
        self.assertIn("excluded", " ".join(out.notes))
        highlights = asyncio.run(tools.discover(population="EUR", limit=25))
        self.assertEqual([i.id for i in highlights.insights if i.kind == "polygenic_score"], ["B", "C"])
        self.assertEqual(highlights.base_rate, out.base_rate)
        self.assertIn("excluded", " ".join(highlights.notes))
        actionable = asyncio.run(tools.discover(lens="actionable", population="EUR"))
        self.assertFalse(any(i.kind == "polygenic_score" for i in actionable.insights))
        self.assertIsNone(actionable.base_rate)
        raw = asyncio.run(tools.polygenic_scores(score_id="A"))
        factor, = raw.factors
        self.assertEqual((factor.raw_score, factor.percentile, factor.coverage), (43, 100, .95))
        self.assertFalse(factor.selection_eligible)
        self.assertEqual(factor.selection_excluded_reason, "unstable_class")
        self.assertIn("artifact", " ".join(raw.notes))
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                       "VALUES ('1',20,'A','G','PASS','0/1',30,99)")
        self.refresh()
        observed, = asyncio.run(tools.polygenic_scores(score_id="A")).factors
        self.assertEqual((observed.raw_score, observed.percentile, observed.selection_eligible),
                         (31, 50, True))

    def test_direct_catalog_stamp_cannot_authorize_an_unproven_panel(self):
        for sid, weight in (("plus", 1.), ("minus", -1.)):
            self.add(sid, [0.]*503, [weight], published=1, reverse_last=False)
        for version, payload, expected_ranks, reason in (
            (6, observed_panel([0.]*503), {"minus": 0., "plus": 100.}, None),
            (6, json.dumps([0.]*503), {"minus": 0., "plus": 100.}, "panel_tail_unproved"),
            (5, json.dumps([0.]*503), {"minus": None, "plus": None}, "rank_withheld"),
        ):
            with self.subTest(version=version, exclusion=reason):
                self.catalog.execute("UPDATE prs_meta SET value=? WHERE key='distributions_version'",
                                     (str(version),))
                self.catalog.execute("UPDATE prs_distributions SET stats_json=?", (payload,))
                self.refresh()
                details = asyncio.run(tools.polygenic_scores(population="EUR"))
                self.assertEqual({f.score_id: f.percentile for f in details.factors}, expected_ranks)
                self.assertEqual({f.selection_excluded_reason for f in details.factors}, {reason})
                self.assertEqual({f.selection_eligible for f in details.factors}, {reason is None})
                deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
                self.assertEqual({i.id for i in deck.insights}, {"minus", "plus"} if reason is None else set())

    def test_exact_support_breaks_display_tie_before_collapse(self):
        # Both grade B and stable. 107/108 exceeds 106/107 by 1/(107*108).
        # A is an upper tail, B central. C forces a second collapsed page.
        from mcp_server import trait_rules

        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                           "VALUES ('1',?,'A','G','PASS','0/1',30,99)", [(i,) for i in range(20, 108)])
            db.execute("UPDATE meta SET value='107' WHERE key='total_variants'")
        self.add("A", [1, 2, 3], [1]*107, trait="same", published=107,
                 positions=[*range(1, 107), 108], reverse_last=False)
        self.add("B", [1, 107, 110], [1]*108, trait="same", published=108, reverse_last=False)
        self.add("C", [-1, 0, 1], [-1]*19, published=19, reverse_last=False)
        self.refresh()
        revision = prs_store.current_revision()
        self.assertTrue(revision)
        for phase in ("fresh", "cached", "rebuilt"):
            with self.subTest(phase=phase):
                if phase == "rebuilt":
                    self.refresh()
                    self.assertNotEqual(prs_store.current_revision(), revision)
                else:
                    self.assertEqual(prs_store.current_revision(), revision)
                raw = asyncio.run(tools.polygenic_scores(population="EUR"))
                self.assertEqual([f.score_id for f in raw.factors], ["A", "B", "C"])
                self.assertEqual(raw.ranked_excluded, 0)
                for f, n, pct in zip(raw.factors[:2], (106, 107), (100, 50), strict=True):
                    self.assertEqual((f.variants_used, f.variants_total, f.coverage), (n, n+1, .9907))
                    self.assertEqual((f.raw_score, f.percentile, trait_rules.prs_grade(f)), (n, pct, "B"))
                    self.assertTrue(f.selection_eligible)
                    direct, = asyncio.run(tools.polygenic_scores(score_id=f.score_id, population="EUR")).factors
                    self.assertEqual(direct, f)
                first = asyncio.run(tools.polygenic_scores(population="EUR", best_per_trait=True, limit=1))
                second = asyncio.run(tools.polygenic_scores(**next_args(first)))
                self.assertEqual(first.total_matches, 2)
                self.assertEqual([(f.score_id, f.other_scores_for_trait)
                                  for f in first.factors + second.factors], [("B", 1), ("C", 0)])
                for lens in ("polygenic_extremes", "highlights"):
                    deck = asyncio.run(tools.discover(lens=lens, population="EUR", limit=25))
                    self.assertEqual([i.id for i in deck.insights if i.kind == "polygenic_score"], ["C"])
                    self.assertEqual((deck.base_rate.traits_evaluated, deck.base_rate.traits_in_tails,
                                      deck.base_rate.expected_in_tails), (2, 1, .2))

    def test_panels_weights_and_missing_bounds(self):
        for sign in (-1, 1):
            for kind in ("beta", "OR", "HR", "log(OR)", "ln(OR)", "log(HR)"):
                unit = 1 if kind == "beta" else math.log(2)
                weights = [sign] * 19 + [sign * 12]
                self.add(kind + str(sign), mirror([x*unit for x in P], sign),
                         [2.**w if kind in ("OR", "HR") else w*unit for w in weights], kind=kind)
                self.panel(kind + str(sign), mirror([x*unit for x in Q], sign), "AFR")
        self.add("missing", Q, [1]*19, reverse_last=False)
        self.add("units", Q, kind="NR")
        for i, w in enumerate((None, "invalid", math.inf, 0, -2)):
            self.add(f"invalid{i}", Q, [2]*19 + [w], kind="OR" if i >= 3 else "beta")
        self.refresh()
        for population in ("EUR", "AFR", "EUR"):
            out = asyncio.run(tools.polygenic_scores(population=population))
            self.assertEqual(out.total_matches, 19)
            for f in out.factors:
                if f.score_id.startswith(("invalid", "missing", "units")):
                    self.assertFalse(f.selection_eligible)
                    self.assertEqual(f.selection_excluded_reason,
                                     "unmapped_weights" if f.score_id == "missing" else "unknown_bounds")
                    continue
                sign = -1 if "-" in f.score_id else 1
                self.assertEqual(f.percentile, 0 if sign < 0 else 100)
                self.assertEqual(f.selection_eligible, population == "AFR")
                self.assertEqual(f.reference_population, population)

    def test_signed_changing_tolerance(self):
        d = 2 ** 53
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("UPDATE variants SET gt='0/0' WHERE pos IN (18,19)")
        for sign, gap in product((-1, 1), (13, 15)):
            sid = f"{sign}_{gap}"
            weights = [sign * x / d for x in
                       [d//16]*15 + [d//16-gap-2, gap, d//2, d//2, 2]]
            panel = [sign * (d-gap-2)/d] * 503
            self.add(sid, panel, weights)
            values = oracle(weights, [1]*17 + [0, 0, None], panel)
            tail = 100 if sign > 0 else 0
            self.assertEqual([x[1] for x in values], [tail, 50 if gap == 13 else tail, tail])
        self.refresh()
        results = asyncio.run(tools.polygenic_scores(population="EUR"))
        self.assertEqual(len(results.factors), 4)
        for f in results.factors:
            self.assertEqual(f.coverage, .95)
            self.assertEqual(f.percentile, 0 if f.score_id.startswith("-") else 100)
            self.assertEqual(f.selection_eligible, f.score_id.endswith("_15"))
        deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual({i.id for i in deck.insights}, {"-1_15", "1_15"})

    def test_independent_completions_include_mixed_sign_and_exact_tail_ties(self):
        from mcp_server import score_stability

        cases = []
        for sign, ties in product((-1, 1), (1, 2)):
            for n, weights, boundary in ((19, [1]*20, 19), (18, [1]*18 + [.125, -.125], 17.75)):
                cases.append(([sign*w for w in weights], [1]*n + [None]*(20-n),
                              mirror([0]*(10-ties) + [boundary]*ties, sign)))
        # Signed terms before, after and between observed contributions.
        for first, last in product((-1e16, -2., 0., 1/16, 1e16), repeat=2):
            weights = [1e16, first, -1e16] + [1]*15 + [last, -.25]
            doses = [1, None, 1] + [1]*15 + [None, 1]
            for panel in (P, Q, [-2e16, -1e16, 0, 0, 0, 1e16, 2e16]):
                cases.append((weights, doses, panel))
        for weights, dosages, panel in cases:
            with self.subTest(weights=weights, panel=panel):
                possible = oracle(weights, dosages, panel)
                raw, rank, category = possible[0]
                rows = [dict(chrom="1", pos=i, effect_allele="G", other_allele="A",
                             weight=w, ref_allele="A", effect_allele_freq=None)
                        for i, w in enumerate(weights)]
                calls = {("1", i): [scoring.GenomeCall("A", "G", "0/1")]
                         for i, d in enumerate(dosages) if d == 1}
                actual = scoring.score_evidence(rows, calls, "beta")
                self.assertEqual(actual.raw, raw)
                pct = scoring.prs_percentile(actual.raw, panel, actual.abs_sum)
                self.assertEqual(pct, rank)
                self.assertEqual(score_stability.rank_class(pct), category)
                reason = score_stability.exclusion(
                    pct, [], [], 20, 20, actual.bounds,
                    lambda lo, hi: scoring.window_rank(panel, lo, hi))
                self.assertEqual(reason is None, all(item[2] == category for item in possible))
                unresolved = [i for i, d in enumerate(dosages) if d is None]
                choices = product(("0/0", "0/1", "1/1"), repeat=len(unresolved))
                for (x, expected_rank, expected_category), genotypes in zip(possible, choices, strict=True):
                    self.assertLessEqual(actual.bounds.low, x)
                    self.assertLessEqual(x, actual.bounds.high)
                    complete = calls | {("1", i): [scoring.GenomeCall("A", "G", gt)]
                                        for i, gt in zip(unresolved, genotypes, strict=True)}
                    result = scoring.score_evidence(rows, complete, "beta")
                    rank = scoring.prs_percentile(result.raw, panel, result.abs_sum)
                    self.assertEqual((result.raw, rank, score_stability.rank_class(rank)),
                                     (x, expected_rank, expected_category))

    def test_large_bounds_allow_proofs_but_hold_inconclusive_cases(self):
        weights = [1]*19 + [0]*280 + [12]
        for sid, panel in (("possible", P), ("stable", Q)):
            self.add(sid, panel, weights, published=300)
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) "
                           "VALUES ('1',?,'A','G','PASS','0/1')", [(i,) for i in range(20, 300)])
        self.refresh()
        possible, stable = asyncio.run(tools.polygenic_scores()).factors
        self.assertEqual(possible.selection_excluded_reason, "stability_unproved")
        self.assertTrue(stable.selection_eligible)

    def test_threshold_89_90_91_with_all_terms_mapped(self):
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) "
                           "VALUES ('1',?,'A','G','PASS','0/1')", [(i,) for i in range(20, 92)])
        for n in (89, 90, 91):
            self.add(str(n), P, [1]*n + [0]*(100-n), published=100, reverse_last=False,
                     positions=[*range(1, n+1), *range(101, 201-n)])
        self.refresh()
        deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual({(i.id, i.evidence.grade) for i in deck.insights}, {("90", "C"), ("91", "C")})
        withheld, = asyncio.run(tools.polygenic_scores(score_id="89")).factors
        self.assertIsNone(withheld.percentile)
        self.assertEqual(withheld.selection_excluded_reason, "rank_withheld")

    def test_filtered_missing_split_unusable_and_covered_control(self):
        import build_callable_regions as coverage

        self.add("A", P)
        self.add("B", Q)
        for case in ("missing_ref", "unusable", "filtered", "conflict", "uncovered",
                     "estimated", "provided", "observed"):
            with self.subTest(case=case):
                with closing(sqlite3.connect(self.genome)) as db, db:
                    db.execute("DELETE FROM variants WHERE pos=20")
                    if case in ("filtered", "conflict", "observed"):
                        db.execute("INSERT INTO variants(chrom,pos,ref,alt,gt,filter) "
                                   "VALUES ('1',20,'A','G','0/0',?)",
                                   ("LowQual" if case == "filtered" else "PASS",))
                    if case == "conflict":
                        db.execute("INSERT INTO variants(chrom,pos,ref,alt,gt,filter) "
                                   "VALUES ('1',20,'A','G','0/1','PASS')")
                if case in ("uncovered", "estimated", "provided"):
                    depth = 0 if case == "uncovered" else 30
                    bed = self.root / "depth.bed"
                    bed.write_text(f"1\t19\t20\t{depth}\n")
                    coverage.build(bed, self.genome, estimated=case == "estimated")
                self.catalog.execute("UPDATE prs_models SET ref_allele=?,effect_allele_freq=? WHERE pos=20",
                                     (None if case in ("missing_ref", "unusable") else "A",
                                      None if case == "unusable" else .5))
                self.refresh()
                fixed = case in ("provided", "observed")
                raw, rank = (43, 100) if fixed or case == "estimated" else (
                    (19, 20) if case == "unusable" else (31, 50))
                a, = asyncio.run(tools.polygenic_scores(score_id="A")).factors
                self.assertEqual((a.raw_score, a.percentile, a.selection_eligible), (raw, rank, fixed))
                self.assertEqual(a.variants_used, 20 if fixed else 19)
                if case == "provided":
                    self.assertEqual(a.evidence.supplied_reference, 1)
                if case == "observed":
                    self.assertEqual(a.evidence.observed, 20)
                deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
                # Without a frequency the panel lacks the row as well. Its members may carry
                # as many copies as the person, so no completion of the person alone decides.
                self.assertEqual([i.id for i in deck.insights],
                                 ["A", "B"] if fixed else [] if case == "unusable" else ["B"])
                if deck.insights:
                    self.assertEqual(deck.insights[0].evidence.grade, "C" if case == "estimated" else "B")

    def test_old_epoch_torn_export_and_stale_panel(self):
        from mcp_server.errors import GenoscopeError

        self.add("A", P)
        self.add("B", Q)
        with patch.object(prs_store, "COVERAGE_VERSION", 4):
            self.refresh()
        for damage in (None, "UPDATE prs_precomputed SET stability='bad' WHERE score_id='B'",
                       "ALTER TABLE prs_precomputed DROP COLUMN stability"):
            with closing(sqlite3.connect(self.genome)) as db, db:
                if damage:
                    db.execute(damage)
                with self.assertRaises(GenoscopeError):
                    prs_store.require_exportable_scores(db)
            self.assertFalse(prs_store.precompute_fresh(self.genome, self.prs))
            with patch("mcp_server.prs_refresh.refresh_prs_precompute", return_value=False):
                self.assertEqual(asyncio.run(tools.polygenic_scores(score_id="A")).entity, "prs_precomputed")
                summary = asyncio.run(tools.genome_summary()).annotation
                self.assertIsNone(summary.polygenic_scores_ranked_excluded)
            self.assertEqual(build_prs_precomputed.main(["--if-stale"]), 0)
            with closing(sqlite3.connect(self.genome)) as db:
                prs_store.require_exportable_scores(db)
            self.assertTrue(prs_store.precompute_fresh(self.genome, self.prs))
        self.catalog.execute("UPDATE prs_meta SET value='3'")
        self.refresh()
        raw = asyncio.run(tools.polygenic_scores())
        self.assertEqual([f.rank_withheld_reason for f in raw.factors], ["reference_distribution_outdated"]*2)
        self.assertFalse(any(f.selection_eligible for f in raw.factors))

    def test_reference_fraction_flag_uses_unrounded_counts(self):
        # Both left neighbors display as the threshold at four decimal places.
        size = 25000
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) "
                           "VALUES ('1',?,'A','G','PASS','0/1')", [(i,) for i in range(20, size+1)])
        for n in (7499, 7500, 23749, 23750):
            sid = str(n)
            self.add(sid, P, [1]*size, published=size, reverse_last=False)
            self.catalog.execute("UPDATE prs_models SET effect_allele='A',other_allele='G' "
                                 "WHERE score_id=? AND pos<=?", (sid, n))
        self.refresh()
        results = asyncio.run(tools.polygenic_scores()).factors
        self.assertEqual(len(results), 4)
        for f in results:
            n = int(f.score_id)
            self.assertEqual("homref_sensitive" in f.caveats, n >= 7500)
            self.assertEqual("platform_sensitive" in f.caveats, n >= 23750)
            self.assertEqual(f.selection_eligible, n < 7500)

    def test_bed_recipe_withheld_rank_and_excluded_rank_are_distinct(self):
        import build_callable_regions as coverage

        panel = [10, 15, 17, 18, 19]
        self.add("bed", panel, [1]*10, published=10, positions=[*range(1, 10), 11])
        self.catalog.execute("UPDATE prs_models SET effect_allele='C',other_allele='T',"
                             "ref_allele='C',effect_allele_freq=.25")
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("DELETE FROM variants WHERE pos<=11")
        expected = oracle([1]*10, [2]*9 + [None], panel)
        self.assertEqual([x[1] for x in expected], [70, 90, 100])
        for token, raw, pct, reason in (("0", 17, None, "rank_withheld"),
                                         ("callable", 18.5, 80, "unstable_class"),
                                         ("callable\t30", 18.5, 80, "unstable_class")):
            bed = self.root / "recipe.bed"
            bed.write_text(f"chr1\t0\t1\t{token}\nchr1\t1\t9\t30\n")
            coverage.build(bed, self.genome)
            self.refresh()
            f, = asyncio.run(tools.polygenic_scores()).factors
            self.assertEqual((f.raw_score, f.percentile, f.selection_excluded_reason), (raw, pct, reason))
            self.assertEqual(asyncio.run(tools.polygenic_scores(best_per_trait=True)).total_matches, 0)
            deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
            self.assertEqual((deck.base_rate.traits_evaluated, deck.withheld_below_evidence), (0, 0))
            self.assertIn("no eligible percentile", " ".join(deck.notes))

    def test_invalid_units_or_overflow_bounds_cannot_win_with_a_raw_rank(self):
        from mcp_server import trait_rules

        self.add("overflow", Q, [1]*19 + [1e308], reverse_last=False)
        self.add("units", Q, kind=None)
        self.add("unmapped", Q, [1]*19, reverse_last=False)
        self.refresh()
        out = asyncio.run(tools.polygenic_scores())
        self.assertEqual(out.ranked_excluded, 3)
        for f in out.factors:
            self.assertEqual((f.percentile, trait_rules.prs_grade(f)), (100, "D"))
            self.assertEqual(f.selection_excluded_reason,
                             "unmapped_weights" if f.score_id == "unmapped" else "unknown_bounds")
        deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual((deck.total_matches, deck.withheld_below_evidence), (0, 0))
        self.assertIn("artifact", " ".join(deck.notes))

    def test_caveat_not_registered_is_excluded_before_grading(self):
        from mcp_server import trait_rules

        self.add("A", Q)
        self.refresh()
        with patch.object(trait_rules, "PRS_KNOWN_CAVEATS", ()):
            out = asyncio.run(tools.polygenic_scores())
            self.assertTrue(out.factors[0].selection_eligible)
            with closing(sqlite3.connect(self.genome)) as db, db:
                db.execute("UPDATE variants SET filter=NULL")
            self.refresh()
            unknown, = asyncio.run(tools.polygenic_scores()).factors
            self.assertEqual(unknown.selection_excluded_reason, "unknown_caveat")
            self.assertEqual(asyncio.run(tools.polygenic_scores(best_per_trait=True)).total_matches, 0)

    def test_shared_tail_change_updates_discovery_and_selection_together(self):
        from mcp_server import score_stability

        self.add("boundary", [0]*8 + [19, 19], [1]*20)
        # Fully observed, rank 10 at either setting. Only the discovery
        # cutoff changes membership for this score.
        self.add("tenth", [0, *range(20, 29)], [1]*19, published=19, reverse_last=False)
        self.refresh()
        raw, tenth = asyncio.run(tools.polygenic_scores()).factors
        self.assertEqual(raw.selection_excluded_reason, "unstable_class")
        self.assertEqual((tenth.percentile, tenth.selection_eligible), (10, True))
        query = dict(lens="polygenic_extremes", population="EUR")
        self.assertEqual(asyncio.run(tools.discover(**query)).insights, [])
        with patch.object(score_stability, "TAIL_PERCENT", 10):
            best = asyncio.run(tools.polygenic_scores(best_per_trait=True)).factors
            deck = asyncio.run(tools.discover(**query))
            self.assertEqual([f.score_id for f in best], ["boundary", "tenth"])
            self.assertEqual([i.id for i in deck.insights], ["boundary", "tenth"])
            self.assertEqual((deck.base_rate.tail_percent, deck.base_rate.expected_in_tails), (10, .4))
        with patch.object(scoring, "MIN_SUPPORTED_PERCENT", 96):
            raw, = asyncio.run(tools.polygenic_scores(score_id="boundary")).factors
            self.assertEqual(raw.rank_withheld_reason, "insufficient_support")

    def test_overflowing_raw_score_cannot_publish_an_unreadable_generation(self):
        self.add("finite", Q)
        self.refresh()
        previous = prs_store.current_revision()
        self.assertTrue(previous)
        self.add("overflow", Q, [1]*19 + [1e308])
        self.catalog.commit()
        self.assertEqual(build_prs_precomputed.main([]), 1)
        with closing(sqlite3.connect(self.genome)) as db:
            self.assertEqual(db.execute("SELECT revision FROM prs_precompute_meta").fetchone()[0],
                             previous)

    def test_both_transports(self):
        if __name__ != "__main__":
            run = subprocess.run([sys.executable, "-m", "tests.test_score_stability",
                                  "StabilityTests.test_both_transports"],
                                 capture_output=True, text=True, timeout=90)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            return
        from fastapi.testclient import TestClient
        import webapp
        from tests.interface_contract import http_connection, stdio_connection
        from tests.test_publication_sessions import Connection

        self.competition()
        self.enterContext(patch.dict(os.environ, GENOSCOPE_REQUIRE_AUTH="0"))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root / "uploads"))
        client = self.enterContext(TestClient(webapp.app, base_url="http://127.0.0.1:8000"))
        for mode, transport in (("http", http_connection(client)), ("stdio", stdio_connection())):
            with self.subTest(mode=mode), transport as send:
                session = Connection(send)
                session.initialize()
                scores = session.tool("polygenic_scores", population="EUR")
                self.assertEqual([f["score_id"] for f in scores["factors"]], ["A", "B", "D", "C"])
                self.assertEqual(scores["ranked_excluded"], 1)
                best = session.tool("polygenic_scores", best_per_trait=True, population="EUR")
                winner = best["factors"][0]
                self.assertEqual((winner["score_id"], winner["other_scores_for_trait"]), ("B", 0))
                summary = session.tool("genome_summary")["annotation"]
                self.assertEqual([summary["polygenic_scores_" + key]
                                  for key in ("evaluated", "withheld", "ranked_excluded")], [4, 0, 1])
                first = session.tool("discover", lens="polygenic_extremes", population="EUR", limit=1)
                second = session.tool("discover", **next_args(first))
                self.assertEqual([p["insights"][0]["id"] for p in (first, second)], ["B", "C"])
                b = session.tool("discover", lens="polygenic_extremes", min_evidence="B", population="EUR")
                self.assertEqual((b["total_matches"], b["withheld_below_evidence"]), (1, 1))
                self.assertEqual(first["base_rate"], second["base_rate"])
                self.assertEqual(first["base_rate"], b["base_rate"])


if __name__ == "__main__":
    unittest.main()
