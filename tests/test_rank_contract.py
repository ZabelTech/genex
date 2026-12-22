"""Numerical contract and discovery fixtures. All inputs are synthetic."""
from collections import Counter
from contextlib import closing, redirect_stdout
from fractions import Fraction
from functools import partial
from itertools import permutations, product
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import build_prs_distributions as panel
import build_prs_models as catalog
from mcp_server import score_stability, scoring
from tests import prs_oracle as ref
from tests.bench_rank import BinaryTotals, single_model_panel


GT = {0: "0/0", 1: "0/1", 2: "1/1", None: "./."}


def report(case, **values):
    if os.getenv("PRS_ORACLE_REPORT"):
        print(json.dumps(dict(case=case, **values), sort_keys=True), flush=True)


def model_rows(weights):
    return [dict(chrom="1", pos=i, effect_allele="G", other_allele="A", weight=w,
                 effect_allele_freq=0., ref_allele="A") for i, w in enumerate(weights, 1)]


def calls(doses):
    return {("1", i): [scoring.GenomeCall("A", "G", GT[d])] for i, d in enumerate(doses, 1)}


class Arithmetic(unittest.TestCase):
    def test_signed_gaps(self):
        D = 2**53
        for sign, gap, mixed in product((1, -1), (13, 15), (False, True)):
            units = [D//16]*15 + [D//16-gap-2, gap, D//2, D//2, 2]
            if mixed:
                # A nonzero negative contribution changes raw but preserves scale.
                units[0] *= -1
            weights = [sign * u/D for u in units]
            target = [1]*17 + [0, 0, None]
            member = ref.score(weights, [1]*16 + [0]*4)
            lattice = ref.lattice([member.raw]*503)
            expected = [ref.percentile(s, lattice) for s in ref.completions(weights, target)]
            observed = []
            for dose in range(3):
                actual = scoring.score_evidence(model_rows(weights), calls(target[:-1]+[dose]), "beta")
                observed.append(scoring.prs_percentile(actual.raw, lattice, actual.abs_sum))
            score = scoring.score_evidence(model_rows(weights), calls(target), "beta")
            decision = scoring.rank_eligibility(score.counts, score.mapped, 20)
            reason = score_stability.exclusion(
                decision.percentile(score.raw, lattice, score.abs_sum), [], [], score.mapped,
                20, score.bounds, partial(scoring.window_rank, lattice))
            report("gap", sign=sign, gap=gap, mixed=mixed, expected=expected,
                   actual=observed, coverage=decision.coverage, exclusion=reason)
            with self.subTest(sign=sign, gap=gap, mixed=mixed):
                tail = 100 if sign == 1 else 0
                self.assertEqual(expected, [tail, 50 if gap == 13 else tail, tail])
                self.assertEqual(observed, expected)
                self.assertEqual((score.counts.used, score.mapped, decision.coverage), (19, 20, .95))
                self.assertEqual(reason, "unstable_class" if gap == 13 else None)

    def test_tie_boundaries_and_extremes(self):
        for sign, scale, gap in product((-1, 1), (1.5, 1.5 * 2**-80, 1.5 * 2**80), (8, 9, 12, 32)):
            query = ref.score([scale], [1])
            lattice = [scale + sign * gap * math.ulp(scale)]
            expected = ref.percentile(query, lattice)
            self.assertEqual(expected, 50 if gap == 8 else (0 if sign > 0 else 100))
            self.assertEqual(scoring.prs_percentile(scale, lattice, scale), expected)
        for x, rank in ((-1, 0), (0, .1), (1, 99.9), (2, 100)):
            values = [0] + [.5]*2004 + [1]
            self.assertEqual(ref.percentile(ref.score([x], [1]), values), rank)
            self.assertEqual(scoring.prs_percentile(x, values, abs(x)), rank)
        self.assertIsNone(ref.percentile(ref.score([0], [1]), []))
        self.assertIsNone(scoring.prs_percentile(0, [], 0))

    def test_cancellation(self):
        weights = [.1, -.2, .001, -.001, 1e-17, .3, -.01, .2, .01, -.1, -1e-17, -.3]
        query = ref.score(weights, [0]*12)
        exact = ref.score(weights, [1]*12)
        self.assertEqual(exact.raw, 0)
        pairs = [ref.score(weights[i:i+2], [1, 1]) for i in range(0, 12, 2)]
        # Reproduce B's binary64 vector merge for all orders, without relying
        # on scheduler luck. Keep this diagnostic distinct from a builder run.
        ranks = Counter()
        for order in permutations(pairs):
            self.assertEqual(sum(pair.raw for pair in order), exact.raw)
            merged = 0.
            for pair in order:
                merged += float(pair.raw)
            ranks[scoring.prs_percentile(0., [merged], 0.)] += 1
        report("merge_simulation", observed=ranks, expected=ref.percentile(query, [exact.raw]))
        self.assertEqual(sum(ranks.values()), 720)
        chunks = []
        for i in range(0, len(weights), 2):
            chunk = BinaryTotals()
            for weight in weights[i:i+2]:
                chunk.add(weight, 1.)
            chunks.append(chunk)
        for order in permutations(chunks):
            merged = BinaryTotals()
            for chunk in order:
                merged.merge(chunk)
            self.assertEqual(merged.export(), (float(exact.raw), float(exact.scale)))

    def test_exact_pilot_products_and_transforms(self):
        for kind in ("beta", "OR", "HR", "log(OR)", "log(HR)"):
            for weights in ((.1, .2, .3), (2., .5, 1.25)):
                doses = (.3, 0., 1.6)
                expected = ref.score(weights, doses, kind)
                for order in permutations(zip(weights, doses, strict=True)):
                    total = BinaryTotals()
                    for weight, dose in order:
                        total.add(math.log(weight) if kind in ("OR", "HR") else weight, dose)
                    self.assertEqual(total.export(), (float(expected.raw), float(expected.scale)))

    def test_evidence_sources(self):
        weights = [1, 2, -4, 8, 16, -32]
        rows = model_rows(weights)
        rows[1]["effect_allele_freq"] = .25
        rows[2]["effect_allele_freq"] = None
        rows[3]["effect_allele"], rows[3]["other_allele"] = "A", "G"
        observed = calls([1, 2, None])
        observed["1", 1].append(scoring.GenomeCall("A", "T", "0/0"))
        observed["1", 2] = None  # failed FILTER only
        observed["1", 6] = [scoring.GenomeCall("A", "G", "0/1"), scoring.GenomeCall("A", "C", "1/1")]
        actual = scoring.score_evidence(rows, observed, "beta",
                                        lambda _, pos: "homozygous_reference" if pos == 4 else None)
        expected = ref.score(weights, [1, .5, 0, 2, 0, 0])
        self.assertEqual((actual.raw, actual.abs_sum), (expected.raw, expected.scale))
        self.assertEqual(actual.counts, scoring.EvidenceCounts(
            observed=1, supplied_reference=1, assumed=1, imputed=2, unusable=1,
            filtered=1, unresolved_split=1))

    def test_sampling(self):
        query = ref.score([1], [1])
        for ties, expected in ((1, (94.9, 95.0)), (0, (95., 95.))):
            original = [0]*(949-ties) + [1]*ties + [2]*50
            members = {f"s{i}": value for i, value in enumerate(original*2)}
            values = list(members.values())
            sampled = ref.lattice(values)
            ranks = (ref.percentile(query, values), ref.percentile(query, sampled))
            report("sample", ties=ties, complete=ranks[0], sampled=ranks[1],
                   both_promote=min(ranks) >= 95)
            self.assertEqual(ranks, expected)
            self.assertEqual(ranks[0], ref.percentile(query, original))
            self.assertEqual(panel._lattice(np.array(values)), sampled)
            self.assertEqual(scoring.prs_percentile(1, sampled, 1), ranks[1])

    def test_full_panel_gate_preserves_display_and_only_promotes_confirmed_tails(self):
        from mcp_server import polygenic_scores as reader
        score = scoring.score_evidence(model_rows([1.]), calls([1]), "beta")
        for tie, expected in ((0, None), (1, "panel_tail_unproved")):
            full = ([0]*(949-tie) + [1]*tie + [2]*50) * 2
            ordered = sorted(full)
            lattice = panel._lattice(np.asarray(full))
            payload = dict(lattice=lattice, lower=ordered, upper=ordered)
            decoded = reader._decode_distribution(json.dumps(payload), len(full))
            self.assertEqual(scoring.prs_percentile(score.raw, decoded.lattice, score.abs_sum), 95)
            self.assertEqual(reader._panel_exclusion(95., decoded, score, 1, ()), expected)
            for damaged in (lattice, {**payload, "upper": []}):
                decoded = reader._decode_distribution(json.dumps(damaged), len(full))
                self.assertEqual(reader._panel_exclusion(95., decoded, score, 1, ()),
                                 "panel_tail_unproved")

    def test_only_explicit_complete_evidence_proves_an_unsampled_tail(self):
        from mcp_server import polygenic_scores as reader
        values = [0.] * 503
        for sign, rank in ((1, 100.), (-1, 0.)):
            score = scoring.score_evidence(model_rows([float(sign)]), calls([1]), "beta")
            for payload, n, eligible in (
                ({"lattice": values, "complete": True}, 503, True),
                (values, 503, False), ({"lattice": values}, 503, False),
                ({"lattice": values, "complete": False}, 503, False),
                ({"lattice": values, "complete": 1}, 503, False),
                ({"lattice": values, "complete": "true"}, 503, False),
                ({"lattice": values, "complete": True}, 504, False),
                ({"lattice": values, "complete": True}, 503., False),
                ({"lattice": values * 2, "complete": True}, 1006, False),
                ({"lattice": values, "complete": True, "lower": values}, 503, False),
            ):
                panel = reader._decode_distribution(json.dumps(payload), n)
                self.assertEqual(scoring.prs_percentile(score.raw, panel.lattice, score.abs_sum), rank)
                expected = None if eligible else "panel_tail_unproved"
                self.assertEqual(reader._panel_exclusion(rank, panel, score, 1, ()), expected)

    def test_equal_fallback_panels_in_both_orders(self):
        from mcp_server import polygenic_scores as reader
        score = scoring.score_evidence(model_rows([1.]), calls([1]), "beta")
        panels = {"EUR": reader._Distribution([0.] * 100, 100),
                  "AFR": reader._Distribution([2.] * 100, 100)}
        for order in permutations(panels.items()):
            candidate = reader._Candidate("P", "Trait", None, "beta", 1, panels=dict(order))
            rank = reader._rank(candidate, score, True, None, 0)
            self.assertEqual((rank.reference, rank.percentile, rank.ambiguous), ("AFR", 0., True))
            rank = reader._rank(candidate, score, True, "EUR", 0)
            self.assertEqual((rank.reference, rank.percentile, rank.ambiguous), ("EUR", 100., False))

    def test_panel_gaps(self):
        for sign, paired in product((1, -1), (False, True)):
            weights = [sign*w for w in (2, 2, 1, 1)]
            query = ref.score(weights, [1, 1, 1, 2])
            masks = [(0, 1), (2, 3)] if paired else [(0, 2), (1, 3)]
            groups = [(451, [ref.score(weights, [0]*4)])]
            for mask in masks:
                doses = [None if i in mask else 0 for i in range(4)]
                options = list(ref.completions(weights, doses))
                self.assertEqual(len(options), 9)
                groups.append((26, options))
            bounds = ref.panel_ranks(query, groups)
            report("gaps", sign=sign, paired=paired, bounds=bounds)
            if sign == 1:
                self.assertEqual(bounds, (94.8 if paired else 100, 100))
            else:
                self.assertEqual(bounds, (0, 5.2 if paired else 0))


def write_model(path, weights, lost=None):
    rows = (f"1\t{'' if i == lost else i}\tG\tA\t{w}\n" for i, w in enumerate(weights, 1))
    path.write_text(f"#pgs_id=P\n#weight_type=beta\n#variants_number={len(weights)}\n"
                    "#HmPOS_build=GRCh37\nhm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n"
                    + "".join(rows))


class Imports(unittest.TestCase):
    def test_literal_precision(self):
        for text, expected in (("-0.3", 50), ("-0.30000000000000001", 100),
                               ("-0.29999999999999999", 0)):
            inputs = ["0.1", "0.2", text]
            with tempfile.TemporaryDirectory() as tmp:
                source = Path(tmp) / "P.txt"
                write_model(source, inputs)
                _, rows = catalog.parse_scorefile(str(source))
            weights = [r["weight"] for r in rows]
            self.assertEqual(weights, [.1, .2, -.3])
            zero = ref.score(weights, [0]*3)
            for multiplier in (1, 16):
                literal = ref.score([Fraction(w)*multiplier for w in inputs], [1]*3)
                stored = ref.score([w*multiplier for w in weights], [1]*3)
                ranks = [ref.percentile(zero, [s.raw]) for s in (literal, stored)]
                report("precision", last=text, multiplier=multiplier,
                       decimal=ranks[0], binary=ranks[1], residual=float(stored.raw))
                self.assertEqual(ranks, [expected, 0])

    def test_conflicting_files_cannot_manufacture_support(self):
        for losses in ((None,), (1,), (2,), (1, 2), (2, 1)):
            with self.subTest(losses=losses), tempfile.TemporaryDirectory() as tmp:
                db = str(Path(tmp) / "prs.db")
                for i, lost in enumerate(losses):
                    write_model(Path(tmp) / f"P_{i}.txt", [1, 2], lost)
                try:
                    catalog.ingest(tmp, {}, db)
                except ValueError:
                    if len(losses) == 1:
                        raise
                with closing(sqlite3.connect(db)) as conn:
                    conn.row_factory = sqlite3.Row
                    rows = conn.execute("SELECT * FROM prs_models WHERE score_id='P' ORDER BY pos").fetchall()
                positions = [r["pos"] for r in rows]
                score = scoring.score_evidence(rows, calls([1, 1]), "beta")
                eligible = scoring.rank_eligibility(score.counts, score.mapped, 2)
                report("import", losses=losses, positions=positions, raw=score.raw,
                       support=eligible.coverage, withheld=eligible.reason)
                if len(losses) == 1:
                    self.assertEqual(positions, [p for p in (1, 2) if p != losses[0]])
                    self.assertEqual(eligible.coverage, 1 if losses == (None,) else .5)
                    self.assertEqual(eligible.reason, None if losses == (None,) else "insufficient_support")
                else:
                    self.assertEqual(positions, [], "conflicting versions must not publish")


@unittest.skipUnless(shutil.which("bcftools"), "indexed fixture needs bcftools")
class Builders(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.db = str(self.root / "prs.db")
        self.vcf = str(self.root / "panel.vcf.gz")
        self.mapping = self.root / "samples.panel"

    def models(self, scores):
        with closing(sqlite3.connect(self.db)) as db, db:
            catalog.create_schema(db)
            for sid, (kind, rows) in scores.items():
                db.execute("INSERT INTO prs_scores VALUES (?, 'same', NULL, ?, ?, 'GRCh37', NULL)",
                           (sid, kind, len(rows)))
                db.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,NULL)",
                               ((sid, r["chrom"], r["pos"], r["effect_allele"], r["other_allele"],
                                 r["weight"], r["effect_allele_freq"]) for r in rows))

    def panel(self, names, records, dest=None):
        target = dest or self.vcf
        if not dest:
            self.mapping.write_text("sample\tsuper_pop\n" + "".join(f"{n}\tEUR\n" for n in names))
        plain = self.root / "panel.vcf"
        with plain.open("w") as stream:
            stream.write('##fileformat=VCFv4.2\n##contig=<ID=1>\n'
                         '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                         '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                         + "\t".join(names) + "\n")
            for pos, alt, doses in records:
                self.assertEqual(len(names), len(doses))
                stream.write(f"1\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t"
                             + "\t".join(GT[d] for d in doses) + "\n")
        subprocess.run(["bcftools", "view", "-Oz", "-o", target, str(plain)], check=True)
        subprocess.run(["bcftools", "index", "-ft", target], check=True)

    def build(self, jobs, name="fixture"):
        args = (self.db, self.vcf, str(self.mapping), name, 1, True)
        if jobs:
            panel.build_parallel(*args, jobs=jobs, fill_eaf=True)
        else:
            panel.build(*args, fill_eaf=True)
        with closing(sqlite3.connect(self.db)) as db:
            return {sid: (obj.get("lattice") if isinstance(obj, dict) else obj) for sid, stats in db.execute(
                "SELECT score_id,stats_json FROM prs_distributions WHERE reference_population='EUR'") for obj in [json.loads(stats)]}

    def test_long_ties(self):
        for n, weight in ((120, .1), (600, .1), (600, .125)):
            rows = model_rows([weight]*n)
            for row in rows:
                row["effect_allele_freq"] = None
            self.models({"P": ("beta", rows)})
            self.panel([f"s{i}" for i in range(503)],
                       ((i, "G", [0]*3 + [1]*500) for i in range(1, n+1)))
            query = ref.score([weight]*n, [1]*n)
            expected = ref.lattice([0]*3 + [query.raw]*500)
            rank = ref.percentile(query, expected)
            self.assertEqual(rank, 50.3)
            for workers in (1, 2, 3, 4):
                panel_totals = single_model_panel(self.db, self.vcf, workers)
                self.assertEqual(panel_totals, [(0., 0.)]*3 + [(float(query.raw), float(query.scale))]*500)
                lattice = panel._lattice(np.array([raw for raw, _ in panel_totals]))
                self.assertEqual(lattice, expected)
                target = BinaryTotals()
                for w in [weight]*n:
                    target.add(w, 1.)
                raw, scale = target.export()
                self.assertEqual(scoring.prs_percentile(raw, lattice, scale), rank)

    def test_native_complete_marker_requires_observation_even_for_zero_weight(self):
        self.models({"P": ("beta", model_rows([0., 1.]))})
        for missing in (False, True):
            self.panel(["a", "b"], [(1, "G", [1, None if missing else 1]), (2, "G", [1, 1])])
            for jobs in (0, 2):
                self.build(jobs)
                with closing(sqlite3.connect(self.db)) as db:
                    payload = json.loads(db.execute("SELECT stats_json FROM prs_distributions").fetchone()[0])
                expected = {"lattice": [1., 1.]}
                if missing:
                    expected.update(lower=[1., 1.], upper=[1., 1.])
                else:
                    expected["complete"] = True
                self.assertEqual(payload, expected)

    def test_rows_without_genotype_or_frequency_are_left_out_of_the_panel(self):
        # The genome leaves the same rows out, so the common part stays complete. With a
        # published frequency the genome does count its alleles, but no member can.
        for freq, expected in ((None, {"lattice": [1., 2.], "complete": True}),
                               (.25, {"lattice": [2.5, 3.5], "lower": [1., 2.], "upper": [7., 8.]})):
            rows = model_rows([1., 3.])
            for row in rows:
                row["effect_allele_freq"] = freq
            self.models({"P": ("beta", rows)})
            self.panel(["a", "b"], [(1, "G", [1, 2])])
            for jobs in (0, 2):
                with self.subTest(freq=freq, jobs=jobs):
                    self.build(jobs)
                    with closing(sqlite3.connect(self.db)) as db:
                        payload, = db.execute("SELECT stats_json FROM prs_distributions").fetchone()
                    self.assertEqual(json.loads(payload), expected)

    def test_members_with_many_missing_calls_get_their_likely_range(self):
        # 24 unit weights and one copy each. The regional builder sees at most two rows
        # at a time and must judge the sum, or it would keep the range of all copies.
        gaps = (0, 5, 6, 12)
        rows = model_rows([1.] * 24)
        for row in rows:
            row["effect_allele_freq"] = .5
        self.models({"P": ("beta", rows)})
        self.panel(["a", "b", "c", "d"],
                   [(pos, "G", [None if pos <= n else 1 for n in gaps]) for pos in range(1, 25)])
        reach = [0, 5, 3 * math.sqrt(6 / 2), 3 * math.sqrt(12 / 2)]
        for jobs in (0, 4):
            with self.subTest(jobs=jobs):
                self.assertEqual(self.build(jobs), {"P": [24.] * 4})
                with closing(sqlite3.connect(self.db)) as db:
                    payload, = db.execute("SELECT stats_json FROM prs_distributions").fetchone()
                stored = json.loads(payload)
                self.assertEqual(stored["lower"], sorted(24 - r for r in reach))
                self.assertEqual(stored["upper"], sorted(24 + r for r in reach))

    def test_nominal_panel_gaps(self):
        for paired in (False, True):
            masks = [(0, 1), (2, 3)] if paired else [(0, 2), (1, 3)]
            records = []
            for i in range(4):
                doses = [0]*451
                for mask in masks:
                    doses += [None if i in mask else 0]*26
                self.assertEqual(doses.count(None), 26)
                records.append((i+1, "G", doses))
            self.panel([f"s{i}" for i in range(503)], records)
            self.models({str(sign): ("beta", model_rows([sign*w for w in (2, 2, 1, 1)]))
                         for sign in (-1, 1)})
            actual = self.build(0)
            for sign in (-1, 1):
                lattice = actual[str(sign)]
                self.assertEqual(lattice, [0.]*503)
                rank = scoring.prs_percentile(sign*7, lattice, 7.)
                self.assertEqual(rank, 100 if sign == 1 else 0)
                with closing(sqlite3.connect(self.db)) as db:
                    payload = json.loads(db.execute("SELECT stats_json FROM prs_distributions "
                                                    "WHERE score_id=?", (str(sign),)).fetchone()[0])
                ranks = [scoring.prs_percentile(sign*7, payload[key], 7.) for key in ("upper", "lower")]
                expected = ([94.8 if paired else 100, 100] if sign == 1
                            else [0, 5.2 if paired else 0])
                self.assertEqual(ranks, expected)

    def test_alias_split_and_transform(self):
        alias = model_rows([1, 2])
        alias[1].update(chrom="chr1", pos=1)
        models = {"ALIAS": ("beta", alias)}
        for kind in ("OR", "HR", "ln(OR)", "log(OR)", "log(HR)"):
            rows = model_rows([.5, 2])
            rows[1]["effect_allele_freq"] = .25
            models[kind] = (kind, rows)
        self.models(models)
        self.panel(["a", "b"], [(1, "G", [1, 2]), (1, "T", [0, 0]), (2, "G", [None, 1])])
        for jobs in (0, 2):
            actual = self.build(jobs)
            for sid, (kind, rows) in models.items():
                with self.subTest(sid=sid, jobs=jobs):
                    weights = [r["weight"] for r in rows]
                    doses = [(1, 1), (2, 2)] if sid == "ALIAS" else [(1, .5), (2, 1)]
                    expected = ref.lattice(ref.score(weights, d, kind).raw for d in doses)
                    self.assertEqual(actual[sid], expected)

    def snapshot(self):
        with closing(sqlite3.connect(self.db)) as db:
            return tuple(db.execute("SELECT * FROM prs_distributions ORDER BY 1,2")) + tuple(
                db.execute("SELECT * FROM prs_meta ORDER BY 1")) + tuple(
                db.execute("SELECT pos,ref_allele,panel_eaf FROM prs_models ORDER BY pos"))

    def assert_rejected(self, before):
        caught = None
        try:
            self.build(2, "replacement")
        except (ValueError, RuntimeError) as error:
            caught = str(error)
        after = self.snapshot()
        report("rebuild", scenario=self.scenario, error=caught, preserved=before == after,
               lattice=[json.loads(row[2]) for row in after if len(row) == 5])
        self.assertEqual(after, before, "last complete distribution changed")
        self.assertIsNotNone(caught, "replacement must report inconsistent identity")

    def identity_fixture(self):
        self.models({"P": ("beta", model_rows([1, 2]))})
        self.panel(["a", "b"], [(1, "G", [0, 2]), (2, "G", [0, 2])])
        self.assertEqual(self.build(0), {"P": [0, 6]})
        return self.snapshot()

    def test_legacy_position_key_requires_original_model_reimport(self):
        before = self.identity_fixture()
        with closing(sqlite3.connect(self.db)) as db, db:
            db.executescript("""
                ALTER TABLE prs_models RENAME TO old;
                CREATE TABLE prs_models(score_id,chrom,pos,effect_allele,other_allele,weight,
                    effect_allele_freq,ref_allele,panel_eaf,PRIMARY KEY(score_id,chrom,pos));
                INSERT INTO prs_models SELECT * FROM old;
                DROP TABLE old;
            """)
        with self.assertRaisesRegex(ValueError, "reimport the legacy"):
            self.build(2)
        self.assertEqual(self.snapshot(), before)

    def test_population_map(self):
        for duplicate in ("EUR", "AFR"):
            with self.subTest(duplicate=duplicate):
                before = self.identity_fixture()
                self.mapping.write_text(self.mapping.read_text() + f"a\t{duplicate}\n")
                if duplicate == "EUR":
                    self.assertEqual(self.build(2), {"P": [0, 6]})
                else:
                    self.scenario = "conflicting population"
                    self.assert_rejected(before)

    def test_regional_identity(self):
        before = self.identity_fixture()
        alternate = str(self.root / "swapped.vcf.gz")
        self.panel(["b", "a"], [(1, "G", [2, 0]), (2, "G", [2, 0])], dest=alternate)
        with patch.object(self, "vcf", alternate):
            self.assertEqual(self.build(2), {"P": [0, 6]})
        self.assertEqual(self.snapshot(), before)
        # Deliver a valid second regional stream with the same samples in
        # reverse order. A headerless reader silently pairs different people.
        real_popen = subprocess.Popen
        seen = self.root / "redirected"

        def region(args, *rest, **kwargs):
            if args[:2] == ["bcftools", "view"] and "-r" in args and "1:2-2" in args[args.index("-r")+1]:
                args = [alternate if a == self.vcf else a for a in args]
                seen.touch()
            return real_popen(args, *rest, **kwargs)

        with patch.object(subprocess, "Popen", region):
            self.scenario = "regional header"
            try:
                self.assert_rejected(before)
            finally:
                self.assertTrue(seen.exists(), "stale regional injection")

    def test_changed_sources(self):
        for scenario in ("panel", "index", "mapping", "model"):
            with self.subTest(scenario=scenario):
                self.scenario = scenario
                before = self.identity_fixture()
                chunks = panel._chunks

                def change(*args, chunks=chunks, scenario=scenario):
                    regions = chunks(*args)
                    if scenario == "model":
                        with closing(sqlite3.connect(self.db)) as db, db:
                            db.execute("UPDATE prs_models SET weight=3 WHERE pos=1")
                    else:
                        source = {"panel": self.vcf, "index": self.vcf+".tbi",
                                  "mapping": str(self.mapping)}[scenario]
                        # Atomic replacement with an identical payload still
                        # changes the file version. No malformed input needed.
                        shutil.copyfile(source, source+".new")
                        os.replace(source+".new", source)
                    return regions

                with patch.object(panel, "_chunks", change):
                    self.assert_rejected(before)

    def selection_inputs(self):
        import build_callable_regions
        from webapp import DDL

        genome = str(self.root / "genome.db")
        missing = str(self.root / "absent")
        self.enterContext(patch.dict(os.environ, GENOME_DB=genome, PRS_DB=self.db,
                                     PRS_PERF_DB=missing, GENOSCOPE_USAGE_LOG="off",
                                     GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""))
        with closing(sqlite3.connect(genome)) as db, db:
            db.executescript(DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('total_variants','3')")
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                           "VALUES ('1',?,'A','G','PASS','0/1',30,99)", [(1,), (2,), (3,)])
        bed = self.root / "supplied.bed"
        bed.write_text("1\t0\t3\tcallable\n")
        build_callable_regions.build(bed, genome)

    def evaluate_pair(self, labels, signs, zeros, copies):
        import build_prs_precomputed
        from mcp_server import discovery, polygenic_scores, trait_rules

        # Supplied coverage prevents the homref block. All effect alleles
        # are REF so 99/1 incur the platform cap, while 98/2 do not.
        models = {}
        records = [(1, "G", [1]*100)]
        ranks = {}
        for pos, (sid, sign, last) in enumerate(zip(labels, signs, copies, strict=True), 2):
            weights = [1, sign]
            rows = model_rows(weights)
            rows[1]["pos"] = pos
            for row in rows:
                row.update(effect_allele="A", other_allele="G")
            models[sid] = ("beta", rows)
            doses = [0]*zeros + [2]*(99-zeros) + [last]
            records.append((pos, "G", [2-d for d in doses]))
            values = [ref.score(weights, [1, d]).raw for d in doses]
            ranks[sid] = ref.percentile(ref.score(weights, [1, 1]), values)
        self.models(models)
        self.panel([f"s{i}" for i in range(100)], records)
        self.build(0)
        with redirect_stdout(sys.stderr):
            self.assertEqual(build_prs_precomputed.main([]), 0)
        details = polygenic_scores.read_scores(None, None, None, 0, "EUR", "coverage_desc", 10, 0)
        self.assertEqual({f.score_id: f.percentile for f in details.factors}, ranks)
        grades = {f.score_id: trait_rules.prs_grade(f) for f in details.factors}
        self.assertEqual(grades, {sid: ref.reference_grade(r) for sid, r in ranks.items()})
        winners = {}
        for floor in ("B", "C"):
            result = discovery._discover_prs("EUR", floor, 10, 0)
            winners[floor] = [i.id for i in result.insights]
            leaders = ref.leaders(ranks, floor)
            disputed = len({ranks[sid] >= 95 for sid in leaders}) > 1
            self.assertEqual(winners[floor], [] if disputed else leaders[:1])
        leaders = ref.leaders(ranks, "C")
        disputed = len({ranks[sid] >= 95 for sid in leaders}) > 1
        report("selection", zeros=zeros, labels=labels, signs=signs, copies=copies,
               ranks=ranks, grades=grades, winners=winners, disputed=disputed)
        self.assertEqual(details.disputed_traits, int(disputed))
        return next(iter(winners["C"]), None), disputed

    def test_joint_selection_with_unresolved_panel_calls(self):
        import build_prs_precomputed
        from mcp_server import discovery, polygenic_scores

        self.selection_inputs()
        for signs in ((1, -1), (1, 1)):
            scores = {}
            records = [(1, "G", [1]*100)]
            for pos, sign in enumerate(signs, 2):
                terms = model_rows([1, sign])
                terms[1]["pos"] = pos
                for term in terms:
                    term.update(effect_allele="A", other_allele="G")
                scores[str(pos)] = ("beta", terms)
                records.append((pos, "G", [2]*98 + [0, None]))
            self.models(scores)
            self.panel([f"s{i}" for i in range(100)], records)
            self.build(2)
            self.assertEqual(build_prs_precomputed.main([]), 0)
            details = polygenic_scores.read_scores(None, None, None, 0, "EUR", "coverage_desc", 10, 0)
            self.assertEqual(len(details.factors), 2)
            self.assertTrue(all(f._possible_grade == "B" and f._assured_grade == "C"
                                for f in details.factors))
            self.assertEqual(details.disputed_traits, int(signs[1] < 0))
            self.assertFalse(discovery._discover_prs("EUR", "B", 10, 0).insights)
            ids = [row.id for row in discovery._discover_prs("EUR", "C", 10, 0).insights]
            self.assertEqual(ids, [] if signs[1] < 0 else ["2"])

    def test_selection_completions(self):
        self.selection_inputs()
        independent, shared = Counter(), Counter()
        for a, b in product(range(3), repeat=2):
            winner, _ = self.evaluate_pair("AB", (1, -1), 98, (a, b))
            independent[winner] += 1
            if a == b:
                shared[winner] += 1
        self.assertEqual(independent, {"A": 2, "B": 2, None: 5})
        self.assertEqual(shared, {None: 3})

    def test_selection_labels(self):
        self.selection_inputs()
        for signs, labels in product(((1, -1), (1, 1)), ("AB", "BA")):
            for doses in product(range(3), repeat=2):
                winner, disputed = self.evaluate_pair(labels, signs, 97, doses)
                self.assertEqual(winner, None if signs == (1, -1) else "A")
                self.assertEqual(disputed, signs == (1, -1))


class RankPilotRunnerTests(unittest.TestCase):
    """Controller correctness only. No timing subprocess or scoring worker is started."""

    def test_scheduling_and_oracle(self):
        from tests import bench_rank as pilot

        events = pilot.schedule(["dyadic600", "decimal120"], 3)
        self.assertEqual(len(events), 12)
        self.assertEqual(events[:6], [
            ("dyadic600", 1, "baseline"), ("dyadic600", 1, "candidate"),
            ("dyadic600", 2, "candidate"), ("dyadic600", 2, "baseline"),
            ("dyadic600", 3, "baseline"), ("dyadic600", 3, "candidate")])
        self.assertEqual(events[6:], [("decimal120", pair, role) for _, pair, role in events[:6]])
        for bad in (([], 1), (["typo"], 1), (["dyadic600"]*2, 1), (["dyadic600"], 0)):
            with self.assertRaises(ValueError):
                pilot.schedule(*bad)
        for case, weights in pilot.CASES.items():
            score = ref.score(weights, [1]*len(weights))
            lattice = ref.lattice([0]*3 + [score.raw]*500)
            oracle = pilot.expected(case)
            self.assertEqual((oracle["rank"], oracle["raw"], oracle["scale"]),
                             (ref.percentile(score, lattice), float(score.raw), float(score.scale)))

    def test_corpus_fingerprint_binds_contents_and_membership(self):
        from tests import bench_rank as pilot

        with tempfile.TemporaryDirectory() as tmp:
            corpus = Path(tmp) / "corpus"
            pilot.make_corpus(corpus, [.125])
            original = pilot.fingerprint(corpus)
            with closing(sqlite3.connect(corpus / "model.db")) as db, db:
                db.execute("UPDATE prs_models SET weight=.25")
            self.assertNotEqual(pilot.fingerprint(corpus), original)
            before = pilot.fingerprint(corpus)
            (corpus / "unexpected").touch()
            self.assertNotEqual(pilot.fingerprint(corpus), before)

    def test_missing_duplicated_unsafe_and_unmatched_receipts(self):
        from copy import deepcopy
        from tests import bench_rank as pilot

        key = "decimal120"
        truth = {key: pilot.expected(key)}
        plan = [dict(case=k, pair=p, role=r, workers=2, event=r)
                for k, p, r in pilot.schedule([key], 1)]
        identity = {"inputs": "frozen corpus"}
        attempts = [dict(slot=s, verified_inputs=identity,
                         observed=dict(slot=s, result=truth[key], resources=dict(elapsed_ns=1,
                                       self_maxrss_kib=1, child_maxrss_kib=1, self_cpu_s=0.,
                                       child_cpu_s=0.))) for s in plan]
        def verify(rows):
            pilot.validate_block(plan, rows, truth, identity, 100)

        verify(attempts)
        for rows in (attempts[:1], attempts[::-1], attempts*2, [attempts[0]]*2):
            with self.assertRaises(ValueError):
                verify(rows)
        for field, value in (("rank", 100), ("used", 119), ("scale", -1.),
                             ("lattice_sha256", "wrong"), ("panel_sha256", "wrong")):
            rows = deepcopy(attempts)
            rows[1]["observed"]["result"][field] = value
            with self.assertRaisesRegex(ValueError, "unsafe"):
                verify(rows)
        rows = deepcopy(attempts)
        rows[1]["verified_inputs"] = {"inputs": "drift"}
        with self.assertRaisesRegex(ValueError, "identity changed"):
            verify(rows)
        rows = deepcopy(attempts)
        rows[1]["observed"]["resources"]["child_maxrss_kib"] = 101
        with self.assertRaisesRegex(ValueError, "ceiling exceeded"):
            verify(rows)

    def test_driver_finishes_only_after_all_verified_stub_responses(self):
        from tests import bench_rank as pilot

        identity = "a"*40
        def fake_archive(repo, revision, dest):
            dest.mkdir()
            (dest / "source").write_text(revision)
            return identity

        with tempfile.TemporaryDirectory() as tmp:
            args = ["bench_rank", "--baseline", "B", "--candidate", "C", "--scratch", tmp,
                    "--cases", "dyadic600", "--pairs", "2"]
            def respond(command, cwd, timeout):
                slot = json.loads(command[-2])
                self.assertEqual(cwd.name, slot["role"])
                return dict(slot=slot, result=pilot.expected(slot["case"]), resources=dict(
                    elapsed_ns=1, self_maxrss_kib=1, child_maxrss_kib=1, self_cpu_s=0., child_cpu_s=0.))

            def corrupt(command, cwd, timeout):
                data = respond(command, cwd, timeout)
                Path(command[-1], "target.json").write_text("[]")
                return data

            with patch.object(pilot, "archive", side_effect=fake_archive), patch.object(sys, "argv", args), \
                    patch.object(pilot, "bound_harness", return_value=identity), \
                    patch.object(pilot, "cgroup_readings", return_value=None):
                with patch.object(pilot, "run_child", side_effect=respond) as runner:
                    pilot.main()
                    self.assertEqual(runner.call_count, 4)
                good, = Path(tmp).iterdir()
                receipt = good / "complete.json"
                completion = receipt.read_bytes()
                self.assertEqual(json.loads(completion)["trials"], 4)
                with patch.object(pilot, "run_child", side_effect=corrupt) as runner:
                    with self.assertRaisesRegex(ValueError, "identity changed"):
                        pilot.main()
                    self.assertEqual(runner.call_count, 1)
                bad, = set(Path(tmp).iterdir()) - {good}
                self.assertEqual(receipt.read_bytes(), completion)
                self.assertFalse((bad / "complete.json").exists())
                self.assertIn("error", json.loads((bad / "receipts.jsonl").read_text()))
