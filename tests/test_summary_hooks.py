"""Hermetic tests for `genome_summary`, the `next` / `rarity_phrase` / `evidence_label`
result hooks and the plain-text SNPedia converter (summary-hooks spec).

Fixtures: the insight-discover world (imported, never edited) plus small genomes, a
full-text manifest and an FTS5 copy of the pubmed fixture built in this file. The discover
module is imported by its bare name first so `unittest discover -s tests` and
`python -m unittest tests.test_summary_hooks` each see a single module object.
"""

from __future__ import annotations

import ast
import asyncio
import json
import os
import pathlib
import re
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing
from unittest import mock

try:
    from test_discover import (_ARTICLES, _ATTRS, _CITES, _ENV_KEYS, _GENOSETS,
                               _build_prs, _spec, budget, build_world, run, use)
except ImportError:  # pragma: no cover — `python -m unittest tests.test_summary_hooks`
    from tests.test_discover import (_ARTICLES, _ATTRS, _CITES, _ENV_KEYS, _GENOSETS,
                                     _build_prs, _spec, budget, build_world, run, use)

import build_genome_summary
from tests.test_variant_identity import CATALOG_SCHEMA
from tests.interface_contract import next_args
from mcp_server import findings, literature
from mcp_server import ancestry_inference, availability, retrieval, summary_checks, trait_panel
from mcp_server import config, prs_store
from mcp_server.app import mcp
from mcp_server.errors import NotFound
from mcp_server.schemas import AncestryOut, AncestrySummary, ErrorOut, Finding, GenomeSummaryOut, VariantCounts
from mcp_server.retrieval import TIER_LABEL
from mcp_server.summary_checks import (NO_RSID_NOTE, X_RATIO_FEMALE_MIN, X_RATIO_MALE_MAX,
                                       Y_CALLS_MALE_MIN, sex_check)
from mcp_server.findings import _wikitext_to_text
from mcp_server.rarity import rarity_phrase
from mcp_server.tools import (discover, genome_summary, infer_ancestry, polygenic_scores,
                              query_findings, query_variant, search_literature)
from mcp_server.variant_stats import STATS_VERSION, fold_stats, variant_stats
from mcp_server.vocabulary import list_vocabulary
from tests import stamp_coverage

_TOOLS = {"query_variant": query_variant, "query_findings": query_findings,
          "infer_ancestry": infer_ancestry, "search_literature": search_literature,
          "polygenic_scores": polygenic_scores, "discover": discover,
          "genome_summary": genome_summary, "list_vocabulary": list_vocabulary}


def _exec_hook(s):
    """Execute a `next` string against the registered tools without eval(); an unknown
    tool name fails the test (spec 2.1: every string parses to a registered tool)."""
    call = ast.parse(s, mode="eval").body
    if call.args or not isinstance(call.func, ast.Name):
        raise AssertionError(f"not a keyword-only tool call: {s!r}")
    if call.func.id not in _TOOLS:
        raise AssertionError(f"next string names an unknown tool: {s!r}")
    kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    return run(_TOOLS[call.func.id](**kwargs))


def _all_strings(model) -> list[str]:
    out = []

    def walk(v):
        if isinstance(v, str):
            out.append(v)
        elif isinstance(v, dict):
            for x in v.values():
                walk(x)
        elif isinstance(v, list):
            for x in v:
                walk(x)
    walk(model.model_dump())
    return out


# ─── small genome builder ────────────────────────────────────────────────────
def make_genome(path, rows, meta=None):
    """Use the upload schema even when the VCF has no quality measurements."""
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_variants_pos ON variants(chrom,pos);
        CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);""")
    c.executescript(CATALOG_SCHEMA)
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                  "VALUES (?,?,?,?,?,60,'PASS',?,?,?)", rows)
    values = {"build": "GRCh37", "total_variants": str(len(rows)), **(meta or {})}
    c.executemany("INSERT INTO meta VALUES (?,?)", values.items())
    c.commit()
    c.close()


_PARS = {"X": ((60001, 2699520), (154931044, 155260560)),
         "Y": ((10001, 2649520), (59034050, 59363566))}


def _oracle(rows):
    """Independent per-row reference for the statistics (straight Python, per-row PAR
    test), to compare against the SQL scan + range-query + subtraction path."""
    bases = set("ACGTacgt")
    het = {"0/1", "1/0", "0|1", "1|0"}
    r = dict(total=0, snv=0, ti=0, het=0, homalt=0, homref=0, hap=0, norsid=0,
             x_np_het=0, x_np_homalt=0, x_np_hap=0, y_np=0, a_het=0, a_homalt=0,
             auto=0, x=0, y=0, m=0, other=0)
    for chrom, pos, rsid, ref, alt, gt, dp, gq in rows:
        k = (chrom[3:] if chrom.lower().startswith("chr") else chrom).upper()
        r["total"] += 1
        is_snv = ref in bases and alt in bases
        r["snv"] += is_snv
        r["ti"] += is_snv and (ref + alt).upper() in {"AG", "GA", "CT", "TC"}
        is_het, is_ha = gt in het, gt in ("1/1", "1|1")
        r["het"] += is_het
        r["homalt"] += is_ha
        r["homref"] += gt in ("0/0", "0|0")
        hap = bool(gt) and gt not in ("", ".") and "/" not in gt and "|" not in gt
        r["hap"] += hap
        r["norsid"] += rsid in (None, "", ".")
        in_par = k in _PARS and any(lo <= pos <= hi for lo, hi in _PARS[k])
        if k.isdigit() and 1 <= int(k) <= 22:
            r["auto"] += 1
            r["a_het"] += is_het
            r["a_homalt"] += is_ha
        elif k == "X":
            r["x"] += 1
            if not in_par:
                r["x_np_het"] += is_het
                r["x_np_homalt"] += is_ha
                r["x_np_hap"] += hap
        elif k == "Y":
            r["y"] += 1
            r["y_np"] += not in_par
        elif k in ("M", "MT"):
            r["m"] += 1
        else:
            r["other"] += 1
    return r


def _edge_rows():
    """A mixed genome: chr-prefixed, bare and lower-case chrx names, rows just inside and
    outside each of the four PAR windows, haploid and hom-ref rows, non-SNV alleles."""
    rows = [
        ("chr1", 100, "rs1", "A", "G", "0/1", 11, 21),     # ti het
        ("1", 200, "rs2", "A", "C", "1/1", 22, 43),        # tv hom-alt, bare name
        ("chr2", 300, "rs3", "AT", "A", "0/1", 33, 64),    # indel
        ("chr2", 400, None, "C", "T", "0/0", None, None),  # no rsid, hom-ref
        ("chr3", 500, ".", "A", "*", "0/1", 7, 9),         # spanning deletion
        ("chr3", 600, "rs5", "A", ".", "1/1", 8, 9),       # alt '.'
        ("chr3", 700, "rs6", "A", "N", "0|1", 9, 9),       # alt 'N'
        ("chr3", 800, "rs7", "g", "a", "0|0", 10, 10),     # lower-case ti, hom-ref phased
        ("chrMT", 1, "rs8", "A", "G", "1/1", 5, 5), ("chrM", 2, "rs9", "C", "T", "1/1", 5, 5),
        ("chrUn_gl000", 5, "rs10", "A", "T", "0/1", 5, 5),
    ]
    for chrom, key in (("chrX", "X"), ("X", "X"), ("chrx", "X"), ("chrY", "Y"), ("Y", "Y")):
        for (lo, hi) in _PARS[key]:
            for pos in (lo - 1, lo, hi, hi + 1):            # edges of each window
                rows.append((chrom, pos, f"rs70{pos}", "A", "G", "0/1", 30, 60))
        rows.append((chrom, 5_000_000, "rs701", "A", "G", "1", 30, 60))   # haploid, non-PAR
        rows.append((chrom, 6_000_000, "rs702", "A", "G", "./.", 30, 60))  # no-call
        rows.append((chrom, 7_000_000, "rs703", "C", "T", "1/1", 30, 60))
    return rows


# ─── 1. variant statistics ──────────────────────────────────────────────────
class VariantStatsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.rows = _edge_rows()
        cls.path = os.path.join(cls.tmp, "g.db")
        make_genome(cls.path, cls.rows)
        with closing(sqlite3.connect(cls.path)) as c:
            c.row_factory = sqlite3.Row
            cls.stats = variant_stats(c)
        cls.counts, cls.sx, cls.quality = fold_stats(cls.stats, no_rsid_note=NO_RSID_NOTE)
        cls.o = _oracle(cls.rows)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_counts_match_independent_row_by_row_oracle(self):
        c, o = self.counts, self.o
        self.assertEqual((c.total, c.snv, c.transitions, c.heterozygous,
                          c.homozygous_alt, c.hom_ref_rows, c.haploid, c.no_rsid),
                         (o["total"], o["snv"], o["ti"], o["het"], o["homalt"],
                          o["homref"], o["hap"], o["norsid"]))
        self.assertEqual((c.autosomes, c.chr_x, c.chr_y, c.chr_m, c.other_contigs),
                         (o["auto"], o["x"], o["y"], o["m"], o["other"]))
        self.assertEqual(c.transversions, o["snv"] - o["ti"])

    def test_non_par_counts_derived_by_subtraction_match_oracle(self):
        """A PAR off-by-one (or a chr-prefix bug) would zero or skew the sex check."""
        o, sx = self.o, self.sx
        self.assertEqual((sx["x_het"], sx["x_homalt"], sx["x_hap"], sx["y_calls"]),
                         (o["x_np_het"], o["x_np_homalt"], o["x_np_hap"], o["y_np"]))
        self.assertEqual((sx["a_het"], sx["a_homalt"]), (o["a_het"], o["a_homalt"]))
        self.assertGreater(sx["x_het"], 0)       # the lower-case 'chrx' rows are counted

    def test_consistency_identities(self):
        c = self.counts
        self.assertEqual(c.total, c.autosomes + c.chr_x + c.chr_y + c.chr_m
                         + c.other_contigs)
        self.assertEqual(c.total, c.snv + c.indel_other)
        self.assertEqual(c.total, c.heterozygous + c.homozygous_alt + c.hom_ref_rows
                         + c.other_gt)
        self.assertLessEqual(c.haploid, c.other_gt)

    def test_hom_ref_rows_are_their_own_field(self):
        c = self.counts
        self.assertEqual(c.hom_ref_rows, 2)      # one '0/0' and one '0|0'
        # neither het nor other_gt: other_gt holds only haploid + no-call rows
        self.assertEqual(c.other_gt, 10)         # 'rs701' and './.' on each of 5 X/Y names
        self.assertEqual(c.haploid, 5)

    def test_star_dot_n_alleles_are_indel_other_not_transversions(self):
        rows = [("1", 1, "rs1", "A", "*", "0/1", 1, 1), ("1", 2, "rs2", "A", ".", "0/1", 1, 1),
                ("1", 3, "rs3", "A", "N", "0/1", 1, 1), ("1", 4, "rs4", "A", "C", "0/1", 1, 1)]
        p = os.path.join(self.tmp, "star.db")
        make_genome(p, rows)
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            cnt, *_ = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        self.assertEqual((cnt.snv, cnt.indel_other, cnt.transitions, cnt.transversions),
                         (1, 3, 0, 1))

    def test_ti_tv_and_means_are_rounded_to_stated_places(self):
        rows = [("1", i, f"rs{i}", "A", alt, "0/1", dp, gq) for i, (alt, dp, gq) in
                enumerate([("G", 10, 20), ("G", 11, 20), ("C", 12, 21)], 1)]
        p = os.path.join(self.tmp, "round.db")
        make_genome(p, rows)
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            cnt, _sx, q = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        self.assertEqual(cnt.ti_tv, 2.0)
        self.assertEqual((q.mean_dp, q.mean_gq), (11.0, 20.3))   # 20.333.. -> 1 decimal
        self.assertEqual((q.rows_with_dp, q.rows_with_gq), (3, 3))
        self.assertEqual(round(2 / 3, 3), 0.667)

    def test_ti_tv_null_without_transversions(self):
        p = os.path.join(self.tmp, "notv.db")
        make_genome(p, [("1", 1, "rs1", "A", "G", "0/1", 1, 1)])
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            cnt, *_ = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        self.assertIsNone(cnt.ti_tv)

    def test_missing_dp_gq_values_give_null_means(self):
        p = os.path.join(self.tmp, "nodpgq.db")
        make_genome(p, [("1", 1, "rs1", "A", "G", "0/1", None, None)])
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            _c, _sx, q = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        self.assertEqual((q.mean_dp, q.mean_gq, q.rows_with_dp, q.rows_with_gq),
                         (None, None, 0, 0))

    def test_stats_are_json_safe_and_versioned(self):
        back = json.loads(json.dumps(self.stats))
        self.assertEqual(back["stats_version"], STATS_VERSION)
        self.assertEqual(back["row_count"], len(self.rows))
        self.assertEqual(fold_stats(back, no_rsid_note=NO_RSID_NOTE)[0], self.counts)
        self.assertTrue(all(c["par"] is None or set(c["par"]) == {"n", "het", "homalt", "hap"}
                            for c in back["chroms"]))

    def test_no_rsid_wording_rule_over_whole_payload(self):
        """The fixed no_rsid_note is the one string that may name what the count is NOT
        ('not a count of novel or private mutations'); every other emitted string must
        avoid 'novel'/'private mutation', and none may call `total` carried variants."""
        self.assertIn("not matched to a dbSNP record", self.counts.no_rsid_note)
        d = tempfile.mkdtemp()
        try:
            paths = build_world(os.path.join(d, "w"))
            with use(paths):
                out = run(genome_summary())
        finally:
            shutil.rmtree(d, ignore_errors=True)
        for s in _all_strings(out):
            low = s.lower()
            self.assertNotIn("variants the person carries", low)
            if s != out.variants.no_rsid_note:
                self.assertNotIn("novel", low)
                self.assertNotIn("private mutation", low)
        for f in (VariantCounts, GenomeSummaryOut):
            self.assertNotIn("carries", json.dumps(f.model_json_schema()).lower()
                             .replace("carried", ""))


# ─── 3 / 7a. sex check ──────────────────────────────────────────────────────
def _sx(x_het=0, x_homalt=0, x_hap=0, y=0, a_het=500, a_homalt=500, x_rows=1):
    return {"x_rows": x_rows, "x_n": x_het + x_homalt + x_hap, "x_het": x_het,
            "x_homalt": x_homalt, "x_hap": x_hap, "y_calls": y,
            "a_het": a_het, "a_homalt": a_homalt}


class SexCheckTests(unittest.TestCase):
    def test_constants_are_the_decided_bands(self):
        self.assertEqual((X_RATIO_MALE_MAX, X_RATIO_FEMALE_MIN, Y_CALLS_MALE_MIN),
                         (0.4, 0.7, 1000))

    def ratio_sx(self, ratio, y):
        # autosome het share 0.5, so non-PAR X het share = ratio * 0.5 (of 1000 calls)
        h = round(ratio * 0.5 * 1000)
        return _sx(x_het=h, x_homalt=1000 - h, y=y)

    def test_boundaries_use_named_constants(self):
        eps = 0.01
        below = X_RATIO_MALE_MAX - eps
        self.assertEqual(sex_check(self.ratio_sx(below, Y_CALLS_MALE_MIN), "male").inferred,
                         "male")
        self.assertEqual(sex_check(self.ratio_sx(below, Y_CALLS_MALE_MIN - 1),
                                    "male").inferred, "undetermined")
        at = sex_check(self.ratio_sx(X_RATIO_MALE_MAX, Y_CALLS_MALE_MIN), "male")
        self.assertEqual(at.x_het_ratio, X_RATIO_MALE_MAX)
        self.assertEqual(at.inferred, "undetermined")                 # strict <
        self.assertEqual(sex_check(self.ratio_sx(X_RATIO_FEMALE_MIN, 0), None).inferred,
                         "female")                                    # >= is inclusive
        self.assertEqual(sex_check(self.ratio_sx(X_RATIO_FEMALE_MIN, Y_CALLS_MALE_MIN),
                                    None).inferred, "undetermined")
        for y in (0, Y_CALLS_MALE_MIN, 10 * Y_CALLS_MALE_MIN):
            mid = (X_RATIO_MALE_MAX + X_RATIO_FEMALE_MIN) / 2
            self.assertEqual(sex_check(self.ratio_sx(mid, y), None).inferred,
                             "undetermined")

    def test_bands_move_with_the_constants(self):
        """The decision is made through the named constants, not inline literals."""
        s = self.ratio_sx(0.5, Y_CALLS_MALE_MIN)
        self.assertEqual(sex_check(s, None).inferred, "undetermined")
        with mock.patch.object(summary_checks, "X_RATIO_MALE_MAX", 0.6):
            self.assertEqual(sex_check(s, None).inferred, "male")
        with mock.patch.object(summary_checks, "Y_CALLS_MALE_MIN", Y_CALLS_MALE_MIN + 1):
            self.assertEqual(sex_check(self.ratio_sx(0.1, Y_CALLS_MALE_MIN), None).inferred,
                             "undetermined")

    def test_female_branch_with_no_ratio_does_not_raise(self):
        for sx in (_sx(a_het=0, a_homalt=0), _sx(), _sx(a_het=0, a_homalt=10)):
            out = sex_check(sx, "female")
            self.assertEqual((out.inferred, out.x_het_ratio), ("undetermined", None))

    def test_haploid_calls_count_as_called_not_zero_denominator(self):
        out = sex_check(_sx(x_hap=100, y=Y_CALLS_MALE_MIN), None)
        self.assertEqual((out.inferred, out.x_het_ratio, out.x_haploid_calls),
                         ("male", 0.0, 100))

    def test_no_chrx_rows_is_none_not_undetermined(self):
        self.assertIsNone(sex_check(_sx(x_rows=0), "male").inferred)

    def test_recorded_vs_inferred_consistency(self):
        male = self.ratio_sx(0.1, Y_CALLS_MALE_MIN)
        self.assertIs(sex_check(male, "Male").consistent, True)
        self.assertIs(sex_check(male, "f").consistent, False)
        self.assertIsNone(sex_check(male, None).consistent)
        self.assertIsNone(sex_check(male, "unknown").consistent)
        self.assertIsNone(sex_check(_sx(), "male").consistent)   # undetermined

    def test_note_table_every_cell_exact(self):
        mismatch = ("inferred sex (male) differs from the recorded sex (female); the "
                    "inference is heuristic (X heterozygosity and chrY call count), so "
                    "treat a mismatch as a prompt to check the sample, not as a finding")
        male = self.ratio_sx(0.1, Y_CALLS_MALE_MIN)
        amb = _sx()                                   # ratio None -> undetermined
        none = _sx(x_rows=0)
        cases = [
            (male, "male", "inferred sex (male) matches the recorded sex"),
            (male, "F", mismatch),
            (amb, "female", "recorded sex is female; the chrX/chrY signal is ambiguous, "
                            "so it can neither confirm nor contradict it"),
            (none, "male", "recorded sex is male; the genome has no chrX rows to infer from"),
            (male, "xyz", "recorded sex 'xyz' is not recognised; inferred sex from "
                          "chrX/chrY is male (heuristic)"),
            (amb, "xyz", "recorded sex 'xyz' is not recognised; the chrX/chrY signal is "
                         "ambiguous"),
            (none, "xyz", "recorded sex 'xyz' is not recognised and the genome has no "
                          "chrX rows to infer from"),
            (male, None, "no sex recorded for this genome; inferred sex from chrX/chrY "
                         "is male (heuristic)"),
            (amb, "", "no sex recorded for this genome; the chrX/chrY signal is ambiguous"),
            (none, None, "no sex recorded for this genome and it has no chrX rows to "
                         "infer from"),
        ]
        for sx, rec, note in cases:
            self.assertEqual(sex_check(sx, rec).note, note, (rec, sx))
        fem = sex_check(self.ratio_sx(1.0, 0), "female")
        self.assertEqual(fem.note, "inferred sex (female) matches the recorded sex")


class SexScenarioTests(unittest.TestCase):
    """End-to-end: fixture genome -> variant_stats -> fold_stats -> sex_check (V3)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def infer(self, name, x_rows, y_rows=0, recorded=None):
        rows = [("chr1", i, f"rsA{i}", "A", "G", "0/1" if i % 2 else "1/1", 30, 60)
                for i in range(1, 201)]
        rows += [("chrX", 10_000_000 + i, f"rsX{i}", "A", "G", gt, 30, 60)
                 for i, gt in enumerate(x_rows)]
        rows += [("chrY", 20_000_000 + i, f"rsY{i}", "A", "G", "1/1", 30, 60)
                 for i in range(y_rows)]
        p = os.path.join(self.tmp, name + ".db")
        make_genome(p, rows)
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            _c, sx, _q = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        return sex_check(sx, recorded)

    def test_a_diploid_only_male_like(self):
        out = self.infer("a", ["1/1"] * 95 + ["0/1"] * 5, y_rows=Y_CALLS_MALE_MIN)
        self.assertEqual(out.inferred, "male")
        self.assertEqual(out.y_calls, Y_CALLS_MALE_MIN)

    def test_b_haploid_only_male_like_is_male_not_undetermined(self):
        out = self.infer("b", ["1"] * 100, y_rows=Y_CALLS_MALE_MIN)
        self.assertEqual((out.inferred, out.x_haploid_calls), ("male", 100))

    def test_c_female_like(self):
        out = self.infer("c", ["0/1", "1/1"] * 50)
        self.assertEqual(out.inferred, "female")

    def test_d_chrx_only_in_par_or_no_calls_is_undetermined(self):
        rows = [("chrX", 60001 + i, f"rs{i}", "A", "G", "0/1", 1, 1) for i in range(5)]
        rows += [("chrX", 5_000_000, "rsN", "A", "G", "./.", 1, 1),
                 ("chr1", 1, "rsA", "A", "G", "0/1", 1, 1),
                 ("chr1", 2, "rsB", "A", "G", "1/1", 1, 1)]
        p = os.path.join(self.tmp, "d.db")
        make_genome(p, rows)
        with closing(sqlite3.connect(p)) as c:
            c.row_factory = sqlite3.Row
            _c, sx, _q = fold_stats(variant_stats(c), no_rsid_note=NO_RSID_NOTE)
        out = sex_check(sx, "female")
        self.assertEqual((out.inferred, out.x_het_ratio), ("undetermined", None))
        self.assertEqual(out.note, "recorded sex is female; the chrX/chrY signal is "
                                   "ambiguous, so it can neither confirm nor contradict it")

    def test_e_no_chrx_rows(self):
        self.assertIsNone(self.infer("e", []).inferred)

    def test_f_recorded_female_inferred_male(self):
        out = self.infer("f", ["1/1"] * 100, y_rows=Y_CALLS_MALE_MIN, recorded="female")
        self.assertEqual((out.inferred, out.consistent), ("male", False))


# ─── 4. degradation ─────────────────────────────────────────────────────────
class _Env:
    """Save and restore the data-source env vars (plus FULLTEXT_MANIFEST)."""
    keys = _ENV_KEYS + ("FULLTEXT_MANIFEST",)

    def __enter__(self):
        self.prev = {k: os.environ.get(k) for k in self.keys}
        return self

    def __exit__(self, *a):
        for k, v in self.prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


class DegradationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.env = _Env().__enter__()
        self.addCleanup(self.env.__exit__)

    def summary(self, **kw):
        sub = kw.pop("_sub", "w")
        paths = build_world(os.path.join(self.tmp, sub), **kw)
        with use(paths):
            return run(genome_summary()), paths

    def test_full_world_has_no_degradation_notes_beyond_live_and_subject(self):
        out, _ = self.summary(prs=[_spec("PGS_A", "EUR", "EFO_1", 50)])
        self.assertIsInstance(out, GenomeSummaryOut)
        self.assertEqual(out.annotation.snpedia.genotypes_carried, 15)
        self.assertEqual(out.annotation.snpedia.genosets_firing, 3)
        self.assertEqual(out.annotation.polygenic_scores_evaluated, 1)
        self.assertEqual(out.annotation.literature_articles, 10)
        self.assertEqual(out.annotation.ancestry.superpopulation, "EUR")
        # computed-live + subject not recorded + allele frequencies not built (this world
        # has no variant_freq table)
        self.assertEqual(len(out.notes), 3)

    def test_snpedia_db_absent(self):
        out, paths = self.summary(snpedia=False, prs=[_spec("PGS_A", "EUR", "EFO_1", 50)])
        self.assertIsNone(out.annotation.snpedia)
        self.assertIn("SNPedia data is not available", out.notes)
        self.assertIsNone(out.annotation.ancestry)
        self.assertIn("ancestry inference is not available: no ancestry frequency table "
                      "on this server", out.notes)
        # The fun lens needs only the curated panel and the genome, so it is still
        # offered without SNPedia; the SNPedia lenses are not. And `discover()` itself is
        # offered because the DEFAULT lens is a blend: the panel, the polygenic scores or
        # the CPIC bundle working is enough for it to return something (D10). Before
        # claim-evidence it was gated on SNPedia alone, which would now hide a working
        # deck behind one absent source.
        self.assertEqual(out.next, ["discover()", "discover(lens='fun')",
                                    "discover(lens='polygenic_extremes')"])
        with use(paths):
            for s in out.next:
                self.assertNotIsInstance(_exec_hook(s), ErrorOut, s)

    def test_snpedia_present_without_genotype_attrs_table(self):
        paths = build_world(os.path.join(self.tmp, "w"))
        with closing(sqlite3.connect(paths["snpedia"])) as c:
            c.execute("DROP TABLE genotype_attrs")
            c.commit()
        with use(paths):
            out = run(genome_summary())
        self.assertIsInstance(out, GenomeSummaryOut)
        self.assertIsNone(out.annotation.snpedia)
        self.assertIn("SNPedia data is not available", out.notes)

    def test_genoset_attrs_absent(self):
        paths = build_world(os.path.join(self.tmp, "w"))
        with closing(sqlite3.connect(paths["snpedia"])) as c:
            c.execute("DROP TABLE genoset_attrs")
            c.commit()
        with use(paths):
            out = run(genome_summary())
        self.assertIsNone(out.annotation.snpedia.genosets_firing)
        self.assertIn("genoset rules are not available in this SNPedia build; firing "
                      "genosets were not evaluated", out.notes)

    def test_prs_db_absent_vs_precompute_missing_have_distinct_notes(self):
        out, _ = self.summary(_sub="a")
        self.assertIsNone(out.annotation.polygenic_scores_evaluated)
        self.assertIn("no polygenic score catalog on this server", out.notes)
        out, _ = self.summary(_sub="b", prs=[_spec("PGS_A", "EUR", "EFO_1", 50)],
                              precompute=False)
        self.assertIsNone(out.annotation.polygenic_scores_evaluated)
        self.assertIn("polygenic scores are not precomputed for this genome", out.notes)
        self.assertNotIn("no polygenic score catalog on this server", out.notes)

    def test_pubmed_absent_and_without_articles_table(self):
        out, _ = self.summary(_sub="a", pubmed="absent")
        self.assertIsNone(out.annotation.literature_articles)
        self.assertIn("no literature corpus for this genome", out.notes)
        paths = build_world(os.path.join(self.tmp, "b"))
        os.remove(paths["pubmed"])
        with closing(sqlite3.connect(paths["pubmed"])) as c:
            c.execute("CREATE TABLE other (x)")
            c.commit()
        with use(paths):
            out = run(genome_summary())
        self.assertIsNone(out.annotation.literature_articles)
        self.assertIn("no literature corpus for this genome", out.notes)

    def test_ancestry_two_distinct_notes(self):
        a, _ = self.summary(_sub="a", pop_freq=False)
        self.assertIsNone(a.annotation.ancestry)
        b, _ = self.summary(_sub="b", n_markers=19)
        self.assertEqual(b.annotation.ancestry,
                         AncestrySummary(superpopulation=None, confidence=0.0,
                                         markers_used=19))
        na = "ancestry inference is not available: no ancestry frequency table on this server"
        nb = ("ancestry could not be inferred: too few ancestry-informative markers in "
              "the genome")
        self.assertIn(na, a.notes)
        self.assertNotIn(nb, a.notes)
        self.assertIn(nb, b.notes)
        self.assertNotIn(na, b.notes)

    def test_genome_absent_is_error_out(self):
        paths = build_world(os.path.join(self.tmp, "w"))
        paths["genome"] = os.path.join(self.tmp, "nope.db")
        with use(paths):
            out = run(genome_summary())
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.error_type, "not_found")

    def test_operational_error_is_raised_not_an_error_out(self):
        paths = build_world(os.path.join(self.tmp, "w"))
        with use(paths), mock.patch.object(
                findings, "carried_genotypes",
                side_effect=sqlite3.OperationalError("database is locked")) as carried:
            with self.assertRaises(sqlite3.OperationalError):
                run(genome_summary())
            carried.assert_called_once()

    def test_coverage_three_cases(self):
        out, paths = self.summary()
        self.assertFalse(out.coverage.available)
        self.assertIn("homozygous reference or may not have been sequenced",
                      out.coverage.note)
        with closing(sqlite3.connect(paths["genome"])) as c:
            c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, "
                      "end INTEGER, status TEXT, mean_dp REAL)")
            stamp_coverage(c)
            c.commit()
        with use(paths):
            empty = run(genome_summary())
            self.assertTrue(empty.coverage.available)
            self.assertEqual((empty.coverage.callable_bases,
                              empty.coverage.low_or_no_coverage_bases,
                              empty.coverage.fraction_callable), (0, 0, None))
            self.assertEqual(empty.coverage.note, "the coverage track is present but "
                                                  "lists no regions")
            with closing(sqlite3.connect(paths["genome"])) as c:
                c.executemany("INSERT INTO callable_regions VALUES ('1',?,?,?,30)",
                              [(1, 300, "callable"), (301, 400, "low_coverage")])
                c.commit()
            full = run(genome_summary())
        self.assertEqual((full.coverage.callable_bases, full.coverage.low_or_no_coverage_bases,
                          full.coverage.fraction_callable), (300, 100, 0.75))
        self.assertEqual(full.coverage.note, "coverage is measured over the listed "
                                             "regions only")

    def test_subject_line_variants_and_meta_cross_check(self):
        base = [("1", 1, "rs1", "A", "G", "0/1", 1, 1), ("1", 2, None, "A", "C", "1/1", 1, 1)]
        cases = [({"subject_name": "Jane", "subject_sex": "female", "subject_age": "41"},
                  "Jane, female, age 41"),
                 ({"subject_sex": "female", "subject_age": "41"}, "female, age 41"),
                 ({"subject_age": "41"}, "age 41"), ({"subject_name": "Jane"}, "Jane")]
        for i, (meta, line) in enumerate(cases):
            p = os.path.join(self.tmp, f"s{i}.db")
            make_genome(p, base, meta=meta)
            paths = build_world(os.path.join(self.tmp, f"w{i}"))
            paths["genome"] = p
            with use(paths):
                out = run(genome_summary())
            self.assertEqual(out.subject.line, line)
            self.assertNotIn("subject details are not recorded in this genome", out.notes)
        # (i) meta equal to the scan -> no note; (ii) different -> exactly one note, scan
        # values reported; (iii) absent or non-numeric -> no note
        for meta, expect in (({"total_variants": "2", "variants_with_rsid": "1"}, 0),
                             ({"total_variants": "99", "variants_with_rsid": "98"}, 1),
                             ({"total_variants": "n/a", "variants_with_rsid": "x"}, 0),
                             ({}, 0)):
            p = os.path.join(self.tmp, "m.db")
            if os.path.exists(p):
                os.remove(p)
            make_genome(p, base, meta=meta)
            paths = build_world(os.path.join(self.tmp, f"wm{len(os.listdir(self.tmp))}"))
            paths["genome"] = p
            with use(paths):
                out = run(genome_summary())
            mism = [n for n in out.notes if n.startswith("meta totals")]
            self.assertEqual(len(mism), expect, meta)
            self.assertEqual((out.variants.total, out.variants.no_rsid), (2, 1))
            if expect:
                self.assertEqual(mism[0],
                                 "meta totals (total_variants=99, variants_with_rsid=98) "
                                 "differ from the scanned counts (total=2, no_rsid=1); "
                                 "the scanned counts are reported")

    def test_missing_subject_details_give_subject_none_with_note(self):
        out, _ = self.summary()
        self.assertIsNone(out.subject)
        self.assertIn("subject details are not recorded in this genome", out.notes)


# ─── 5 / 6. stored statistics and the scan count ────────────────────────────
class StoredStatsTests(unittest.TestCase):
    LIVE = ("variant statistics were computed live because they are not precomputed for "
            "this genome (or are out of date); run `python build_genome_summary.py "
            "--genome <path>` to precompute them")

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.env = _Env().__enter__()
        self.addCleanup(self.env.__exit__)
        self.paths = build_world(os.path.join(self.tmp, "w"))
        self.genome = self.paths["genome"]

    def get(self):
        with use(self.paths):
            return run(genome_summary())

    def stored(self):
        with closing(sqlite3.connect(self.genome)) as c:
            return c.execute("SELECT value FROM meta WHERE key='genome_summary_stats'"
                             ).fetchall()

    def core(self, out):
        return (out.variants, out.sex_check, out.call_quality)

    def test_script_exit_codes(self):
        self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
        self.assertEqual(build_genome_summary.main(
            ["--genome", os.path.join(self.tmp, "missing.db")]), 1)
        empty = os.path.join(self.tmp, "empty.db")
        sqlite3.connect(empty).close()
        self.assertEqual(build_genome_summary.main(["--genome", empty]), 2)

    def test_stored_equals_live_and_has_no_live_note(self):
        live = self.get()
        self.assertIn(self.LIVE, live.notes)
        self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
        st = json.loads(self.stored()[0][0])
        self.assertEqual(st["stats_version"], STATS_VERSION)
        with mock.patch("mcp_server.genome_summary.variant_stats",
                        side_effect=AssertionError("valid cache triggered a live scan")):
            stored = self.get()
        self.assertNotIn(self.LIVE, stored.notes)
        self.assertEqual(self.core(stored), self.core(live))

    def test_one_row_with_empty_cached_contigs_reports_the_live_count(self):
        self.paths["genome"] = os.path.join(self.tmp, "one-row.db")
        damaged = {"stats_version": STATS_VERSION, "row_count": 1, "chroms": []}
        make_genome(self.paths["genome"], [("chr1", 1, "rs1", "A", "G", "0/1", 10, 20)],
                    {"genome_summary_stats": json.dumps(damaged)})
        out = self.get()
        self.assertEqual(out.variants.total, 1)
        self.assertIn(self.LIVE, out.notes)

    def test_impossible_subgroup_counts_use_the_live_result(self):
        live = self.get()
        self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
        damaged = json.loads(self.stored()[0][0])
        contig = damaged["chroms"][0]
        contig["ti"] = contig["snv"] + 1
        with closing(sqlite3.connect(self.genome)) as c, c:
            c.execute("UPDATE meta SET value=? WHERE key='genome_summary_stats'",
                      (json.dumps(damaged),))
        out = self.get()
        self.assertEqual(self.core(out), self.core(live))
        self.assertIn(self.LIVE, out.notes)

    def test_summary_replaces_the_cache_without_creating_a_missing_meta_table(self):
        for _ in range(2):
            self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
        self.assertEqual(len(self.stored()), 1)
        with closing(sqlite3.connect(self.genome)) as c, c:
            c.execute("DROP TABLE meta")
        self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 1)
        with closing(sqlite3.connect(self.genome)) as c:
            self.assertIsNone(c.execute("SELECT 1 FROM sqlite_master WHERE name='meta'").fetchone())
        with use(self.paths):
            result = run(genome_summary())
        self.assertEqual(result.entity, "genome")
        self.assertIn("Reprocess", result.suggestion)

    def test_stale_or_broken_stored_value_falls_back_with_note(self):
        build_genome_summary.main(["--genome", self.genome])
        good = json.loads(self.stored()[0][0])
        base = self.get()
        self.assertNotIn(self.LIVE, base.notes)

        def put(value):
            with closing(sqlite3.connect(self.genome)) as c:
                c.execute("INSERT OR REPLACE INTO meta VALUES ('genome_summary_stats', ?)",
                          (value,))
                c.commit()
        put(json.dumps({**good, "stats_version": STATS_VERSION + 1}))
        other_version = self.get()
        put("{not json")
        bad_json = self.get()
        put(json.dumps(good))
        with closing(sqlite3.connect(self.genome)) as c:   # row inserted after the script
            c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt) "
                      "VALUES ('7',1,'rsNew','A','G',60,'PASS','0/1')")
            c.commit()
        row_changed = self.get()
        for out in (other_version, bad_json, row_changed):
            self.assertIn(self.LIVE, out.notes)
        self.assertEqual(self.core(other_version), self.core(base))
        self.assertEqual(row_changed.variants.total, base.variants.total + 1)

    def test_summary_never_writes_to_the_genome(self):
        with open(self.genome, "rb") as f:
            before = f.read()
        self.get()
        with open(self.genome, "rb") as f:
            self.assertEqual(f.read(), before)

    def test_no_module_level_memo(self):
        first = self.get()
        other = os.path.join(self.tmp, "other.db")
        make_genome(other, [("1", 1, "rs1", "A", "G", "0/1", 1, 1)])
        self.paths = {**self.paths, "genome": other}
        second = self.get()
        self.assertEqual(second.variants.total, 1)
        self.assertNotEqual(first.variants.total, second.variants.total)

    def _recorded_scan(self):
        stmts = []
        real = config.connect_ro

        def spy(label):
            conn = real(label)
            if label == "genome":
                conn.set_trace_callback(stmts.append)
            return conn
        with mock.patch.object(config, "connect_ro", spy):
            self.get()
        return stmts

    def test_exactly_one_whole_table_scan_on_fallback_none_when_stored(self):
        scan = re.compile(r"GROUP\s+BY\s+chrom\s*$")
        self.assertEqual(sum(bool(scan.search(s.strip())) for s in self._recorded_scan()), 1)
        build_genome_summary.main(["--genome", self.genome])
        self.assertEqual(sum(bool(scan.search(s.strip())) for s in self._recorded_scan()), 0)

    def test_par_queries_only_for_x_and_y_with_raw_chrom(self):
        p = os.path.join(self.tmp, "xy.db")
        make_genome(p, [("chrX", 100, "r1", "A", "G", "0/1", 1, 1),
                        ("Y", 100, "r2", "A", "G", "0/1", 1, 1),
                        ("chr1", 100, "r3", "A", "G", "0/1", 1, 1)])
        self.paths = {**self.paths, "genome": p}
        par = [s for s in self._recorded_scan() if "BETWEEN" in s]
        self.assertEqual(len(par), 4)                      # 2 windows x (X, Y)
        self.assertFalse(any("chr1" in s for s in par))


# ─── 9 / D9. next hooks ─────────────────────────────────────────────────────
def _make_lit_world(root, **kw):
    """The discover world plus (a) a full-text manifest listing every fixture paper as
    downloaded and (b) an `articles_fts` FTS5 index on a copy of the pubmed fixture
    (paths['pubmed_fts']); `paths['pubmed']` stays the LIKE-fallback variant."""
    paths = build_world(root, **kw)
    man = os.path.join(root, "manifest.sqlite")
    with closing(sqlite3.connect(man)) as c:
        c.execute("CREATE TABLE fulltext (pmid TEXT PRIMARY KEY, pmcid TEXT, status TEXT)")
        c.executemany("INSERT INTO fulltext VALUES (?,?,?)",
                      [(p, None, "downloaded") for p, _t in _ARTICLES] +
                      [("1010", None, "downloaded")])
        c.commit()
    paths["manifest"] = man
    if os.path.exists(paths["pubmed"]):
        fts = os.path.join(root, "pubmed_fts.db")
        shutil.copy(paths["pubmed"], fts)
        with closing(sqlite3.connect(fts)) as c:
            c.execute("CREATE VIRTUAL TABLE articles_fts USING fts5(title, abstract, "
                      "content='articles')")
            c.execute("INSERT INTO articles_fts(rowid,title,abstract) "
                      "SELECT rowid,title,abstract FROM articles")
            c.commit()
        paths["pubmed_fts"] = fts
    return paths


class _LitCase(unittest.TestCase):
    world_kwargs: dict = {"prs": [_spec("PGS_A", "EUR", "EFO_1", 50)]}

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = _make_lit_world(os.path.join(cls.tmp, "w"), **cls.world_kwargs)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def setUp(self):
        self.env = _Env().__enter__()
        self.addCleanup(self.env.__exit__)
        os.environ.update({"GENOME_DB": self.paths["genome"],
                           "SNPEDIA_DB": self.paths["snpedia"],
                           "PUBMED_DB": self.paths["pubmed"], "PRS_DB": self.paths["prs"],
                           "GWAS_DB": self.paths["gwas"],
                           "FULLTEXT_MANIFEST": self.paths["manifest"]})

    def fts(self):
        os.environ["PUBMED_DB"] = self.paths["pubmed_fts"]


class NextHookTests(_LitCase):
    def test_query_variant_next_needs_a_genotype_attrs_row(self):
        self.assertEqual(run(query_variant(rsid="rs101")).next,
                         ["query_findings(rsid='rs101')"])
        # a stored variant SNPedia has no genotype row for: no string
        out = run(query_variant(chrom="19", pos=2001))
        self.assertEqual(out.next, [])            # rs8812001 not in genotype_attrs

    def test_query_variant_position_recovery_uses_queried_rsid(self):
        out = run(query_variant(rsid="rs1815739"))     # genome stores rs1857733425
        self.assertEqual(out.variants[0].rsid, "rs1857733425")
        self.assertEqual(out.next, ["query_findings(rsid='rs1815739')"])

    def test_query_variant_by_position_uses_first_rows_stored_rsid(self):
        out = run(query_variant(chrom="1", pos=1010))
        self.assertEqual(out.next, ["query_findings(rsid='rs101')"])

    def test_query_variant_coverage_status_has_no_next(self):
        g = os.path.join(self.tmp, "cov.db")
        shutil.copy(self.paths["genome"], g)
        with closing(sqlite3.connect(g)) as c:
            c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, "
                      "end INTEGER, status TEXT, mean_dp REAL)")
            c.execute("INSERT INTO callable_regions VALUES ('1', 4000, 6000, 'callable', 31)")
            stamp_coverage(c)
            c.commit()
        os.environ["GENOME_DB"] = g
        out = run(query_variant(chrom="1", pos=5000))
        self.assertEqual((out.status, out.variants, out.next),
                         ("homozygous_reference", [], []))

    def test_query_findings_rules(self):
        out = run(query_findings(rsid="rs101"))
        self.assertEqual(out.next[0], "infer_ancestry()")
        self.assertTrue(out.next[1].startswith("search_literature(pmid="))
        self.assertNotIn("discover()", out.next)        # by-id, not a browse
        browse = run(query_findings(limit=3))
        self.assertIn("discover()", browse.next)
        self.assertLessEqual(len(browse.next), 3)
        with_pop = run(query_findings(rsid="rs101", population="EUR"))
        self.assertNotIn("infer_ancestry()", with_pop.next)
        kw = run(query_findings(keyword="rare good thing"))
        self.assertNotIn("discover()", kw.next)

    def test_query_findings_first_pmid_must_exist_in_corpus(self):
        out = run(query_findings(rsid="rs110"))      # cites only 1099, not in articles
        self.assertEqual([s for s in out.next if s.startswith("search_literature")], [])
        f = Finding(type="snpedia", id="rs1", pmids=["555", "1001", "1003"])
        nxt = findings._findings_next([f], "rs1", None, None, None, "EUR")
        self.assertEqual(nxt, ["search_literature(pmid='1001')"])   # later present wins

    def test_pmid_lookup_is_chunked_and_str_typed(self):
        pm = [str(i) for i in range(2000, 3500)] + ["1001", "1002"]
        self.assertEqual(findings._pmids_in_corpus(pm), {"1001", "1002"})
        self.assertEqual(findings._pmids_in_corpus([1001, 424242]), {"1001"})
        f = Finding(type="snpedia", id="rs1", pmids=pm)
        self.assertEqual(findings._findings_next([f], "rs1", None, None, None, "EUR"),
                         ["search_literature(pmid='1001')"])

    def test_pubmed_without_articles_table_is_no_corpus(self):
        odd = os.path.join(self.tmp, "noart.db")
        with closing(sqlite3.connect(odd)) as c:
            c.execute("CREATE TABLE x (y)")
            c.commit()
        os.environ["PUBMED_DB"] = odd
        self.assertEqual(findings._pmids_in_corpus(["1001"]), set())
        out = run(query_findings(rsid="rs101"))
        self.assertEqual([s for s in out.next if s.startswith("search_literature")], [])

    def test_empty_pages_have_empty_next(self):
        out = run(findings.query_findings(limit=10, offset=1000))
        self.assertGreater(out.total_matches, 0)
        self.assertEqual((out.findings, out.next), ([], []))
        self.fts()
        lit = run(literature.search_literature(query="zebrafishword", offset=1000))
        self.assertGreater(lit.total_matches, 0)
        self.assertEqual((lit.articles, lit.next), ([], []))

    def test_first_item_only_rules_are_stable_under_the_cap(self):
        full = run(query_findings(limit=100))
        with budget(len(full.model_dump_json()) // 3):
            capped = run(query_findings(limit=100))
        self.assertTrue(capped.truncated)
        self.assertLess(len(capped.findings), len(full.findings))
        self.assertEqual(capped.next, full.next)

    def test_infer_ancestry_gating_is_per_string(self):
        out = run(infer_ancestry())
        # the rarity hook names the lens that still foregrounds rarity: the default
        # lens is now `highlights`, which does not (claim-evidence spec §11)
        self.assertEqual(out.next, ["query_findings(population='EUR')",
                                    "discover(lens='surprising', population='EUR')",
                                    "polygenic_scores(population='EUR')"])
        with closing(sqlite3.connect(self.paths["snpedia"])) as c:
            attrs = c.execute("SELECT * FROM genotype_attrs").fetchall()
            c.execute("ALTER TABLE genotype_attrs RENAME TO ga_off")
            c.commit()
        try:
            self.assertEqual(run(infer_ancestry()).next,
                             ["polygenic_scores(population='EUR')"])
        finally:
            with closing(sqlite3.connect(self.paths["snpedia"])) as c:
                c.execute("ALTER TABLE ga_off RENAME TO genotype_attrs")
                c.commit()
        self.assertEqual(len(attrs), len(_ATTRS))

    def test_infer_ancestry_null_population_has_no_next(self):
        unknown = AncestryOut(superpopulation=None, confidence=0.0, markers_used=3)
        with mock.patch.object(ancestry_inference, "infer_population", return_value=unknown) as infer:
            self.assertEqual(run(infer_ancestry()).next, [])
        infer.assert_called_once_with()

    def test_polygenic_scores_precompute_gate(self):
        for sig in ("missing table", "stale sig"):
            with closing(sqlite3.connect(self.paths["genome"])) as c:
                if sig == "missing table":
                    c.execute("ALTER TABLE prs_precomputed RENAME TO pp_off")
                else:
                    c.execute("UPDATE prs_precomputed SET catalog_sig='0:0'")
                c.commit()
            try:
                self.assertEqual(run(infer_ancestry()).next,
                                 ["query_findings(population='EUR')",
                                  "discover(lens='surprising', population='EUR')"], sig)
            finally:
                with closing(sqlite3.connect(self.paths["genome"])) as c:
                    if sig == "missing table":
                        c.execute("ALTER TABLE pp_off RENAME TO prs_precomputed")
                    else:
                        # the signature build_prs_precomputed stamps: catalog + scoring
                        # version ([[prs-scoring]]), not config.catalog_sig alone
                        c.execute("UPDATE prs_precomputed SET catalog_sig=?",
                                  (prs_store.precompute_sig(self.paths["prs"]),))
                    c.commit()
        os.environ["PRS_DB"] = os.path.join(self.tmp, "no_prs.db")      # prs.db absent
        self.assertNotIn("polygenic_scores(population='EUR')", run(infer_ancestry()).next)

    def test_polygenic_scores_next_and_population_normalisation(self):
        out = run(polygenic_scores())
        self.assertEqual(out.next, ["infer_ancestry()", "discover(lens='polygenic_extremes')"])
        self.assertEqual(run(polygenic_scores(population="European")).next,
                         ["discover(lens='polygenic_extremes')"])
        self.assertEqual(run(polygenic_scores(population=" eur ")).next,
                         ["discover(lens='polygenic_extremes', population='EUR')"])
        self.assertEqual(run(polygenic_scores(trait="no such trait")).next, [])

    def test_search_literature_fts_and_like_sites(self):
        like = run(search_literature(query="zebrafishword", include_abstract=False))
        self.assertGreater(like.total_matches, 0)                     # LIKE fallback
        self.assertIsNone(like.articles[0].score)
        self.assertEqual(like.next, [f"search_literature(pmid={like.articles[0].pmid!r})",
                                     "query_findings(keyword='zebrafishword')"])
        self.fts()
        fts = run(search_literature(query="zebrafishword", include_abstract=False))
        self.assertIsNotNone(fts.articles[0].score)                   # FTS5 path
        self.assertEqual(fts.next, [f"search_literature(pmid={fts.articles[0].pmid!r})",
                                    "query_findings(keyword='zebrafishword')"])
        # A malformed MATCH must still return the same page as the LIKE path.
        with mock.patch.object(retrieval, "fts_query", return_value='"') as malformed:
            fallback = run(search_literature(query="zebrafishword", include_abstract=False))
        malformed.assert_called_once_with("zebrafishword")
        self.assertEqual(fallback, like)

    def test_search_literature_with_abstract_omits_the_pmid_hint(self):
        out = run(search_literature(query=["zebrafishword", "other"]))
        self.assertEqual(out.next, ["query_findings(keyword=['zebrafishword', 'other'])"])

    def test_search_literature_pmid_fetch_and_early_empty_have_no_next(self):
        self.assertEqual(run(search_literature(pmid="1001")).next, [])
        self.fts()
        self.assertEqual(run(search_literature(query="!!!")).next, [])

    def test_search_literature_without_manifest_or_snpedia(self):
        os.environ["FULLTEXT_MANIFEST"] = os.path.join(self.tmp, "none.sqlite")
        none = run(search_literature(query="zebrafishword"))
        self.assertEqual((none.articles, none.next), ([], []))
        os.environ["FULLTEXT_MANIFEST"] = self.paths["manifest"]
        os.environ["SNPEDIA_DB"] = os.path.join(self.tmp, "no_snpedia.db")
        out = run(search_literature(query="zebrafishword", include_abstract=False))
        self.assertEqual(out.next, [f"search_literature(pmid={out.articles[0].pmid!r})"])

    def test_without_snpedia_no_query_findings_infer_or_discover_strings(self):
        os.environ["SNPEDIA_DB"] = os.path.join(self.tmp, "no_snpedia.db")
        out = run(query_variant(rsid="rs101"))
        self.assertEqual(out.next, [])
        text = " ".join(run(search_literature(query="zebrafishword")).next)
        for bad in ("query_findings", "infer_ancestry", "discover()"):
            self.assertNotIn(bad, text)

    def test_every_emitted_string_resolves_and_at_most_three(self):
        self.fts()
        results = [run(query_variant(rsid="rs101")), run(query_findings(limit=5)),
                   run(query_findings(rsid="rs101")), run(infer_ancestry()),
                   run(polygenic_scores()), run(genome_summary()),
                   run(search_literature(query="zebrafishword", include_abstract=False))]
        seen = set()
        for r in results:
            self.assertLessEqual(len(r.next), 3)
            self.assertTrue(r.next)
            for s in r.next:
                out = _exec_hook(s)
                self.assertNotIsInstance(out, ErrorOut, s)
                seen.add(s.split("(")[0])
        # no hook points back at the overview or at the raw-row lookup
        # list_vocabulary is not reached from these tools; its own hooks are executed
        # through _exec_hook in tests/test_api_upgrades.py.
        self.assertEqual(seen, set(_TOOLS) - {"query_variant", "genome_summary",
                                              "list_vocabulary"})

    def test_exec_hook_rejects_unknown_tool(self):
        with self.assertRaises(AssertionError):
            _exec_hook("nope(a=1)")

    def test_genome_summary_next_follows_its_own_sections(self):
        # The opening call offers the default lens, the fun traits and the good news;
        # the cap of three leaves polygenic_extremes to the snpedia-absent case.
        out = run(genome_summary())
        self.assertEqual(out.next, ["discover()", "discover(lens='fun')",
                                    "discover(lens='good_news')"])

    def test_genome_summary_omits_fun_when_the_panel_is_unusable(self):
        # Offering a lens that can only answer "panel unavailable" wastes the opening call.
        prev = trait_panel.PANEL_PATH
        trait_panel.PANEL_PATH, trait_panel._PANEL_CACHE = os.path.join(self.tmp, "none.json"), None
        try:
            out = run(genome_summary())
        finally:
            trait_panel.PANEL_PATH, trait_panel._PANEL_CACHE = prev, None
        self.assertNotIn("discover(lens='fun')", out.next)
        self.assertEqual(out.next[:2], ["discover()", "discover(lens='good_news')"])


class MoreResultsTests(_LitCase):
    """Why: every paged tool returned `total_matches`, but nothing in the response said
    "this is page one, here is the call for page two". The owner saw answers built from
    the first page as if it were the whole list, so the tool edge now says so in
    `more_results`, and tells the model to mention what it did not read."""

    def test_a_partial_page_names_what_is_left_and_the_exact_next_call(self):
        out = run(query_findings(limit=2))
        self.assertGreater(out.total_matches, 2)
        left = out.total_matches - 2
        self.assertIn(f"results 1-2 of {out.total_matches}: {left} more not returned",
                      out.more_results)
        self.assertIn("Next page: query_findings(limit=2, offset=2, continuation=", out.more_results)
        self.assertIn("tell the person how many results you left out", out.more_results)

    def test_the_flag_says_when_every_page_must_be_fetched(self):
        """Why: the owner's rule. A person who asks for "all", "every", an "exhaustive" or
        a "comprehensive" answer is owed every result, not the first page and a count, so
        the flag itself, both briefings and the skill say to fetch every page then."""
        out = run(query_findings(limit=2))
        skill = (pathlib.Path(__file__).resolve().parents[1] / "skills" / "genoscope"
                 / "SKILL.md").read_text(encoding="utf-8")
        from mcp_server import app, prompts
        for where, text in (("more_results", out.more_results),
                            ("INSTRUCTIONS", app.INSTRUCTIONS),
                            ("GoodBasePrompt", prompts._GOOD_BASE_PROMPT),
                            ("SKILL.md", skill)):
            text = " ".join(text.replace("\\\n", "").split())
            for word in ("all", "every", "exhaustive", "comprehensive"):
                self.assertRegex(text, rf"asks?(ed)? for [^.]*\b{word}\b", (where, word))
            self.assertIn("fetch every page before you answer", text, where)
            if where != "more_results":
                self.assertIn("more_results", text, where)

    def test_the_named_call_really_is_the_next_page(self):
        """Why: a next call that overlaps or skips is worse than none. Following it must
        give exactly the items the unpaged list has after the first page."""
        whole = run(query_findings(limit=100))
        first = run(query_findings(limit=2))
        call = re.search(r"Next page: (.*?\))\.", first.more_results).group(1)
        second = _exec_hook(call)
        self.assertEqual([f.id for f in first.findings + second.findings],
                         [f.id for f in whole.findings[:4]])
        self.assertIn("results 3-4 of", second.more_results)

    def test_the_call_repeats_the_filters_that_were_given_and_only_those(self):
        """Why: page two of a filtered query without the filter is a different list; a
        call that spells out all fourteen defaults is noise the model has to parse."""
        out = run(query_findings(keyword="snp", limit=1, order_by="magnitude_desc"))
        if out.total_matches > 1:
            self.assertIn("Next page: query_findings(keyword='snp', limit=1, offset=1, continuation=",
                          out.more_results)

    def test_a_complete_answer_and_an_empty_page_carry_no_flag(self):
        whole = run(query_findings(limit=100))
        self.assertEqual(len(whole.findings), whole.total_matches)
        self.assertIsNone(whole.more_results)
        self.assertEqual(run(query_findings(limit=100, offset=1000)).error_type,
                         "invalid_continuation")
        self.assertIsNone(run(query_findings(rsid="rs101")).more_results)

    def test_the_last_page_carries_no_flag(self):
        whole = run(query_findings(limit=100))
        first = run(query_findings(limit=whole.total_matches - 1))
        last = run(query_findings(**next_args(first)))
        self.assertEqual(len(last.findings), 1)
        self.assertIsNone(last.more_results)

    def test_a_page_the_size_cap_shortened_is_flagged_from_what_was_kept(self):
        """Why: the cap drops trailing items after the tool chose its page, so the flag
        must count what was actually returned, agree with the truncation note about the
        offset, and still leave the response inside the cap it was measured against."""
        full = run(query_findings(limit=100))
        cap = len(full.model_dump_json()) // 3
        with budget(cap):
            capped = run(query_findings(limit=100))
        kept = len(capped.findings)
        self.assertTrue(capped.truncated)
        self.assertLess(kept, len(full.findings))
        self.assertIn(f"continue from offset={kept}", capped.truncation)
        self.assertIn(f"results 1-{kept} of {full.total_matches}", capped.more_results)
        self.assertIn(f"Next page: query_findings(limit=100, offset={kept}, continuation=",
                      capped.more_results)
        self.assertLessEqual(len(capped.model_dump_json()), cap)

    def test_every_tool_that_pages_is_flagged_and_the_others_are_not(self):
        """Why: the flag is written at the tool edge precisely so that no paged tool can
        be forgotten. A tool with an `offset` parameter and a `total_matches` gets it;
        `search_literature` pages with max_results, and its call must say so."""
        self.fts()
        lit = run(search_literature(query="zebrafishword", max_results=1))
        if lit.total_matches > 1:
            self.assertIn("Next page: search_literature(query='zebrafishword', "
                          "max_results=1, offset=1", lit.more_results)
        prs = run(polygenic_scores(limit=1))
        if prs.total_matches > 1:
            self.assertIn("Next page: polygenic_scores(limit=1, offset=1, continuation=", prs.more_results)
        self.assertIsNone(run(query_variant(rsid="rs101")).more_results)   # no offset
        paged = {t.name for t in run(mcp.list_tools())
                 if "offset" in t.inputSchema["properties"]}
        self.assertEqual(paged, {"discover", "query_findings", "polygenic_scores",
                                 "search_literature", "clinical_variants",
                                 "list_vocabulary"})
        for t in run(mcp.list_tools()):
            if t.name in paged:
                self.assertIn("more_results", json.dumps(t.outputSchema), t.name)
                self.assertIn("more_results", t.description, t.name)


class HookFailureTests(_LitCase):
    """D9: a prerequisite check that fails never fails the tool."""

    def locked_snpedia(self):
        real = config.connect_ro

        def fake(label):
            if label == "snpedia":
                raise sqlite3.OperationalError("database is locked")
            return real(label)
        return mock.patch.object(config, "connect_ro", fake)

    def test_locked_snpedia_omits_string_keeps_result_logs_once(self):
        with self.locked_snpedia(), self.assertLogs("genoscope.tools", "WARNING") as cm:
            out = run(query_variant(rsid="rs101"))
        self.assertEqual((out.total_matches, out.next), (1, []))
        self.assertEqual(len(cm.records), 1)
        self.assertIn("next hint", cm.records[0].getMessage())
        self.assertIsNotNone(cm.records[0].exc_info)

    def test_locked_pubmed_during_query_findings_keeps_findings(self):
        real = config.connect_ro
        state = {"on": False}

        def fake(label):
            if label == "pubmed" and state["on"]:
                raise sqlite3.OperationalError("database is locked")
            return real(label)
        orig = findings._findings_next

        def arm(*a, **k):
            state["on"] = True
            return orig(*a, **k)
        with mock.patch.object(config, "connect_ro", fake), \
                mock.patch.object(findings, "_findings_next", arm), \
                self.assertLogs("genoscope.tools", "WARNING"):
            out = run(query_findings(rsid="rs101"))
        self.assertTrue(state["on"])
        self.assertEqual(out.total_matches, 1)
        self.assertEqual([s for s in out.next if s.startswith("search_literature")], [])

    def test_plain_not_found_logs_nothing(self):
        os.environ["SNPEDIA_DB"] = os.path.join(self.tmp, "gone.db")
        with mock.patch.object(availability._log, "warning") as warn:
            out = run(query_variant(rsid="rs101"))
        self.assertEqual(out.next, [])
        warn.assert_not_called()

    def test_hint_helper_contract(self):
        self.assertEqual(availability.hint("x", lambda: 5), 5)
        self.assertIsNone(availability.hint("x", lambda: (_ for _ in ()).throw(
            NotFound("absent"))))
        with self.assertLogs("genoscope.tools", "WARNING") as cm:
            self.assertIsNone(availability.hint("lbl", lambda: 1 / 0))
        self.assertIn("'lbl'", cm.records[0].getMessage())


# ─── 10. hook content ───────────────────────────────────────────────────────
class HookContentTests(_LitCase):
    def test_rarity_phrase_matches_discover_helper_and_none_at_zero(self):
        out = run(query_findings(population="EUR", limit=100))
        got = {f.id: f for f in out.findings if f.type == "snpedia"}
        checked = 0
        for f in got.values():
            if f.population_geno_freq:
                self.assertEqual(f.rarity_phrase,
                                 rarity_phrase(f.population_geno_freq, "EUR"))
                checked += 1
        self.assertGreaterEqual(checked, 3)
        zero = got["rs104"]                 # stored with frequency 0.0
        self.assertEqual(zero.population_geno_freq, 0.0)
        self.assertEqual(zero.frequency_flag, "absent_in_population")
        self.assertIsNone(zero.rarity_phrase)
        self.assertIsNone(run(query_findings(rsid="rs101")).findings[0].rarity_phrase)

    def test_evidence_label_on_pmid_findings_and_articles(self):
        out = run(query_findings(keyword="zebrafishword", limit=100))
        pm = [f for f in out.findings if f.type == "pmid"]
        self.assertGreater(len(pm), 3)
        for f in pm:
            self.assertEqual(f.evidence_label, TIER_LABEL.get(f.evidence_tier))
        self.assertTrue({f.evidence_tier for f in pm} >= {2, 3, 4})
        for tier in (1, 2, 3, 4):
            self.assertEqual(retrieval.tier_label(tier), TIER_LABEL[tier])
        self.assertIsNone(retrieval.tier_label(None))
        self.assertIsNone(retrieval.tier_label(7))
        art = run(search_literature(pmid="1002")).articles[0]             # by-PMID
        self.assertEqual(art.evidence_label, TIER_LABEL[3])
        like = run(search_literature(query="zebrafishword")).articles      # LIKE path
        self.fts()
        fts = run(search_literature(query="zebrafishword")).articles       # FTS path
        for a in like + fts:
            self.assertEqual(a.evidence_label, TIER_LABEL.get(a.evidence_tier))
        self.assertTrue(like and fts)


class HookContentNoTierTests(_LitCase):
    world_kwargs = {"pubmed": "no_tier"}

    def test_no_evidence_column_is_a_schema_error_on_every_literature_path(self):
        for indexed in (False, True):
            if indexed:
                self.fts()
            for out in (run(query_findings(keyword="zebrafishword", limit=100)),
                        run(search_literature(pmid="1001")),
                        run(search_literature(query="zebrafishword"))):
                self.assertIsInstance(out, ErrorOut)
                self.assertEqual(out.entity, "pubmed")
                self.assertIn("rebuild", out.suggestion)


# ─── 11. wikitext converter ─────────────────────────────────────────────────
class WikitextToTextTests(unittest.TestCase):
    def check(self, raw, want):
        self.assertEqual(_wikitext_to_text(raw), want, raw)

    def test_pmid_families(self):
        self.check("{{PMID|123|OA=1}}", "PMID 123")
        self.check("{{PMID|123}}", "PMID 123")
        self.check("{{PMID Auto|PMID=123|Title=A study|OA=1}}", "PMID 123: A study")
        self.check("{{PMID Auto|PMID=123}}", "PMID 123")
        self.check("{{PMID Auto|PMID=123|Title=A [[gene]] study {{PMID|9}}}}",
                   "PMID 123: A gene study")
        self.check("{{PMID Auto|Title=no digits}}", None)

    def test_gwas_summary_and_report_families(self):
        self.check("{{PMID Auto GWAS|PMID=123|Trait=Trait|Pval=1e-8|OR=1.4|RiskAllele=A}}",
                   "GWAS (PMID 123): Trait; p=1e-8; OR 1.4; risk allele A")
        self.check("{{PMID Auto GWAS|PMID=5|Trait=T|Pval=None|OR=None|RiskAllele=}}",
                   "GWAS (PMID 5): T")
        self.check("{{PMID Auto GWAS|PMID=5}}", "GWAS (PMID 5)")
        self.check("{{PMID Auto GWAS|Trait=T}}", "GWAS: T")
        self.check("{{GWAS Summary|PubMedID=77|Condition=C|pValue=1e-5|OR=2|95CI=1-3|"
                   "Risk Allele=G}}",
                   "GWAS summary (PMID 77): C; p=1e-5; OR 2; 95% CI 1-3; risk allele G")
        self.check("{{Report GE|PubMed=8|Disease=D|OddsRatioAll=1.2|RiskAllele=A|"
                   "RiskPopulation=EUR}}",
                   "Association report (PMID 8): D; OR 1.2; risk allele A; population EUR")

    def test_omim_doi_haplogroup_clingen(self):
        self.check("{{omim|123456|desc=Some thing}}", "OMIM 123456: Some thing")
        self.check("{{omim|123456}}", "OMIM 123456")
        self.check("see {{doi|10.1/x}} here", "see doi:10.1/x here")
        self.check("{{hgsnp|derived_haplogroup=R1b|ancestral_allele=A|derived_allele=G}}",
                   "Haplogroup SNP: derived haplogroup R1b; ancestral allele A; "
                   "derived allele G")
        self.check("{{hgsnp|derived_haplogroup=|ancestral_allele=}}", None)
        self.check("clade {{haplogroup|R1b}} marker", "clade haplogroup R1b marker")
        self.check("{{haplogroup snp|x}}", None)
        self.check("{{Include|ClinGen Actionability Adult}}",
                   "ClinGen actionability list: Adult")
        self.check("{{:ClinGen Actionability Pediatric}}",
                   "ClinGen actionability list: Pediatric")

    def test_clinvar_mapping_snapshot_allele_and_multivalues(self):
        def cv(sig, extra=""):
            return _wikitext_to_text("{{ClinVar|CLNSIG=%s|ALT=A|REF=G|FwdREF=C%s}}"
                                     % (sig, extra))
        self.assertEqual(cv("5"), "ClinVar (SNPedia snapshot, allele A): pathogenic")
        self.assertEqual(cv("255"), "ClinVar (SNPedia snapshot, allele A): other")
        self.assertEqual(cv("4|5"),
                         "ClinVar (SNPedia snapshot, allele A): likely pathogenic/pathogenic")
        self.assertEqual(cv("42"), "ClinVar (SNPedia snapshot, allele A): 42")  # raw code
        for code, word in findings._CLNSIG_WORDS.items():
            self.assertIn(word, cv(code))
        self.check("{{ClinVar|CLNSIG=4|5|CLNDBN=Cond1|Cond2|CLNREVSTAT=a|b|"
                   "CLNACC=RCV1|RCV2|ALT=A|REF=G|VP=zzz|CAF=0.1}}",
                   "ClinVar (SNPedia snapshot, allele A): likely pathogenic/pathogenic "
                   "for Cond1, Cond2; review: a, b; RCV1, RCV2")
        self.check("{{ClinVar|CLNSIG=5|CLNDBN=not_provided|Cond1|Cond1|ALT=A}}",
                   "ClinVar (SNPedia snapshot, allele A): pathogenic for Cond1")
        self.check("{{ClinVar|CLNDBN=Foo|CLNREVSTAT=r|CLNACC=RCV9|ALT=A}}",
                   "ClinVar (SNPedia snapshot, allele A): condition: Foo; review: r; RCV9")
        self.check("{{ClinVar|ALT=A}}", None)
        self.check("{{ClinVar|CLNSIG=5|ALT=A|FwdALT=T|Reversed=true}}",
                   "ClinVar (SNPedia snapshot, allele T): pathogenic")
        self.check("{{ClinVar|CLNSIG=5}}", "ClinVar (SNPedia snapshot): pathogenic")
        out = cv("5", "|CLNDBN=X")
        self.assertNotIn("REF", out)
        self.assertNotIn("FwdREF", out)
        self.assertIn("SNPedia snapshot", out)

    def test_dropped_templates_and_links(self):
        self.check("{{Rsnum|rsid=1}}\n{{population diversity|x}}", None)
        self.check("{{ population diversity | a=[[b]] }}", None)
        self.check("{{on chip|a}}{{Genotype|b}}", None)
        self.check("{{Genoset|x}}{{#show: page | ?x}}ok", "ok")
        self.check("a {{Rsnum|x=[[link]]|y={{nested|z}}}} b", "a b")
        out = _wikitext_to_text("{{totally unknown|a|[[b]]}} body {{also unknown}}")
        self.assertEqual(out, "body")

    def test_links_headings_lists_markup(self):
        self.check("[[a|b]] and [[a]] [http://x label] [http://y] [[File:x.png]] "
                   "[[Category:C]]", "b and a label http://y")
        self.check("== Head ==\n=== Sub ===\ntext", "Head:\nSub:\ntext")
        self.check("* one\n** two\n#* three\n# four", "- one\n- two\n- three\n- four")
        self.check(": indented\n; term : def\n;alone", "indented\nterm: def\nalone:")
        self.check("a '''bold''' ''it'' <b>x</b> y<br>z <ref>r</ref><ref n=1/>",
                   "a bold it x y\nz")
        self.check("mid * star = eq : colon", "mid * star = eq : colon")
        self.check("text <!-- hidden --> __NOTOC__ end", "text end")

    def test_block_lines_break_out_of_list_items(self):
        self.check("* item {{PMID Auto|PMID=4|Title=T}} tail",
                   "- item\nPMID 4: T\ntail")
        self.check("# {{PMID Auto|PMID=4|Title=T}}", "PMID 4: T")

    def test_template_output_is_opaque_to_line_start_rules(self):
        self.check("{{PMID Auto|PMID=4|Title=* star == x}}", "PMID 4: * star == x")
        self.check("{{omim|1|desc=#hash}}", "OMIM 1: #hash")

    def test_redirect_not_a_list_item(self):
        self.check("#REDIRECT [[Rs53576]]", "Redirect: Rs53576")
        self.check("#redirect [[Gs1|x]]", "Redirect: Gs1")

    def test_empty_and_plain_text(self):
        self.assertIsNone(_wikitext_to_text(None))
        self.assertIsNone(_wikitext_to_text(""))
        self.assertIsNone(_wikitext_to_text("  \n "))
        plain = "The oxytocin receptor gene. prosematch53576 marker."
        self.check(plain, plain)
        for raw in ("== H ==\n* a\n{{PMID|1}} [[x|y]]", plain,
                    "{{ClinVar|CLNSIG=5|ALT=A}}\nmore"):
            once = _wikitext_to_text(raw)
            self.assertEqual(_wikitext_to_text(once), once, raw)

    def test_unbalanced_openers_stay_literal_and_never_raise(self):
        self.check("a {{ b", "a {{ b")
        self.check("a [[ b", "a [[ b")
        self.check("a <!-- b", "a <!-- b")
        self.check("x {{PMID|5}} y {{ z", "x PMID 5 y {{ z")
        for bad in ("{{", "}}", "[[", "]]", "{{{{", "{{a|{{b}}", "[[a|[[b]]", "{|", "|}",
                    "", "0", "{{PMID Auto|PMID=" * 50):
            _wikitext_to_text(bad)

    def test_sentinel_characters_in_input_cannot_forge_a_template(self):
        self.assertEqual(_wikitext_to_text("a 0 b"), "a 0 b")

    def test_tables_dropped(self):
        self.check("before\n{|\n|a||b\n|}\nafter", "before\n\nafter")

    def test_no_markup_leaks_across_all_fixture_pages(self):
        pages = [json.loads(json.dumps(f"page of {r}")) for r in _CITES]
        pages += [f"page of {g[0]}" for g in _GENOSETS]
        pages += ["{{Rsnum|rsid=53576|Gene=OXTR}}\nThe oxytocin receptor gene. "
                  "prosematch53576 marker.",
                  "{{Genoset|magnitude=3}}\n== Criteria ==\n# [[Rs101(A;G)]] {{#show: x}}"]
        for raw in pages:
            out = _wikitext_to_text(raw)
            self.assertIsNotNone(out)
            for tok in ("{{", "}}", "[[", "]]"):
                self.assertNotIn(tok, out)
            self.assertLessEqual(len(out), len(raw))

    def test_findings_content_is_plain_text_end_to_end(self):
        d = tempfile.mkdtemp()
        try:
            paths = build_world(os.path.join(d, "w"))
            with closing(sqlite3.connect(paths["snpedia"])) as c:
                page = ("{{Rsnum|rsid=101}}\n== Summary ==\nA [[gene|GENA]] thing "
                        "{{PMID Auto|PMID=999|Title=T}}")
                c.execute("UPDATE snpedia_pages SET raw_json=? WHERE title='Rs101'",
                          (json.dumps({"revisions": [{"*": page}]}),))
                c.execute("UPDATE snpedia_pages SET raw_json=? WHERE title='Gs1'",
                          (json.dumps({"revisions": [{"*": "{{Genoset|x}}* [[Rs101]]"}]}),))
                c.commit()
            with use(paths):
                out = run(query_findings(limit=100))
        finally:
            shutil.rmtree(d, ignore_errors=True)
        by = {f.id: f for f in out.findings}
        self.assertEqual(by["rs101"].content,
                         "Summary:\nA GENA thing\nPMID 999: T")
        self.assertEqual(by["gs1"].content, "- Rs101")


class ToolRegistrationTests(unittest.TestCase):
    def test_genome_summary_registered_with_output_schema(self):
        tool = next(t for t in run(mcp.list_tools()) if t.name == "genome_summary")
        self.assertIsNotNone(tool.outputSchema)
        self.assertIn("Use first", tool.description)


if __name__ == "__main__":
    unittest.main()
