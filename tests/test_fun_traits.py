"""Hermetic tests for the `fun` lens of `discover` and its curated panel (fun-traits spec).

Synthetic panels are written to a temp file and injected through `trait_panel.PANEL_PATH`;
the shipped `mcp_server/traits_panel.json` is only touched by the "shipped panel" guards.
Fixture worlds come from tests/test_discover.py (imported as a module, never edited).
"""

from __future__ import annotations

import ast
import asyncio
import copy
import json
import logging
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import contextmanager

try:                      # one module object under both run modes (see plan step 2b)
    import test_discover as td
except ImportError:
    from tests import test_discover as td

from tests.interface_contract import next_args
from mcp_server import genome_context, trait_panel
from mcp_server.app import mcp
from mcp_server.schemas import DiscoverOut, ErrorOut
from mcp_server.tools import (discover, polygenic_scores, query_findings, query_variant,
                              search_literature)
from tests import stamp_coverage

logging.getLogger("genoscope.panel").propagate = False   # keep expected ERROR logs off stderr
logging.getLogger("genoscope.panel").addHandler(logging.NullHandler())

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHIPPED = os.path.join(ROOT, "mcp_server", "traits_panel.json")
EXCLUSIONS = os.path.join(ROOT, "specs", "fun-traits", "panel-exclusions.md")


def run(coro):
    return asyncio.run(coro)


def _entry(**ov):
    """A valid synthetic entry (invented site). Overrides replace top-level keys."""
    e = {
        "id": "synthetic_taste", "title": "Synthetic taste", "category": "taste_food",
        "gene": "SYNA",
        "snp": {"rsid": "rs9000001", "chrom": "7", "pos": 5000, "ref": "G", "alt": "A",
                "strand": "+"},
        "outcomes": {
            "hom_ref": {"label": "Ref label", "sentence": "You carry two reference copies."},
            "het": {"label": "Het label", "sentence": "You carry one copy."},
            "hom_alt": {"label": "Alt label", "sentence": "You carry two alt copies."}},
        "self_check": "Do you notice this?",
        "evidence": {"grade": "A", "basis": "replicated GWAS", "pmids": ["1001", "1002"]},
        "populations": ["EUR"],
        "caveats": ["effect is small"],
    }
    e.update(ov)
    return e


def _entry2(**ov):
    """Second synthetic site where the GRCh37 REFERENCE allele is the trait allele, so
    the notable outcome is hom_alt for most people; EAS-only, grade B."""
    e = _entry(id="synthetic_refnotable", title="Synthetic ref-notable", category="senses",
               snp={"rsid": "rs9000002", "chrom": "8", "pos": 6000, "ref": "T", "alt": "C",
                    "strand": "+"},
               outcomes={
                   "hom_ref": {"label": "Rare TT", "sentence": "You carry the rare TT form."},
                   "het": {"label": "Mixed TC", "sentence": "You carry TC."},
                   "hom_alt": {"label": "Common CC", "sentence": "You carry the common CC."}},
               evidence={"grade": "B", "basis": "one big cohort", "pmids": ["1003"]},
               populations=["EAS"], self_check="Do you see it?")
    e.update(ov)
    return e


def _entry3(**ov):
    """Palindromic A/T site (plus-strand alleles used as written)."""
    e = _entry(id="synthetic_palin", title="Synthetic palindromic", category="sleep",
               snp={"rsid": "rs9000003", "chrom": "9", "pos": 7000, "ref": "A", "alt": "T",
                    "strand": "+"},
               evidence={"grade": "A", "basis": "functional variant", "pmids": ["1006"]},
               self_check="Are you a lark?")
    e.update(ov)
    return e


def _panel_obj(traits=None, **top):
    p = {"schema_version": 2, "panel_version": "t", "build": "GRCh37",
         "inclusion_rules": "x", "traits": [_entry(), _entry2(), _entry3()]
         if traits is None else traits}
    p.update(top)
    return p


@contextmanager
def with_panel(obj_or_text):
    """Point the loader at a temp panel file and reset the process-wide state."""
    d = tempfile.mkdtemp()
    path = os.path.join(d, "traits_panel.json")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(obj_or_text if isinstance(obj_or_text, str) else json.dumps(obj_or_text))
    prev = trait_panel.PANEL_PATH
    trait_panel.PANEL_PATH = path
    trait_panel._PANEL_CACHE = None
    genome_context.REF_MISMATCH_LOGGED.clear()
    try:
        yield path
    finally:
        trait_panel.PANEL_PATH = prev
        trait_panel._PANEL_CACHE = None
        genome_context.REF_MISMATCH_LOGGED.clear()
        shutil.rmtree(d, ignore_errors=True)


def load(obj_or_text):
    with with_panel(obj_or_text):
        return trait_panel.load_panel()


# ─── loader ──────────────────────────────────────────────────────────────────
class LoaderTests(unittest.TestCase):
    def test_each_rule_skips_only_that_entry(self):
        """Why: a wrong strand/allele/grade silently inverts or inflates an answer, so
        each structural rule must reject its entry whole with the first failing token
        while the valid siblings still load."""
        def mut(f):
            e = _entry2(); f(e); return e
        cases = [
            ("bad_snp.ref", lambda e: e["snp"].update(ref="N")),
            ("bad_snp.ref", lambda e: e["snp"].update(ref="g")),
            ("bad_snp.ref", lambda e: e["snp"].update(ref="GA")),
            ("bad_snp.alt", lambda e: e["snp"].update(alt="a")),
            ("bad_snp.alt", lambda e: e["snp"].update(alt="T")),          # == ref
            ("bad_snp.strand", lambda e: e["snp"].update(strand="-")),
            ("bad_snp.strand", lambda e: e["snp"].pop("strand")),
            ("bad_snp.chrom", lambda e: e["snp"].update(chrom="chr1")),
            ("bad_snp.chrom", lambda e: e["snp"].update(chrom="X")),
            ("bad_snp.pos", lambda e: e["snp"].update(pos="6000")),
            ("bad_snp.pos", lambda e: e["snp"].update(pos=6000.0)),
            ("bad_snp.pos", lambda e: e["snp"].update(pos=True)),
            ("bad_snp.pos", lambda e: e["snp"].update(pos=0)),
            ("bad_snp.rsid", lambda e: e.update(snp="rs1")),
            ("bad_snp.rsid", lambda e: e["snp"].update(rsid="rs12\n")),
            ("bad_grade", lambda e: e["evidence"].update(grade="C")),
            ("bad_grade", lambda e: e.update(evidence=[])),
            ("bad_pmids", lambda e: e["evidence"].update(pmids=[])),
            ("bad_pmids", lambda e: e["evidence"].update(pmids=[1003])),
            ("bad_pmids", lambda e: e["evidence"].update(pmids=["1", "1"])),
            ("bad_outcomes.het", lambda e: e["outcomes"].pop("het")),
            ("bad_outcomes.hom_ref", lambda e: e.update(outcomes=[])),
            ("bad_outcomes.hom_alt", lambda e: e["outcomes"]["hom_alt"].pop("label")),
            ("bad_outcomes.het", lambda e: e["outcomes"]["het"].update(sentence="no dot")),
            ("bad_outcomes.het", lambda e: e["outcomes"]["het"].update(label="x" * 41)),
            ("bad_self_check", lambda e: e.update(self_check="not a question")),
            ("bad_basis", lambda e: e["evidence"].update(basis="  ")),
            ("bad_populations", lambda e: e.update(populations=["EUR", "EUR"])),
            ("bad_populations", lambda e: e.update(populations=["XXX"])),
            ("bad_populations", lambda e: e.update(populations=[])),
            ("bad_caveats", lambda e: e.update(caveats=[])),
            ("bad_caveats", lambda e: e.update(caveats=["ok", " "])),
            ("bad_gene", lambda e: e.update(gene=None)),
            ("bad_gene", lambda e: e.update(gene=" ")),
            ("bad_curator_note", lambda e: e.update(curator_note="")),
            ("bad_title", lambda e: e.update(title="x" * 81)),
            ("bad_category", lambda e: e.update(category="medical")),
            ("bad_id", lambda e: e.update(id="Bad Id")),
            ("missing_key", lambda e: e.pop("self_check")),
            ("unknown_key", lambda e: e.update(strnad="+")),
            ("unknown_key", lambda e: e["snp"].update(extra=1)),
            ("unknown_key", lambda e: e["outcomes"]["het"].update(extra=1)),
            ("unknown_key", lambda e: e["evidence"].update(extra=1)),
        ]
        for token, f in cases:
            with self.subTest(token=token):
                bad = mut(f)
                bad_id = bad.get("id") if isinstance(bad.get("id"), str) else None
                p = load(_panel_obj([_entry(), bad, _entry3()]))
                self.assertIsNone(p.fatal)
                self.assertEqual([t["id"] for t in p.traits],
                                 ["synthetic_taste", "synthetic_palin"])
                self.assertEqual(len(p.skipped), 1)
                self.assertEqual(p.skipped[0][1], token)

    def test_non_object_entry_and_missing_id_render_by_index(self):
        """Why: the skipped note must stay deterministic even without a usable id."""
        e = _entry2(); e.pop("id")
        p = load(_panel_obj([_entry(), "oops", e]))
        self.assertEqual(p.skipped, [("#1", "not_object"), ("#2", "missing_key")])

    def test_duplicates_first_wins_in_fixed_order(self):
        """Why: two traits on one site/id would double-report; the first in file order
        wins and the token names the first duplicate kind (id, rsid, site)."""
        dup_site = _entry2(id="other_a"); dup_site["snp"].update(
            rsid="rs777", chrom="7", pos=5000)
        dup_rsid = _entry2(id="other_b"); dup_rsid["snp"]["rsid"] = "rs9000001"
        dup_id = _entry2(id="synthetic_taste")
        both = _entry2(id="synthetic_taste"); both["snp"]["rsid"] = "rs9000001"
        p = load(_panel_obj([_entry(), dup_id, dup_rsid, dup_site, both]))
        self.assertEqual(p.skipped, [("synthetic_taste", "duplicate_id"),
                                     ("other_b", "duplicate_rsid"),
                                     ("other_a", "duplicate_site"),
                                     ("synthetic_taste", "duplicate_id")])
        self.assertEqual([t["id"] for t in p.traits], ["synthetic_taste"])

    def test_two_failing_rules_report_the_earlier(self):
        """Why: the reason token is the first failing rule in the fixed order."""
        e = _entry2(self_check="no question"); e["snp"]["strand"] = "-"
        self.assertEqual(load(_panel_obj([_entry(), e])).skipped,
                         [("synthetic_refnotable", "bad_snp.strand")])

    def test_fatal_causes_have_exact_strings(self):
        """Why: the user-visible degradation note quotes these strings."""
        shape = "traits_panel.json has the wrong shape (expected an object with a traits list)"
        cases = [
            ("{not json", "traits_panel.json is not valid JSON"),
            ("[]", shape),
            (json.dumps({"schema_version": 1, "build": "GRCh37", "traits": {}}), shape),
            (_panel_obj(schema_version=1), "unsupported schema_version (expected 2)"),
            (_panel_obj(schema_version="2"), "unsupported schema_version (expected 2)"),
            (_panel_obj(schema_version=True), "unsupported schema_version (expected 2)"),
            (_panel_obj(build="GRCh38"), "unsupported build (expected GRCh37)"),
            (_panel_obj(traits=[]), "traits_panel.json has no traits"),
        ]
        for obj, fatal in cases:
            with self.subTest(fatal=fatal):
                p = load(obj)
                self.assertEqual((p.fatal, p.traits), (fatal, []))

    def test_missing_and_unreadable_file(self):
        with with_panel("{}") as path:
            os.remove(path)
            self.assertEqual(trait_panel.load_panel().fatal, "traits_panel.json not found")
        with with_panel("{}") as path:
            with open(path, "wb") as fh:
                fh.write(b"\xff\xfe\x00bad")
            self.assertEqual(trait_panel.load_panel().fatal, "traits_panel.json could not be read")
        with with_panel("{}") as path:
            os.remove(path); os.mkdir(path)      # a directory: OSError on open
            self.assertEqual(trait_panel.load_panel().fatal, "traits_panel.json could not be read")

    def test_unknown_top_level_key_ignored(self):
        p = load(_panel_obj(future_field=1))
        self.assertEqual((p.fatal, p.skipped, len(p.traits)), (None, [], 3))

    def test_skipped_is_deterministic_and_logged_once(self):
        """Why: skipped text feeds a note (must not vary run to run) and the ERROR log
        must fire once per load, not per request."""
        bad = _entry2(); bad["snp"]["ref"] = "N"
        obj = _panel_obj([_entry(), bad])
        with with_panel(obj):
            with self.assertLogs("genoscope.panel", "ERROR") as cm:
                a = trait_panel.load_panel(); b = trait_panel.load_panel()
            self.assertIs(a, b)
            self.assertEqual(len(cm.records), 1)
        self.assertEqual(load(obj).skipped, load(obj).skipped)

    def test_default_path_independent_of_cwd(self):
        """Why: the path is resolved relative to the package, never the working dir."""
        prev = os.getcwd(); trait_panel._PANEL_CACHE = None
        try:
            os.chdir(tempfile.gettempdir())
            p = trait_panel.load_panel()
        finally:
            os.chdir(prev); trait_panel._PANEL_CACHE = None
        self.assertIsNone(p.fatal)
        self.assertGreaterEqual(len(p.traits), 1)


# ─── shipped panel guards (data is delivered; never edited here) ─────────────
class ShippedPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        trait_panel._PANEL_CACHE = None
        cls.panel = trait_panel.load_panel()
        trait_panel._PANEL_CACHE = None

    def test_loads_clean(self):
        """Why: a bad commit to the panel must fail CI instead of degrading production."""
        self.assertIsNone(self.panel.fatal)
        self.assertEqual(self.panel.skipped, [])
        self.assertGreaterEqual(len(self.panel.traits), 1)

    def test_every_entry_covers_classes_and_allowed_sets(self):
        for t in self.panel.traits:
            self.assertEqual(set(t["outcomes"]), {"hom_ref", "het", "hom_alt"}, t["id"])
            self.assertLessEqual(set(t["populations"]), {"AFR", "AMR", "EAS", "EUR", "SAS"})
            self.assertIn(t["category"], trait_panel.FUN_CATEGORIES)

    def test_no_placeholder_text(self):
        with open(SHIPPED, encoding="utf-8") as fh:
            self.assertNotIn("(see rule)", fh.read())

    def _lactase(self):
        model = next((m for m in self.panel.models if m["id"] == "lactase_persistence"), None)
        self.assertIsNotNone(model, "lactase_persistence must be a shipped model")
        hits = [s for s in model["sites"] if s["rsid"] == "rs4988235"]
        self.assertEqual(len(hits), 1, "rs4988235 must be in the shipped lactase model")
        return model, hits[0]

    def test_rs4988235_literals(self):
        """Why: literature names these alleles on the opposite strand; a hard-coded
        spot check catches an accidental edit that would invert lactase persistence."""
        model, site = self._lactase()
        self.assertEqual({k: site[k] for k in ("chrom", "pos", "ref", "alt", "strand")},
                         {"chrom": "2", "pos": 136608646, "ref": "G", "alt": "A",
                          "strand": "+"})
        self.assertEqual(model["populations"], ["EUR"])
        s = " ".join(model["outcomes"]["non_persistent"]["sentence"].lower().split())
        self.assertIn("non-persistent", s)
        for bad in ("none of the known", "no known", "any known", "known lactase"):
            self.assertNotIn(bad, s)

    def test_exclusions_file_lists_deferred_traits(self):
        """Why: deferred and rejected candidates must be recorded where maintainers look."""
        self.assertTrue(os.path.isfile(EXCLUSIONS), "panel-exclusions.md is missing")
        with open(EXCLUSIONS, encoding="utf-8") as fh:
            text = fh.read()
        self.assertTrue(text.strip())
        low = text.lower()
        self.assertIn("mc1r", low)
        self.assertIn("abo", low)
        self.assertIn("needs a model (v2 candidate)", low)


# ─── genotype determination (genome DB only) ─────────────────────────────────
def _genome(rows, *, meta=None, callable=None, prefix=False, dpgq=True, autosomes=False,
            filler=()):
    """In-memory genome. rows: (chrom, pos, ref, alt, gt[, dp, gq[, rsid[, filter]]]).
    meta: total_variants value (str/int) or None for no total_variants. callable: list of
    (chrom, start, end, status) or None for no table."""
    c = sqlite3.connect(":memory:")
    c.row_factory = sqlite3.Row
    c.executescript("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);"
                    "INSERT INTO meta VALUES ('build', 'GRCh37');"
                    "CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,"
                    " rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT, dp INTEGER, gq INTEGER,"
                    " info TEXT); CREATE INDEX idx_pos ON variants(chrom,pos);")
    pre = "chr" if prefix else ""

    def add(chrom, pos, ref, alt, gt, dp=40, gq=99, rsid="rsX", filt="PASS"):
        if dpgq:
            c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES (?,?,?,?,?,60,?,?,?,?)",
                      (pre + chrom, pos, rsid, ref, alt, filt, gt, dp, gq))
        else:
            c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt) "
                      "VALUES (?,?,?,?,?,60,?,?)", (pre + chrom, pos, rsid, ref, alt, filt, gt))
    for r in rows:
        add(*r)
    if autosomes:
        for i in range(1, 23):
            add(str(i), 1, "A", "G", "0/1", rsid=f"rsW{i}")
    if meta is not None:
        c.execute("INSERT INTO meta VALUES ('total_variants', ?)", (str(meta),))
    if callable is not None:
        c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER, "
                  "status TEXT, mean_dp REAL)")
        c.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)", callable)
        stamp_coverage(c)
    c.commit()
    return c


def _trait(**kw):
    t = trait_panel._validate_trait(_entry(**kw), 0)[0]
    assert t is not None
    return t


def det(conn, trait=None, ref_freq=None):
    return genome_context.determine_genotype(conn, trait or _trait(),
                                     genome_context.GenotypeContext(ref_freq=ref_freq or {}))


class DeterminationTests(unittest.TestCase):
    """Site: chr7:5000 G>A (panel rs9000001)."""

    def setUp(self):
        genome_context.REF_MISMATCH_LOGGED.clear()

    def r(self, *rows, **kw):
        return det(_genome([("7", 5000, *x) for x in rows], **kw))

    def test_real_calls_by_class_with_one_zero_and_zero_zero(self):
        """Why: classification is by genotype class, and production holds `1/0` and
        `0/0` rows, so both must work."""
        for gt, cls, geno in [("0/1", "het", "(A;G)"), ("1/0", "het", "(A;G)"),
                              ("1/1", "hom_alt", "(A;A)"), ("0/0", "hom_ref", "(G;G)")]:
            with self.subTest(gt=gt):
                g = self.r(("G", "A", gt))
                self.assertEqual((g.cls, g.genotype, g.assumed, g.confirmed, g.reason),
                                 (cls, geno, False, False, None))
                self.assertIsNotNone(g.call_row)

    def test_split_siblings_and_conflicts(self):
        """Why: `bcftools norm -m -any` leaves `0/0` siblings; they must never turn a real
        het/hom-alt into a conflict, while two disagreeing non-ref rows must."""
        for sib in (("G", "T", "0/0"), ("G", "<NON_REF>", "0/0")):
            g = self.r(("G", "A", "0/1", 40, 99), sib)
            self.assertEqual((g.cls, g.call_row["alt"]), ("het", "A"))
        g = self.r(("G", "A", "1/1"), ("G", "T", "0/0"))
        self.assertEqual(g.cls, "hom_alt")
        self.assertEqual(self.r(("G", "A", "0/1"), ("G", "A", "1/1")).reason,
                         "conflicting_rows")

    def test_duplicates_keep_the_failed_filter_and_cannot_outvote_a_conflict(self):
        strong = ("G", "A", "0/1", 30, 40, "rs1", "PASS")
        weak = ("G", "A", "1|0", 30, 40, "rs1", "LowQual")
        for rows in [(weak, strong), (strong, weak)]:
            result = self.r(*rows)
            self.assertEqual((result.genotype, result.call_row["filter"]), ("(A;G)", "LowQual"))
            disputed = self.r(*rows, ("G", "a", "0/0", 50, 80),
                              autosomes=True, meta=2_000_000)
            self.assertEqual(disputed.reason, "conflicting_rows")
            self.assertFalse(disputed.assumed)

    def test_no_call_and_third_allele(self):
        self.assertEqual(self.r(("G", "A", "./.")).reason, "no_call")
        self.assertEqual(self.r(("G", "A", "0/2")).reason, "no_call")   # index outside ALT
        self.assertEqual(self.r(("G", "<NON_REF>", "0/1")).reason, "unexpected_allele")

    def test_ref_mismatch_logged_once(self):
        """Why: a REF that disagrees with the panel means the entry's strand/coordinate is
        wrong; never infer a genotype, and don't flood the log on every request."""
        conn = _genome([("7", 5000, "C", "T", "0/1")])
        with self.assertLogs("genoscope.panel", "ERROR") as cm:
            a = det(conn); b = det(conn)
        self.assertEqual((a.reason, b.reason, a.cls), ("ref_mismatch", "ref_mismatch", None))
        self.assertEqual(len(cm.records), 1)
        self.assertIn("synthetic_taste", cm.output[0])
        # multi-base REF whose first base differs is a mismatch too
        self.assertEqual(self.r(("CA", "C", "0/1")).reason, "ref_mismatch")

    def test_anchored_indels_are_ignored_not_unexpected(self):
        """Why: an indel anchored at the site leaves the SNP base unchanged, so a trait
        that is really reference there must not be reported as unexpected."""
        for ref, alt in (("GA", "G"), ("G", "GA"), ("GAT", "G")):
            g = self.r((ref, alt, "0/1"), meta=3_000_000, autosomes=True)
            self.assertEqual((g.cls, g.assumed), ("hom_ref", True), (ref, alt))

    def test_changes_or_removes_the_base(self):
        for ref, alt, gt in [("GA", "TC", "0/1"), ("G", "*", "0/1"), ("GA", "AG", "1/1"),
                             ("G", "TT", "0/1")]:
            with self.subTest(ref=ref, alt=alt):
                self.assertEqual(self.r((ref, alt, gt)).reason, "unexpected_allele")

    def test_unsplit_multiallelic_never_reference_even_with_coverage(self):
        """Why: a `0/2` carrier of T read as reference would be a silent wrong answer."""
        cov = [("7", 4000, 6000, "callable")]
        for ref, alt, gt in [("G", "GA,T", "0/2"), ("G", "A,T", "1/2")]:
            with self.subTest(alt=alt):
                self.assertEqual(self.r((ref, alt, gt), callable=cov).reason,
                                 "unexpected_allele")

    def test_placeholder_alt(self):
        for alt in (".", "<NON_REF>", "<*>"):
            g = self.r(("G", alt, "0/0"), callable=[])
            self.assertEqual((g.cls, g.assumed, g.confirmed), ("hom_ref", False, False), alt)
        self.assertEqual(self.r(("G", ".", "0/1")).reason, "unexpected_allele")

    def test_catch_all_rows_never_assumed_or_confirmed(self):
        cov = [("7", 4000, 6000, "callable")]
        for ref, alt in [("N", "A"), ("G", ""), ("G", None), ("G", "N"), ("", "A")]:
            with self.subTest(ref=ref, alt=alt):
                g = self.r((ref, alt, "0/1"), callable=cov)
                self.assertEqual((g.cls, g.reason, g.confirmed, g.assumed),
                                 (None, "unexpected_allele", False, False))

    def test_weakest_evidence_row_wins_with_nulls_last(self):
        """Why: report the weakest evidence behind a call; null dp/gq is least preferred."""
        g = self.r(("G", "A", "0/1", None, None), ("G", "A", "0/1", 30, 60),
                   ("G", "A", "0/1", 12, 25), ("G", "A", "0/1", 12, 25))
        self.assertEqual((g.call_row["dp"], g.call_row["gq"]), (12, 25))
        g = self.r(("G", "A", "0/1", None, None), ("G", "A", "0/1", None, None))
        self.assertEqual(g.call_row["id"] if "id" in g.call_row.keys() else 1, 1)
        self.assertEqual(g.cls, "het")

    def test_no_dp_gq_measurements(self):
        g = self.r(("G", "A", "0/1"), dpgq=False)
        self.assertEqual(g.cls, "het")
        self.assertIsNone(g.call_row["dp"])

    def test_no_row_branches_flag_level(self):
        """Why: the four no-row branches decide whether we assert reference at all."""
        cov = [("7", 4000, 6000, "callable")]
        g = self.r(callable=cov)
        self.assertEqual((g.cls, g.confirmed, g.assumed, g.stored_chrom),
                         ("hom_ref", True, False, "7"))
        for low in ([("7", 4000, 6000, "no_coverage")], [], [("7", 1, 10, "callable")]):
            self.assertEqual(self.r(callable=low, meta=3_000_000, autosomes=True).reason,
                             "no_coverage")
        g = self.r(meta=3_000_000, autosomes=True)
        self.assertEqual((g.cls, g.assumed, g.confirmed, g.genotype),
                         ("hom_ref", True, False, "(G;G)"))
        self.assertEqual(self.r(meta=10).reason, "not_wgs")

    def test_callable_prefix_forms(self):
        for pre in ("", "chr"):
            g = det(_genome([], callable=[(pre + "7", 4000, 6000, "callable")]))
            self.assertEqual((g.cls, g.stored_chrom), ("hom_ref", pre + "7"))

    def test_plausibility_guard(self):
        """Why: where the reference genotype is rare, a missing row is more likely a missed
        call than a true reference; assuming it would assert the rare outcome."""
        kw = dict(meta=3_000_000, autosomes=True)
        c = _genome([], **kw)
        t = _trait()
        self.assertEqual(det(c, t, {"rs9000001": 0.01}).reason, "implausible_reference")
        self.assertEqual(det(c, t, {"rs9000001": 0.0}).reason, "implausible_reference")
        for f in (genome_context.ASSUMED_REF_MIN_FREQ, 0.5):
            self.assertTrue(det(c, t, {"rs9000001": f}).assumed)
        self.assertTrue(det(c, t, {}).assumed)
        self.assertTrue(det(c, t, {"rs_other": 0.001}).assumed)
        # guard never applies to a real 0/0 row or a coverage-confirmed reference
        low = {"rs9000001": 0.001}
        g = det(_genome([("7", 5000, "G", "A", "0/0")], **kw), t, low)
        self.assertEqual((g.cls, g.assumed), ("hom_ref", False))
        g = det(_genome([], callable=[("7", 1, 9999, "callable")], **kw), t, low)
        self.assertEqual((g.cls, g.confirmed), ("hom_ref", True))
        self.assertEqual(genome_context.ASSUMED_REF_MIN_FREQ, 0.02)

    def test_chrom_prefix_and_differing_rsid_and_palindromic(self):
        """Why: production stores `chr7`; position is the key, never the rsID; palindromic
        sites use the plus-strand alleles as written with no flipping."""
        for prefix in (False, True):
            g = det(_genome([("7", 5000, "G", "A", "0/1", 40, 99, "rs1857733425")],
                            prefix=prefix))
            self.assertEqual((g.cls, g.stored_chrom), ("het", ("chr7" if prefix else "7")))
        t = trait_panel._validate_trait(_entry3(), 2)[0]
        for gt, cls, geno in [("0/1", "het", "(A;T)"), ("1/1", "hom_alt", "(T;T)")]:
            g = det(_genome([("9", 7000, "A", "T", gt)]), t)
            self.assertEqual((g.cls, g.genotype), (cls, geno))

    def test_ref_is_trait_allele_site(self):
        """Why: at ADH1B/ACTN3-like sites most people are hom-alt rows, and an absent row
        means the (rare) ref/ref class; classification must follow the genotype class."""
        t = trait_panel._validate_trait(_entry2(), 1)[0]
        self.assertEqual(det(_genome([("8", 6000, "T", "C", "1/1")]), t).cls, "hom_alt")
        g = det(_genome([], meta=3_000_000, autosomes=True), t)
        self.assertEqual((g.cls, g.assumed), ("hom_ref", True))


class LooksLikeWgsTests(unittest.TestCase):
    def test_cases(self):
        """Why: the heuristic gates every assumed reference; each clause must matter."""
        rows = [("1", 5, "A", "G", "0/1")]
        self.assertFalse(genome_context.looks_like_wgs(_genome(rows, autosomes=True)))   # no meta, small
        self.assertFalse(genome_context.looks_like_wgs(_genome(rows, meta=100, autosomes=True)))
        for pre in (False, True):
            full = _genome(rows, meta=genome_context.WGS_MIN_VARIANTS, autosomes=True, prefix=pre)
            self.assertTrue(genome_context.looks_like_wgs(full))
        part = _genome(rows, meta=5_000_000)
        part.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,gt) VALUES "
                     "('2',1,'x','A','G','0/1')")
        self.assertFalse(genome_context.looks_like_wgs(part))     # >= threshold, autosomes missing
        c = _genome(rows, meta=genome_context.WGS_MIN_VARIANTS - 1, autosomes=True)
        self.assertFalse(genome_context.looks_like_wgs(c))
        # Even with many rows, corrupt or missing counts cannot support assumed reference.
        orig = genome_context.WGS_MIN_VARIANTS
        try:
            genome_context.WGS_MIN_VARIANTS = 22
            for bad in ("abc", "-5", "1.5", "", "2_000_000", "+4000000", "３００００００"):
                c = _genome(rows, meta=bad, autosomes=True)
                self.assertFalse(genome_context.looks_like_wgs(c), bad)
            c = _genome(rows, meta=0, autosomes=True)
            c.execute("DELETE FROM meta")
            self.assertFalse(genome_context.looks_like_wgs(c))           # key absent
            genome_context.WGS_MIN_VARIANTS = 10 ** 6
            self.assertFalse(genome_context.looks_like_wgs(_genome(rows, meta="abc", autosomes=True)))
        finally:
            genome_context.WGS_MIN_VARIANTS = orig


# ─── lens through discover() ─────────────────────────────────────────────────
def _exec_next(s):
    call = ast.parse(s, mode="eval").body
    kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    fn = {"query_findings": query_findings, "polygenic_scores": polygenic_scores,
          "search_literature": search_literature,
          "query_variant": query_variant}[call.func.id]
    return run(fn(**kwargs))


class FunCase(unittest.TestCase):
    """Per-test world: td.build_world plus direct inserts (meta, autosomes, extra rows,
    callable_regions, pop_freq) and an injected synthetic panel."""

    def world(self, panel=None, *, rows=(), wgs=False, callable=None, freq=None,
              source="provided", **build_kw):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        paths = td.build_world(os.path.join(tmp, "w"), **build_kw)
        g = sqlite3.connect(paths["genome"])
        for chrom, pos, ref, alt, gt, *rest in rows:
            dp, gq = (rest + [40, 99])[:2] if rest else (40, 99)
            if build_kw.get("dpgq", True):
                g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq)"
                          " VALUES (?,?,'rsGENOME',?,?,60,'PASS',?,?,?)",
                          (chrom, pos, ref, alt, gt, dp, gq))
            else:
                g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt) "
                          "VALUES (?,?,'rsGENOME',?,?,60,'PASS',?)", (chrom, pos, ref, alt, gt))
        if wgs:
            g.execute("UPDATE meta SET value='4870614' WHERE key='total_variants'")
            have = {r[0] for r in g.execute("SELECT DISTINCT chrom FROM variants")}
            for i in range(1, 23):
                if str(i) not in have:
                    g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,"
                              "dp,gq) VALUES (?,1,?,'A','G',60,'PASS','0/1',40,99)"
                              if build_kw.get("dpgq", True) else
                              "INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt) "
                              "VALUES (?,1,?,'A','G',60,'PASS','0/1')", (str(i), f"rsW{i}"))
        if callable is not None:
            g.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER,"
                      " status TEXT, mean_dp REAL)")
            g.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)", callable)
            stamp_coverage(g, source)
        g.commit(); g.close()
        if freq and build_kw.get("snpedia", True) and build_kw.get("pop_freq", True):
            s = sqlite3.connect(paths["snpedia"])
            for rsid, pop, label, f in freq:
                s.execute("INSERT INTO pop_freq VALUES (?,?,?,?)", (rsid, pop, label, f))
            s.commit(); s.close()
        prev = {k: os.environ.get(k) for k in td._ENV_KEYS}
        os.environ.update({"GENOME_DB": paths["genome"], "SNPEDIA_DB": paths["snpedia"],
                           "PUBMED_DB": paths["pubmed"], "PRS_DB": paths["prs"],
                           "GWAS_DB": paths["gwas"]})

        def restore():
            for k, v in prev.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        self.addCleanup(restore)
        self.paths = paths
        cm = with_panel(_panel_obj() if panel is None else panel)
        cm.__enter__()
        self.addCleanup(cm.__exit__, None, None, None)
        return paths

    def fun(self, **kw):
        kw.setdefault("limit", 25)
        out = run(discover(lens="fun", **kw))
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def by_id(self, out, rsid):
        return next(i for i in out.insights if i.id == rsid)

    def assertInvariant(self, out, valid):
        und = 0
        for n in out.notes:
            if "could not be determined from this genome" in n:
                und = int(n.split(" ", 1)[0])
        self.assertEqual(out.total_matches + out.withheld_below_evidence + und, valid)


G1 = ("7", 5000, "G", "A", "0/1")      # synthetic_taste het
G2 = ("8", 6000, "T", "C", "1/1")      # synthetic_refnotable hom_alt
G3 = ("9", 7000, "A", "T", "0/1")      # synthetic_palin het


class LensFieldTests(FunCase):
    def test_field_contract_and_case_insensitive_lens(self):
        """Why: the lens must honour the shared insight envelope, with trait-specific
        wording coming from the panel and fixed templates only."""
        self.world(rows=[G1, G2, G3])
        out = run(discover(lens=" FUN ", limit=25))
        self.assertIsInstance(out, DiscoverOut)
        self.assertEqual((out.lens, out.total_matches, out.population), ("fun", 3, "EUR"))
        i = self.by_id(out, "rs9000001")
        self.assertEqual((i.kind, i.source, i.genotype, i.gene, i.direction, i.magnitude,
                          i.percentile, i.raw_score, i.clump_size),
                         ("trait", "curated_panel", "(A;G)", "SYNA", None, None, None, None, 1))
        self.assertEqual(i.title, "Synthetic taste: Het label")
        self.assertEqual(i.why, "A well-replicated taste and food trait you can check against "
                                "your own experience (curated evidence grade A).")
        self.assertEqual((i.outcome, i.self_check, i.category),
                         ("You carry one copy.", "Do you notice this?", "taste_food"))
        self.assertEqual(i.evidence.grade, "A")
        # claim-evidence spec §3: the panel's curated grade is claim-level, and says so
        # with the one shared prefix. The old wording ("not the paper-type proxy the other
        # lenses use") is false now that CPIC and GWAS statements are claim-level too.
        self.assertEqual(i.evidence.basis, "claim-level: replicated GWAS")
        self.assertEqual(i.evidence.pmids, ["1001", "1002"])
        self.assertEqual(i.call.dp, 40)
        self.assertFalse(i.call.low_confidence)
        self.assertEqual(i.caveats, ["effect is small"])
        self.assertIsNone(self.by_id(out, "rs9000001").rarity)   # no pop_freq row for it

    def test_invalid_lens_message_lists_fun(self):
        self.world()
        out = run(discover(lens="nope"))
        self.assertIsInstance(out, ErrorOut)
        self.assertIn("fun", out.message)

    def test_alt_alt_and_ref_ref_notable_outcomes(self):
        """Why: at sites where the reference allele is the trait allele the answer must
        follow the genotype class; a 'has the variant' implementation would fail this."""
        self.world(rows=[G2], wgs=True)
        out = self.fun()
        i = self.by_id(out, "rs9000002")
        self.assertEqual((i.title, i.outcome, i.genotype),
                         ("Synthetic ref-notable: Common CC", "You carry the common CC.", "(C;C)"))
        self.world(rows=[], wgs=True)          # no row: ref/ref, the rare TT form
        i = self.by_id(self.fun(), "rs9000002")
        self.assertEqual((i.title, i.outcome, i.genotype),
                         ("Synthetic ref-notable: Rare TT", "You carry the rare TT form.",
                          "(T;T)"))

    def test_low_confidence_call_sorts_last_and_is_flagged(self):
        """Why: weak calls must be visible as such and never lead the list."""
        self.world(rows=[("7", 5000, "G", "A", "0/1", 4, 99), G3])
        out = self.fun()
        ids = [i.id for i in out.insights]
        self.assertEqual(ids[-1], "rs9000001")
        low = self.by_id(out, "rs9000001")
        self.assertTrue(low.call.low_confidence)
        self.assertIn("low_confidence_call", low.caveats)
        self.assertFalse(self.by_id(out, "rs9000003").call.low_confidence)

    def test_other_lenses_do_not_see_the_panel(self):
        """Why: fun traits must never leak into the four SNPedia/PRS lenses (fun-traits
        D3). That decision's wider claim — that `fun` is never blended into anything — is
        superseded by claim-evidence D13/§7: `highlights` and `actionable` deliberately
        read the panel, so they are asserted separately below. The four old lenses must
        still not touch it, because a curated trait there would be ranked by a rule
        (rarity, repute, percentile) that says nothing about it."""
        self.world(rows=[G1])
        with_panel_out = {}
        for lens in ("surprising", "good_news", "risks", "polygenic_extremes"):
            o = run(discover(lens=lens, limit=25))
            with_panel_out[lens] = o.model_dump_json()
            for i in getattr(o, "insights", []):
                self.assertNotEqual((i.kind, i.source), ("trait", "curated_panel"))
                self.assertEqual((i.outcome, i.self_check, i.category), (None, None, None))
        trait_panel.PANEL_PATH = os.path.join(tempfile.gettempdir(), "does-not-exist.json")
        trait_panel._PANEL_CACHE = None
        for lens, js in with_panel_out.items():
            self.assertEqual(run(discover(lens=lens, limit=25)).model_dump_json(), js)
        self.assertIsNone(trait_panel._PANEL_CACHE, "other lenses must not load the panel")

    def test_highlights_and_actionable_do_load_the_panel(self):
        """The other side of the rule above (claim-evidence §7, D13): the two new lenses
        are built on the panel, so a missing panel must change their output — if it did
        not, they would be silently dropping the `fun` source."""
        self.world(rows=[G1])
        for lens in ("highlights", "actionable"):
            trait_panel._PANEL_CACHE = None
            o = run(discover(lens=lens, limit=25))
            self.assertIsNotNone(trait_panel._PANEL_CACHE, lens)
            with_panel = o.model_dump_json()
            if lens == "highlights":    # `actionable` keeps only the three lifestyle
                self.assertTrue(      # ids, which this synthetic panel does not have
                    any(i.source == "curated_panel" for i in o.insights), lens)
            trait_panel.PANEL_PATH = os.path.join(tempfile.gettempdir(), "no-panel.json")
            trait_panel._PANEL_CACHE = None
            without = run(discover(lens=lens, limit=25))
            self.assertNotEqual(without.model_dump_json(), with_panel, lens)
            self.assertIn(f"fun source unavailable: {trait_panel.load_panel().fatal}",
                          without.notes)
            trait_panel.PANEL_PATH = os.path.join(
                os.path.dirname(trait_panel.__file__), "traits_panel.json")
            trait_panel._PANEL_CACHE = None


class LensRarityTests(FunCase):
    def test_rarity_from_pop_freq(self):
        """Why: rarity is looked up by the panel rsid and the plus-strand genotype label,
        including the reference label for an assumed reference."""
        self.world(rows=[G1, G2], wgs=True,
                   freq=[("rs9000001", "EUR", "A;G", 0.04), ("rs9000003", "EUR", "A;A", 0.5),
                         ("rs9000002", "EUR", "C;C", 0.0)])
        out = self.fun()
        r = self.by_id(out, "rs9000001").rarity
        self.assertEqual((r.population, r.genotype_freq, r.phrase),
                         ("EUR", 0.04, "about 1 in 25 people of EUR ancestry"))
        a = self.by_id(out, "rs9000003")          # assumed (A;A)
        self.assertTrue(a.rarity.genotype_freq == 0.5)
        zero = self.by_id(out, "rs9000002")       # real (C;C), freq stored 0.0
        self.assertIsNone(zero.rarity)
        self.assertIn("genotype_not_in_population_table", zero.caveats)

    def test_other_population_rows_give_null_without_caveat(self):
        self.world(rows=[G1], freq=[("rs9000001", "EUR", "A;G", 0.04)])
        out = self.fun(population="AFR")
        i = self.by_id(out, "rs9000001")
        self.assertIsNone(i.rarity)
        self.assertNotIn("genotype_not_in_population_table", i.caveats)

    def test_snpedia_absent_degrades(self):
        self.world(rows=[G1], snpedia=False)
        out = self.fun(population="EUR")
        self.assertIsNone(self.by_id(out, "rs9000001").rarity)


class LensNextTests(FunCase):
    def run_all_next(self, out):
        for i in out.insights:
            for s in i.next:
                self.assertNotIsInstance(_exec_next(s), ErrorOut, s)

    def test_next_real_assumed_confirmed_all_execute(self):
        """Why: every emitted `next` must resolve; the rsID-form would raise NotFound
        for a differing genome rsID or an assumed reference."""
        self.world(rows=[G1], wgs=True, snpedia=False)          # real call; rsID differs
        out = self.fun(population="EUR")
        self.assertEqual(self.by_id(out, "rs9000001").next[0],
                         "query_variant(chrom='7', pos=5000)")
        self.assertEqual([n for n in self.by_id(out, "rs9000002").next    # assumed: no
                          if n.startswith("query_variant")], [])           # query_variant
        self.run_all_next(out)
        self.world(rows=[], callable=[("7", 1, 99999, "callable"), ("8", 1, 99999, "callable"),
                                      ("9", 1, 99999, "callable")])
        out = self.fun()
        i = self.by_id(out, "rs9000001")
        self.assertEqual(i.next[0], "query_variant(chrom='7', pos=5000)")
        self.assertIn("confirmed_reference_by_coverage", i.caveats)
        self.assertIsNone(i.call)
        self.run_all_next(out)

    def test_search_literature_only_for_in_corpus_pmid(self):
        """Why: the corpus link must resolve; pmid 1002 is in the fixture corpus, 5 is not."""
        e = _entry(evidence={"grade": "A", "basis": "b", "pmids": ["5", "1002"]})
        self.world(_panel_obj([e]), rows=[G1])
        out = self.fun()
        i = out.insights[0]
        self.assertEqual(i.next[-1], "search_literature(pmid='1002')")
        self.assertEqual(i.evidence.pmids, ["5", "1002"])   # kept though 5 is not in corpus
        self.run_all_next(out)
        self.world(_panel_obj([e]), rows=[G1], pubmed="absent")
        i = self.fun().insights[0]
        self.assertEqual(i.next, ["query_variant(chrom='7', pos=5000)"])
        self.assertEqual(i.evidence.pmids, ["5", "1002"])

    def test_retracted_pmid_removed_and_flagged(self):
        """Why: the field must never advertise a corpus-retracted paper (parent contract)."""
        e = _entry(evidence={"grade": "A", "basis": "b", "pmids": ["1007", "1002", "1008"]})
        self.world(_panel_obj([e]), rows=[G1])
        i = self.fun().insights[0]
        self.assertEqual(i.evidence.pmids, ["1002"])
        self.assertEqual(i.caveats.count("curated_citation_retracted"), 1)
        self.assertNotIn("1007", " ".join(i.next))
        self.assertEqual(i.caveats[-1], "curated_citation_retracted")
        # everything retracted: pmids empty, no search_literature
        e = _entry(evidence={"grade": "A", "basis": "b", "pmids": ["1007"]})
        self.world(_panel_obj([e]), rows=[G1])
        i = self.fun().insights[0]
        self.assertEqual((i.evidence.pmids, i.next), ([], ["query_variant(chrom='7', pos=5000)"]))

    def test_missing_retraction_column_cannot_validate_curated_citations(self):
        e = _entry(evidence={"grade": "A", "basis": "b", "pmids": ["1007", "1002"]})
        self.world(_panel_obj([e]), rows=[G1], pubmed="no_tier")
        out = run(discover(lens="fun"))
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.entity, "pubmed")


class LensNoRowBranchTests(FunCase):
    ASSUMED_NOTE = ("{n} result(s) assume a homozygous-reference genotype because the genome "
                    "has no variant at the site and no coverage track to confirm it (caveat "
                    "assumed_reference_no_coverage_track)")
    UND = ("{n} panel trait(s) could not be determined from this genome (no-call, conflicting "
           "calls, an unexpected allele, a reference base that disagrees with the panel, or "
           "no coverage at the site) and are not shown ({parts})")
    NOT_WGS = ("{k} trait(s) were not determined because this upload does not look like a "
               "whole genome, so a missing variant row cannot be read as reference")
    IMPLAUSIBLE = ("{k} trait(s) were not determined because the genome has no variant row "
                   "at the site but the reference genotype is rare in {pop} ancestry, so a "
                   "missed call is more likely than a true reference genotype")

    def test_branch1_track_confirms(self):
        """Why: a coverage-confirmed reference is a real finding, not an assumption."""
        self.world(wgs=True, callable=[("7", 1, 9999, "callable"), ("8", 1, 9999, "callable"),
                                       ("9", 1, 9999, "callable")])
        out = self.fun()
        self.assertEqual(out.total_matches, 3)
        for i in out.insights:
            self.assertIn("confirmed_reference_by_coverage", i.caveats)
            self.assertNotIn("assumed_reference_no_coverage_track", i.caveats)
            self.assertIsNone(i.call)
        self.assertFalse(any("assume a homozygous" in n for n in out.notes))

    def test_branch2_track_says_no_coverage(self):
        """Why: when the track exists it alone decides; low or no coverage is unknown."""
        for cov in ([("7", 1, 9999, "no_coverage"), ("8", 1, 9999, "callable"),
                     ("9", 1, 9999, "callable")],
                    [("8", 1, 9999, "callable"), ("9", 1, 9999, "callable")]):
            self.world(wgs=True, callable=cov)
            out = self.fun()
            self.assertEqual(out.total_matches, 2)
            self.assertIn(self.UND.format(n=1, parts="no_coverage: 1"), out.notes)
            self.assertNotIn("rs9000001", [i.id for i in out.insights])
            self.assertInvariant(out, 3)

    def test_branch3_assumed_on_wgs_like(self):
        self.world(wgs=True)
        out = self.fun()
        self.assertEqual(out.total_matches, 3)
        for i in out.insights:
            self.assertIn("assumed_reference_no_coverage_track", i.caveats)
            self.assertIsNone(i.call)
            self.assertFalse(any(q.startswith("query_variant") for q in i.next))
        self.assertIn(self.ASSUMED_NOTE.format(n=3), out.notes)

    def test_branch5_estimated_track_is_an_assumption_and_says_so(self):
        """Why: every upload without a coverage file gets an estimated track. Reading it as
        "no coverage" emptied the lens for each reference genotype; reading it as a
        confirmation would claim more than an interpolation between calls can show."""
        cover = [("7", 1, 9999, "callable"), ("8", 1, 9999, "callable"),
                 ("9", 1, 6999, "callable")]                  # rs9000003 lies in a gap
        self.world(wgs=True, callable=cover, source="estimated")
        out = self.fun()
        self.assertEqual(sorted(i.id for i in out.insights), ["rs9000001", "rs9000002"])
        for i in out.insights:
            self.assertIn("assumed_reference_estimated_coverage", i.caveats)
            self.assertNotIn("confirmed_reference_by_coverage", i.caveats)
            self.assertNotIn("assumed_reference_no_coverage_track", i.caveats)
            self.assertFalse(any(q.startswith("query_variant") for q in i.next))
        self.assertIn("2 result(s) assume a homozygous-reference genotype because the genome has no "
                      "variant at the site and only an estimate of the coverage there, made from the "
                      "read depth of neighbouring calls (caveat assumed_reference_estimated_coverage)",
                      out.notes)
        self.assertIn(self.UND.format(n=1, parts="no_coverage: 1"), out.notes)
        self.assertInvariant(out, 3)
        # A rare reference genotype stays implausible, and a small upload stays unread.
        self.world(wgs=True, callable=cover, source="estimated",
                   freq=[("rs9000001", "EUR", "G;G", 0.01)])
        self.assertEqual([i.id for i in self.fun().insights], ["rs9000002"])
        self.world(callable=cover, source="estimated")
        out = self.fun()
        self.assertEqual(out.insights, [])
        self.assertIn(self.UND.format(n=3, parts="no_coverage: 1, not_wgs: 2"), out.notes)

    def test_branch4_small_upload_not_wgs(self):
        self.world()
        out = self.fun()
        self.assertEqual(out.insights, [])
        self.assertEqual(out.notes[-2:], [self.UND.format(n=3, parts="not_wgs: 3"),
                                          self.NOT_WGS.format(k=3)])
        self.assertInvariant(out, 3)
        self.assertFalse(any("no candidates for lens 'fun'" in n for n in out.notes))

    def test_guard_cases(self):
        """Why: see _determine_genotype; here through the lens, with exact notes."""
        low = [("rs9000001", "EUR", "G;G", 0.01)]
        self.world(wgs=True, freq=low)                                    # (a)
        out = self.fun()
        self.assertEqual(sorted(i.id for i in out.insights), ["rs9000002", "rs9000003"])
        self.assertIn(self.UND.format(n=1, parts="implausible_reference: 1"), out.notes)
        self.assertIn(self.IMPLAUSIBLE.format(k=1, pop="EUR"), out.notes)
        self.assertInvariant(out, 3)
        for f in (0.02, 0.5):                                             # (b)
            self.world(wgs=True, freq=[("rs9000001", "EUR", "G;G", f)])
            out = self.fun()
            self.assertEqual(out.total_matches, 3)
            self.assertIn(self.ASSUMED_NOTE.format(n=3), out.notes)
        self.world(wgs=True, freq=[("rs9000001", "EUR", "A;G", 0.001)])  # (c) no ref;ref row
        self.assertEqual(self.fun().total_matches, 3)
        self.world(wgs=True, pop_freq=False)                              # (c) no population
        out = self.fun()
        self.assertEqual(out.total_matches, 3)
        self.assertEqual(out.population, None)
        self.world(rows=[("7", 5000, "G", "A", "0/0")], wgs=True, freq=low)   # (d)
        i = self.by_id(self.fun(), "rs9000001")
        self.assertEqual((i.genotype, i.call is not None), ("(G;G)", True))
        self.world(wgs=True, freq=low, callable=[("7", 1, 9999, "callable"),
                                                 ("8", 1, 9999, "callable"),
                                                 ("9", 1, 9999, "callable")])
        self.assertEqual(self.fun().total_matches, 3)

    def test_combined_notes_and_order(self):
        """Why: the note order is part of the contract (spec 'Note order')."""
        # WGS-like with a low-frequency ref + withheld B trait, via min_evidence='A'
        self.world(rows=[("9", 7000, "A", "T", "./.")], wgs=True,
                   freq=[("rs9000001", "EUR", "G;G", 0.001)])
        out = self.fun(min_evidence="A")
        self.assertEqual(out.notes[0], "population inferred as EUR (confidence "
                         + out.notes[0].split("confidence ")[1])
        self.assertEqual(out.notes[1:], [
            self.UND.format(n=2, parts="no_call: 1, implausible_reference: 1"),
            self.IMPLAUSIBLE.format(k=1, pop="EUR"),
            "1 more candidates graded below A were withheld; pass min_evidence='B' to "
            "include them"])
        self.assertInvariant(out, 3)
        # not_wgs + withheld note order
        self.world()
        out = self.fun(min_evidence="A")
        self.assertEqual(out.notes[1:], [
            self.UND.format(n=2, parts="not_wgs: 2"), self.NOT_WGS.format(k=2),
            "1 more candidates graded below A were withheld; pass min_evidence='B' to "
            "include them"])

    def test_undetermined_reasons_and_never_reference(self):
        """Why: every undetermined reason is counted in the fixed order, and rows that
        are not clean reference calls are never rescued by coverage or the WGS rule."""
        t4 = _entry(id="synthetic_four"); t4["snp"].update(rsid="rs9000004", chrom="10", pos=100)
        panel = _panel_obj([_entry(), _entry2(), _entry3(), t4])
        self.world(panel, wgs=True, rows=[
            ("7", 5000, "G", "A", "./."),               # no_call
            ("8", 6000, "T", "T,G", "0/2"),             # unexpected_allele (unsplit)
            ("9", 7000, "G", "T", "0/1"),               # ref_mismatch
            ("10", 100, "G", "A", "0/1"), ("10", 100, "G", "A", "1/1")])   # conflicting
        out = self.fun()
        self.assertEqual(out.insights, [])
        self.assertIn(self.UND.format(
            n=4, parts="no_call: 1, unexpected_allele: 1, ref_mismatch: 1, "
                       "conflicting_rows: 1"), out.notes)
        self.assertInvariant(out, 4)
        self.assertFalse(any("assume" in n for n in out.notes))
        # N reference / empty alt with coverage: still not returned, not confirmed
        self.world(_panel_obj([_entry(), _entry2()]), wgs=True,
                   callable=[("7", 1, 9999, "callable"), ("8", 1, 9999, "callable")],
                   rows=[("7", 5000, "N", "A", "0/1"), ("8", 6000, "T", "", "0/1")])
        out = self.fun()
        self.assertEqual(out.insights, [])
        self.assertIn(self.UND.format(n=2, parts="unexpected_allele: 2"), out.notes)

    def test_matching_real_row_has_no_assumption_caveat(self):
        self.world(rows=[G1], wgs=True)
        i = self.by_id(self.fun(), "rs9000001")
        self.assertEqual(i.caveats, ["effect is small"])
        self.assertIsNotNone(i.call)
        self.assertIn(self.ASSUMED_NOTE.format(n=2), self.fun().notes)


class LensOrderingTests(FunCase):
    def test_ancestry_caveats_and_ordering(self):
        """Why: out-of-ancestry traits are shown but sorted after in-ancestry ones, and
        the caveat says why; nothing is silently skipped."""
        self.world(rows=[G1, G2, G3])
        out = self.fun()
        ids = [i.id for i in out.insights]
        self.assertEqual(ids, ["rs9000001", "rs9000003", "rs9000002"])   # EAS-only B last
        self.assertIn("outside_established_ancestry", self.by_id(out, "rs9000002").caveats)
        self.assertNotIn("outside_established_ancestry", self.by_id(out, "rs9000001").caveats)
        self.world(rows=[G1, G2, G3], pop_freq=False)
        out = self.fun()
        self.assertEqual(out.total_matches, 3)
        for i in out.insights:
            self.assertIn("ancestry_unknown", i.caveats)
        self.assertEqual([i.id for i in out.insights], ["rs9000001", "rs9000003", "rs9000002"])

    def test_caveat_order(self):
        """Why: caveat order is part of the contract."""
        self.world(rows=[("8", 6000, "T", "C", "0/1", 4, 99)],
                   freq=[("rs9000002", "EUR", "C;T", 0.0)])
        i = self.by_id(self.fun(), "rs9000002")
        self.assertEqual(i.caveats, ["effect is small", "low_confidence_call",
                                     "outside_established_ancestry",
                                     "genotype_not_in_population_table"])

    def test_min_evidence_withholds_and_note(self):
        self.world(rows=[G1, G2, G3])
        out = self.fun(min_evidence="A")
        self.assertEqual((out.total_matches, out.withheld_below_evidence), (2, 1))
        self.assertIn("1 more candidates graded below A were withheld; pass "
                      "min_evidence='B' to include them", out.notes)
        self.assertInvariant(out, 3)
        out = self.fun(min_evidence="D")
        self.assertEqual(out.withheld_below_evidence, 0)
        # note is only for a page not already full
        out = self.fun(min_evidence="A", limit=2)
        self.assertFalse(any("withheld" in n for n in out.notes))

    def test_selection_scopes_withheld_ids_to_the_lens_in_file_order(self):
        from mcp_server import discovery
        from tests.test_traits_v2 import model_entry

        below = _entry2()
        first = model_entry(1, evidence=below["evidence"])
        outside = model_entry(2, evidence=below["evidence"])
        with with_panel(_panel_obj([_entry(), below], models=[first, outside])):
            selected = discovery._select_panel(
                trait_panel.load_panel(), "A", {first["id"], below["id"], _entry()["id"]})
        self.assertEqual(selected.withheld_ids, [below["id"], first["id"]])
        self.assertEqual([t["id"] for t in selected.traits], [_entry()["id"]])
        self.assertEqual(selected.models, [])

    def test_malformed_rows_and_withheld_models_do_not_change_page_order(self):
        from tests.test_traits_v2 import model_entry

        # A bad lookup width skips the entry before grading. Neither a skipped nor
        # a below-floor model can reserve sites or add missing-call notes.
        short, long = model_entry(1), model_entry(2)
        short["rule"]["rows"][0]["when"] = [0]
        long["rule"]["rows"][0]["when"] = [0, 0, 0]
        below = model_entry(3, evidence=_entry2()["evidence"])
        panel = _panel_obj([_entry(), _entry2()], models=[short, long, below, model_entry()])
        self.world(panel, rows=[G1, ("11", 50000, "G", "A", "1/1"),
                               ("11", 50050, "T", "C", "1/1")])
        first = self.fun(min_evidence="A", limit=1)
        self.assertEqual((first.total_matches, first.withheld_below_evidence), (2, 2))
        self.assertEqual(first.insights[0].id, "rs9000001")
        self.assertIn("2 panel entries were skipped as malformed (synthetic_model_1: "
                      "bad_rule.rows, synthetic_model_2: bad_rule.rows); the rest are shown",
                      first.notes)
        self.assertFalse(any("determined" in n for n in first.notes))
        second = run(discover(**next_args(first)))
        self.assertEqual(second.insights[0].id, "synthetic_model_0")
        self.assertEqual(second.insights[0].outcome, "You carry both.")
        self.assertEqual(second.notes, first.notes)
        self.assertIsNone(second.more_results)

    def test_paging_and_clamping(self):
        self.world(rows=[G1, G2, G3])
        full = [i.id for i in self.fun().insights]
        paged = []
        args = dict(lens="fun", limit=1)
        for _ in range(3):
            out = run(discover(**args))
            args = next_args(out) if out.more_results else {}
            self.assertEqual(out.total_matches, 3)
            paged += [i.id for i in out.insights]
        self.assertEqual(paged, full)
        self.assertIsNone(out.more_results)
        from mcp_server import discovery
        out = run(discovery.discover(lens="fun", limit=1, offset=10))
        self.assertEqual((out.insights, out.total_matches), ([], 3))
        self.assertFalse(any("no candidates" in n for n in out.notes))
        self.assertEqual(len(self.fun(limit=0).insights), 1)       # clamped up to 1
        self.assertEqual(len(self.fun(limit=999, offset=-5).insights), 3)

    def test_deterministic(self):
        self.world(rows=[G1, G2], wgs=True)
        self.assertEqual(self.fun().model_dump_json(), self.fun().model_dump_json())

    def test_count_invariant_with_skipped_and_empty_panel(self):
        bad = _entry2(); bad["snp"]["ref"] = "N"
        self.world(_panel_obj([_entry(), bad]), rows=[G1])
        out = self.fun()
        self.assertIn("1 panel entries were skipped as malformed (synthetic_refnotable: "
                      "bad_snp.ref); the rest are shown", out.notes)
        self.assertInvariant(out, 1)
        # every entry malformed: loads (not fatal), empty-result note explains it
        self.world(_panel_obj([bad]), rows=[G1])
        out = self.fun()
        self.assertEqual(out.insights, [])
        self.assertIn("no candidates for lens 'fun': the panel has no valid entries",
                      out.notes)


class LensDegradationTests(FunCase):
    def test_panel_fatal_degrades_with_note(self):
        """Why: a bad panel must not stop the server or the other lenses."""
        self.world(_panel_obj(schema_version=9), rows=[G1])
        out = self.fun()
        self.assertEqual((out.total_matches, out.insights), (0, []))
        self.assertEqual(out.notes[-1], "fun panel unavailable: unsupported schema_version "
                                        "(expected 2); the other lenses are unaffected")
        self.assertIsInstance(run(discover(lens="good_news")), DiscoverOut)
        self.assertGreater(run(discover(lens="good_news")).total_matches, 0)

    def test_genome_absent_is_error_out(self):
        self.world(rows=[G1])
        os.environ["GENOME_DB"] = os.path.join(self.paths["genome"] + ".missing")
        self.assertIsInstance(run(discover(lens="fun")), ErrorOut)

    def test_no_dpgq_measurements(self):
        """Why: genomes without dp/gq must still work, with null call fields."""
        self.world(rows=[G1], dpgq=False)
        i = self.by_id(self.fun(), "rs9000001")
        self.assertEqual((i.call.dp, i.call.gq, i.call.low_confidence), (None, None, False))


class ShippedLensTests(FunCase):
    def test_lactase_strand_and_direction_guard(self):
        """Why: the shipped lactase entry uses plus-strand G>A while the literature names
        the opposite strand; an inverted entry would tell lactase-persistent users the
        opposite. Expectations are hard-coded, not read from the panel file."""
        trait_panel._PANEL_CACHE = None
        real = next((m for m in trait_panel.load_panel().models
                     if m["id"] == "lactase_persistence"), None)
        trait_panel._PANEL_CACHE = None
        self.assertIsNotNone(real, "lactase_persistence must be a shipped model")
        site = next(s for s in real["sites"] if s["rsid"] == "rs4988235")
        self.assertEqual((site["chrom"], site["pos"], site["ref"], site["alt"]),
                         ("2", 136608646, "G", "A"))
        panel = _panel_obj([], models=[{k: v for k, v in real.items() if k != "file_index"}])
        for gt, persistent in [(None, False), ("0/1", True), ("1/1", True)]:
            self.world(panel, rows=[("2", 136608646, "G", "A", gt)] if gt else [], wgs=True)
            i = next(i for i in self.fun().insights if i.id == "lactase_persistence")
            text = f"{i.title} {i.outcome}".lower()
            if persistent:
                self.assertIn("persistent", text.replace("non-persistent", ""))
                self.assertNotIn("non-persistent", text)
            else:
                self.assertIn("non-persistent", text)

    def test_shipped_panel_limit_25_is_not_error_out(self):
        """Why: 21 long insights must fit the response cap at the maximum page size."""
        trait_panel._PANEL_CACHE = None
        shipped = trait_panel.load_panel()
        trait_panel._PANEL_CACHE = None
        self.world(_panel_obj(
            copy.deepcopy([{k: v for k, v in t.items() if k != "file_index"}
                           for t in shipped.traits]),
            models=copy.deepcopy([{k: v for k, v in m.items() if k != "file_index"}
                                  for m in shipped.models])), wgs=True)
        out = self.fun(limit=25)
        self.assertFalse(out.truncated)
        self.assertEqual(out.total_matches + out.withheld_below_evidence
                         + sum(int(n.split(" ", 1)[0]) for n in out.notes
                               if "could not be determined" in n),
                         len(shipped.traits) + len(shipped.models))


class DocstringTests(unittest.TestCase):
    def test_description_mentions_fun_and_stays_short(self):
        tool = next(t for t in run(mcp.list_tools()) if t.name == "discover")
        d = " ".join(tool.description.split())
        self.assertIn("fun (curated checkable traits", d)
        # The old pin, "except lens 'fun'", stated a rule that is now FALSE: CPIC
        # pharmacogenomics, GWAS statements and ClinVar are claim-level too, so `fun` is
        # no longer the one exception to "the grade is a proxy". The same rule is pinned
        # by its replacement, the three `evidence.basis` prefixes, each of which must
        # appear so a caller can tell the three kinds of grade apart (claim-evidence §3).
        for prefix in ("claim-level:", "paper-type proxy:", "score-level:"):
            self.assertIn(prefix, d)
        self.assertLess(len(d), 2000)


if __name__ == "__main__":
    unittest.main()
