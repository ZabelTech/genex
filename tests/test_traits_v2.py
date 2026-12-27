"""Tests for multi-site models in the traits panel and the `fun` lens (traits-v2 spec).

Group A is an oracle: genomes are built from the independently verified file
`specs/traits-v2/panel.verified.json`, never from the shipped panel, then run through the
real `discover(lens='fun')` against the real shipped `mcp_server/traits_panel.json`.
Fixture helpers come from tests/test_fun_traits.py (same cross-module style as the rest).
"""

from __future__ import annotations

import asyncio
import copy
import itertools
import json
import os
import sqlite3
import unittest
from unittest import mock

try:
    import test_fun_traits as tf
except ImportError:
    from tests import test_fun_traits as tf

from mcp_server import genome_context, trait_panel
from mcp_server import config, discovery
from mcp_server.schemas import DiscoverOut
from mcp_server.tools import discover
from tests import stamp_coverage

ROOT = tf.ROOT
VERIFIED = os.path.join(ROOT, "specs", "traits-v2", "panel.verified.json")
with open(tf.SHIPPED, encoding="utf-8") as _fh:
    SHIP = json.load(_fh)                         # the shipped file, parsed once, never edited
SHIP_MODELS = {m["id"]: m for m in SHIP["models"]}
# original-feel O10 (owner, 2026-12-14): the sentence says how the result was obtained
# and no longer tells the person what not to do with it.
NOT_A_BLOOD_TEST = "This is predicted from DNA, not measured."
NO_INDEL = "Not determined: this upload does not show small-insertion/deletion calls."

# verified-file id -> shipped id (fixed here, the shipped panel is not consulted)
ID_MAP = {"abo_blood_group": "abo_blood_group", "red_hair_mc1r": "red_hair_mc1r",
          "lactase_persistence_multi": "lactase_persistence",
          "bitter_taste_tas2r38_diplotype": "bitter_taste_ptc",
          "secretor_status_fut2_multi": "secretor_status_fut2"}

# The nine reason texts and their order, transcribed from the spec ("Insight fields" and
# "Ordering, counts, notes"); deliberately not read from the code under test.
REASON_TEXT = {
    "no_call": "a site has a missing or incomplete genotype call",
    "unexpected_allele": ("a site has an unexpected allele or a row that does not exactly "
                          "match the expected variant"),
    "conflicting_rows": "a site has conflicting rows",
    "ref_mismatch": "the reference base in this genome disagrees with the panel",
    "no_coverage": "the coverage track does not confirm a site",
    "not_wgs": ("this upload does not look like a whole genome, so a missing variant row "
                "cannot be read as reference"),
    "implausible_reference": ("a site has no variant row but the reference genotype is rare "
                              "in this ancestry, so a missed call is more likely"),
    "no_indel_evidence": "this upload does not show small-insertion/deletion calls",
    "all_sites_assumed": ("no site is called or confirmed by a coverage track, so a coverage "
                          "gap is more likely than a true all-reference result"),
}
REASON_ORDER = ("no_call", "unexpected_allele", "ref_mismatch", "conflicting_rows",
                "no_coverage", "not_wgs", "implausible_reference", "no_indel_evidence",
                "all_sites_assumed")
# D13: the gated ABO pattern (B-like markers in African or unknown ancestry) has its own
# outcome; pinned here as text, the verified file does not carry it.
D13_LABEL = "Blood group B or A, not predictable"
D13_SENTENCE = ("The B markers here usually mean group B, but in people with African ancestry "
                "this same pattern often comes from a B-like O version beside a group A copy, "
                "so no group is predicted; only a blood test can tell.")

# hard-coded ABO coordinates (chr 9, GRCh37), independent of the shipped file
ABO_F = ("9", 136132908, "T", "TC")       # rs8176719
ABO_B = ("9", 136131322, "G", "T")        # rs8176746
ABO_B2 = ("9", 136131315, "C", "G")       # rs8176747
ABO_O2 = ("9", 136131316, "C", "T")       # rs41302905
ABO_SITES = (ABO_F, ABO_B, ABO_B2, ABO_O2)
TAS_P49 = ("7", 141673345, "C", "G")      # rs713598
TAS_ALA = ("7", 141672705, "G", "A")      # rs1726866
TAS_VAL = ("7", 141672604, "T", "C")      # rs10246939


def row(site, gt):
    return (*site, gt)


def shipped_rows(mid, copies):
    """Genome rows for a shipped model: rsid -> alt copies (1 -> 0/1, 2 -> 1/1, 0 -> none)."""
    sites = {s["rsid"]: s for s in SHIP_MODELS[mid]["sites"]}
    return [(s["chrom"], s["pos"], s["ref"], s["alt"], "0/1" if n == 1 else "1/1")
            for r, n in copies.items() if n for s in [sites[r]]]


class ModelCase(tf.FunCase):
    """World with the real shipped panel on a WGS-like genome; rows are swapped per case."""

    prefix = False

    def fun(self, **kw):
        """As FunCase.fun, but a call that never resolves fails instead of hanging."""
        kw.setdefault("limit", 25)
        out = tf.run(asyncio.wait_for(discover(lens="fun", **kw), 60))
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def setup_world(self, panel=None, *, wgs=True, indel=True, freq=None, rows=(),
                    pop_freq=None, prefix=False):
        self.world(SHIP if panel is None else panel, rows=rows, wgs=wgs, freq=freq,
                   pop_freq=bool(freq) if pop_freq is None else pop_freq)
        p = mock.patch.object(genome_context, "INDEL_EVIDENCE_MIN", 1)
        p.start()
        self.addCleanup(p.stop)
        if indel:
            g = sqlite3.connect(self.paths["genome"])
            g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES ('5',100,'rsINDEL','A','AT',60,'PASS','0/1',40,99)")
            g.commit(); g.close()
        self.prefix = prefix
        if prefix:      # the production format: chr-prefixed contigs
            g = sqlite3.connect(self.paths["genome"])
            g.execute("UPDATE variants SET chrom='chr'||chrom")
            g.commit(); g.close()

    def set_rows(self, rows, callable=None, source="provided"):
        g = sqlite3.connect(self.paths["genome"])
        g.execute("DELETE FROM variants WHERE rsid='rsGENOME'")
        for chrom, pos, ref, alt, gt, *rest in rows:
            dp, gq = (rest + [40, 99])[:2] if rest else (40, 99)
            g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES (?,?,'rsGENOME',?,?,60,'PASS',?,?,?)",
                      (("chr" if self.prefix else "") + chrom, pos, ref, alt, gt, dp, gq))
        g.execute("DROP TABLE IF EXISTS callable_regions")
        g.execute("DROP TABLE IF EXISTS callable_regions_meta")
        if callable is not None:
            g.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER,"
                      " status TEXT, mean_dp REAL)")
            g.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)",
                          [(("chr" if self.prefix else "") + c, a, b, st)
                           for c, a, b, st in callable])
            stamp_coverage(g, source)
        g.commit(); g.close()

    def one(self, mid, rows=(), pop="EUR", callable=None, infer=False, source="provided", **kw):
        """Set the genome rows, run the lens, return the insight with id `mid`."""
        self.set_rows(rows, callable, source)
        out = self.fun(population=pop, **kw) if pop else self.fun(**kw)
        if pop is None and not infer:
            self.assertIsNone(out.population, "population must be unresolved here")
        self.out = out
        return next(i for i in out.insights if i.id == mid)

    def assertNotDetermined(self, ins, reason):
        self.assertEqual(ins.title.rsplit(": ", 1)[1], "not determined", ins.title)
        self.assertEqual(ins.outcome,
                         f"Not determined: {REASON_TEXT[reason]}.")
        self.assertIn(f"not_determined_{reason}", ins.caveats)


def cover(*sites):
    return [(s[0], s[1], s[1], "callable") for s in sites]


# ─── A. oracle from the verified file ────────────────────────────────────────
class OracleTests(ModelCase):
    POPS = ("EUR", "EAS", "AMR", "SAS", "AFR", None)

    def test_every_verified_table_row_and_placement(self):
        """Why: the shipped coordinates, alleles, counters and rule tables must reproduce
        every row of the independently verified tables; a wrong site or counter in the
        panel makes a person's blood group, hair colour or lactose answer wrong. Genomes
        are built from the verified file alone."""
        self.assertTrue(os.path.isfile(VERIFIED), "panel.verified.json is missing")
        with open(VERIFIED, encoding="utf-8") as fh:
            verified = json.load(fh)
        self.setup_world()
        table_rows = placements = 0
        for item in verified["entries"]:
            if item["kind"] != "model":
                continue
            v, mid = item["entry"], ID_MAP[item["id"]]
            rule, sites = v["rule"], {s["rsid"]: s for s in v["sites"]}

            def srows(copies, sites=sites):
                return [(s["chrom"], s["pos"], s["ref"], s["alt"],
                         "0/1" if copies[r] == 1 else "1/1")
                        for r, s in sites.items() if copies.get(r)]

            def check(copies, key, pops=("EUR",), cov=None, row=None):
                for pop in pops:
                    ins = self.one(mid, srows(copies), pop=pop, callable=cov)
                    want = row.get("outcome_if_ancestry", {}).get(
                        pop or "unknown", key) if row else key
                    gated = bool(row) and want != row["outcome"]
                    o = ({"label": D13_LABEL, "sentence": D13_SENTENCE} if gated
                         else v["outcomes"][want])
                    with self.subTest(model=mid, key=want, pop=pop, copies=copies):
                        self.assertEqual(ins.outcome, o["sentence"])
                        self.assertIn(o["label"], ins.title)
            if rule["type"] == "count_table":
                for r in rule["table"]:
                    copies = {a["rsid"]: (r[k] if a["counts"] == "alt" else 2 - r[k])
                              for k, a in rule["input_alleles"].items()}
                    gated = "outcome_if_ancestry" in r
                    cov = (cover(*[(s["chrom"], s["pos"]) for s in v["sites"]])
                           if not any(copies.values()) else None)
                    check(copies, r["outcome"], self.POPS if gated else ("EUR",), cov, r)
                    table_rows += 1
            else:
                rsids = [t["rsid"] for t in rule["input_alleles"][
                    "R" if "R" in rule["input_alleles"] else "n"]["sum_of"]]
                outs = {str(r[next(k for k in r if k in ("R", "n"))]): r["outcome"]
                        for r in rule["table"]}
                table_rows += len(rule["table"])
                place = [({}, outs["0"])]
                place += [({r: 1}, outs["1"]) for r in rsids]
                place += [({r: 2}, outs[">=2"]) for r in rsids]
                place += [({a: 1, b: 1}, outs[">=2"]) for a, b in itertools.combinations(rsids, 2)]
                if mid == "red_hair_mc1r":
                    place.append(({rsids[0]: 2, rsids[1]: 1}, outs[">=2"]))
                for copies, key in place:
                    check(copies, key)
                    placements += 1
        self.assertEqual(table_rows, 27 + 3 + 3 + 27 + 9)
        self.assertEqual(placements, 29 + 21)


# ─── B. reference-allele traps ───────────────────────────────────────────────
class ReferenceTrapTests(ModelCase):
    def test_abo_missing_rows_are_o_only_on_wgs_with_indels(self):
        """Why: the GRCh37 reference carries the O allele, so a genome with no ABO rows
        is O/O only if the upload really covers the sites; elsewhere it must not say O."""
        self.setup_world()
        i = self.one("abo_blood_group")
        self.assertIn("Blood group O (predicted)", i.title)
        self.assertIn("assumed_reference_no_coverage_track", i.caveats)
        self.assertIn("assumed_reference_sites: rs8176719, rs8176746, rs8176747, rs41302905",
                      i.caveats)
        self.assertTrue(i.outcome.endswith(NOT_A_BLOOD_TEST))
        self.assertIn("Blood group A (predicted)", self.one("abo_blood_group", [row(ABO_F, "0/1")]).title)

    def test_estimated_depth_is_an_assumption_for_models_too(self):
        """Why: an upload without a coverage file carries an estimated track. It permits the
        same assumption as no track and must be named; a site in one of its gaps is unread."""
        self.setup_world()
        sites = cover(ABO_F, ABO_B, ABO_B2, ABO_O2)
        i = self.one("abo_blood_group", callable=sites, source="estimated")
        self.assertIn("Blood group O (predicted)", i.title)
        self.assertIn("assumed_reference_estimated_coverage", i.caveats)
        self.assertNotIn("confirmed_reference_by_coverage", i.caveats)
        i = self.one("abo_blood_group", callable=sites[1:], source="estimated")
        self.assertNotDetermined(i, "no_coverage")
        taste = cover(TAS_P49, TAS_ALA, TAS_VAL)
        self.assertNotDetermined(self.one("bitter_taste_ptc", callable=taste, source="estimated"),
                                 "all_sites_assumed")

    def test_abo_non_wgs_is_never_o(self):
        """Why: without a whole genome a missing row means nothing; the indel gate ends
        evaluation before any site is read, whatever the indel count."""
        self.setup_world(wgs=False)
        i = self.one("abo_blood_group")
        self.assertNotDetermined(i, "no_indel_evidence")
        self.assertEqual(i.outcome, NO_INDEL)
        self.assertNotIn("Blood group", i.title)

    def test_not_wgs_reason_on_models_without_indel_sites(self):
        """Why: a missing row on a non-WGS upload is an unread site, not reference."""
        self.setup_world(wgs=False)
        i = self.one("secretor_status_fut2")
        self.assertNotDetermined(i, "not_wgs")
        i = self.one("red_hair_mc1r")
        self.assertNotDetermined(i, "not_wgs")

    def test_tas2r38_counts_the_reference_allele(self):
        """Why: ala262 is the REFERENCE allele at rs1726866; counting alt would turn
        PAV/PAV tasters into non-tasters."""
        self.setup_world()
        both = [row(TAS_P49, "1/1"), row(TAS_VAL, "1/1")]
        self.assertIn("Probably a strong taster", self.one("bitter_taste_ptc", both).title)
        self.assertIn("Probably a non-taster",
                      self.one("bitter_taste_ptc", [row(TAS_ALA, "1/1")]).title)
        self.assertNotDetermined(self.one("bitter_taste_ptc"), "all_sites_assumed")
        i = self.one("bitter_taste_ptc", callable=cover(TAS_P49, TAS_ALA, TAS_VAL))
        self.assertIn("Probably in between", i.title)
        self.assertIn("confirmed_reference_by_coverage", i.caveats)

    def test_tas2r38_joint_guard_cannot_be_bypassed(self):
        """Why: 'called or confirmed' is the guard; one broken site next to assumed sites
        must not let an all-reference answer rest on missing rows alone."""
        self.setup_world()
        third = {"no_call": [row(TAS_VAL, "./.")],
                 "unexpected": [(*TAS_VAL[:2], "T", "G", "0/1")]}
        for name, rows in third.items():
            with self.subTest(third=name):
                self.assertNotDetermined(self.one("bitter_taste_ptc", rows), "all_sites_assumed")
                i = self.one("bitter_taste_ptc", rows, callable=cover(TAS_P49, TAS_ALA))
                self.assertIn("Probably in between", i.title)
                self.assertIn("confirmed_reference_by_coverage", i.caveats)
                self.assertIn("unread_sites_do_not_change_outcome: rs10246939", i.caveats)

    def test_tas2r38_implausible_third_site_keeps_the_guard(self):
        """Why: an implausible-reference site is unread; the other two merely assumed
        sites must still trip the guard."""
        self.setup_world(freq=[("rs10246939", "EUR", "T;T", 0.001)])
        i = self.one("bitter_taste_ptc")
        self.assertNotDetermined(i, "all_sites_assumed")

    def test_photic_sneeze_assumed_on_wgs_absent_otherwise(self):
        """Why: a single-SNP trait keeps the first-round rule: reference is assumed only
        on a whole genome and is flagged."""
        self.setup_world()
        i = self.one("rs10427255")
        self.assertIn("more likely", i.title)
        self.assertIn("assumed_reference_no_coverage_track", i.caveats)
        self.setup_world(wgs=False)
        self.set_rows([])
        out = self.fun(population="EUR")
        self.assertNotIn("rs10427255", [i.id for i in out.insights])
        self.assertTrue(any("could not be determined" in n for n in out.notes))


# ─── C. the six ABO conditions ───────────────────────────────────────────────
class AboConditionTests(ModelCase):
    def test_split_sibling_at_a_model_site_requires_a_compatible_call(self):
        self.setup_world()
        observed = row(ABO_B, "0/1")
        covered = cover(*ABO_SITES)
        other = [row(ABO_F, "0/1"), row(ABO_B2, "0/1")]
        expected = self.one("abo_blood_group", other + [observed], callable=covered)
        self.assertIn("Blood group B", expected.title)
        for alt, gt, reason in [("A", "0/0", None), ("T", "1|0", None),
                                (".", "0/0", None), ("<NON_REF>", "0/0", None),
                                ("T", "0/0", "conflicting_rows"),
                                ("T", "1/1", "conflicting_rows"),
                                ("A", "0/1", "unexpected_allele")]:
            sibling = ("9", ABO_B[1], "G", alt, gt)
            for order in itertools.permutations([observed, sibling]):
                with self.subTest(order=order):
                    result = self.one("abo_blood_group", other + list(order), callable=covered)
                    if reason:
                        self.assertNotDetermined(result, reason)
                    else:
                        self.assertEqual(result.title, expected.title)
        for extra in [("9", ABO_B[1], "G", "A", "0/0"),
                      ("9", ABO_B[1], "G", "GA", "0/0")]:
            result = self.one("abo_blood_group", other + [extra], callable=covered)
            self.assertNotDetermined(result, "unexpected_allele")
        conflict = ("Chr9", ABO_B[1], "g", "t", "0/0")
        result = self.one("abo_blood_group", other + [observed, conflict], callable=covered)
        self.assertNotDetermined(result, "conflicting_rows")

    def test_1_exact_insertion_row_only(self):
        """Why (J1.1): only the exact T>TC row is the insertion; any other ALT at the
        site (longer, deletion, other base, spanning) must not be read as a genotype."""
        self.setup_world()
        self.assertIn("Blood group A", self.one("abo_blood_group", [row(ABO_F, "0/1")]).title)
        for ref, alt in (("T", "TCC"), ("TC", "T"), ("T", "TA"), ("T", "*")):
            with self.subTest(alt=alt):
                i = self.one("abo_blood_group", [(*ABO_F[:2], ref, alt, "0/1")])
                self.assertNotDetermined(i, "unexpected_allele")

    def test_2_indel_evidence_gate(self):
        """Why (J1.2): an SNV-only or non-WGS upload cannot show an insertion, so its
        missing ABO row says nothing; the default threshold is pinned."""
        self.assertEqual(genome_context.INDEL_EVIDENCE_MIN, 10_000)
        self.setup_world(indel=False)
        for rows in ([], [row(ABO_B, "0/1")]):
            i = self.one("abo_blood_group", rows)
            self.assertNotDetermined(i, "no_indel_evidence")
            self.assertEqual(i.outcome, NO_INDEL)
        self.setup_world(wgs=False)
        self.assertNotDetermined(self.one("abo_blood_group", [row(ABO_F, "0/1")]),
                                 "no_indel_evidence")

    def test_3_ancestry_gate(self):
        """Why (J1.3): the B-looking pattern is ambiguous in African-ancestry genomes;
        it must read 'not predictable' for AFR and unknown, and nothing else changes."""
        self.setup_world()
        b = [row(ABO_F, "0/1"), row(ABO_B, "0/1"), row(ABO_B2, "0/1")]
        for pop in ("EUR", "EAS"):
            self.assertIn("Blood group B", self.one("abo_blood_group", b, pop=pop).title)
        for pop in ("AFR", None):
            i = self.one("abo_blood_group", b, pop=pop)
            self.assertEqual(i.outcome, D13_SENTENCE)
            self.assertIn(D13_LABEL, i.title)
            self.assertIn("indeterminate_result", i.caveats)
        for pop in ("AMR", "SAS"):
            i = self.one("abo_blood_group", b, pop=pop)
            self.assertIn("Blood group B", i.title)
            self.assertIn("outside_established_ancestry", i.caveats)
        ab = [row(ABO_F, "1/1"), row(ABO_B, "0/1"), row(ABO_B2, "0/1")]
        self.assertIn("Blood group AB", self.one("abo_blood_group", ab, pop="AFR").title)

    def test_4_overlapping_or_broken_rows_never_give_a_group(self):
        """Why (J1.4): an overlapping non-exact row, a no-call, conflicting rows or a
        wrong reference base at an ABO site must never end in a default O."""
        self.setup_world()
        cases = {"MNV over b2/o2": [("9", 136131315, "CC", "GT", "0/1")],
                 "deletion spanning b": [("9", 136131320, "GTAG", "G", "0/1")],
                 "ref mismatch": [("9", 136131315, "A", "G", "0/1")],
                 "conflicting": [row(ABO_B, "0/1"), row(ABO_B, "1/1")]}
        for site in ABO_SITES:
            cases[f"unexpected alt {site[1]}"] = [(*site[:2], site[2], "A" if site[3] != "A" else "C", "0/1")]
            cases[f"no-call {site[1]}"] = [row(site, "./.")]
        for name, rows in cases.items():
            with self.subTest(case=name):
                i = self.one("abo_blood_group", rows)
                self.assertIn("not determined", i.title)
                self.assertNotIn("Blood group", i.title)
                self.assertNotIn(" O ", i.outcome)
        i = self.one("abo_blood_group", [row(ABO_B, "0/1"), row(ABO_B, "1/1")])
        self.assertNotDetermined(i, "conflicting_rows")

    def test_5_sentence_label_and_assumed_caveat(self):
        """Why (J1.5): the whole sentence, with its not-a-blood-test line, is shown and
        the assumed-reference caveat accompanies results resting on missing rows."""
        with open(VERIFIED, encoding="utf-8") as fh:
            ver = next(e["entry"] for e in json.load(fh)["entries"] if e["id"] == "abo_blood_group")
        self.setup_world()
        i = self.one("abo_blood_group", [row(ABO_F, "0/1")])
        self.assertEqual(i.outcome, ver["outcomes"]["A"]["sentence"])
        self.assertTrue(i.outcome.endswith(NOT_A_BLOOD_TEST))
        self.assertTrue(i.title.endswith("Blood group A (predicted)"))
        self.assertIn("assumed_reference_no_coverage_track", i.caveats)
        full = [row(ABO_F, "0/1"), (*ABO_B[:2], "G", "T", "0/0"), row((*ABO_B2[:3], "G"), "0/0"),
                (*ABO_O2[:2], "C", "T", "0/0")]
        i = self.one("abo_blood_group", full)
        self.assertNotIn("assumed_reference_no_coverage_track", i.caveats)
        self.assertNotIn("assumed_reference_sites", " ".join(i.caveats))

    def test_6_unequal_b_markers(self):
        """Why (J1.6): b and b2 are one allele; unequal copies mean the data is not
        what the table assumes and must be 'not predictable'."""
        self.setup_world()
        for rows in ([row(ABO_B, "0/1")], [row(ABO_B2, "0/1")]):
            i = self.one("abo_blood_group", rows)
            self.assertEqual(i.outcome, SHIP_MODELS["abo_blood_group"]["outcomes"]["indeterminate"]["sentence"])
            self.assertIn("indeterminate_result", i.caveats)

    def test_81_tuples_against_the_verified_table(self):
        """Why: the table has 27 rows; the other 54 tuples must fall to 'indeterminate'
        and every unequal-B tuple must be indeterminate, so no pre-check is lost when the
        prose pre-checks became a default."""
        with open(VERIFIED, encoding="utf-8") as fh:
            ver = next(e["entry"] for e in json.load(fh)["entries"] if e["id"] == "abo_blood_group")
        keys = list(ver["rule"]["input_alleles"])
        table = {tuple(r[k] for k in keys): r for r in ver["rule"]["table"]}
        self.assertEqual(len(table), 27)
        model = SHIP_MODELS["abo_blood_group"]
        for pop in (None, "EUR", "AFR", "EAS"):
            for t in itertools.product(range(3), repeat=4):
                got = discovery._apply_rule(model, dict(zip("f b b2 o2".split(), t)), pop)
                r = table.get(t)
                want = (r.get("outcome_if_ancestry", {}).get(pop or "unknown", r["outcome"])
                        if r else "indeterminate")
                if r and want != r["outcome"]:      # D13: the gated pattern's own outcome
                    want = "indeterminate_b_or_a"
                with self.subTest(t=t, pop=pop):
                    self.assertEqual(got, want)
                    if t[1] != t[2]:
                        self.assertEqual(got, "indeterminate")

    def test_indel_row_classification_table(self):
        """Why: each row of the spec's classification table decides whether a site is
        read; one case per row, including the reference-only placeholder."""
        site = {"pos": 100, "ref": "T", "alt": "TC"}
        cases = [("T", "TC", 100, "match"), ("T", ".", 100, "match"), ("T", "<NON_REF>", 100, "match"),
                 ("T", "A,TC", 100, "unexpected_allele"), ("T", "TCC", 100, "unexpected_allele"),
                 ("T", "*", 100, "unexpected_allele"), ("TC", "T", 100, "unexpected_allele"),
                 ("G", "A", 100, "ref_mismatch"), ("GT", "G", 99, "unexpected_allele"),
                 ("TT", "GG", 100, "unexpected_allele")]
        for ref, alt, pos, want in cases:
            with self.subTest(ref=ref, alt=alt):
                self.assertEqual(discovery._classify_model_row(
                    {"pos": pos, "ref": ref, "alt": alt}, site), want)


# ─── D. no-call policy and other gates ───────────────────────────────────────
class PolicyTests(ModelCase):
    LAC = {"main": "rs4988235", "other": "rs41380347"}

    def lrows(self, **copies):
        return shipped_rows("lactase_persistence", copies)

    def test_monotone_forced_and_unforced_for_both_unread_kinds(self):
        """Why: a site we cannot read must not veto an outcome that no completion could
        change (forced), and must veto one it could (unforced); both unread kinds
        (no-call and unexpected allele) behave the same, so a model-wide veto fails."""
        self.setup_world()
        lac = {s["rsid"]: s for s in SHIP_MODELS["lactase_persistence"]["sites"]}
        mc = {s["rsid"]: s for s in SHIP_MODELS["red_hair_mc1r"]["sites"]}

        def bad(site, kind):
            return ((site["chrom"], site["pos"], site["ref"], site["alt"], "./.") if kind == "nocall"
                    else (site["chrom"], site["pos"], site["ref"], "T" if site["alt"] != "T" else "A", "0/1"))
        for kind in ("nocall", "unexpected"):
            with self.subTest(kind=kind):
                unread = bad(lac["rs4988235"], kind)
                i = self.one("lactase_persistence", self.lrows(rs41380347=2) + [unread])
                self.assertEqual(i.outcome, SHIP_MODELS["lactase_persistence"]["outcomes"]
                                 ["persistent"]["sentence"])
                self.assertIn("unread_sites_do_not_change_outcome: rs4988235", i.caveats)
                i = self.one("lactase_persistence", [unread])
                self.assertNotDetermined(i, "no_call" if kind == "nocall" else "unexpected_allele")
                unread = bad(mc["rs1805009"], kind)
                two = shipped_rows("red_hair_mc1r", {"rs1805006": 1, "rs1805007": 1}) + [unread]
                i = self.one("red_hair_mc1r", two)
                self.assertNotIn("not determined", i.title)
                self.assertIn("unread_sites_do_not_change_outcome: rs1805009", i.caveats)
                one = shipped_rows("red_hair_mc1r", {"rs1805006": 1}) + [unread]
                self.assertIn("not determined", self.one("red_hair_mc1r", one).title)

    def test_forced_outcomes_have_the_expected_sentence(self):
        """Why: pins which outcome stands when forced (persistent / two_R), not just that
        something stands."""
        self.setup_world()
        nc = [("2", 136608646, "G", "A", "./.")]
        i = self.one("lactase_persistence", self.lrows(rs41380347=1) + nc)
        self.assertEqual(i.outcome, SHIP_MODELS["lactase_persistence"]["outcomes"]["persistent"]["sentence"])
        i = self.one("lactase_persistence", nc)
        self.assertNotDetermined(i, "no_call")

    def test_fut2_null_homozygote_with_unread_weak_is_not_determined(self):
        """Why: a non-secretor call needs the second FUT2 site; a no-call there can turn
        it into 'unclear' (spec D6)."""
        self.setup_world()
        rows = shipped_rows("secretor_status_fut2", {"rs601338": 2}) + [("19", 49206631, "A", "T", "./.")]
        self.assertNotDetermined(self.one("secretor_status_fut2", rows), "no_call")

    def test_abo_and_fut2_never_force_a_determinate_outcome_with_an_unread_site(self):
        """Why (D1.4): enumerate every unread subset and every completion of the read
        sites; an unreadable ABO or FUT2 site may never produce a blood group or secretor
        answer, for EUR, AFR and unknown ancestry. A no-call never defaults to O."""
        for mid in ("abo_blood_group", "secretor_status_fut2"):
            model = SHIP_MODELS[mid]
            rsids = [s["rsid"] for s in model["sites"]]
            for pop in ("EUR", "AFR", None):
                for n in range(1, len(rsids) + 1):
                    for unread in itertools.combinations(rsids, n):
                        known = [r for r in rsids if r not in unread]
                        for vals in itertools.product(range(3), repeat=len(known)):
                            key = discovery._resolve_unread(model, dict(zip(known, vals)),
                                                        list(unread), pop)
                            with self.subTest(mid=mid, pop=pop, unread=unread, vals=vals):
                                if key is not None:
                                    self.assertTrue(model["outcomes"][key].get("indeterminate"))

    def test_tas2r38_forced_cases(self):
        """Why: the one model where an unread site can still be forced (by enumeration of
        the verified table); the caveat must name the unread site and the two read sites
        must be reference, called or confirmed."""
        self.setup_world()
        ref_p49, ref_ala = row(TAS_P49, "0/0"), row(TAS_ALA, "0/0")
        for rows, cov in (([ref_p49, ref_ala, row(TAS_VAL, "./.")], None),
                          ([row(TAS_VAL, "./.")], cover(TAS_P49, TAS_ALA))):
            i = self.one("bitter_taste_ptc", rows, callable=cov)
            self.assertIn("Probably in between", i.title)
            self.assertIn("unread_sites_do_not_change_outcome: rs10246939", i.caveats)
        i = self.one("bitter_taste_ptc", [row(TAS_P49, "./."), row(TAS_ALA, "0/0"), row(TAS_VAL, "0/0")])
        self.assertIn("Probably in between", i.title)
        self.assertIn("unread_sites_do_not_change_outcome: rs713598", i.caveats)
        i = self.one("bitter_taste_ptc", [row(TAS_P49, "./."), row(TAS_ALA, "1/1"), row(TAS_VAL, "0/1")])
        self.assertIn("Rare TAS2R38 combination", i.title)
        self.assertIn("indeterminate_result", i.caveats)
        self.assertIn("unread_sites_do_not_change_outcome: rs713598", i.caveats)

    def test_envelope_parts_per_result_kind(self):
        """Why: a non-determination makes no prediction, so it carries no call, no
        assumed/ancestry caveats and nothing to drill into; an indeterminate outcome keeps
        its call and assumed caveats and is counted by the assumed-reference note."""
        self.setup_world()
        nd = self.one("bitter_taste_ptc")
        self.assertIsNone(nd.call)
        self.assertEqual(nd.next, [])
        self.assertIsNone(nd.self_check)
        for c in nd.caveats:
            self.assertFalse(c.startswith(("assumed_", "confirmed_", "unread_", "low_conf",
                                           "ancestry_", "outside_")), c)
        ind = self.one("abo_blood_group", [row(ABO_B, "0/1"), (*ABO_B2[:2], "C", "G", "0/0")], pop=None)
        self.assertIn("indeterminate_result", ind.caveats)
        self.assertIsNotNone(ind.call)
        self.assertIsNone(ind.self_check)
        self.assertIn("assumed_reference_no_coverage_track", ind.caveats)
        self.assertIn("ancestry_unknown", ind.caveats)
        n_assumed = sum("assumed_reference_no_coverage_track" in i.caveats
                        and not i.outcome.startswith("Not determined") for i in self.out.insights)
        self.assertIn(f"{n_assumed} result(s) assume a homozygous-reference genotype because "
                      "the genome has no variant at the site and no coverage track to "
                      "confirm it (caveat assumed_reference_no_coverage_track)", self.out.notes)

    def test_non_wgs_never_assumed_for_any_model(self):
        """Why: a non-whole-genome upload must never produce an assumed-reference model
        result, however many sites are missing."""
        self.setup_world(wgs=False)
        self.set_rows([row(ABO_F, "0/1")])
        out = self.fun(population="EUR")
        for i in out.insights:
            self.assertNotIn("assumed_reference_no_coverage_track", i.caveats, i.id)

    def test_callable_track_decides_for_models(self):
        """Why: with a coverage track a missing row is confirmed reference or no
        coverage, never assumed (same as traits)."""
        self.setup_world()
        sites = [(s["chrom"], s["pos"]) for s in SHIP_MODELS["secretor_status_fut2"]["sites"]]
        i = self.one("secretor_status_fut2", callable=cover(*sites))
        self.assertIn("confirmed_reference_by_coverage", i.caveats)
        self.assertNotIn("assumed_reference_no_coverage_track", i.caveats)
        i = self.one("secretor_status_fut2", callable=[("19", 1, 2, "callable")])
        self.assertNotDetermined(i, "no_coverage")

    def test_implausible_reference_per_site(self):
        """Why: a rare ref;ref genotype at a missing row is more likely a missed call."""
        self.setup_world(freq=[("rs601338", "EUR", "G;G", 0.001)])
        self.assertNotDetermined(self.one("secretor_status_fut2"), "implausible_reference")


# ─── E. loader ───────────────────────────────────────────────────────────────
def model_entry(i=0, **ov):
    """A small valid synthetic model: 2 SNV sites on chr 11, lookup rule, three outcomes."""
    a, b = f"rs91{i:02d}01", f"rs91{i:02d}02"
    e = {"id": f"synthetic_model_{i}", "title": "Synthetic model", "category": "taste_food",
         "gene": "SYNM",
         "sites": [{"rsid": a, "chrom": "11", "pos": 50000 + i * 100, "ref": "G", "alt": "A",
                    "strand": "+"},
                   {"rsid": b, "chrom": "11", "pos": 50050 + i * 100, "ref": "T", "alt": "C",
                    "strand": "+"}],
         "counters": [{"name": "a", "terms": [{"site": a, "allele": "alt"}]},
                      {"name": "b", "terms": [{"site": b, "allele": "alt"}]}],
         "rule": {"type": "lookup", "counters": ["a", "b"], "default": "mixed",
                  "rows": [{"when": [0, 0], "outcome": "none"},
                           {"when": [2, 2], "outcome": "both"}]},
         "outcomes": {"none": {"label": "None", "sentence": "You carry neither."},
                      "both": {"label": "Both", "sentence": "You carry both."},
                      "mixed": {"label": "Mixed", "sentence": "Unclear.", "indeterminate": True}},
         "self_check": "Do you notice this?",
         "evidence": {"grade": "A", "basis": "replicated", "pmids": ["1001", "1002"]},
         "populations": ["EUR"], "caveats": ["effect is small"]}
    e.update(ov)
    return e


def thresholds_model(**ov):
    e = model_entry()
    e["counters"] = [{"name": "n", "terms": [{"site": e["sites"][0]["rsid"], "allele": "alt"},
                                              {"site": e["sites"][1]["rsid"], "allele": "alt"}]}]
    e["rule"] = {"type": "thresholds", "counter": "n",
                 "bands": [{"min": 0, "outcome": "none"}, {"min": 2, "outcome": "both"}]}
    e["outcomes"] = {"none": e["outcomes"]["none"], "both": e["outcomes"]["both"]}
    e.update(ov)
    return e


def any_model(**ov):
    e = thresholds_model()
    e["rule"] = {"type": "any_allele", "counter": "n", "present": "both", "absent": "none"}
    e.update(ov)
    return e


def mpanel(models, traits=None):
    return tf._panel_obj([] if traits is None else traits, models=models)


class ModelLoaderTests(unittest.TestCase):
    def mut(self, base, f):
        e = base()
        f(e)
        return e

    def test_each_token_skips_only_that_model(self):
        """Why: a wrong strand, counter or rule silently changes an answer; each rule must
        reject its model whole with the first failing token while traits and sibling
        models still load."""
        def site(**kw): return lambda e: e["sites"][0].update(kw)
        def popsite(k): return lambda e: e["sites"][0].pop(k)
        M, T, A = model_entry, thresholds_model, any_model
        cases = [
            ("unknown_key", M, lambda e: e.update(extra=1)),
            ("unknown_key", M, site(literature="x")),
            ("unknown_key", M, lambda e: e["counters"][0].update(x=1)),
            ("unknown_key", M, lambda e: e["counters"][0]["terms"][0].update(x=1)),
            ("unknown_key", M, lambda e: e["rule"].update(x=1)),
            ("unknown_key", M, lambda e: e["rule"]["rows"][0].update(why="x")),
            ("unknown_key", T, lambda e: e["rule"]["bands"][0].update(x=1)),
            ("unknown_key", M, lambda e: e.update(pre_checks=[{"type": "not_all_assumed", "x": 1}])),
            ("unknown_key", M, lambda e: e["outcomes"]["none"].update(x=1)),
            ("unknown_key", M, lambda e: e["evidence"].update(x=1)),
            ("missing_key", M, lambda e: e.pop("self_check")),
            ("missing_key", M, lambda e: e.pop("rule")),
            ("bad_id", M, lambda e: e.update(id="Bad")),
            ("bad_title", M, lambda e: e.update(title="x" * 81)),
            ("bad_category", M, lambda e: e.update(category="medical")),
            ("bad_gene", M, lambda e: e.update(gene=" ")),
            ("bad_sites", M, lambda e: e.update(sites=e["sites"][:1])),
            ("bad_sites", M, lambda e: e.update(sites="x")),
            ("bad_sites", M, lambda e: e["sites"][1].update(rsid=e["sites"][0]["rsid"])),
            ("bad_sites", M, lambda e: e.update(sites=[copy.deepcopy(e["sites"][0]) for _ in range(9)])),
            ("bad_site.rsid", M, popsite("rsid")),
            ("bad_site.rsid", M, site(rsid="rs1x")),
            ("bad_site.chrom", M, site(chrom="X")),
            ("bad_site.chrom", M, popsite("chrom")),
            ("bad_site.pos", M, site(pos=0)),
            ("bad_site.pos", M, popsite("pos")),
            ("bad_site.ref", M, site(ref="N")),
            ("bad_site.ref", M, popsite("ref")),
            ("bad_site.alt", M, site(alt="G")),
            ("bad_site.alt", M, site(alt="AC")),                 # indel without shared first base
            ("bad_site.alt", M, lambda e: e["sites"][0].update(ref="GA", alt="GC")),   # MNV
            ("bad_site.alt", M, popsite("alt")),
            ("bad_site.strand", M, site(strand="-")),
            ("bad_site.strand", M, popsite("strand")),
            ("bad_site.role", M, site(role=" ")),
            ("overlapping_sites", M, lambda e: e["sites"][0].update(ref="GTTTTT", alt="G", pos=50045)),
            ("bad_counters", M, lambda e: e.update(counters=[])),
            ("bad_counters", M, lambda e: e["counters"][0].pop("name")),
            ("bad_counters", M, lambda e: e["counters"][0]["terms"][0].pop("allele")),
            ("bad_counters", M, lambda e: e["counters"][1].update(name="a")),
            ("bad_counters", M, lambda e: e["counters"][0]["terms"][0].update(site="rs1")),
            ("bad_counters", M, lambda e: e["counters"][0]["terms"].append(copy.deepcopy(e["counters"][0]["terms"][0]))),
            ("bad_counters", M, lambda e: e["counters"].pop()),   # a site in no counter
            ("bad_rule.type", M, lambda e: e["rule"].pop("type")),
            ("bad_rule.type", M, lambda e: e["rule"].update(type="bogus")),
            ("bad_rule.counters", M, lambda e: e["rule"].update(counters=["a", "zzz"])),
            ("bad_rule.counter", T, lambda e: e["rule"].update(counter="zzz")),
            ("bad_rule.counter", A, lambda e: e["rule"].pop("counter")),
            ("bad_rule.rows", M, lambda e: e["rule"].update(rows={})),
            ("bad_rule.rows", M, lambda e: e["rule"].update(rows=[None])),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].update(note=" ")),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].pop("when")),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].update(when=[0])),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].update(when=[0, 3])),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][1].update(when=[0, 0])),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].pop("outcome")),
            ("bad_rule.rows", M, lambda e: e["rule"]["rows"][0].update(outcome_if_ancestry={"XXX": "both"})),
            ("bad_rule.default", M, lambda e: e["rule"].pop("default")),
            ("bad_rule.default", M, lambda e: e["rule"].update(default=3)),
            ("bad_rule.bands", T, lambda e: e["rule"]["bands"][0].update(min=1)),
            ("bad_rule.bands", T, lambda e: e["rule"]["bands"][1].pop("outcome")),
            ("bad_rule.bands", T, lambda e: e["rule"]["bands"][1].update(min=0)),
            ("bad_rule.bands", T, lambda e: e["rule"]["bands"][1].update(min=5)),
            ("bad_rule.outcome", M, lambda e: e["rule"]["rows"][0].update(outcome="nope")),
            ("bad_rule.outcome", M, lambda e: e["rule"].update(default="nope")),
            ("bad_rule.outcome", M, lambda e: e["rule"]["rows"][0].update(outcome_if_ancestry={"AFR": "nope"})),
            ("bad_rule.outcome", T, lambda e: e["rule"]["bands"][1].update(outcome="nope")),
            ("bad_rule.outcome", A, lambda e: e["rule"].update(present="nope")),
            ("bad_rule.outcome", A, lambda e: e["rule"].pop("absent")),
            ("bad_rule.outcome", M, lambda e: e.update(outcomes={})),
            ("bad_rule.unused_outcome", M, lambda e: e["outcomes"].update(extra=copy.deepcopy(e["outcomes"]["none"]))),
            ("bad_pre_checks", M, lambda e: e.update(pre_checks=[{"type": "other"}])),
            ("bad_pre_checks", M, lambda e: e.update(pre_checks="x")),
            ("bad_outcomes.none", M, lambda e: e["outcomes"]["none"].update(sentence="no dot")),
            ("bad_outcomes.both", M, lambda e: e["outcomes"]["both"].update(label="x" * 41)),
            ("bad_outcomes.mixed", M, lambda e: e["outcomes"]["mixed"].update(indeterminate=False)),
            ("bad_outcomes.mixed", M, lambda e: e["outcomes"]["mixed"].update(indeterminate="yes")),
            ("bad_outcomes", M, lambda e: [e["outcomes"][k].update(indeterminate=True) for k in ("none", "both")]),
            ("bad_self_check", M, lambda e: e.update(self_check="no question")),
            ("bad_grade", M, lambda e: e["evidence"].update(grade="C")),
            ("bad_basis", M, lambda e: e["evidence"].update(basis=" ")),
            ("bad_pmids", M, lambda e: e["evidence"].update(pmids=[])),
            ("bad_populations", M, lambda e: e.update(populations=["XXX"])),
            ("bad_caveats", M, lambda e: e.update(caveats=[])),
            ("bad_curator_note", M, lambda e: e.update(curator_note="")),
        ]
        for token, base, f in cases:
            with self.subTest(token=token, f=f.__code__.co_firstlineno):
                bad = self.mut(base, f)
                p = tf.load(mpanel([bad, model_entry(1)], [tf._entry()]))
                self.assertIsNone(p.fatal)
                self.assertEqual([t["id"] for t in p.traits], ["synthetic_taste"])
                self.assertEqual([m["id"] for m in p.models], ["synthetic_model_1"])
                self.assertEqual(len(p.skipped), 1)
                self.assertEqual(p.skipped[0][1], token)
        # a not-object entry, and an id-less model rendered by index
        e = model_entry(); e.pop("id")
        p = tf.load(mpanel([model_entry(1), "oops", e]))
        self.assertEqual(p.skipped, [("#m1", "not_object"), ("#m2", "missing_key")])

    def test_valid_variants_load(self):
        """Why: models on different chromosomes, indel sites, ancestry rows and the
        pre-check must load; over-strict validation would hide the shipped models."""
        e = model_entry()
        e["sites"][1].update(chrom="12")                      # different chromosomes never compared
        e["sites"][0].update(pos=50050)
        e["sites"][1].update(pos=50050)
        indel = model_entry(1)
        indel["sites"][0].update(ref="T", alt="TC")
        indel["rule"]["rows"][0]["outcome_if_ancestry"] = {"AFR": "mixed", "unknown": "mixed"}
        indel["pre_checks"] = [{"type": "not_all_assumed"}]
        p = tf.load(mpanel([e, indel, model_entry(2)]))
        self.assertEqual((p.skipped, len(p.models)), ([], 3))
        self.assertEqual([m["file_index"] for m in p.models], [0, 1, 2])

    def test_duplicates_across_traits_and_models_traits_win(self):
        """Why: one site or id must not be answered twice; traits come first in file
        order, and a duplicating model is skipped whole (adds nothing to the sets)."""
        t = tf._entry()                                       # synthetic_taste rs9000001 7:5000
        by_id = model_entry(); by_id["id"] = "synthetic_taste"
        by_rsid = model_entry(1); by_rsid["sites"][0]["rsid"] = "rs9000001"
        by_rsid["counters"][0]["terms"][0]["site"] = "rs9000001"
        by_site = model_entry(2); by_site["sites"][1].update(chrom="7", pos=5000)
        later = model_entry(3)
        p = tf.load(mpanel([by_id, by_rsid, by_site, later], [t]))
        self.assertEqual(p.skipped, [("synthetic_taste", "duplicate_id"),
                                     ("synthetic_model_1", "duplicate_rsid"),
                                     ("synthetic_model_2", "duplicate_site")])
        self.assertEqual([m["id"] for m in p.models], ["synthetic_model_3"])
        twin = model_entry(3)
        p = tf.load(mpanel([later, twin]))
        self.assertEqual(p.skipped, [("synthetic_model_3", "duplicate_id")])

    def test_fatal_strings_and_shapes(self):
        """Why: the degradation note quotes these strings; v1 files must be rejected
        because they carry no models."""
        err = "unsupported schema_version (expected 2)"
        shape = "traits_panel.json has the wrong shape (expected an object with a traits list)"
        for obj, fatal in [(tf._panel_obj(schema_version=1), err),
                           (mpanel("x"), shape),
                           (mpanel({"a": 1}), shape),
                           (tf._panel_obj([], models=[]), "traits_panel.json has no traits")]:
            self.assertEqual(tf.load(obj).fatal, fatal)
        p = tf.load(tf._panel_obj())                           # models absent works
        self.assertEqual((p.fatal, p.models, len(p.traits)), (None, [], 3))
        p = tf.load(mpanel([model_entry()]))                   # traits may be empty
        self.assertEqual((p.fatal, len(p.models)), (None, 1))
        self.assertEqual(trait_panel.Panel([1], [], None).models, [])    # positional construction

    def test_error_logged_once_per_load(self):
        """Why: a malformed model must be visible in the server log, once per load."""
        with self.assertLogs("genoscope.panel", level="ERROR") as cm:
            with tf.with_panel(mpanel([model_entry(), model_entry(1, category="x")])):
                trait_panel.load_panel()
                trait_panel.load_panel()
        self.assertEqual(len(cm.records), 1)
        self.assertIn("synthetic_model_1: bad_category", cm.output[0])


# ─── F. lens behaviour ───────────────────────────────────────────────────────
class ModelLensTests(ModelCase):
    def mrow(self, i, which, gt="1/1"):
        s = model_entry(i)["sites"][which]
        return (s["chrom"], s["pos"], s["ref"], s["alt"], gt)

    def test_envelope_fields(self):
        """Why: models share the envelope the clients read; fields that make no sense for
        several sites must be null rather than invented."""
        self.setup_world()
        out = self.fun(population="EUR")
        abo = self.by_id(out, "abo_blood_group")
        self.assertEqual((abo.kind, abo.source, abo.category, abo.genotype, abo.rarity,
                          abo.gene, abo.clump_size), ("trait", "curated_panel", "blood_group",
                                                      None, None, "ABO", 1))
        self.assertEqual(abo.why, "A curated blood group prediction from 4 DNA sites that you "
                                  "can check against your own experience (curated evidence "
                                  "grade A).")
        self.assertEqual(abo.self_check, SHIP_MODELS["abo_blood_group"]["self_check"])
        self.assertTrue(abo.evidence.basis.startswith(discovery._FUN_BASIS_PREFIX))

    def test_ordering_counts_and_invariant(self):
        """Why: results with a determinate outcome come first, then indeterminate ones and
        non-determinations (with their reason); every model is counted once."""
        self.setup_world()
        out = self.fun(population="EUR")
        self.assertEqual(out.total_matches, 21)
        self.assertInvariant(out, 21)
        ids = [i.id for i in out.insights]
        nd = [i for i in out.insights if i.outcome.startswith("Not determined")]
        self.assertEqual([i.id for i in nd], ["bitter_taste_ptc"])
        self.assertEqual(ids[-1], "bitter_taste_ptc")
        out = self.fun(population="EUR", limit=25)
        self.set_rows([row(ABO_B, "0/1")])
        out = self.fun(population="EUR")
        ids = [i.id for i in out.insights]
        self.assertEqual(ids[-2:], ["abo_blood_group", "bitter_taste_ptc"])
        self.assertNotIn("indeterminate_result",
                         " ".join(" ".join(i.caveats) for i in out.insights[:-2]))
        self.assertTrue(any("1 model(s) were not determined from this genome and are listed "
                            "after every result with a determinate outcome "
                            "(all_sites_assumed: 1)" == n for n in out.notes), out.notes)
        for n in out.notes:
            if "model(s) were not determined" in n:
                self.assertNotIn("could not be determined", n)

    def test_models_note_reason_order_and_note_order(self):
        """Why: the models note has a fixed reason order and position among the notes,
        and must not match the trait-note phrase the count invariant parses."""
        reasons = list(REASON_ORDER)
        self.assertEqual(len(reasons), 9)
        models = [model_entry(i) for i in range(9)]
        bad = model_entry(9, category="x")
        self.setup_world(mpanel(models + [bad], [tf._entry()]), wgs=False)
        evals = iter(reasons[::-1])
        with mock.patch.object(discovery, "_determine_model",
                               side_effect=lambda *a: discovery._ModelEval(reason=next(evals))):
            out = self.fun(population="EUR")
        want = ("9 model(s) were not determined from this genome and are listed after every "
                "result with a determinate outcome (" + ", ".join(f"{r}: 1" for r in reasons) + ")")
        self.assertIn(want, out.notes)
        pos = {k: next(i for i, n in enumerate(out.notes) if k in n)
               for k in ("skipped as malformed", "model(s) were not determined",
                         "could not be determined")}
        self.assertLess(pos["skipped as malformed"], pos["model(s) were not determined"])
        self.assertLess(pos["could not be determined"], pos["model(s) were not determined"])
        self.assertEqual(out.total_matches, 9)
        self.assertInvariant(out, 10)

    def test_note_order_with_traits_and_withheld(self):
        """Why: the full note order is part of the contract (spec 'Ordering, counts,
        notes'): skipped, undetermined traits, not_wgs, models, withheld."""
        b_model = model_entry(0); b_model["evidence"]["grade"] = "B"
        a_model = model_entry(1)
        self.setup_world(mpanel([b_model, a_model, model_entry(2, category="x")],
                                [tf._entry(), tf._entry2()]), wgs=False)
        out = self.fun(population="EUR", min_evidence="A")
        self.assertEqual(out.withheld_below_evidence, 2)           # B trait and B model together
        keys = ["skipped as malformed", "could not be determined", "were not determined because",
                "model(s) were not determined", "more candidates graded below"]
        idx = [next(i for i, n in enumerate(out.notes) if k in n) for k in keys]
        self.assertEqual(idx, sorted(idx))
        self.assertNotIn("synthetic_model_0", [i.id for i in out.insights])

    def test_call_is_weakest_row_and_low_confidence_sorts_last(self):
        """Why: a model resting on a shaky row must say so and rank behind clean results."""
        self.setup_world()
        rows = shipped_rows("red_hair_mc1r", {"rs1805006": 1, "rs1805007": 1})
        rows = [(*rows[0], 40, 99), (*rows[1], 40, 10)]
        i = self.one("red_hair_mc1r", rows)
        self.assertEqual((i.call.gq, i.call.low_confidence), (10, True))
        self.assertIn("low_confidence_call", i.caveats)
        ids = [x.id for x in self.out.insights]
        self.assertGreater(ids.index("red_hair_mc1r"), ids.index("lactase_persistence"))

    def test_next_strings_resolve(self):
        """Why: `next` is a ready-to-call follow-up; positions must exist and assumed
        sites get none."""
        self.setup_world()
        i = self.one("red_hair_mc1r", shipped_rows("red_hair_mc1r", {"rs1805006": 1, "rs1805007": 1}))
        calls = [n for n in i.next if n.startswith("query_variant")]
        self.assertEqual(calls, ["query_variant(chrom='16', pos=89985918)",
                                 "query_variant(chrom='16', pos=89986117)"])
        for n in i.next:
            self.assertNotIsInstance(tf._exec_next(n), type(None))
            self.assertFalse(hasattr(tf._exec_next(n), "error") and tf._exec_next(n).error)

    def test_literal_caveat_formats(self):
        """Why: tests and clients match these strings exactly."""
        self.setup_world()
        i = self.one("red_hair_mc1r", shipped_rows("red_hair_mc1r", {"rs1805006": 1}))
        self.assertIn("assumed_reference_sites: rs11547464, rs1805007, rs201326893, rs1805008, rs1805009",
                      i.caveats)

    def test_retracted_pmid_on_a_non_determination(self):
        """Why: a non-determination still cites its paper list; a corpus-retracted PMID
        must not be advertised, and it adds only its allowed caveats."""
        self.setup_world(mpanel([model_entry(evidence={"grade": "A", "basis": "b",
                                                       "pmids": ["1007", "1002"]})]), wgs=False)
        i = self.one("synthetic_model_0")
        self.assertEqual(i.evidence.pmids, ["1002"])
        self.assertEqual(i.caveats, ["effect is small", "curated_citation_retracted",
                                     "not_determined_not_wgs"])
        self.assertEqual((i.call, i.next), (None, []))

    def test_models_only_panel_still_reads_the_genome(self):
        """Why: a panel with no single-SNP traits must still open the genome."""
        self.setup_world(mpanel([model_entry()]), wgs=False,
                         rows=[self.mrow(0, 0, "0/0"), self.mrow(0, 1, "0/0")])
        out = self.fun(population="EUR")
        self.assertEqual([(i.id, "None" in i.title) for i in out.insights],
                         [("synthetic_model_0", True)])

    def test_bad_model_never_breaks_the_lens(self):
        """Why: one malformed model must cost only itself."""
        self.setup_world(mpanel([model_entry(category="x")], [tf._entry()]), rows=[tf.G1])
        out = self.fun(population="EUR")
        self.assertEqual([i.id for i in out.insights], ["rs9000001"])
        self.assertTrue(any("synthetic_model_0: bad_category" in n for n in out.notes))

    def test_min_evidence_withholds_models_and_traits_alike(self):
        """Why: the grade filter must treat models like traits and count them once."""
        g = model_entry(); g["evidence"]["grade"] = "B"
        self.setup_world(mpanel([g, model_entry(1)], [tf._entry(), tf._entry2()]), wgs=False)
        out = self.fun(population="EUR", min_evidence="A")
        self.assertEqual(out.withheld_below_evidence, 2)
        self.assertNotIn("synthetic_model_0", [i.id for i in out.insights])

    def test_full_page_fits_the_response_cap(self):
        """Why: model sentences and caveats are long; 21 insights at the maximum page size
        must stay inside the cap with nothing dropped."""
        self.setup_world()
        out = self.fun(population="EUR", limit=25)
        self.assertEqual(len(out.insights), 21)
        self.assertFalse(out.truncated)
        self.assertLessEqual(len(out.model_dump_json()), config.max_response_chars())

    def test_ref_mismatch_hard_stop_logs_once(self):
        """Why: a wrong panel reference base must stop the model and be logged once per
        process, not per request."""
        self.setup_world()
        self.set_rows([("9", 136131315, "A", "G", "0/1")])
        with self.assertLogs("genoscope.panel", level="ERROR") as cm:
            for _ in range(2):
                i = self.one("abo_blood_group", [("9", 136131315, "A", "G", "0/1")])
        self.assertNotDetermined(i, "ref_mismatch")
        self.assertEqual(sum("abo_blood_group" in r for r in cm.output), 1)

    def test_trait_order_unchanged_without_models(self):
        """Why: the first-round trait order is a contract; a models-free panel must keep
        it (grade, then file order, ancestry last)."""
        self.setup_world(tf._panel_obj(), rows=[tf.G1, tf.G2, tf.G3], wgs=False)
        out = self.fun()
        self.assertEqual([i.id for i in out.insights], ["rs9000001", "rs9000003", "rs9000002"])


# ─── G. shipped panel guards ─────────────────────────────────────────────────
class ShippedPanelV2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        trait_panel._PANEL_CACHE = None
        cls.panel = trait_panel.load_panel()
        trait_panel._PANEL_CACHE = None

    def test_loads_clean_with_expected_content(self):
        """Why: a bad commit to the panel must fail CI, not degrade production."""
        self.assertIsNone(self.panel.fatal)
        self.assertEqual(self.panel.skipped, [])
        self.assertEqual(len(self.panel.traits), 16)
        self.assertEqual([m["id"] for m in self.panel.models],
                         ["abo_blood_group", "red_hair_mc1r", "lactase_persistence",
                          "bitter_taste_ptc", "secretor_status_fut2"])

    def test_retired_ids_exist_only_as_models_and_no_shared_sites(self):
        """Why: the single-SNP entries were replaced by models (D9); a leftover would
        answer the same site twice."""
        tids = {t["id"] for t in self.panel.traits}
        self.assertFalse(tids & {"lactase_persistence", "bitter_taste_ptc", "secretor_status_fut2"})
        tsites = {(t["snp"]["chrom"], t["snp"]["pos"]) for t in self.panel.traits}
        msites = {(s["chrom"], s["pos"]) for m in self.panel.models for s in m["sites"]}
        self.assertFalse(tsites & msites)

    def test_photic_sneeze_literals(self):
        """Why: pins the one new single-SNP trait without reading the verified file."""
        t = next(t for t in self.panel.traits if t["id"] == "photic_sneeze")
        self.assertEqual({k: t["snp"][k] for k in ("rsid", "chrom", "pos", "ref", "alt")},
                         {"rsid": "rs10427255", "chrom": "2", "pos": 146125523, "ref": "C",
                          "alt": "T"})
        self.assertEqual((t["populations"], t["evidence"]["grade"]), (["EUR"], "B"))
        self.assertIn("more likely", t["outcomes"]["hom_ref"]["label"])

    def test_abo_literals_and_sentences(self):
        """Why: the four ABO coordinates decide the answer, and every predicted outcome
        must say it was predicted from DNA and not measured, without a disclaimer."""
        m = next(m for m in self.panel.models if m["id"] == "abo_blood_group")
        self.assertEqual([(s["chrom"], s["pos"], s["ref"], s["alt"]) for s in m["sites"]],
                         list(ABO_SITES))
        for key, o in m["outcomes"].items():
            if not o.get("indeterminate"):
                self.assertIn(NOT_A_BLOOD_TEST, o["sentence"], key)
                self.assertNotIn("transfusion", o["sentence"], key)
                self.assertNotIn("medical decision", o["sentence"], key)
        self.assertEqual(m["category"], "blood_group")


# ─── review fixes: gate through inference, chr-prefixed genome, indel evidence ─
class AncestryInferenceTests(ModelCase):
    """The ABO gate fed by the real inference path (world with pop_freq, no `population`)."""
    B = [row(ABO_F, "0/1"), row(ABO_B, "0/1"), row(ABO_B2, "0/1")]

    def tune(self, eur, afr):
        """Per-marker frequency of the user's A;G genotype for EUR and AFR (20 markers)."""
        s = sqlite3.connect(self.paths["snpedia"])
        for pop, f in (("EUR", eur), ("AFR", afr)):
            s.execute("UPDATE pop_freq SET freq=? WHERE rsid LIKE 'rs880%' AND population=?",
                      (f, pop))
        s.commit(); s.close()

    def test_decisive_eur_inference_opens_the_gate(self):
        """Why (D14): a clear European inference must still give group B, otherwise the
        gate would make the answer useless for everyone."""
        self.setup_world(pop_freq=True)
        i = self.one("abo_blood_group", self.B, pop=None, infer=True)
        self.assertEqual((self.out.population, self.out.population_source), ("EUR", "inferred"))
        self.assertIn("Blood group B (predicted)", i.title)

    def test_african_inference_closes_the_gate(self):
        """Why (D14): markers pointing to AFR make the B-like pattern ambiguous; the
        answer must be 'B or A, not predictable', never group B."""
        self.setup_world(pop_freq=True)
        self.tune(eur=0.05, afr=0.6)
        i = self.one("abo_blood_group", self.B, pop=None, infer=True)
        self.assertEqual(self.out.population, "AFR")
        self.assertIn(D13_LABEL, i.title)
        self.assertEqual(i.outcome, D13_SENTENCE)

    def test_low_confidence_inference_closes_the_gate(self):
        """Why (D14): EUR 0.508 over AFR 0.492 is a coin flip; treating it as European
        turned an ambiguous pattern into 'Blood group B (predicted)' with no caveat.
        Rarity and caveats keep the inferred value (EUR), only the gate sees 'unknown'."""
        self.setup_world(pop_freq=True)
        self.tune(eur=0.6010, afr=0.6)
        i = self.one("abo_blood_group", self.B, pop=None, infer=True)
        self.assertEqual(self.out.population, "EUR")
        self.assertTrue(any("confidence 0.508" in n for n in self.out.notes), self.out.notes)
        self.assertIn(D13_LABEL, i.title)
        self.assertNotIn("Blood group B (predicted)", i.title)
        self.assertNotIn("outside_established_ancestry", i.caveats)
        self.assertNotIn("ancestry_unknown", i.caveats)

    def test_caller_population_opens_the_gate_whatever_the_markers(self):
        """Why (D14): a supplied population is the caller asserting the person's ancestry."""
        self.setup_world(pop_freq=True)
        self.tune(eur=0.6010, afr=0.6)
        i = self.one("abo_blood_group", self.B, pop="EUR")
        self.assertIn("Blood group B (predicted)", i.title)

    def test_decisive_threshold_edges(self):
        """Why (D14): pins the numbers: confidence 0.99 and at most 0.01 on AFR."""
        from mcp_server.schemas import AncestryOut
        def anc(conf, afr, pop="EUR"):
            return AncestryOut(superpopulation=pop, confidence=conf, markers_used=30,
                               posteriors={"AFR": afr, "EUR": conf})
        self.assertTrue(discovery._ancestry_decisive(anc(0.99, 0.01)))
        self.assertFalse(discovery._ancestry_decisive(anc(0.989, 0.01)))
        self.assertFalse(discovery._ancestry_decisive(anc(0.99, 0.011)))
        self.assertFalse(discovery._ancestry_decisive(anc(0.999, 0.0, pop=None)))


class ChrPrefixedGenomeTests(ModelCase):
    def test_models_read_chr_prefixed_rows_and_coverage(self):
        """Why: production genomes store `chr9`, not `9`. If the site lookup only matched
        bare contigs every model site would read as 'no row' and ABO would say O for
        everyone; the coverage track is prefixed too."""
        self.setup_world(prefix=True)
        i = self.one("abo_blood_group", [row(ABO_F, "0/1")])
        self.assertIn("Blood group A (predicted)", i.title)
        self.assertIn("assumed_reference_sites: rs8176746, rs8176747, rs41302905", i.caveats)
        self.assertEqual(i.next[0], "query_variant(chrom='chr9', pos=136132908)")
        self.assertFalse(getattr(tf._exec_next(i.next[0]), "error", None))
        i = self.one("bitter_taste_ptc", callable=cover(TAS_P49, TAS_ALA, TAS_VAL))
        self.assertIn("Probably in between", i.title)
        self.assertIn("confirmed_reference_by_coverage", i.caveats)
        i = self.one("lactase_persistence", shipped_rows("lactase_persistence", {"rs41380347": 1}))
        self.assertIn("Likely digests milk as an adult", i.title)


class IndelEvidenceTests(ModelCase):
    def conn(self, clean, junk=True):
        rows = [("1", 1000 + i, "A", "AT", "0/1") for i in range(clean)]
        if junk:
            rows += [("2", 10, "AT", "*", "0/1"), ("2", 20, "A", "<DEL>", "0/1"),
                     ("2", 30, "A", "AT,ATT", "0/1"), ("2", 40, "AC", "GT", "0/1"),
                     ("2", 50, "AT", "", "0/1"), ("2", 60, "AT", None, "0/1"),
                     ("2", 70, "A", "G", "0/1")]
        return tf._genome(rows)

    def test_only_clean_indels_count_at_the_real_threshold(self):
        """Why (D2): the ABO model reads insertions only if the genome demonstrably stores
        small indels. Placeholders, spanning deletions, symbolic or unsplit multi-allelic
        ALTs, MNVs and empty ALTs are not evidence; 9,999 clean rows are not enough and
        10,000 are."""
        self.assertEqual(genome_context.INDEL_EVIDENCE_MIN, 10_000)
        self.assertFalse(genome_context.GenotypeContext().indel_evidence(self.conn(9_999)))
        self.assertTrue(genome_context.GenotypeContext().indel_evidence(self.conn(10_000)))
        self.assertFalse(genome_context.GenotypeContext().indel_evidence(self.conn(9_999, junk=True)))

    def test_deletion_starting_900bp_upstream_overlaps_the_site(self):
        """Why (J1.4): a long deletion that starts far upstream still removes the base;
        the lookup window must reach it, so rs8176746 is unread, not assumed reference."""
        self.setup_world()
        i = self.one("abo_blood_group", [("9", 136131322 - 900, "A" * 901, "A", "0/1")])
        self.assertNotDetermined(i, "unexpected_allele")


class RobustnessTests(unittest.TestCase):
    def test_unbounded_site_positions_are_rejected(self):
        """Why (D15): a huge `pos` validated and then overflowed SQLite at query time,
        breaking the lens for everyone; both validators bound it."""
        for pos in (10 ** 30, 2 ** 31):
            m = model_entry(); m["sites"][0]["pos"] = pos
            self.assertEqual(trait_panel._validate_model(m, 0), (None, "bad_site.pos"))
            t = tf._entry(); t["snp"]["pos"] = pos
            self.assertEqual(trait_panel._validate_trait(t, 0), (None, "bad_snp.pos"))
        m = model_entry(); m["sites"][0]["pos"] = 2 ** 31 - 1
        self.assertIsNone(trait_panel._validate_model(m, 0)[1])

    def test_unreadable_reason_never_raises(self):
        """Why (D15): a bare next() raised StopIteration inside the worker thread, which
        never resolves the awaiting Future: the tool call hung forever. It must give a
        fixed token instead."""
        model = trait_panel._validate_model(model_entry(), 0)[0]
        conn = tf._genome([("11", 50000, "G", "A", "0/0"), ("11", 50050, "T", "C", "0/0")])
        with mock.patch.object(discovery, "_resolve_unread", return_value=None):
            ev = discovery._determine_model(conn, model, genome_context.GenotypeContext(), None)
        self.assertEqual((ev.outcome_key, ev.reason), (None, "no_call"))


if __name__ == "__main__":
    unittest.main()
