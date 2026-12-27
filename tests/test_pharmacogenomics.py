"""Hermetic tests for `pharmacogenomics(gene=None)` and its bundle builder
(specs/pharmacogenomics/spec.md). Every behaviour test runs against the REAL checked-in
bundle `mcp_server/pgx_panel.json`; synthetic genomes are small SQLite files selected
through GENOME_DB. Test-local copies of the bundle are used only where the spec allows it
(synthetic classification, lookup gap, synthetic activity-score ambiguity, loader failures,
skipped-allele caveat). No network, no skips.

Expected diplotypes below were pinned from what the real bundle yields (D13); the hand-back
lists them for the orchestrator to check against CPIC.
"""

from __future__ import annotations

import asyncio
import contextlib
import copy
import io
import json
import logging
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path
from unittest import mock

import build_callable_regions
import build_pgx_data as bpd
from mcp_server import genome_context
from mcp_server import pgx
from mcp_server.pgx import pharmacogenomics
from mcp_server.schemas import Capped
from mcp_server.server import mcp
from tests import stamp_coverage

logging.getLogger("genoscope.pgx").propagate = False      # expected ERROR logs off stderr
logging.getLogger("genoscope.pgx").addHandler(logging.NullHandler())

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUNDLE_PATH = os.path.join(ROOT, "mcp_server", "pgx_panel.json")
with open(BUNDLE_PATH, encoding="utf-8") as _fh:
    RAW = json.load(_fh)
KNOWN_INVERTED = {("CYP3A5", "rs776746"), ("CYP2C19", "rs3758581"), ("DPYD", "rs1801265")}
HAPB3 = "c.1129-5923C>G, c.1236G>A (HapB3)"
INTRONIC = "c.1129-5923C>G"


def run(coro):
    return asyncio.run(coro)


def bsite(gene, rsid):
    """The real bundle's site dict for an rsID (coordinates are never hard-coded)."""
    return next(s for s in RAW["genes"][gene]["sites"] if s.get("rsid") == rsid)


def row(gene, rsid, gt, alt=None, ref=None, dp=30, gq=50, filt="PASS"):
    s = bsite(gene, rsid)
    return (s["chrom"], s["pos37"], ref or s["ref37"], alt or s["alts37"][0], gt, dp, gq, filt)


class PgxCase(unittest.TestCase):
    """Fixture plumbing: temp genomes, GENOME_DB, bundle cache reset."""

    def setUp(self):
        self._dirs = []
        self._env = {k: os.environ.get(k) for k in ("GENOME_DB", "GENOSCOPE_MAX_RESPONSE_CHARS")}
        self._panel = pgx.PANEL_PATH
        pgx._BUNDLE_CACHE = None
        pgx._REF_MISMATCH_LOGGED.clear()

    def tearDown(self):
        for k, v in self._env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        pgx.PANEL_PATH = self._panel
        pgx._BUNDLE_CACHE = None
        pgx._REF_MISMATCH_LOGGED.clear()
        for d in self._dirs:
            shutil.rmtree(d, ignore_errors=True)

    def tmpdir(self):
        d = tempfile.mkdtemp()
        self._dirs.append(d)
        return d

    def make_genome(self, rows=(), wgs=True, track=None, chr_prefix=True):
        """WGS-like = meta.total_variants >= WGS_MIN_VARIANTS plus one row per autosome
        (the `genome_context.looks_like_wgs` rule). `track`: [(chrom, start, end, status)]."""
        path = os.path.join(self.tmpdir(), "result.sqlite")
        c = sqlite3.connect(path)
        c.executescript("""CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT,
            pos INTEGER, rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT); CREATE TABLE meta (key TEXT, value TEXT);
            INSERT INTO meta VALUES ('build', 'GRCh37');""")

        def ins(ch, pos, ref, alt, gt, dp=30, gq=50, filt="PASS"):
            c.execute("INSERT INTO variants(chrom,pos,ref,alt,filter,gt,dp,gq) "
                      "VALUES (?,?,?,?,?,?,?,?)", (ch, pos, ref, alt, filt, gt, dp, gq))
        if wgs:
            c.execute("INSERT INTO meta VALUES ('total_variants', ?)",
                      (str(genome_context.WGS_MIN_VARIANTS),))
            for i in range(1, 23):
                ins(f"chr{i}", 5, "A", "G", "0/1")
        else:
            c.execute("INSERT INTO meta VALUES ('total_variants', ?)", (str(len(rows)),))
        for ch, pos, ref, alt, gt, dp, gq, filt in rows:
            ins(f"chr{ch}" if chr_prefix else ch, pos, ref, alt, gt, dp, gq, filt)
        if track is not None:
            c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER, "
                      "status TEXT, mean_dp REAL)")
            c.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)", track)
            stamp_coverage(c)
        c.commit()
        c.close()
        os.environ["GENOME_DB"] = path
        return path

    def call(self, rows=(), gene=None, **kw):
        self.make_genome(rows, **kw)
        return pgx._pharmacogenomics(gene)

    def gene(self, rows=(), gene="CYP2C19", **kw) -> pgx.PgxGene:
        out = self.call(rows, gene, **kw)
        self.assertEqual(len(out.genes), 1)
        return out.genes[0]

    def call_mcp(self, args):
        r = run(mcp.call_tool("pharmacogenomics", args))
        s = r[1] if isinstance(r, tuple) else r
        return s.get("result", s)

    def local_bundle(self, mutate):
        """A test-local copy of the real bundle, edited in memory and loader-fed."""
        b = copy.deepcopy(RAW)
        mutate(b)
        path = os.path.join(self.tmpdir(), "pgx_panel.json")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(b if isinstance(b, str) else json.dumps(b))
        pgx.PANEL_PATH = path
        pgx._BUNDLE_CACHE = None
        return path

    @staticmethod
    def dips(g):
        return [d.diplotype for d in g.diplotypes]

    @staticmethod
    def site_of(g, rsid):
        return next(s for s in (g.sites or [g.site]) if s.rsid == rsid)


class ZeroDepthPgxTests(PgxCase):
    def test_zero_depth_import_cannot_turn_unmeasured_tpmt_into_reference(self):
        genome = self.make_genome(wgs=False)
        bed = Path(genome).with_suffix(".bed")
        sites = RAW["genes"]["TPMT"]["sites"]

        def upload_track(tail):
            bed.write_text("".join(f"{s['chrom']}\t{s['pos37'] - 1}\t{s['pos37']}\t{tail}\n"
                                   for s in sites))
            return build_callable_regions.build(str(bed), genome)

        def result():
            gene, = self.call_mcp({"gene": "TPMT"})["genes"]
            return gene["sites_measured"], gene.get("phenotype"), gene["confidence"]

        self.assertEqual(upload_track("0"), 45)
        self.assertEqual(result()[:2], (0, None))
        with self.assertRaisesRegex(ValueError, "callable interval has zero depth"):
            upload_track("callable\t0")
        self.assertEqual(result()[:2], (0, None))
        self.assertEqual(upload_track("callable\t30"), 45)
        self.assertEqual(result(), (0, "Normal Metabolizer", "moderate"))

        # A previous importer could write this track with valid stamps and
        # zero at every defining site. A bare VCF has no replacement evidence.
        with contextlib.closing(sqlite3.connect(genome)) as db, db:
            db.execute("UPDATE callable_regions SET mean_dp=0")
        held = self.call_mcp({"gene": "TPMT"})
        self.assertEqual((held["error"], held["entity"]), (True, "genome"))
        self.assertNotIn("genes", held)


# ─── 1. all-reference WGS-like genome ────────────────────────────────────────
class AllReferenceTests(PgxCase):
    EXPECTED = {   # pinned from the real bundle (D13); checked against CPIC by the orchestrator
        "CYP2C19": ("*1/*1", "Normal Metabolizer"),
        "CYP2C9": ("*1/*1", "Normal Metabolizer"),
        "TPMT": ("*1/*1", "Normal Metabolizer"),
        "NUDT15": ("*1/*1", "Normal Metabolizer"),
        "SLCO1B1": ("*1/*1", "Normal Function"),
        "CYP3A5": ("*3/*3", "Poor Metabolizer"),
        "UGT1A1": ("*1/*1", "Normal Metabolizer"),
    }

    def test_each_diplotype_gene_gets_its_reference_diplotype(self):
        """Why: an all-reference genome is the commonest input; each gene must resolve from
        assumed sites to one diplotype, and the GRCh37 base (not CPIC's reference row)
        decides it. Regression: a missed rs776746 inversion would call CYP3A5 *1/*1 Normal,
        wrong for about 86 percent of Europeans (CPIC: Poor Metabolizer 0.857 in Europe).
        No defining site has a row here, so D20 caps every confidence at moderate."""
        out = self.call()
        got = {g.gene: g for g in out.genes}
        for name, (dip, phen) in self.EXPECTED.items():
            self.assertEqual(self.dips(got[name]), [dip], name)
            self.assertEqual(got[name].phenotype, phen, name)
            self.assertEqual(got[name].confidence, "moderate", name)
            self.assertEqual(got[name].sites_assumed, got[name].sites_total, name)
        self.assertEqual(out.genome.reference_assumption, "assumed_on_wgs_like_genome")

    def test_no_measured_site_is_never_high_confidence(self):
        """Why: D20. A result built only from "no row, so reference" assumptions must not
        claim high confidence, however many sites agree; one real row at a defining site
        (even a reference call) is what earns it."""
        for gene in pgx.SUPPORTED_GENES:
            g = self.gene(gene=gene)
            self.assertEqual(g.sites_measured, 0, gene)
            self.assertEqual(g.confidence, "moderate", gene)
        self.assertEqual(self.gene([row("CYP2C19", "rs4244285", "0/0")]).confidence, "high")
        self.assertEqual(self.gene([row("DPYD", "rs67376798", "0/0")], gene="DPYD").confidence,
                         "high")
        self.assertEqual(self.gene([row("ABCG2", "rs2231142", "0/0")], gene="ABCG2").confidence,
                         "high")

    def test_cyp3a5_without_rows_is_star3_homozygous(self):
        """Why: the highest-impact bug in this feature. GRCh37 carries C at rs776746, the *3
        base, so no row there means *3/*3 Poor Metabolizer, never *1/*1."""
        g = self.gene(gene="CYP3A5")
        self.assertEqual(self.dips(g), ["*3/*3"])
        self.assertEqual(g.phenotype, "Poor Metabolizer")
        s = self.site_of(g, "rs776746")
        self.assertEqual((s.call, s.genotype, s.inverted), ("assumed_reference", "C/C", True))

    def test_inverted_reference_with_supplied_coverage_and_direct_control(self):
        for rows, call in (([], "supplied_reference"),
                           ([row("CYP3A5", "rs776746", "0/0")], "measured")):
            with self.subTest(call=call):
                genome = self.make_genome(rows, wgs=False)
                bed = Path(genome).with_suffix(".bed")
                bed.write_text("chr7\t99200000\t99300000\tcallable\n")
                build_callable_regions.build(bed, genome)
                gene, = self.call_mcp({"gene": "CYP3A5"})["genes"]
                site, = [s for s in gene["sites"] if s["rsid"] == "rs776746"]
                self.assertEqual((site["call"], site["genotype"], site["inverted"]),
                                 (call, "C/C", True))
                self.assertEqual(gene["sites_measured"], len(rows))
                self.assertEqual([d["diplotype"] for d in gene["diplotypes"]], ["*3/*3"])
                self.assertEqual(gene["phenotype"], "Poor Metabolizer")

    def test_inverted_sites_assumed_as_grch37_base_and_listed(self):
        """Why: each inverted site must show the assumed GRCh37 genotype and stay visible in
        the compact all-genes listing, with a caveat explaining the inversion."""
        out = self.call()
        for gname, rsid in KNOWN_INVERTED:
            g = next(x for x in out.genes if x.gene == gname)
            s = self.site_of(g, rsid)
            ref37 = bsite(gname, rsid)["ref37"]
            self.assertEqual(s.call, "assumed_reference")
            self.assertEqual(s.genotype, f"{ref37}/{ref37}")
            self.assertTrue(any(rsid in c and "star-allele base" in c for c in g.caveats))

    def test_cyp2c19_reference_genome_is_star1_not_star38(self):
        """Why: CPIC's CYP2C19 reference row is *38 (A at rs3758581) but GRCh37 has G, the *1
        base; an ordinary genome must read *1/*1, and the *38 display note must be shown."""
        g = self.gene(gene="CYP2C19")
        self.assertEqual(self.dips(g), ["*1/*1"])
        self.assertEqual(g.reference_allele, "*38")
        self.assertTrue(any("reference allele for CYP2C19 is *38" in c for c in g.caveats))

    def test_dpyd_reference_genome_reports_c85_homozygous_as_normal_variant(self):
        """Why: at rs1801265 GRCh37 carries G, the c.85T>C base; DPYD counts variants against
        CPIC's reference row, so an all-reference genome is c.85T>C homozygous. It is
        normal activity, so it is listed separately and does not change the score."""
        g = self.gene(gene="DPYD")
        self.assertEqual(g.diplotypes, [])
        self.assertEqual((g.activity_score, g.phenotype), ("2.0", "Normal Metabolizer"))
        self.assertEqual(g.variants_found, [])
        self.assertEqual([(v.site, v.genotype, v.zygosity) for v in g.normal_variants_observed],
                         [("rs1801265", "G/G", "homozygous")])
        s = self.site_of(g, "rs1801265")
        self.assertEqual((s.call, s.genotype), ("assumed_reference", "G/G"))

    def test_single_variant_genes_on_reference_genome(self):
        """Why: single-site reports must show the assumed genotype with CPIC's labels, say
        the result rests on the absence of a call (D15), and not be rated high."""
        out = self.call()
        got = {g.gene: g for g in out.genes}
        want = {"VKORC1": ("C/C", None), "ABCG2": ("G/G", "Normal Function"),
                "CYP4F2": ("C/C", None)}
        for name, (gt, phen) in want.items():
            g = got[name]
            self.assertEqual(g.kind, "single_variant")
            self.assertEqual(g.site.genotype, gt)
            self.assertEqual(g.phenotype, phen)
            self.assertEqual(g.confidence, "moderate")
            self.assertTrue(any("rests on the absence of a variant call" in c
                                for c in g.caveats))


# ─── 2. CYP2C19 ──────────────────────────────────────────────────────────────
class Cyp2c19Tests(PgxCase):
    def test_bundle_coordinates_of_key_sites(self):
        """Why: a build or lifting error would silently misplace every CYP2C19 call."""
        s2, s17 = bsite("CYP2C19", "rs4244285"), bsite("CYP2C19", "rs12248560")
        self.assertEqual((s2["chrom"], s2["pos37"], s2["ref37"], s2["alts37"]),
                         ("10", 96541616, "G", ["A"]))
        self.assertEqual((s17["chrom"], s17["pos37"], s17["ref37"], s17["alts37"]),
                         ("10", 96521657, "C", ["T"]))

    def test_star1_star2(self):
        """Why: the commonest actionable CYP2C19 result; *38 must not appear without an A at
        rs3758581."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1")])
        self.assertEqual(self.dips(g), ["*1/*2"])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertNotIn("*38", " ".join(self.dips(g)))

    def test_star2_star2(self):
        """Why: homozygous no-function call is the Poor Metabolizer case for clopidogrel."""
        g = self.gene([row("CYP2C19", "rs4244285", "1/1")])
        self.assertEqual(self.dips(g), ["*2/*2"])
        self.assertEqual(g.phenotype, "Poor Metabolizer")

    def test_star1_star17(self):
        """Why: *17 increased function gives Rapid Metabolizer."""
        g = self.gene([row("CYP2C19", "rs12248560", "0/1")])
        self.assertEqual(self.dips(g), ["*1/*17"])
        self.assertEqual(g.phenotype, "Rapid Metabolizer")

    def test_star2_star17(self):
        """Why: one no-function and one increased-function allele is Intermediate."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1"), row("CYP2C19", "rs12248560", "0/1")])
        self.assertEqual(self.dips(g), ["*2/*17"])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")

    def test_realistic_star2_heterozygote_reports_the_conventional_call(self):
        """Why: the case that drove D17-D19. A real *2 carrier is het at rs4244285 and
        rs12769205, which fits *1/*2 (Intermediate) and *2/*35 (Poor). PharmCAT's
        Disclaimers Table 2 reports *1/*2, and its scoring rule says why: *1 is scored
        densely (DataManager.fixCyp2c19) so *1/*2 scores 38 while *2/*35 scores 4. The
        reported phenotype follows that call (D18), every alternative stays visible with
        CPIC's frequencies (D19), drugs are listed for the reported phenotype only, and
        confidence is capped at moderate because the diplotype itself is unresolved."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1"), row("CYP2C19", "rs12769205", "0/1")])
        self.assertEqual({d.diplotype: d.score for d in g.diplotypes},
                         {"*1/*2": 38, "*2/*35": 4})
        self.assertEqual([d.diplotype for d in g.diplotypes if d.conventional_call], ["*1/*2"])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertEqual(g.confidence, "moderate")
        self.assertEqual(g.phenotype_range, "Intermediate or Poor Metabolizer")
        self.assertEqual({c.phenotype for c in g.phenotype_candidates},
                         {"Intermediate Metabolizer", "Poor Metabolizer"})
        self.assertIn("*2/*35 (Poor Metabolizer), which cannot be ruled out", g.ambiguity)
        self.assertIn("standard pharmacogenomic tool reports", g.ambiguity)
        self.assertIn("same copy of the gene or on different copies", g.ambiguity)
        alt = next(d for d in g.diplotypes if d.diplotype == "*2/*35")
        self.assertEqual(alt.frequency_note, "*35: not observed in East Asian and European "
                         "samples, 1.6-3.2% in African American/Afro-Caribbean and "
                         "Sub-Saharan African samples (CPIC)")
        self.assertIsNone(g.diplotypes[0].frequency_note)     # not for the reported call
        clop = next(d for d in g.drugs if d.drug == "clopidogrel")
        self.assertIsNone(clop.applies_to_phenotypes)         # one reported phenotype
        self.assertEqual(clop.classification, RAW["genes"]["CYP2C19"]["drugs"][
            [x["drug"] for x in RAW["genes"]["CYP2C19"]["drugs"]].index("clopidogrel")][
            "classification"]["Intermediate Metabolizer"])
        self.assertEqual(g.drugs_note, "drugs are listed for Intermediate Metabolizer, the "
                         "phenotype of *1/*2; the alternative candidates would give Poor "
                         "Metabolizer")

    def test_tied_top_score_reports_no_phenotype(self):
        """Why: D18 reports the top-scoring candidate only when there is exactly one. Het
        at rs4244285, rs12769205 and rs17882687 fits *2/*15 (Intermediate) and *2/*35
        (Poor) with the same score, so nothing chooses between them: `phenotype` stays
        null, the range spans both, drugs are listed per candidate phenotype, and the
        wording must not claim the match score picked one."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1"), row("CYP2C19", "rs12769205", "0/1"),
                       row("CYP2C19", "rs17882687", "0/1")])
        self.assertEqual({d.diplotype: d.score for d in g.diplotypes},
                         {"*2/*15": 5, "*2/*35": 5})
        self.assertFalse(any(d.conventional_call for d in g.diplotypes))
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.phenotype_range, "Intermediate or Poor Metabolizer")
        self.assertEqual(g.confidence, "low")
        self.assertIn("match score does not choose between them", g.ambiguity)
        self.assertIn("several possible phenotypes", g.drugs_note)
        clop = next(d for d in g.drugs if d.drug == "clopidogrel")
        self.assertEqual(clop.applies_to_phenotypes,
                         ["Intermediate Metabolizer", "Poor Metabolizer"])
        for d in g.diplotypes:                       # every candidate is an alternative
            self.assertTrue(d.frequency_note, d.diplotype)

    def test_star38_only_with_an_A_at_rs3758581(self):
        """Why: *38 (CPIC's reference row) is real but only when the genome carries the
        GRCh38 reference base A at the inverted site."""
        g = self.gene([row("CYP2C19", "rs3758581", "0/1")])
        self.assertEqual(self.dips(g), ["*1/*38"])
        g = self.gene([row("CYP2C19", "rs3758581", "1/1")])
        self.assertEqual(self.dips(g), ["*38/*38"])
        self.assertTrue(any("*38" in c for c in g.caveats))

    def test_relevance_predicate_with_synthetic_classification(self):
        """Why: drugs listed per candidate must name only the phenotypes CPIC recommends
        something for; a pair that is No Recommendation for every candidate is absent."""
        def mutate(b):
            d = b["genes"]["CYP2C19"]["drugs"]
            base = {"rxnorm": None, "level": "A", "guideline_name": "t", "other_genes": [],
                    "guideline_url": "https://example.invalid/g"}
            d.append({**base, "drug": "zz-strong-im-only", "classification": {
                "Intermediate Metabolizer": {"general": "Strong"},
                "Poor Metabolizer": {"general": "No Recommendation"},
                "Normal Metabolizer": {"general": "No Recommendation"}}})
            d.append({**base, "drug": "zz-never", "classification": {
                "Intermediate Metabolizer": {"general": "No Recommendation"},
                "Poor Metabolizer": {"general": "No Recommendation"}}})
        self.local_bundle(mutate)
        g = self.gene([row("CYP2C19", "rs4244285", "0/1"), row("CYP2C19", "rs12769205", "0/1"),
                       row("CYP2C19", "rs17882687", "0/1")])          # tied: both phenotypes
        names = {d.drug: d for d in g.drugs}
        self.assertEqual(names["zz-strong-im-only"].applies_to_phenotypes,
                         ["Intermediate Metabolizer"])
        self.assertEqual(names["zz-strong-im-only"].classification,
                         {"Intermediate Metabolizer": "Strong"})
        self.assertNotIn("zz-never", names)
        normal = self.gene()
        self.assertNotIn("zz-strong-im-only", {d.drug for d in normal.drugs})


# ─── 3. TPMT ─────────────────────────────────────────────────────────────────
class TpmtTests(PgxCase):
    def test_star1_3a_versus_3b_3c(self):
        """Why: the textbook unphased ambiguity, and PharmCAT Disclaimers Table 1's first
        TPMT row: *1/*3A (Intermediate) is reported, *3B/*3C (Poor) cannot be ruled out.
        Both are returned, the reported phenotype is *1/*3A's (D18), the range still says
        Poor is possible, and thiopurine drugs are listed for Intermediate."""
        g = self.gene([row("TPMT", "rs1800460", "0/1"), row("TPMT", "rs1142345", "0/1")],
                      gene="TPMT")
        self.assertEqual(self.dips(g), ["*1/*3A", "*3B/*3C"])
        self.assertEqual([d.score for d in g.diplotypes], [47, 2])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertEqual(g.confidence, "moderate")
        self.assertEqual([c.phenotype for c in g.phenotype_candidates],
                         ["Intermediate Metabolizer", "Poor Metabolizer"])
        self.assertIn("*3B/*3C (Poor Metabolizer), which cannot be ruled out", g.ambiguity)
        self.assertEqual(g.phenotype_range, "Intermediate or Poor Metabolizer")
        self.assertIn("alternative candidates would give Poor Metabolizer", g.drugs_note)
        self.assertEqual({d.drug for d in g.drugs},
                         {"azathioprine", "mercaptopurine", "thioguanine"})

    def test_phenotype_range_formatting(self):
        """Why: the range is how a reader says "at least intermediate"; order is by
        severity, the shared word appears once, Indeterminate is left out, and an unknown
        name sorts last without crashing."""
        self.assertEqual(pgx.phenotype_range(["Poor Metabolizer", "Normal Metabolizer",
                                              "Intermediate Metabolizer"]),
                         "Normal, Intermediate or Poor Metabolizer")
        self.assertEqual(pgx.phenotype_range(["Poor Function", "Decreased Function"]),
                         "Decreased or Poor Function")
        self.assertIsNone(pgx.phenotype_range(["Indeterminate", "Poor Metabolizer"]))
        self.assertEqual(pgx.phenotype_range(["Zeta Metabolizer", "Poor Metabolizer"]),
                         "Poor Metabolizer or Zeta Metabolizer")


# ─── 4. CYP2C9 (activity score) ──────────────────────────────────────────────
class Cyp2c9Tests(PgxCase):
    def test_star1_star3(self):
        """Why: CYP2C9 phenotype comes from the summed activity score, keyed as CPIC keys
        its recommendations ("1.0")."""
        g = self.gene([row("CYP2C9", "rs1057910", "0/1")], gene="CYP2C9")
        self.assertEqual(self.dips(g), ["*1/*3"])
        self.assertEqual(g.diplotypes[0].activity_score, "1.0")
        self.assertEqual(g.phenotype, RAW["genes"]["CYP2C9"]["phenotypes"]["1.0"])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        cel = next(d for d in g.drugs if d.drug == "celecoxib")
        self.assertEqual(cel.classification,
                         RAW["genes"]["CYP2C9"]["drugs"][[x["drug"] for x in RAW["genes"][
                             "CYP2C9"]["drugs"]].index("celecoxib")]["classification"]["1.0"][
                             "general"])

    def test_the_drug_pair_carries_cpics_own_recommendation_for_the_called_phenotype(self):
        """Why: the owner asked for the recommendation text itself. Without it the model
        has only a strength label and a link, so on a client with no web search it has no
        dosing to give, and with one it has to go looking. The text is the one CPIC wrote
        for THIS phenotype (activity score 1.0), not the normal metabolizer's, and it
        comes with what the phenotype does to the drug."""
        g = self.gene([row("CYP2C9", "rs1057910", "0/1")], gene="CYP2C9")
        raw = next(x for x in RAW["genes"]["CYP2C9"]["drugs"] if x["drug"] == "celecoxib")
        cel = next(d for d in g.drugs if d.drug == "celecoxib")
        self.assertEqual(cel.recommendation, raw["recommendation"]["1.0"]["general"])
        self.assertEqual(cel.implication, raw["implication"]["1.0"]["general"])
        self.assertIn("lowest recommended starting dose", cel.recommendation)
        self.assertNotEqual(cel.recommendation, raw["recommendation"]["2.0"]["general"])
        normal = self.gene([], gene="CYP2C9")
        self.assertEqual(next(d for d in normal.drugs if d.drug == "celecoxib").recommendation,
                         raw["recommendation"]["2.0"]["general"])

    def test_several_possible_phenotypes_give_the_recommendation_per_phenotype(self):
        """Why: when the calls do not single out one phenotype the drug list spans the
        candidates, and one recommendation would silently be the wrong one for the
        others. Each text must stay under the key it belongs to, like `classification`."""
        pair = {"drug": "x", "level": "A", "classification": {"1.0": {"general": "Moderate"},
                                                              "2.0": {"general": "Strong"}},
                "recommendation": {"1.0": {"general": "lower dose"},
                                   "2.0": {"general": "standard dose"}},
                "implication": {"1.0": {"general": "reduced metabolism"}}}
        gd = mock.Mock(drugs=[pair])
        (d,) = pgx.drugs_for_keys(gd, ["1.0", "2.0"], "scores")
        self.assertEqual(d.recommendation, {"1.0": "lower dose", "2.0": "standard dose"})
        self.assertEqual(d.implication, {"1.0": "reduced metabolism"})
        self.assertEqual(d.applies_to_scores, ["1.0", "2.0"])
        (one,) = pgx.drugs_for_keys(gd, ["1.0"], "scores")
        self.assertEqual((one.recommendation, one.implication),
                         ("lower dose", "reduced metabolism"))

    def test_candidates_with_different_scores_union_drugs(self):
        """Why: one phenotype can span several activity scores whose recommendations
        differ; the drug list must cover every candidate score and say so (test-local
        bundle: *3 set to 0.5 and a synthetic *X = rs1799853 + rs1057910 at 0.5, so a
        double het fits *1/*X (1.5) and *2/*3 (1.0), both Intermediate)."""
        s2, s3 = bsite("CYP2C9", "rs1799853"), bsite("CYP2C9", "rs1057910")

        def mutate(b):
            al = b["genes"]["CYP2C9"]["alleles"]
            al["*3"]["activity"] = "0.5"
            al["*3"]["function"] = "Decreased function"
            al["*X"] = {"function": "Decreased function", "activity": "0.5",
                        "defs": {s2["id"]: s2["alts37"][0], s3["id"]: s3["alts37"][0]}}
        self.local_bundle(mutate)
        g = self.gene([row("CYP2C9", "rs1799853", "0/1"), row("CYP2C9", "rs1057910", "0/1")],
                      gene="CYP2C9")
        self.assertEqual(sorted(self.dips(g)), ["*1/*X", "*2/*3"])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertIn("several activity scores", g.drugs_note)
        cel = next(d for d in g.drugs if d.drug == "celecoxib")
        self.assertEqual(cel.applies_to_scores, ["1.0", "1.5"])


# ─── 5. SLCO1B1 ──────────────────────────────────────────────────────────────
class Slco1b1Tests(PgxCase):
    def test_fallback_when_no_star_pair_fits(self):
        """Why: SLCO1B1 has many rare alleles; when no star pair fits, PharmCAT falls back
        to rs4149056 alone, and so do we, with low confidence and no top-level phenotype."""
        g = self.gene([row("SLCO1B1", "rs4149056", "0/1"), row("SLCO1B1", "rs185905373", "0/1"),
                       row("SLCO1B1", "rs556524705", "0/1")], gene="SLCO1B1")
        self.assertEqual(g.diplotypes, [])
        self.assertIsNone(g.phenotype)
        self.assertEqual((g.fallback.site, g.fallback.genotype, g.fallback.interpretation),
                         ("rs4149056", "T/C", "Decreased Function"))
        self.assertEqual(g.confidence, "low")
        self.assertIn("single-site", g.drugs_note)
        self.assertIn("simvastatin", {d.drug for d in g.drugs})

    def test_fallback_when_candidates_have_no_phenotype(self):
        """Why: an allele CPIC has not assigned a function (*50) leaves every candidate
        without a phenotype, which is also a fallback condition."""
        g = self.gene([row("SLCO1B1", "rs200331427", "0/1")], gene="SLCO1B1")
        self.assertEqual(self.dips(g), ["*1/*50"])
        self.assertIsNone(g.diplotypes[0].phenotype)
        self.assertEqual(g.fallback.interpretation, "Normal Function")
        self.assertEqual(g.confidence, "low")

    def test_key_site_shown_with_star_candidates(self):
        """Why: rs4149056 drives statin myopathy; its genotype is always visible."""
        g = self.gene([row("SLCO1B1", "rs4149056", "0/1"), row("SLCO1B1", "rs2306283", "0/1")],
                      gene="SLCO1B1")
        self.assertEqual(g.rs4149056_genotype, "T/C")
        self.assertIsNone(g.fallback)
        self.assertEqual(self.dips(g), ["*1/*15", "*5/*37"])


# ─── 6. DPYD ─────────────────────────────────────────────────────────────────
class DpydTests(PgxCase):
    def test_a_row_at_rs1801265_reports_fewer_c85_copies(self):
        """Why: variant copies are counted against CPIC's reference row (A), not GRCh37."""
        g = self.gene([row("DPYD", "rs1801265", "0/1")], gene="DPYD")
        self.assertEqual([(v.site, v.zygosity) for v in g.normal_variants_observed],
                         [("rs1801265", "heterozygous")])
        g = self.gene([row("DPYD", "rs1801265", "1/1")], gene="DPYD")
        self.assertEqual(g.normal_variants_observed, [])
        self.assertEqual(g.activity_score, "2.0")

    def test_decreased_function_variant(self):
        """Why: c.2846A>T het is a classic fluoropyrimidine toxicity variant: score 1.5,
        Intermediate, no diplotype string, and the phase note."""
        g = self.gene([row("DPYD", "rs67376798", "0/1")], gene="DPYD")
        self.assertEqual(g.diplotypes, [])
        self.assertEqual((g.activity_score, g.phenotype), ("1.5", "Intermediate Metabolizer"))
        self.assertEqual([(v.allele, v.zygosity) for v in g.variants_found],
                         [("c.2846A>T", "heterozygous")])
        self.assertTrue(any("does not depend on phase" in c for c in g.caveats))
        self.assertTrue(g.phase_note)
        self.assertEqual(g.confidence, "high")
        self.assertEqual({d.drug for d in g.drugs}, {"capecitabine", "fluorouracil"})

    def test_hapb3_intronic_alone_and_with_exonic(self):
        """Why: HapB3 is scored from rs75017182; alone it is CPIC's c.1129-5923C>G, with the
        exonic rs56038477 it is HapB3; either way one copy at 0.5 (never 1.0), and the
        intronic-only call is a defined allele, not a discordance."""
        g = self.gene([row("DPYD", "rs75017182", "0/1")], gene="DPYD")
        self.assertEqual([v.allele for v in g.variants_found], [INTRONIC])
        self.assertEqual((g.activity_score, g.confidence), ("1.5", "high"))
        g = self.gene([row("DPYD", "rs75017182", "0/1"), row("DPYD", "rs56038477", "0/1")],
                      gene="DPYD")
        self.assertEqual([v.allele for v in g.variants_found], [HAPB3])
        self.assertEqual(g.activity_score, "1.5")

    def test_exonic_without_intronic_is_not_scored(self):
        """Why: rs56038477 T with rs75017182 read as reference matches no CPIC allele."""
        g = self.gene([row("DPYD", "rs56038477", "0/1")], gene="DPYD")
        self.assertEqual(g.variants_found, [])
        self.assertEqual(g.activity_score, "2.0")
        self.assertTrue(any("rs56038477" in c and "not scored" in c for c in g.caveats))

    def test_exonic_proxy_when_intronic_unread(self):
        """Why: PharmCAT falls back to the exonic proxy when the intronic site is missing;
        the unread site defines a decreased allele, so the score is a floor."""
        g = self.gene([row("DPYD", "rs75017182", "./."), row("DPYD", "rs56038477", "0/1")],
                      gene="DPYD")
        self.assertEqual([v.allele for v in g.variants_found], [HAPB3])
        self.assertEqual(g.activity_label, "at least as low as 1.5")
        self.assertEqual(g.confidence, "low")
        self.assertTrue(any("inferred from rs56038477" in c for c in g.caveats))

    def test_two_heterozygous_decreased_variants(self):
        """Why: CPIC assumes two decreased variants sit on different copies; that is an
        assumption on unphased data, so confidence is capped at moderate."""
        g = self.gene([row("DPYD", "rs75017182", "0/1"), row("DPYD", "rs67376798", "0/1")],
                      gene="DPYD")
        self.assertEqual(g.activity_score, "1.0")
        self.assertEqual(g.phenotype, RAW["genes"]["DPYD"]["phenotypes"]["1.0"])
        self.assertEqual(g.confidence, "moderate")
        self.assertTrue(any("different copies" in c for c in g.caveats))

    def test_undetermined_decreased_site_withholds_a_normal_score(self):
        """Why: an unread site that defines a no/decreased-function allele means a normal
        DPYD result cannot be concluded (D5)."""
        g = self.gene([row("DPYD", "rs67376798", "./.")], gene="DPYD")
        self.assertIsNone(g.phenotype)
        self.assertIsNone(g.activity_score)
        self.assertEqual(g.activity_label,
                         "not determined: site rs67376798 (no_call) could not be read")
        self.assertEqual(g.drugs, [])
        self.assertEqual(g.confidence, "low")

    def test_no_non_numeric_dpyd_activity_in_bundle(self):
        """Why: the n/a path exists for CPIC's non-numeric values; DPYD has none today, so
        if CPIC adds one this test flags that the path needs a real-bundle test."""
        self.assertEqual(RAW["counts"]["non_numeric_activity_alleles"]["DPYD"], 0)


# ─── 7. repeats, indels, multi-allelic rows ──────────────────────────────────
class RepeatAndIndelTests(PgxCase):
    def ugt(self, rows):
        s = bsite("UGT1A1", "rs3064744")
        rr = [(s["chrom"], s["pos37"], R, A, gt, 30, 50, "PASS") for R, A, gt in rows]
        g = self.gene(rr, gene="UGT1A1")
        return g, self.site_of(g, "rs3064744")

    def test_split_minimal_rows_rebuild_star28_star37(self):
        """Why: a per-record normalised genome stores TA8 and TA9 as C>CAT and C>CATAT in
        separate rows; they must combine to *28/*37, flagged low confidence (repeat)."""
        s = bsite("UGT1A1", "rs3064744")
        self.assertEqual((s["ref37"], s["alts37"]), ("CAT", ["C", "CATAT", "CATATAT"]))
        g, site = self.ugt([("C", "CAT", "0/1"), ("C", "CATAT", "0/1")])
        self.assertEqual(site.genotype, "CATAT/CATATAT")
        self.assertEqual(site.quality, "low_confidence")
        self.assertEqual(self.dips(g), ["*28/*37"])
        self.assertTrue(any("short tandem repeat" in c for c in g.caveats))
        self.assertEqual(g.confidence, "moderate")

    def test_shared_ref_spellings_also_accepted(self):
        """Why: the positions-VCF spelling (CAT>CATAT) is the same allele as C>CAT."""
        g, site = self.ugt([("CAT", "CATAT", "0/1"), ("CAT", "CATATAT", "0/1")])
        self.assertEqual(self.dips(g), ["*28/*37"])

    def test_three_copies_conflict(self):
        """Why: more than two allele copies at one site is impossible; never guess."""
        g, site = self.ugt([("C", "CAT", "1/1"), ("C", "CATAT", "0/1")])
        self.assertEqual(site.call, "conflicting")

    def test_mixed_forms_deletion_plus_insertion(self):
        """Why: a long-REF deletion row and a minimal insertion row are one deletion copy
        and one TA8 copy, not a REF mismatch."""
        g, site = self.ugt([("CAT", "C", "0/1"), ("C", "CAT", "0/1")])
        self.assertEqual(site.genotype, "C/CATAT")
        self.assertEqual(self.dips(g), ["*28/*36"])

    def test_unlisted_repeat_length_is_unexpected(self):
        """Why: a repeat length no definition uses must not be matched to the nearest one."""
        g, site = self.ugt([("C", "CATATAT", "0/1")])
        self.assertEqual(site.call, "unexpected_allele")

    def test_nudt15_insertion_both_spellings(self):
        """Why: NUDT15's GAGTCG repeat insertion appears in minimal or shared-REF form."""
        s = bsite("NUDT15", "rs746071566")
        ins = "AGGAGTCGGAGTC"
        for R, A in (("A", "AGGAGTC"), ("AGGAGTC", ins)):
            g = self.gene([(s["chrom"], s["pos37"], R, A, "0/1", 30, 50, "PASS")],
                          gene="NUDT15")
            self.assertEqual(self.site_of(g, "rs746071566").genotype, f"AGGAGTC/{ins}")

    def test_split_placeholder_can_use_the_insertions_minimal_reference(self):
        """A normalized insertion and its placeholder may share only the anchor base."""
        for gene, rsid, alt in (("UGT1A1", "rs3064744", "CATAT"),
                                ("NUDT15", "rs746071566", "AGGAGTCGGAGTC")):
            s = bsite(gene, rsid)
            ref = s["ref37"]
            minimal = s["min"][alt]
            for R, A in (minimal, (ref, alt)):
                variant = row(gene, rsid, "0/1", ref=R, alt=A)
                for gt, dp, expected in (("0/0", 30, f"{ref}/{alt}"),
                                         ("0/0", 40, f"{ref}/{ref}"),
                                         ("0/1", 30, None)):
                    p = row(gene, rsid, gt, ref=minimal[0], alt="<NON_REF>", dp=dp)
                    for pair in ([variant, p], [p, variant]):
                        with self.subTest(gene=gene, rows=pair):
                            g = self.gene(pair, gene=gene)
                            site = self.site_of(g, rsid)
                            self.assertEqual(site.call, "measured" if expected else "unexpected_allele")
                            self.assertEqual(site.genotype, expected)
                            self.assertEqual("repeated calls" in " ".join(g.caveats), dp == 40)

    def test_anchor_alone_cannot_confirm_a_repeat(self):
        """A minimal REF only applies beside the matching concrete insertion."""
        for rows in ([("C", "<NON_REF>", "0/0")],
                     [("CAT", "C", "0/1"), ("C", "<NON_REF>", "0/0")],
                     [("C", "CAT", "0/1"), ("CG", "<NON_REF>", "0/0")]):
            _, site = self.ugt(rows)
            self.assertEqual(site.call, "unexpected_allele")
            self.assertIsNone(site.genotype)


class SiteResolutionTests(PgxCase):
    def test_ignore_only_row_is_resolved_as_no_row(self):
        """Why: an anchored indel at an SNV site belongs to another variant; the SNV site
        falls back to the WGS assumption rather than becoming undetermined."""
        s = bsite("CYP2C19", "rs4244285")
        g = self.gene([(s["chrom"], s["pos37"], "G", "GA", "0/1", 30, 50, "PASS")])
        self.assertEqual(self.site_of(g, "rs4244285").call, "assumed_reference")

    def test_ref_mismatch_wins_over_match(self):
        """Why: a disagreeing reference base means strand or build trouble; never call."""
        s = bsite("CYP2C19", "rs4244285")
        with self.assertLogs("genoscope.pgx", level="ERROR") as cm:
            g = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                           (s["chrom"], s["pos37"], "T", "C", "0/1", 30, 50, "PASS")])
            self.gene([(s["chrom"], s["pos37"], "T", "C", "0/1", 30, 50, "PASS")])
        self.assertEqual(self.site_of(g, "rs4244285").call, "ref_mismatch")
        self.assertEqual(len(cm.output), 1)          # logged once per site per process

    def test_unexpected_wins_over_match(self):
        """Why: a third allele at a site makes the genotype unknowable."""
        s = bsite("CYP2C19", "rs4244285")
        g = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                       (s["chrom"], s["pos37"], "G", "*", "0/1", 30, 50, "PASS")])
        self.assertEqual(self.site_of(g, "rs4244285").call, "unexpected_allele")

    def test_any_low_confidence_matching_row_marks_site(self):
        """Why: the cautious reading when two rows describe one site."""
        s = bsite("UGT1A1", "rs887829")
        g = self.gene([row("UGT1A1", "rs887829", "0/1", dp=3), row("UGT1A1", "rs887829", "0/0")],
                      gene="UGT1A1")
        self.assertEqual(self.site_of(g, "rs887829").quality, "low_confidence")
        self.assertEqual(s["ref37"], self.site_of(g, "rs887829").ref37)

    def test_row_classification_rules(self):
        """Why: each rule keeps a row from being misread (spec rules a-f)."""
        snv = bsite("CYP2C19", "rs4244285")
        other = {**snv, "id": "x", "ref37": "GT", "alts37": ["G"], "min": {"G": ["GT", "G"]},
                 "type": "indel"}
        self.assertEqual(pgx.classify_row("G", "GA", snv, []), ("ignore", None))
        self.assertEqual(pgx.classify_row("GT", "G", snv, [other])[0], "ignore")
        self.assertEqual(pgx.classify_row("G", "<NON_REF>", snv, []), ("match", "G"))
        self.assertEqual(pgx.classify_row("G", "*", snv, [])[0], "unexpected_allele")
        self.assertEqual(pgx.classify_row("T", "A", snv, [])[0], "ref_mismatch")
        self.assertEqual(pgx.classify_row("GTT", "G", snv, [])[0], "ignore")
        self.assertEqual(pgx.classify_row("G", "C", snv, [])[0], "unexpected_allele")

    def test_haploid_gt_is_no_call(self):
        """Why: a haploid call on an autosome is not a heterozygote."""
        g = self.gene([row("CYP2C19", "rs4244285", "1")])
        self.assertEqual(self.site_of(g, "rs4244285").call, "no_call")

    def test_low_confidence_contributing_call_lowers_confidence(self):
        """Why: a variant call with low depth is weak evidence; confidence says so."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1", dp=4)])
        self.assertEqual(self.site_of(g, "rs4244285").quality, "low_confidence")
        self.assertEqual(g.confidence, "moderate")
        g = self.gene([row("CYP2C19", "rs4244285", "0/1", filt="LowQual")])
        self.assertEqual(g.confidence, "moderate")

    def test_unknown_dp_gq(self):
        """A VCF without DP or GQ yields NULL measurements, not low quality."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1", dp=None, gq=None)])
        self.assertEqual(self.site_of(g, "rs4244285").quality, "ok")
        self.assertEqual(g.confidence, "high")

    def test_bare_chrom_rows_are_read(self):
        """Why: test fixtures and some genomes store bare contigs."""
        g = self.gene([row("CYP2C19", "rs4244285", "0/1")], chr_prefix=False)
        self.assertEqual(self.dips(g), ["*1/*2"])


class UndeterminedNamingTests(PgxCase):
    def test_null_rsid_site_named_by_position_and_not_covered_counted(self):
        """Why: sites without rsIDs must still be identifiable and drillable, while the
        hundreds of plain not-covered sites stay a count."""
        s = next(x for x in RAW["genes"]["CYP2C9"]["sites"] if not x.get("rsid"))
        r = (s["chrom"], s["pos37"], s["ref37"], s["alts37"][0], "./.", 30, 50, "PASS")
        out = self.call([r], gene="CYP2C9", wgs=False)
        g = out.genes[0]
        label = f"{s['chrom']}:{s['pos37']} (no_call)"
        cav = next(c for c in g.caveats if c.startswith("could not be read"))
        self.assertIn(label, cav)
        self.assertIn(f"{g.sites_total - 1} defining sites not covered", cav)
        self.assertIn(f'query_variant(chrom="{s["chrom"]}", pos={s["pos37"]})', g.next)
        self.assertEqual(sum(1 for x in g.sites if x.call == "not_covered"), g.sites_total - 1)

    def test_named_sites_capped_at_ten(self):
        """Why: a long list of unread sites would drown the caveats."""
        sites = [x for x in RAW["genes"]["CYP2C9"]["sites"] if x.get("rsid")][:12]
        rows = [(s["chrom"], s["pos37"], s["ref37"], s["alts37"][0], "./.", 30, 50, "PASS")
                for s in sites]
        self.make_genome(rows, wgs=False)
        out = pgx._pharmacogenomics(None)
        g = next(x for x in out.genes if x.gene == "CYP2C9")
        cav = next(c for c in g.caveats if c.startswith("could not be read"))
        self.assertIn("and 2 more", cav)
        self.assertLessEqual(len(out.model_dump_json()), 50_000)
        self.assertEqual(sum(1 for x in g.sites if x.call == "no_call"), 12)


# ─── 8. single-variant genes ─────────────────────────────────────────────────
class SingleVariantTests(PgxCase):
    def test_measured_heterozygotes(self):
        """Why: VKORC1 and CYP4F2 have no CPIC phenotype (warfarin uses genotypes
        directly) and must say so; ABCG2 has one; no dose is invented. Since the owner
        asked for CPIC's recommendation text in the response, a dose figure may appear,
        but only inside a drug pair's `recommendation` or `implication`, which are CPIC's
        words: everything this tool writes itself still carries none, and warfarin, which
        has no per-phenotype recommendation, gets no text at all."""
        out = self.call([row("VKORC1", "rs9923231", "0/1"), row("ABCG2", "rs2231142", "0/1"),
                         row("CYP4F2", "rs2108622", "0/1")])
        got = {g.gene: g for g in out.genes}
        v = got["VKORC1"]
        self.assertEqual(v.allele_labels, ["rs9923231 reference (C)", "rs9923231 variant (T)"])
        self.assertIsNone(v.phenotype)
        self.assertIn("not applicable to the warfarin guideline", v.phenotype_note)
        self.assertEqual(v.confidence, "high")
        self.assertEqual(got["ABCG2"].phenotype, "Decreased Function")
        self.assertIsNone(got["CYP4F2"].phenotype)
        self.assertEqual(got["CYP4F2"].allele_labels,
                         ["rs2108622 reference (C)", "rs2108622 variant (T)"])
        own = out.model_copy(deep=True)
        for g in own.genes:
            for d in g.drugs:
                d.recommendation = d.implication = None
        text = own.model_dump_json().lower()
        for word in (" mg", "dose of", "dosing:"):
            self.assertNotIn(word, text)
        warf = next(d for d in v.drugs if d.drug == "warfarin")
        self.assertIsNone(warf.classification)
        self.assertIsNone(warf.recommendation)
        self.assertTrue(warf.guideline_url)

    def test_supplied_single_site_and_old_payloads(self):
        from pydantic import ValidationError

        site = bsite("ABCG2", "rs2231142")
        pos = site["pos37"]
        genome = self.make_genome(wgs=False)
        bed = Path(genome).with_suffix(".bed")
        bed.write_text(f"{site['chrom']}\t{pos-1}\t{pos}\t30\n")
        build_callable_regions.build(bed, genome)
        g, = self.call_mcp({"gene": "ABCG2"})["genes"]
        self.assertEqual((g["site"]["origin"], g["site"]["call"]),
                         ("supplied_depth", "supplied_reference"))
        self.assertEqual((g["sites_measured"], g["sites_supplied_reference"], g["confidence"]),
                         (0, 1, "moderate"))
        self.assertIn("inferred", " ".join(g["caveats"]))
        legacy = dict(g, sites_measured=1)
        del legacy["sites_supplied_reference"]
        with self.assertRaises(ValidationError):
            pgx.PgxGene.model_validate(legacy)
        with self.assertRaises(ValidationError):
            pgx.PgxGene.model_validate(dict(g, sites_measured=True))

    def test_undetermined_single_site(self):
        """Why: with no row on a non-WGS genome nothing is known."""
        g = self.gene(gene="VKORC1", wgs=False)
        self.assertEqual(g.confidence, "not_determined")
        self.assertEqual(g.site.call, "not_covered")

    def test_low_quality_measured_is_moderate(self):
        """Why: a weak measured call should not read as high confidence."""
        g = self.gene([row("ABCG2", "rs2231142", "0/1", gq=5)], gene="ABCG2")
        self.assertEqual(g.confidence, "moderate")


# ─── 10. non-WGS genomes, tracks, withholding ────────────────────────────────
class NonWgsTests(PgxCase):
    def test_non_wgs_genome_assumes_nothing_and_calls_nothing_normal(self):
        """Why: on a panel or exome upload a missing row is not evidence of reference
        (D5); no gene may be called normal."""
        out = self.call([row("CYP2C19", "rs4244285", "0/1")], wgs=False)
        self.assertEqual(out.genome.reference_assumption, "none")
        for g in out.genes:
            self.assertEqual(g.sites_assumed, 0, g.gene)
            self.assertIn(g.confidence, ("low", "not_determined"), g.gene)
            self.assertNotIn(g.phenotype, ("Normal Metabolizer", "Normal Function"), g.gene)
        tp = next(g for g in out.genes if g.gene == "TPMT")
        self.assertEqual((tp.diplotypes, tp.diplotypes_total, tp.phenotype, tp.drugs),
                         ([], 0, None, []))
        self.assertEqual(tp.drugs_note, "phenotype unresolved: no defining site could be read")
        self.assertEqual(tp.confidence, "not_determined")

    def test_withheld_normal_on_wgs_with_one_no_call(self):
        """Why: when every candidate is normal but a defining site is unread, a normal
        result cannot be concluded (D5). rs753545734 is used because losing it leaves only
        *1/*1; losing rs1142345 would open *3C and make the candidates disagree instead."""
        g = self.gene([row("TPMT", "rs753545734", "./.")], gene="TPMT")
        self.assertIsNone(g.phenotype)
        self.assertEqual([c.phenotype for c in g.phenotype_candidates], ["Normal Metabolizer"])
        self.assertIsNone(g.phenotype_range)
        self.assertEqual(g.drugs, [])
        self.assertEqual(g.drugs_note, "phenotype withheld: site rs753545734 (no_call) could "
                         "not be read, so a normal result cannot be concluded; drug guidance "
                         "is not listed")
        self.assertEqual(g.confidence, "low")

    def test_withheld_normal_with_track_gap(self):
        """Why: the same rule with a coverage track that misses one site."""
        sites = RAW["genes"]["TPMT"]["sites"]
        track = [(s["chrom"], s["pos37"], s["pos37"] + len(s["ref37"]) - 1, "callable")
                 for s in sites if s.get("rsid") != "rs753545734"]
        g = self.gene(gene="TPMT", wgs=False, track=track)
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.drugs_note, "phenotype withheld: 1 defining site not covered by "
                         "this genome could not be read, so a normal result cannot be "
                         "concluded; drug guidance is not listed")

    def test_legacy_track_infers_reference_with_unknown_origin(self):
        """A legacy mean cannot distinguish supplied status from derived callability."""
        sites = RAW["genes"]["TPMT"]["sites"]
        track = [(s["chrom"], s["pos37"], s["pos37"] + len(s["ref37"]) - 1, "callable")
                 for s in sites]
        out = self.call(gene="TPMT", wgs=False, track=track)
        g = out.genes[0]
        self.assertEqual((g.sites_measured, g.sites_supplied_reference, g.sites_supplied_unknown),
                         (0, 45, 45))
        self.assertEqual({s.origin for s in g.sites}, {"supplied_unknown"})
        self.assertIn("unknown", " ".join(g.caveats))
        self.assertEqual(g.phenotype, "Normal Metabolizer")
        self.assertEqual(out.genome.reference_assumption, "coverage_track")

    def test_tpmt_evidence_partition_and_quality(self):
        sites = RAW["genes"]["TPMT"]["sites"]
        rows = [(s["chrom"], s["pos37"], s["ref37"], s["alts37"][0],
                 "0/0", 30, 99, "PASS") for s in sites]
        for n, weak, confidence in ((0, False, "moderate"), (1, False, "high"),
                                    (1, True, "moderate"), (45, False, "high")):
            with self.subTest(n=n, weak=weak):
                records = rows[:n]
                if weak:
                    records[0] = (*records[0][:-3], 3, 99, "PASS")
                genome = self.make_genome(records, wgs=False)
                bed = Path(genome).with_suffix(".bed")
                forms = ["callable", "30", "callable\t30", "callable\t1", "callable\t."]
                bed.write_text("".join(
                    f"{s['chrom']}\t{s['pos37']-1}\t{s['pos37']}\t{forms[i%5]}\n"
                    for i, s in enumerate(sites)))
                build_callable_regions.build(bed, genome)
                g, = pgx._pharmacogenomics("TPMT").genes
                compact = next(x for x in pgx._pharmacogenomics(None).genes if x.gene == "TPMT")
                self.assertEqual(g.model_dump(exclude={"sites"}), compact.model_dump(exclude={"sites"}))
                self.assertEqual(g.confidence, confidence)
                self.assertEqual((g.sites_measured, g.sites_supplied_reference, g.sites_assumed,
                                  g.sites_undetermined), (n, 45-n, 0, 0))
                self.assertEqual((g.sites_supplied_explicit, g.sites_supplied_depth,
                                  g.sites_supplied_unknown),
                                 (36-n, 9, 0) if n < 45 else (0, 0, 0))
                for i, site in enumerate(g.sites):
                    if i < n:
                        self.assertEqual((site.call, site.origin), ("measured", "row"))
                        self.assertEqual(site.quality, "low_confidence" if weak else "ok")
                    else:
                        self.assertEqual((site.call, site.quality), ("supplied_reference", None))
                        self.assertEqual(site.origin, "supplied_depth" if i%5 == 1
                                         else "supplied_explicit")
                if n < 45:
                    self.assertIn("inferred", " ".join(compact.caveats))
                    self.assertIn("supplied", " ".join(compact.caveats))
                self.assertTrue(g.drugs)

    def test_estimated_or_filtered_single_site_is_never_measured(self):
        site = bsite("ABCG2", "rs2231142")
        pos, chrom = site["pos37"], site["chrom"]
        for wgs, status, call, origin in ((False, "callable", "not_covered", "estimated"),
                                          (True, "callable", "assumed_reference", "estimated"),
                                          (True, "filtered", "no_call", "filtered"),
                                          (True, "no_coverage", "not_covered", "no_coverage")):
            with self.subTest(wgs=wgs, status=status):
                genome = self.make_genome(wgs=wgs, track=[(chrom, pos, pos, status)])
                with contextlib.closing(sqlite3.connect(genome)) as db, db:
                    stamp_coverage(db, source="estimated")
                g, = pgx._pharmacogenomics("ABCG2").genes
                self.assertEqual((g.site.call, g.site.origin, g.sites_measured), (call, origin, 0))
                self.assertEqual(g.sites_estimated, int(call == "assumed_reference"))
                self.assertEqual(g.sites_filtered, int(status == "filtered"))
                self.assertEqual(g.confidence, "moderate" if g.sites_assumed else "not_determined")

    def test_lookup_gap_gives_null_phenotype_low_confidence(self):
        """Why: CPIC has no phenotype for some function pairs; never invent one. The real
        bundle has no gap today, so a test-local copy nulls one."""
        def mutate(b):
            g = b["genes"]["CYP3A5"]
            g["phenotypes"]["No function / Normal function"] = None
            g["phenotype_gaps"]["No function / Normal function"] = "synthetic gap"
        self.local_bundle(mutate)
        g = self.gene([row("CYP3A5", "rs776746", "0/1")], gene="CYP3A5")
        self.assertEqual(self.dips(g), ["*1/*3"])
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.confidence, "low")
        self.assertEqual(g.drugs, [])
        self.assertIn("synthetic gap", g.drugs_note)
        self.assertIn("No function / Normal function", g.drugs_note)

    def test_null_function_allele_gives_no_phenotype(self):
        """Why: CPIC has not assigned a function to some new alleles (CYP2C9 *76-*94);
        a carrier must not be phenotyped, nor silently called *1."""
        al = RAW["genes"]["CYP2C9"]["alleles"]["*80"]
        sid, base = next(iter(al["defs"].items()))
        s = next(x for x in RAW["genes"]["CYP2C9"]["sites"] if x["id"] == sid)
        g = self.gene([(s["chrom"], s["pos37"], s["ref37"], base, "0/1", 30, 50, "PASS")],
                      gene="CYP2C9")
        self.assertIn("*1/*80", self.dips(g))
        self.assertIsNone(g.phenotype)
        self.assertIn("has not assigned a function", g.drugs_note)


class ManyCandidatesTests(PgxCase):
    def test_agreeing_candidates_report_phenotype_moderate(self):
        """Why: several diplotypes that agree still give a phenotype, at moderate."""
        g = self.gene([row("SLCO1B1", "rs4149056", "0/1"), row("SLCO1B1", "rs2306283", "0/1")],
                      gene="SLCO1B1")
        self.assertEqual(g.phenotype, "Decreased Function")
        self.assertEqual(g.confidence, "moderate")
        self.assertEqual(g.diplotypes_total, 2)

    def test_more_than_twenty_candidates_truncate(self):
        """Why: an unread site can leave dozens of pairs; list 20, keep the true count."""
        g = self.gene([row("TPMT", "rs1142345", "0/1")], gene="TPMT", wgs=False)
        self.assertGreater(g.diplotypes_total, 20)
        self.assertEqual(len(g.diplotypes), 20)
        self.assertTrue(any(f"{g.diplotypes_total} diplotypes fit" in c for c in g.caveats))


# ─── 11/12. arguments, errors, bundle failures ───────────────────────────────
class ArgumentAndErrorTests(PgxCase):
    def test_gene_filter_lists_all_sites_case_insensitively(self):
        """Why: gene= is the drill-down and the documented way to page."""
        out = self.call(gene="cyp2c9")
        self.assertEqual([g.gene for g in out.genes], ["CYP2C9"])
        self.assertEqual(len(out.genes[0].sites), out.genes[0].sites_total)
        self.assertEqual(out.not_callable, [])

    def test_unknown_gene_is_structured_not_found(self):
        """Why: through the registry the error must arrive as data, not a ToolError."""
        self.make_genome()
        res = self.call_mcp({"gene": "NOPE"})
        self.assertEqual(res["error_type"], "not_found")
        self.assertIn("CYP2C19", res["message"])
        self.assertIn("CYP2D6", res["message"])

    def test_cyp2d6_is_not_callable_never_called(self):
        """Why: an SNV-only CYP2D6 diplotype could hide copy-number changes (D4)."""
        out = self.call(gene="CYP2D6")
        self.assertEqual(out.genes, [])
        self.assertEqual([n.gene for n in out.not_callable], ["CYP2D6"])
        self.assertIn("copy-number", out.not_callable[0].reason)
        out = self.call()
        self.assertIn("CYP2D6", [n.gene for n in out.not_callable])
        self.assertNotIn("CYP2D6", [g.gene for g in out.genes])
        self.assertFalse(set(pgx.NOT_CALLABLE) & set(pgx.SUPPORTED_GENES))

    def test_missing_bundle_is_structured_not_available(self):
        """Why: a missing data file must degrade to a clear message, never a crash."""
        self.make_genome()
        pgx.PANEL_PATH = os.path.join(self.tmpdir(), "absent.json")
        res = self.call_mcp({})
        self.assertEqual(res["error_type"], "not_available")
        self.assertIn("pharmacogenomics reference bundle is unavailable", res["message"])
        self.assertIn("build_pgx_data.py", res["message"])

    def test_invalid_bundles(self):
        """Why: bad JSON, wrong shape or a newer schema must each give not_available."""
        self.make_genome()
        for text in ("{not json", json.dumps({"genes": []}),
                     json.dumps({**RAW, "schema_version": pgx.SCHEMA_VERSION + 1})):
            path = os.path.join(self.tmpdir(), "p.json")
            with open(path, "w") as fh:
                fh.write(text)
            pgx.PANEL_PATH, pgx._BUNDLE_CACHE = path, None
            res = self.call_mcp({})
            self.assertEqual(res["error_type"], "not_available", text[:30])

    def test_malformed_gene_is_dropped_and_named(self):
        """Why: one bad gene must not take down the others; asking for it says why."""
        self.local_bundle(lambda b: b["genes"]["TPMT"]["alleles"]["*3A"].pop("function"))
        out = self.call()
        self.assertNotIn("TPMT", [g.gene for g in out.genes])
        self.assertTrue(any("TPMT" in n and "function" in n for n in out.notes))
        res = self.call_mcp({"gene": "TPMT"})
        self.assertEqual(res["error_type"], "not_available")
        self.assertIn("TPMT", res["message"])

    def test_skew_skipped_alleles_caveat(self):
        """Why: CPIC alleles newer than the pinned PharmCAT positions are not covered; a
        carrier could be read as reference, so the gene says so (D16)."""
        g = self.gene(gene="CYP2C19")
        cav = next(c for c in g.caveats if c.startswith("newer alleles are not covered"))
        skew = [s for s in RAW["genes"]["CYP2C19"]["skipped_alleles"]
                if s["reason"].startswith("defining site absent")]
        self.assertIn(f"{len(skew)} CPIC alleles", cav)
        tp = self.gene(gene="TPMT")
        self.assertFalse(any(c.startswith("newer alleles") for c in tp.caveats))


# ─── 14. disclaimer, size, truncation, steering ──────────────────────────────
class ResponseShapeTests(PgxCase):
    def test_no_disclaimer_only_the_panel_scope(self):
        """O14 keeps the response schema and the explanation of panel limits."""
        out = self.call()
        text = out.model_dump_json()
        self.assertNotIn("disclaimer", text)
        self.assertEqual(text.count(pgx.PANEL_SCOPE_NOTE), 1)
        self.assertIn(pgx.PANEL_SCOPE_NOTE, out.notes)
        self.assertIn("does not rule out variants", pgx.PANEL_SCOPE_NOTE)

    def test_responses_fit_the_cap(self):
        """Why: an over-cap response is truncated or refused; the default answers must fit."""
        many = []
        for gname in pgx.SUPPORTED_DIPLOTYPE_GENES:
            snv = [s for s in RAW["genes"][gname]["sites"] if s["type"] == "snv"
                   and s.get("rsid")][:3]
            many += [row(gname, s["rsid"], "0/1") for s in snv]
        everything = [(s["chrom"], s["pos37"], s["pos37"] + len(s["ref37"]) - 1, "callable")
                      for g in RAW["genes"].values() for s in g["sites"]]
        cases = [dict(), dict(rows=many), dict(wgs=False), dict(wgs=False, track=everything)]
        for kw in cases:
            rows = kw.pop("rows", ())
            out = self.call(rows, **kw)
            self.assertLessEqual(len(out.model_dump_json()), 50_000, kw)
        for gname in ("CYP2C9", "DPYD"):
            out = self.call(gene=gname)
            self.assertLessEqual(len(out.model_dump_json()), 50_000, gname)

    def test_truncation_names_shed_genes_and_fits(self):
        """Why: this tool has no offset; the note must name the omitted genes and the
        calls that fetch them, and the final payload must fit, including when the
        replacement note is longer than the base note."""
        full = self.call()
        size = len(full.model_dump_json())
        saw_extra_shed = False
        for budget in range(size - 200, size // 3, -97):
            m = full.model_copy(deep=True)
            base = full.model_copy(deep=True)
            Capped.cap(base, budget)
            res = m.cap(budget)
            self.assertIsNone(res)
            self.assertLessEqual(len(m.model_dump_json()), budget)
            shed = [g.gene for g in full.genes[len(m.genes):]]
            self.assertTrue(shed)
            self.assertIn("omitted " + ", ".join(shed), m.truncation)
            for g in shed:
                self.assertIn(f'pharmacogenomics(gene="{g}")', m.truncation)
            if len(m.genes) < len(base.genes):
                saw_extra_shed = True
        self.assertTrue(saw_extra_shed, "no budget exercised the longer-note re-shed")

    def test_truncation_through_the_tool_edge(self):
        """Why: the guard must call the override, end to end."""
        self.make_genome()
        os.environ["GENOSCOPE_MAX_RESPONSE_CHARS"] = "12000"
        res = self.call_mcp({})
        self.assertTrue(res["truncated"])
        self.assertIn('pharmacogenomics(gene="', res["truncation"])
        self.assertLessEqual(len(json.dumps(res)), 14000)

    def test_tool_registered_with_docstring_rules(self):
        """Why: clients choose tools by description; it must open with "Use when" and fit."""
        t = {x.name: x for x in run(mcp.list_tools())}["pharmacogenomics"]
        d = " ".join(t.description.split())
        self.assertTrue(d.startswith("Use when"))
        self.assertLessEqual(len(d), 2000)
        self.assertIn("CYP2D6", d)
        self.assertIn("up to 20", d)
        self.assertIn("supplied_reference", d)
        self.assertIn("unique", d)
        self.assertNotIn("every CPIC diplotype", d)
        self.assertNotIn("only when they all agree", pgx.__doc__)


# ─── bundle integrity ────────────────────────────────────────────────────────
class BundleIntegrityTests(unittest.TestCase):
    """The real bundle. A missing function silently calls an allele normal; a missed
    inversion flips CYP3A5 for 86 percent of Europeans."""

    def test_gene_set_is_d9(self):
        self.assertEqual(set(RAW["genes"]), set(pgx.SUPPORTED_GENES))

    def test_sites_complete_and_verified(self):
        for g, e in RAW["genes"].items():
            for s in e["sites"]:
                for k in ("chrom", "pos37", "ref37", "alts37"):
                    self.assertTrue(s.get(k), (g, s.get("id"), k))
                self.assertTrue(s["verified"], (g, s["id"]))
        c = RAW["counts"]
        self.assertEqual(c["ref_verified"], c["sites"])
        self.assertEqual(c["lifted"], c["sites"])

    def test_inverted_sites_are_exactly_the_known_three(self):
        got = {(g, s.get("rsid")) for g, e in RAW["genes"].items() for s in e["sites"]
               if s.get("inverted")}
        self.assertEqual(got, KNOWN_INVERTED)

    def test_alleles_have_function_keys_and_valid_defs(self):
        for g, e in RAW["genes"].items():
            ids = {s["id"]: s for s in e["sites"]}
            ref = e["alleles"][e["reference_allele"]]
            self.assertEqual(set(ref["defs"]), set(ids), g)
            for sid, site in ids.items():
                if site["type"] == "snv":
                    self.assertEqual(ref["defs"][sid], site["grch38"]["ref"], (g, sid))
            for n, a in e["alleles"].items():
                self.assertIn("function", a, (g, n))
                if e["lookup"] == "activity_score":
                    self.assertIn("activity", a, (g, n))
                for sid, v in a["defs"].items():
                    self.assertIn(sid, ids, (g, n))
                    allowed = {ids[sid]["ref37"], *ids[sid]["alts37"]}
                    self.assertTrue(set(v.split("|")) <= allowed, (g, n, sid, v))

    def test_alleles_without_cpic_function_are_the_known_set(self):
        """Why: these are kept (so a carrier is not read as *1) but never phenotyped; a new
        one appearing after a rebuild should be noticed."""
        got = {g: sorted(n for n, a in e["alleles"].items() if a["function"] is None)
               for g, e in RAW["genes"].items()}
        got = {g: v for g, v in got.items() if v}
        self.assertEqual(set(got), {"CYP2C19", "CYP2C9", "CYP3A5", "SLCO1B1", "VKORC1",
                                    "CYP4F2"})
        self.assertEqual(got["CYP2C9"], sorted(f"*{i}" for i in range(76, 95)))
        self.assertEqual(RAW["counts"]["alleles_without_function"],
                         {g: len(v) for g, v in got.items()})

    def test_activity_sums_have_lookup_keys(self):
        for g in ("CYP2C9", "DPYD"):
            e = RAW["genes"][g]
            nums = {pgx.canonical_score(a["activity"]) for a in e["alleles"].values()
                    if pgx.is_numeric(a["activity"])}
            for a in nums:
                for b in nums:
                    k = pgx.canonical_score(Decimal(a) + Decimal(b))
                    self.assertIn(k, e["phenotypes"], (g, k))
                    if e["phenotypes"][k] is None:
                        self.assertIn(k, e["phenotype_gaps"])
            for d in e["drugs"]:
                for k in (d.get("classification") or {}):
                    if pgx.is_numeric(k):
                        self.assertEqual(k, pgx.canonical_score(k), (g, d["drug"]))
                        self.assertIn(k, e["phenotypes"], (g, d["drug"], k))

    def test_canonical_score(self):
        for v in (1, "1.00", "1.0", Decimal("1")):
            self.assertEqual(pgx.canonical_score(v), "1.0")
        self.assertEqual(pgx.canonical_score("0.50"), "0.5")
        for value in ("n/a", "NaN", "Infinity"):
            self.assertFalse(pgx.is_numeric(value))
            self.assertEqual(pgx.canonical_score(value), value)

    def test_null_phenotypes_have_reasons(self):
        for g, e in RAW["genes"].items():
            for k, v in e["phenotypes"].items():
                if v is None:
                    self.assertIn(k, e["phenotype_gaps"], (g, k))

    def test_phenotype_order_covers_every_phenotype(self):
        for g in pgx.SUPPORTED_DIPLOTYPE_GENES:
            for v in RAW["genes"][g]["phenotypes"].values():
                if v is not None:
                    self.assertTrue(v in pgx.PHENOTYPE_ORDER or v == "Indeterminate", (g, v))

    def test_single_variant_genes_reduced(self):
        for g, rsid in bpd.SINGLE_VARIANT_SITES.items():
            e = RAW["genes"][g]
            self.assertEqual([s["rsid"] for s in e["sites"]], [rsid])
            self.assertEqual(len(e["alleles"]), 2)
            self.assertEqual(e["site_rsid"], rsid)
        self.assertEqual(RAW["counts"]["single_variant_dropped_sites"]["CYP4F2"], 19)
        self.assertEqual(RAW["counts"]["single_variant_dropped_alleles"]["CYP4F2"], 20)

    def test_min_forms_recompute(self):
        for g, e in RAW["genes"].items():
            for s in e["sites"]:
                for alt in s["alts37"]:
                    self.assertEqual(s["min"][alt], list(pgx.trim_min(s["ref37"], alt)))

    def test_header_and_counts_match_body(self):
        self.assertEqual(bpd.check_counts(RAW), [])
        self.assertEqual(bpd.integrity_failures(RAW), [])
        p = RAW["provenance"]
        self.assertTrue(p["cpic_version"] and p["date_accessed"] and p["pharmcat_version"])
        self.assertNotIn("disclaimer", RAW)      # original-feel O10
        listed = sum(1 for s in p["skipped_alleles"] if s["reason"] != "structural")
        self.assertEqual(RAW["counts"]["skipped_alleles"], listed)
        per_gene = sorted((g, s["allele"]) for g, e in RAW["genes"].items()
                          for s in e["skipped_alleles"]
                          if s["reason"] != "single-variant reduction")
        self.assertEqual(per_gene, sorted((s["gene"], s["allele"]) for s in p["skipped_alleles"]))

    def test_core_alleles_present(self):
        for g, n in bpd.CORE_ALLELES:
            self.assertIn(n, RAW["genes"][g]["alleles"], (g, n))


# ─── build script (pure functions, literal inputs) ───────────────────────────
class BuildScriptTests(unittest.TestCase):
    def test_iupac_and_snv_mapping(self):
        self.assertEqual(bpd.expand_iupac("R"), "A|G")
        self.assertEqual(bpd.map_allele_string("R", "A", "A", ["G"], "t"), "A|G")
        self.assertEqual(bpd.map_allele_string("G", "A", "A", ["G"], "t"), "G")
        with self.assertRaises(bpd.BuildError):
            bpd.map_allele_string("C", "A", "A", ["G"], "t")

    def test_indel_mapping_of_every_real_string(self):
        """Why: each CPIC indel/repeat wording must land on exactly one VCF allele."""
        cases = [
            ("TA(6)", "TA(7)", "CAT", ["C", "CATAT", "CATATAT"], "C"),
            ("TA(8)", "TA(7)", "CAT", ["C", "CATAT", "CATATAT"], "CATAT"),
            ("TA(9)", "TA(7)", "CAT", ["C", "CATAT", "CATATAT"], "CATATAT"),
            ("GAGTCG(2)", "GAGTCG(3)", "AGGAGTC", ["A", "AGGAGTCGGAGTC"], "A"),
            ("GAGTCG(3) or GAGTCG(4)", "GAGTCG(3)", "AGGAGTC", ["A", "AGGAGTCGGAGTC"],
             "AGGAGTC|AGGAGTCGGAGTC"),
            ("insCGGG", "del", "C", ["CGCGG"], "CGCGG"),
            ("delA", "A", "GA", ["G"], "G"),
            ("GG", "G", "T", ["TG"], "TG"),
            ("AA", "A", "T", ["TA"], "TA"),
            ("ATGA(1)", "ATGA(2)", "GATGA", ["G"], "G"),
            ("delG", "G", "TG", ["T"], "T"),
            ("insT", "del", "C", ["CT"], "CT"),
            ("delAAGT", "AAGT", "CAAGT", ["C"], "C"),
            ("delAGAAATGGAA", "AGAAATGGAA", "CAATGGAAAGA", ["C"], "C"),
        ]
        for s, refv, ref, alts, want in cases:
            self.assertEqual(bpd.map_allele_string(s, refv, ref, alts, "t"), want, s)
            self.assertEqual(bpd.map_allele_string(refv, refv, ref, alts, "t"), ref, refv)

    def test_unmapped_strings_fail(self):
        with self.assertRaises(bpd.BuildError):
            bpd.map_allele_string("insGG", "del", "C", ["CT"], "t")
        with self.assertRaises(bpd.BuildError):
            bpd.map_allele_string("TA(12)", "TA(7)", "CAT", ["C", "CATAT"], "t")
        with self.assertRaises(bpd.BuildError):
            bpd.map_allele_string("del", "X", "C", ["CT", "CTT"], "t")

    def test_join_site(self):
        rows = [{"pos": 100, "ref": "A", "alts": ["G"]},
                {"pos": 233760233, "ref": "CAT", "alts": ["C", "CATAT"]}]
        self.assertEqual(bpd.join_site(100, "g.100A>G", rows)["pos"], 100)
        self.assertEqual(bpd.join_site(233760235, "g.233760235TA[7]", rows)["pos"], 233760233)
        self.assertIsNone(bpd.join_site(101, "g.101A>G", rows))
        self.assertIsNone(bpd.join_site(233760300, "g.233760300del", rows))

    def test_lift_record(self):
        ok = lambda c, p: [("chr10", p + 1000, "+", 1)]
        self.assertEqual(bpd.lift_record(ok, "chr10", 50, 3), ("10", 1050))
        for bad in (lambda c, p: [], lambda c, p: [("chr10", p, "-", 1)],
                    lambda c, p: [("chr10", 1, "+", 1), ("chr11", 2, "+", 1)]):
            with self.assertRaises(bpd.BuildError):
                bpd.lift_record(bad, "chr10", 50, 1)
        jump = lambda c, p: [("chr10", 5 if p == 49 else 500, "+", 1)]
        with self.assertRaises(bpd.BuildError):
            bpd.lift_record(jump, "chr10", 50, 2)

    def test_verify_site(self):
        self.assertEqual(bpd.verify_site("G", "g", {"G", "A"}), ("G", False))
        self.assertEqual(bpd.verify_site("T", "C", {"T", "C"}), ("C", True))
        with self.assertRaises(bpd.BuildError):
            bpd.verify_site("T", "G", {"T", "C"})          # differs, unused
        with self.assertRaises(bpd.BuildError):
            bpd.verify_site("A", "G", {"A", "C"})
        with self.assertRaises(bpd.BuildError):
            bpd.verify_site("CATA", "CATT", {"CATA", "C"})  # indel mismatch past base 1

    def test_min_forms(self):
        self.assertEqual(bpd.min_forms("CAT", ["CATAT"], "t"), {"CATAT": ["C", "CAT"]})
        with self.assertRaises(bpd.BuildError):
            bpd.min_forms("CAT", ["CAG"], "t")              # not left-aligned: shares "A"
        good = {"G": {"sites": [{"id": "1:1:A", "ref37": "A", "alts37": ["G"],
                                 "min": {"G": ["A", "G"]}}]}}
        self.assertEqual(bpd.check_min_forms(good), [])
        good["G"]["sites"][0]["min"]["G"] = ["A", "T"]
        self.assertTrue(bpd.check_min_forms(good))

    def test_trim_min(self):
        self.assertEqual(pgx.trim_min("CAT", "CATAT"), ("C", "CAT"))
        self.assertEqual(pgx.trim_min("CAT", "C"), ("CAT", "C"))
        self.assertEqual(pgx.trim_min("G", "A"), ("G", "A"))

    def test_d2_filter_and_classification(self):
        pairs = [{"genesymbol": "CYP2C19", "drugname": "a", "cpiclevel": "A"},
                 {"genesymbol": "CYP2C19", "drugname": "b", "cpiclevel": "C"},
                 {"genesymbol": "CYP2D6", "drugname": "c", "cpiclevel": "A"},
                 {"genesymbol": "CYP2C19", "drugname": "d", "cpiclevel": "A/B",
                  "guidelineurl": None}]
        self.assertEqual([p["drugname"] for p in bpd.filter_pairs(pairs)], ["a", "d"])
        recs = [{"drugname": "x", "lookupkey": {"CYP2C9": "1.50"}, "classification": "Strong",
                 "population": "general "},
                {"drugname": "y", "lookupkey": {"CYP2C9": "1", "HLA-B": "neg"},
                 "classification": "Strong", "population": "general"}]
        self.assertEqual(bpd.classification_for("CYP2C9", "x", "activity_score", recs),
                         ({"1.5": {"general": "Strong"}}, []))
        self.assertEqual(bpd.classification_for("CYP2C9", "y", "activity_score", recs),
                         (None, ["HLA-B"]))
        drugs = bpd.build_drugs("CYP2C19", "function_pair", pairs, [])
        self.assertEqual([(d["drug"], d["guideline_url"]) for d in drugs],
                         [("a", None), ("d", None)])

    def test_recommendation_text_is_keyed_like_the_classification(self):
        """Why: the server looks the text up with the same phenotype key it uses for the
        classification ("1.5", not CPIC's "1.50"), so a key that is spelled differently
        is a recommendation that never reaches the person. A multi-gene row's text is
        about a combination this tool does not call, so it is left out; "n/a" is CPIC's
        blank, not a recommendation; two different texts for one key are a build error,
        never a silent pick."""
        recs = [{"drugname": "x", "lookupkey": {"CYP2C9": "1.50"}, "population": "general ",
                 "drugrecommendation": "Start at  half\nthe dose.",
                 "implications": {"CYP2C9": "Reduced metabolism"}},
                {"drugname": "x", "lookupkey": {"CYP2C9": "2"}, "population": "general",
                 "drugrecommendation": "n/a", "implications": "Normal metabolism"},
                {"drugname": "x", "lookupkey": {"CYP2C9": "1", "HLA-B": "neg"},
                 "population": "general", "drugrecommendation": "combined advice",
                 "implications": "combined"}]
        rec, imp = bpd.recommendation_text_for("CYP2C9", "x", "activity_score", recs)
        self.assertEqual(rec, {"1.5": {"general": "Start at half the dose."}})
        self.assertEqual(imp, {"1.5": {"general": "Reduced metabolism"},
                               "2.0": {"general": "Normal metabolism"}})
        clash = recs[:1] + [dict(recs[0], drugrecommendation="Something else.")]
        with self.assertRaises(bpd.BuildError):
            bpd.recommendation_text_for("CYP2C9", "x", "activity_score", clash)

    def test_every_classified_pair_in_the_shipped_bundle_has_its_text(self):
        """Why: a pair with a strength label and no recommendation is the gap this change
        closes; the shipped bundle must not have one."""
        missing = [(g, d["drug"]) for g, e in RAW["genes"].items() for d in e["drugs"]
                   if d.get("classification") and not d.get("recommendation")]
        self.assertEqual(missing, [])

    def test_phenotype_gaps(self):
        alleles = {"*1": {"function": "Normal function"}, "*2": {"function": "No function"}}
        results = [{"genesymbol": "G", "result": "Normal Metabolizer", "gene_result_lookup": [
            {"function1": "Normal function", "function2": "Normal function"}]}]
        phen, gaps = bpd.build_phenotypes("G", "function_pair", results, alleles)
        self.assertEqual(phen["Normal function / Normal function"], "Normal Metabolizer")
        self.assertIsNone(phen["No function / Normal function"])
        self.assertIn("No function / Normal function", gaps)

    def test_gene_notes_and_dpyd_check(self):
        self.assertEqual(bpd.gene_notes({"symbol": "DPYD", "notesondiplotype": "x"}),
                         {"phase_note": "x"})
        self.assertEqual(bpd.gene_notes({"symbol": "CYP2C9", "notesondiplotype": " y "}),
                         {"diplotype_note": "y"})
        self.assertEqual(bpd.gene_notes({"symbol": "TPMT", "notesondiplotype": None}), {})
        d = copy.deepcopy(RAW["genes"])
        self.assertEqual(bpd.check_dpyd(d), [])
        d["DPYD"].pop("phase_note")
        self.assertTrue(bpd.check_dpyd(d))

    def test_single_variant_reduction(self):
        sites = [{"id": "s1", "rsid": "rs2108622"}, {"id": "s2", "rsid": "rs3093105"}]
        alleles = {"*1": {"function": None, "defs": {"s1": "C", "s2": "T"}},
                   "*3": {"function": None, "defs": {"s1": "T"}},
                   "*4": {"function": None, "defs": {"s1": "T", "s2": "C"}}}
        keep, kept, ds, da = bpd.reduce_single_variant("CYP4F2", sites, alleles, "*1")
        self.assertEqual([s["id"] for s in keep], ["s1"])
        self.assertEqual(kept["*3"]["label"], "rs2108622 variant (T)")
        self.assertEqual((ds, da), (["s2"], ["*4"]))
        alleles.pop("*3")
        with self.assertRaises(bpd.BuildError):
            bpd.reduce_single_variant("CYP4F2", sites, alleles, "*1")

    def _mini_cpic(self):
        def loc(pos, rs, hgvs, v):
            return {"variantallele": v, "sequence_location": {
                "position": pos, "dbsnpid": rs, "chromosomelocation": hgvs}}
        defs = [
            {"genesymbol": "CYP3A5", "name": "*1", "matchesreferencesequence": True,
             "structuralvariation": False, "allele_location_value": [
                 loc(100, "rs1", "g.100A>G", "A"), loc(200, "rs2", "g.200C>T", "C"),
                 loc(300, "rs3", "g.300G>A", "G")]},
            {"genesymbol": "CYP3A5", "name": "*2", "matchesreferencesequence": False,
             "structuralvariation": False, "allele_location_value": [
                 loc(100, "rs1", "g.100A>G", "G"), loc(300, "rs3", "g.300G>A", "A")]},
            {"genesymbol": "CYP3A5", "name": "*3", "matchesreferencesequence": False,
             "structuralvariation": False, "allele_location_value": [
                 loc(200, "rs2", "g.200C>T", "T")]},
            {"genesymbol": "CYP3A5", "name": "*4", "matchesreferencesequence": False,
             "structuralvariation": True, "allele_location_value": []},
            {"genesymbol": "CYP3A5", "name": "*5", "matchesreferencesequence": False,
             "structuralvariation": False, "allele_location_value": []},
        ]
        cpic = {"definitions": defs, "pairs": [], "recommendations": [],
                "alleles": [{"genesymbol": "CYP3A5", "name": "*1",
                             "clinicalfunctionalstatus": "Normal function"},
                            {"genesymbol": "CYP3A5", "name": "*3",
                             "clinicalfunctionalstatus": "No function"}],
                "gene": [{"symbol": "CYP3A5", "lookupmethod": "PHENOTYPE"}],
                "gene_results": [{"genesymbol": "CYP3A5", "result": "Normal Metabolizer",
                                  "gene_result_lookup": [{"function1": "Normal function",
                                                          "function2": "Normal function"}]}]}
        rows = {"CYP3A5": [{"chrom": "chr7", "pos": 100, "id": "rs1", "ref": "A",
                            "alts": ["G"], "gene": "CYP3A5"},
                           {"chrom": "chr7", "pos": 200, "id": "rs2", "ref": "C",
                            "alts": ["T"], "gene": "CYP3A5"}]}
        return cpic, rows

    def test_d16_skew_skips_whole_allele(self):
        """Why: an allele whose site is missing from the positions VCF must never be
        matched on the remainder of its sites; its site-only-used sites are dropped."""
        cpic, rows = self._mini_cpic()
        entry, stats = bpd.assemble_gene(
            "CYP3A5", cpic, rows, lambda c, p, n: ("7", p + 1000),
            lambda c, p, n: {1100: "A", 1200: "C"}[p], "3.4.0", lambda *_: None)
        self.assertEqual(sorted(entry["alleles"]), ["*1", "*3"])
        self.assertEqual([s["pos37"] for s in entry["sites"]], [1200])
        self.assertEqual(entry["alleles"]["*1"]["defs"], {"7:1200:C": "C"})
        reasons = {s["allele"]: s["reason"] for s in entry["skipped_alleles"]}
        self.assertEqual(reasons, {"*2": "defining site absent from PharmCAT positions 3.4.0",
                                   "*4": "structural", "*5": "no defining variants"})
        self.assertEqual(stats, {"structural": 1, "definitionless": 1, "skew": 1})
        self.assertIsNone(entry["phenotypes"]["No function / Normal function"])

    def test_a_site_without_its_grch37_sequence_is_not_verified(self):
        """Why: the first pass collects the regions and has no sequence yet. Its sites were
        marked as verified all the same, so the check before writing could never fail."""
        cpic, rows = self._mini_cpic()
        for sequence, failures in (("C", []), (None, ["CYP3A5 site 7:1200:C not verified"])):
            entry, _ = bpd.assemble_gene("CYP3A5", cpic, rows, lambda c, p, n: ("7", p + 1000),
                                         lambda c, p, n: sequence, "3.4.0", lambda *_: None)
            self.assertEqual(bpd.check_sites({"CYP3A5": entry}), failures)

    def test_core_allele_presence(self):
        genes = copy.deepcopy(RAW["genes"])
        self.assertEqual(bpd.check_core_alleles(genes), [])
        genes["CYP2C19"]["alleles"].pop("*17")
        self.assertEqual(bpd.check_core_alleles(genes),
                         ["core allele CYP2C19 *17 is not a matchable allele in the bundle"])

    def test_recording_places_agree(self):
        """Why: skipped alleles are named in provenance, per gene and in counts alike."""
        b = bpd.assemble_header(copy.deepcopy(RAW["genes"]),
                                {"tag_name": "v9.9.9", "published_at": "2026-01-01T00:00:00Z"},
                                "2026-01-02", "3.4.0", "pharmcat_positions_3.4.0.vcf",
                                RAW["provenance"]["single_variant_dropped_sites"])
        self.assertEqual(b["provenance"]["date_accessed"], "2026-01-02")
        self.assertEqual(b["panel_version"], "cpic-9.9.9+pharmcat-3.4.0")
        self.assertEqual(b["counts"], RAW["counts"])
        self.assertEqual(b["provenance"]["skipped_alleles"], RAW["provenance"]["skipped_alleles"])

    def test_pharmcat_version_parsing(self):
        self.assertEqual(bpd.pharmcat_version_of("/x/pharmcat_positions_3.4.0.vcf.bgz", []),
                         "3.4.0")
        self.assertEqual(bpd.pharmcat_version_of("/x/p.vcf", ["##source=PharmCAT version=3.5.1"]),
                         "3.5.1")
        self.assertIsNone(bpd.pharmcat_version_of("/x/p.vcf", ["##fileformat=VCFv4.2"]))

    def test_cli_usage_errors_exit_2_without_network(self):
        def boom(*a, **k):
            raise AssertionError("network used")
        with mock.patch("urllib.request.urlopen", boom), \
                contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(bpd.main(["--download-dir", os.path.join(ROOT, "tmp-dl")]), 2)
            self.assertEqual(bpd.main(["--date-accessed", "2026-13-45",
                                       "--download-dir", tempfile.gettempdir()]), 2)
            self.assertEqual(bpd.main(["--date-accessed", "today"]), 2)
        self.assertFalse(os.path.exists(os.path.join(ROOT, "tmp-dl")))

    def test_verify_site_allow_list(self):
        """Why: D24 closes the build's worst trap. A lifted GRCh37 base that differs from
        the GRCh38 REF and happens to equal a defined ALT looks exactly like a genuine
        reference-is-variant site, so it was accepted anywhere; at a site that is not known
        to be inverted it is a lifting or strand error and must fail the build."""
        self.assertEqual(bpd.verify_site("T", "C", {"T", "C"}, True), ("C", True))
        with self.assertRaises(bpd.BuildError) as e:
            bpd.verify_site("T", "C", {"T", "C"}, False)
        self.assertIn("not on the allow-list", str(e.exception))
        self.assertEqual(bpd.verify_site("T", "T", {"T"}, False), ("T", False))
        self.assertEqual(bpd.INVERTED_ALLOWED, KNOWN_INVERTED)

    def test_every_inverted_site_in_the_bundle_is_allow_listed(self):
        """Why: the bundle and the allow-list must not drift apart."""
        got = {(g, s.get("rsid")) for g, e in RAW["genes"].items() for s in e["sites"]
               if s.get("inverted")}
        self.assertEqual(got, bpd.INVERTED_ALLOWED)

    def test_assemble_gene_rejects_mismatched_snv_reference_before_lift(self):
        """A swapped GRCh38 REF/ALT can map two distinct definitions to the same base."""
        cpic, rows = self._mini_cpic()
        rows["CYP3A5"][1].update(ref="T", alts=["C"])
        with self.assertRaisesRegex(bpd.BuildError, "rs2.*CPIC reference"):
            bpd.assemble_gene("CYP3A5", cpic, rows, lambda c, p, n: ("7", p + 1000),
                              lambda c, p, n: "T", "3.4.0", lambda *_: None)

    def test_assemble_gene_fails_on_an_unlisted_inverted_site(self):
        """Why: the same rule reached through the real assembly path, where the GRCh37 base
        T at the kept site equals *3's defining base."""
        cpic, rows = self._mini_cpic()
        with self.assertRaises(bpd.BuildError) as e:
            bpd.assemble_gene("CYP3A5", cpic, rows, lambda c, p, n: ("7", p + 1000),
                              lambda c, p, n: "T", "3.4.0", lambda *_: None)
        self.assertIn("not on the allow-list", str(e.exception))
        for d in cpic["definitions"]:                 # rename the site to an allowed one
            for v in d["allele_location_value"]:
                if v["sequence_location"]["position"] == 200:
                    v["sequence_location"]["dbsnpid"] = "rs776746"
        rows["CYP3A5"][1]["id"] = "rs776746"
        entry, _ = bpd.assemble_gene("CYP3A5", cpic, rows, lambda c, p, n: ("7", p + 1000),
                                     lambda c, p, n: "T", "3.4.0", lambda *_: None)
        self.assertEqual([(s["rsid"], s["ref37"], s["inverted"]) for s in entry["sites"]],
                         [("rs776746", "T", True)])

    def test_allele_frequency_parsing(self):
        """Why: CPIC sends nulls for unsampled population groups and full-precision floats;
        the bundle keeps only real fractions, rounded, so the stored numbers cannot be read
        as percentages or grow the file needlessly."""
        self.assertEqual(bpd.allele_frequency(
            {"European": 0.032099508, "Oceanian": None, "Latino ": 0.0}, "t"),
            {"European": 0.0321, "Latino": 0.0})
        self.assertEqual(bpd.allele_frequency(None, "t"), {})
        for bad in ([0.1], {"European": "lots"}, {"European": 1.5}, {"European": True}):
            with self.assertRaises(bpd.BuildError):
                bpd.allele_frequency(bad, "t")

    def test_pharmcat_dense_score_marking(self):
        """Why: D17's first half. The flag is what makes CYP2C19 *1 score 35 instead of 1,
        and a rebuild that lost *1 (or the flag) must fail rather than quietly reorder
        every CYP2C19 result."""
        self.assertEqual(bpd.PHARMCAT_DENSE_SCORE, (("CYP2C19", "*1"),))
        self.assertTrue(RAW["genes"]["CYP2C19"]["alleles"]["*1"]["score_dense"])
        self.assertFalse(any(a.get("score_dense") for g, e in RAW["genes"].items()
                             for n, a in e["alleles"].items() if (g, n) != ("CYP2C19", "*1")))
        cpic, rows = self._mini_cpic()
        for d in cpic["definitions"]:
            d["genesymbol"] = "CYP2C19"
            if d["name"] == "*1":                     # CPIC's reference row is *38 here,
                d["name"] = "*38"                     # so *1 is missing altogether
        for a in cpic["alleles"] + cpic["gene"] + cpic["gene_results"]:
            a["genesymbol"] = a["symbol"] = "CYP2C19"
            if a.get("name") == "*1":
                a["name"] = "*38"
        rows["CYP2C19"] = rows.pop("CYP3A5")
        for r in rows["CYP2C19"]:
            r["gene"] = "CYP2C19"
        with self.assertRaises(bpd.BuildError) as e:
            bpd.assemble_gene("CYP2C19", cpic, rows, lambda c, p, n: ("10", p + 1000),
                              lambda c, p, n: {1100: "A", 1200: "C"}[p], "3.4.0",
                              lambda *_: None)
        self.assertIn("dense-score fix", str(e.exception))

    def test_provenance_records_the_live_api(self):
        """Why: the API can be ahead of the release tag, so the bundle says both what it
        read and when (the reviewer cannot otherwise tell which data a count came from)."""
        note = RAW["provenance"]["source_note"]
        self.assertIn("live CPIC API", note)
        self.assertIn(RAW["provenance"]["date_accessed"], note)
        self.assertIn(RAW["provenance"]["cpic_version"], note)
        self.assertIn("ahead of the cpic-data release tag", note)

    def test_read_fasta_ref_with_samtools(self):
        """Why: the --fasta verification path must read 1-based bases and fail clearly."""
        d = tempfile.mkdtemp()
        try:
            fa = os.path.join(d, "ref.fa")
            with open(fa, "w") as fh:
                fh.write(">chr10\nACGTACGTAC\nGGGCCCAAAT\n")
            subprocess.run(["samtools", "faidx", fa], check=True)
            self.assertEqual(bpd.read_fasta_ref(fa, "chr10", 1, 1), "A")
            self.assertEqual(bpd.read_fasta_ref(fa, "chr10", 11, 1), "G")
            self.assertEqual(bpd.read_fasta_ref(fa, "chr10", 8, 7), "TACGGGC")
            with self.assertRaises(bpd.BuildError):
                bpd.read_fasta_ref(fa, "chr99", 1, 1)
        finally:
            shutil.rmtree(d, ignore_errors=True)


# ─── PharmCAT's documented overlap cases (D17) ───────────────────────────────
class PharmcatDisclaimersTests(PgxCase):
    """Every row of PharmCAT's `docs/Disclaimers.md` Tables 1 and 2 that covers a v1 gene.
    Hand-written from that document: the genotype in its "Higher Score" column must come
    first here too, the lower-score genotype must still be offered, and the phenotypes are
    the ones the document prints (N/A where CPIC assigns none). This is the pin on D17: the
    first implementation scored *2/*35 above *1/*2 and would fail every CYP2C19 row.
    """
    # (gene, heterozygous rsIDs, higher-score genotype, lower-score genotypes, phenotype of
    #  the higher-score genotype as the document prints it)
    ROWS = (
        ("UGT1A1", ("rs887829", "rs3064744:CATAT"), "*1/*80+*28", ("*28/*80",),
         "Intermediate Metabolizer"),
        ("UGT1A1", ("rs887829", "rs3064744:CATATAT"), "*1/*80+*37", ("*37/*80",),
         "Intermediate Metabolizer"),
        ("TPMT", ("rs1800460", "rs1142345"), "*1/*3A", ("*3B/*3C",),
         "Intermediate Metabolizer"),
        ("TPMT", ("rs56161402", "rs112339338"), "*1/*46", ("*8/*33",),
         "Intermediate Metabolizer"),
        ("CYP2C9", ("rs114071557", "rs28371686"), "*1/*36", ("*5/*36",), "Indeterminate"),
        ("CYP2C19", ("rs367543002", "rs367543003", "rs3758581"), "*38/*40", ("*1/*34",), None),
        ("CYP2C19", ("rs28399504", "rs12248560"), "*1/*4", ("*4/*17",),
         "Intermediate Metabolizer"),
        ("CYP2C19", ("rs12769205", "rs17882687"), "*1/*35", ("*15/*35",),
         "Intermediate Metabolizer"),
        ("CYP2C19", ("rs4244285", "rs12769205"), "*1/*2", ("*2/*35",),
         "Intermediate Metabolizer"),
        ("CYP2C19", ("rs4244285", "rs58973490"), "*1/*2", ("*2/*11",),
         "Intermediate Metabolizer"),
        ("CYP2C19", ("rs4244285", "rs12769205", "rs3758581"), "*2/*38",
         ("*1/*2", "*2/*35"), "Intermediate Metabolizer"),
        ("SLCO1B1", ("rs2306283", "rs11045819"), "*1/*14", ("*4/*37",), "Normal Function"),
        ("SLCO1B1", ("rs2306283", "rs4149056"), "*1/*15", ("*5/*37",), "Decreased Function"),
        ("SLCO1B1", ("rs2306283", "rs34671512"), "*1/*20", ("*19/*37",), "Normal Function"),
        ("SLCO1B1", ("rs2306283", "rs11045819", "rs11045852", "rs11045853"), "*1/*25",
         ("*4/*28",), "Indeterminate"),
        ("SLCO1B1", ("rs2306283", "rs59502379"), "*1/*31", ("*9/*37",), "Decreased Function"),
        ("SLCO1B1", ("rs2306283", "rs11045819", "rs11045852"), "*1/*32", ("*4/*24",),
         "Indeterminate"),
        ("SLCO1B1", ("rs4149056", "rs34671512"), "*1/*40", ("*5/*19",), "Indeterminate"),
        ("SLCO1B1", ("rs2306283", "rs11045819", "rs11045852", "rs74064213"), "*1/*43",
         ("*4/*44",), "Indeterminate"),
        ("SLCO1B1", ("rs2306283", "rs11045819", "rs59113707"), "*1/*53", ("*4/*27",), None),
        ("SLCO1B1", ("rs2306283", "rs4149056", "rs71581941"), "*1/*45", ("*15/*45",),
         "Decreased Function"),
    )

    def rows_for(self, gene, hets):
        out = []
        for spec in hets:
            rsid, _, alt = spec.partition(":")
            s = bsite(gene, rsid)
            out.append((s["chrom"], s["pos37"], s["ref37"], alt or s["alts37"][0], "0/1",
                        30, 50, "PASS"))
        return out

    def test_every_documented_row_for_a_v1_gene(self):
        """Why: these are the only cases PharmCAT itself documents as score-ordered, so they
        are the sharpest available check that our score is PharmCAT's score."""
        for gene, hets, high, lows, phen in self.ROWS:
            with self.subTest(gene=gene, high=high):
                g = self.gene(self.rows_for(gene, hets), gene=gene)
                got = {d.diplotype: d.score for d in g.diplotypes}
                self.assertEqual(g.diplotypes[0].diplotype, high, got)
                for low in lows:
                    self.assertIn(low, got)
                    self.assertLess(got[low], got[high], (gene, low))
                self.assertEqual(g.phenotype, phen, (gene, high))
                self.assertTrue(g.diplotypes[0].conventional_call)

    def test_rows_whose_alleles_this_panel_does_not_carry(self):
        """Why: four documented rows name alleles this bundle skips, and silence about that
        would look like a passing test. NUDT15 *2 has no defining variants in CPIC, and
        CYP2C19 *43-*52 postdate the pinned PharmCAT positions file (D16)."""
        skipped = {(g, s["allele"]) for g, e in RAW["genes"].items()
                   for s in e["skipped_alleles"]}
        for gene, allele in (("NUDT15", "*2"), ("CYP2C19", "*43"), ("CYP2C19", "*44"),
                             ("CYP2C19", "*49"), ("CYP2C19", "*50")):
            self.assertNotIn(allele, RAW["genes"][gene]["alleles"], (gene, allele))
            self.assertIn((gene, allele), skipped, (gene, allele))

    def test_cyp2c9_star71_row_reflects_cpics_current_definition(self):
        """Why: the document pairs CYP2C9 *1/*71 with *10/*22, but CPIC now defines *22 at
        rs2031308986 and *71 as rs9332130 + rs9332239, so today the lower-score partner is
        *10/*12. The score ordering - the point of the row - still holds."""
        g = self.gene(self.rows_for("CYP2C9", ("rs9332130", "rs9332239")), gene="CYP2C9")
        self.assertEqual([(d.diplotype, d.score) for d in g.diplotypes],
                         [("*1/*71", 90), ("*10/*12", 2)])
        self.assertEqual(set(RAW["genes"]["CYP2C9"]["alleles"]["*71"]["defs"]),
                         {bsite("CYP2C9", r)["id"] for r in ("rs9332130", "rs9332239")})

    def test_scoring_rule_details(self):
        """Why: the two parts of D17 that a naive count gets wrong. (a) CYP2C19 *1 is scored
        densely, as PharmCAT's DataManager.fixCyp2c19 makes it; (b) a wobble position does
        not score when the base assigned to that allele is the GRCh38 reference, so *2
        (four defined cells, three of them wobbles) scores 3 against a reference background,
        not 4."""
        gd = pgx.load_bundle().genes["CYP2C19"]
        self.assertTrue(RAW["genes"]["CYP2C19"]["alleles"]["*1"]["score_dense"])
        self.assertEqual(sum(1 for c in gd.score["*1"] if c), len(gd.sites))
        self.assertEqual(sum(1 for c in gd.score["*2"] if c), 4)
        i = [j for j, s in enumerate(gd.sites) if s.get("rsid") == "rs58973490"][0]
        ref38, alt = gd.ref38[i], gd.sites[i]["alts37"][0]
        self.assertEqual(len(gd.score["*2"][i]), 2)                    # a wobble cell
        self.assertEqual(pgx._cell_score(gd, i, "*2", ref38), 0)       # reference: no score
        self.assertEqual(pgx._cell_score(gd, i, "*2", alt), 1)
        det = [(j, (s["ref37"], s["ref37"])) for j, s in enumerate(gd.sites)]
        self.assertEqual(pgx.diplotype_score(gd, "*1", "*1", det), 2 * len(gd.sites))

    def test_missing_positions_are_dropped_from_the_score(self):
        """Why: PharmCAT drops an unread position from the count (Named Allele Matcher 101,
        "Missing Positions"), which is the only reason one sample's score differs from
        another's. A no-call at a *1-defining position must lower *1/*2's score by one."""
        full = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                          row("CYP2C19", "rs12769205", "0/1")])
        part = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                          row("CYP2C19", "rs12769205", "0/1"),
                          row("CYP2C19", "rs12248560", "./.")])
        self.assertEqual(full.diplotypes[0].score, 38)
        self.assertEqual(part.diplotypes[0].diplotype, "*1/*2")
        self.assertEqual(part.diplotypes[0].score, 37)


# ─── D18 / D19: the reported call and its alternatives ───────────────────────
class ConventionalCallTests(PgxCase):
    def test_slco1b1_normal_function_reported_over_indeterminate(self):
        """Why: PharmCAT Table 1's SLCO1B1 *1/*14 row. The alternative is Indeterminate, so
        the range cannot span it; the drug list must follow the reported phenotype."""
        g = self.gene([row("SLCO1B1", "rs2306283", "0/1"), row("SLCO1B1", "rs11045819", "0/1")],
                      gene="SLCO1B1")
        self.assertEqual([(d.diplotype, d.conventional_call) for d in g.diplotypes],
                         [("*1/*14", True), ("*4/*37", False)])
        self.assertEqual(g.phenotype, "Normal Function")
        self.assertIsNone(g.phenotype_range)                 # Indeterminate is not a rank
        self.assertIn("alternative candidates would give Indeterminate", g.drugs_note)
        self.assertEqual(next(d for d in g.drugs if d.drug == "simvastatin").classification,
                         "Strong")

    def test_slco1b1_tie_keeps_both_phenotypes(self):
        """Why: the tie the reviewer named: *4/*15 and *5/*14 explain the same number of
        positions, so no phenotype is reported even though both are decreased-ish."""
        g = self.gene([row("SLCO1B1", "rs2306283", "0/1"), row("SLCO1B1", "rs11045819", "0/1"),
                       row("SLCO1B1", "rs4149056", "0/1")], gene="SLCO1B1")
        self.assertEqual({d.diplotype: d.score for d in g.diplotypes},
                         {"*4/*15": 3, "*5/*14": 3})
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.phenotype_range, "Possible Decreased or Decreased Function")
        self.assertEqual(g.confidence, "low")

    def test_nudt15_repeat_insertion_with_star3(self):
        """Why: an indel and an SNV together. It is the same overlap shape as PharmCAT
        Table 1's NUDT15 row (that row's *2 is not in this bundle): *1/*3 explains both
        positions and is reported as Intermediate, *3/*6 (Poor) stays as the alternative,
        and the repeat site keeps confidence off high."""
        g = self.gene([row("NUDT15", "rs116855232", "0/1"),
                       row("NUDT15", "rs746071566", "0/1",
                           alt="AGGAGTCGGAGTC")], gene="NUDT15")
        self.assertEqual([(d.diplotype, d.score, d.conventional_call) for d in g.diplotypes],
                         [("*1/*3", 22, True), ("*3/*6", 2, False)])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertEqual(g.phenotype_range, "Intermediate or Poor Metabolizer")
        self.assertEqual(g.confidence, "moderate")
        self.assertTrue(any("short tandem repeat" in c for c in g.caveats))
        self.assertEqual({d.drug for d in g.drugs},
                         {"azathioprine", "mercaptopurine", "thioguanine"})

    def test_ugt1a1_combination_allele_reported(self):
        """Why: PharmCAT Table 1's UGT1A1 row, the common real-world genotype (het rs887829
        with TA7/TA8): *1/*80+*28 is reported as Intermediate and *28/*80 (Indeterminate)
        is kept. CPIC publishes *80+*28 as an allele, so no combination syntax is invented."""
        s = bsite("UGT1A1", "rs3064744")
        g = self.gene([row("UGT1A1", "rs887829", "0/1"),
                       (s["chrom"], s["pos37"], s["ref37"], "CATAT", "0/1", 30, 50, "PASS")],
                      gene="UGT1A1")
        self.assertEqual([(d.diplotype, d.score) for d in g.diplotypes],
                         [("*1/*80+*28", 6), ("*28/*80", 2)])
        self.assertEqual(g.phenotype, "Intermediate Metabolizer")
        self.assertEqual(next(d for d in g.diplotypes
                              if d.diplotype == "*28/*80").frequency_note[:4], "*28:")
        self.assertEqual({d.drug for d in g.drugs}, {"atazanavir", "belinostat", "irinotecan"})

    def test_a_normal_top_candidate_is_still_withheld_when_a_site_is_unread(self):
        """Why: D18 must not undo D5. With rs1142345 unread, *1/*1 is the top-scoring
        candidate, but a *3C carrier would look the same, so no phenotype and no drug
        guidance are given - and the wording says which site was unreadable."""
        g = self.gene([row("TPMT", "rs1142345", "./.")], gene="TPMT")
        self.assertEqual(g.diplotypes[0].diplotype, "*1/*1")
        self.assertTrue(g.diplotypes[0].conventional_call)
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.drugs, [])
        self.assertIn("would report (Normal Metabolizer), but site rs1142345 (no_call) could "
                      "not be read", g.ambiguity)
        self.assertIn("a normal result cannot be concluded", g.drugs_note)
        self.assertEqual(g.confidence, "low")

    def test_a_top_candidate_without_a_cpic_phenotype_reports_nothing(self):
        """Why: PharmCAT Table 1's CYP2C19 *38/*40 row, whose phenotype the document prints
        as N/A: *40 has no CPIC function, so the top-scoring candidate cannot supply a
        phenotype and none is invented from the runner-up (*1/*34, Indeterminate)."""
        g = self.gene([row("CYP2C19", "rs367543002", "0/1"),
                       row("CYP2C19", "rs367543003", "0/1"),
                       row("CYP2C19", "rs3758581", "0/1")])
        self.assertEqual([(d.diplotype, d.phenotype) for d in g.diplotypes],
                         [("*38/*40", None), ("*1/*34", "Indeterminate")])
        self.assertIsNone(g.phenotype)
        self.assertFalse(any(d.conventional_call and d.phenotype for d in g.diplotypes))
        self.assertTrue(any("has not assigned a function to *40" in c for c in g.caveats))
        self.assertIn("candidate diplotypes disagree", g.drugs_note)
        for d in g.drugs:          # only the runner-up has a phenotype to key on
            self.assertIn(d.applies_to_phenotypes, (None, ["Indeterminate"]))


class FrequencyTests(PgxCase):
    def test_note_wording_and_rarest_allele_choice(self):
        """Why: D19's sentence must read as data, never as a verdict - no "improbable" or
        "most likely" - and must describe the limiting (rarest) allele of the pair."""
        b = pgx.load_bundle()
        note = pgx.frequency_note(b.genes["CYP2C19"], "*2", "*35")
        self.assertEqual(note, "*35: not observed in East Asian and European samples, "
                         "1.6-3.2% in African American/Afro-Caribbean and Sub-Saharan "
                         "African samples (CPIC)")
        self.assertEqual(pgx.frequency_note(b.genes["CYP2C9"], "*1", "*80"),
                         "*80: CPIC publishes no allele frequency for it")
        self.assertEqual(pgx._rarest_allele(b.genes["CYP2C19"], "*1", "*35"), "*35")
        for word in ("improbable", "most likely", "unlikely", "probably"):
            self.assertNotIn(word, note.lower())

    def test_frequencies_change_no_call_no_score_no_order(self):
        """Why: D19 is display only. Deleting every frequency from the bundle must leave the
        candidates, their scores, the reported phenotype and their order untouched."""
        base = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                          row("CYP2C19", "rs12769205", "0/1")])

        def strip(b):
            for e in b["genes"].values():
                for a in e["alleles"].values():
                    a.pop("frequency", None)
        self.local_bundle(strip)
        bare = self.gene([row("CYP2C19", "rs4244285", "0/1"),
                          row("CYP2C19", "rs12769205", "0/1")])
        self.assertEqual([(d.diplotype, d.score, d.phenotype, d.conventional_call)
                          for d in bare.diplotypes],
                         [(d.diplotype, d.score, d.phenotype, d.conventional_call)
                          for d in base.diplotypes])
        self.assertEqual((bare.phenotype, bare.confidence), (base.phenotype, base.confidence))
        self.assertEqual(bare.diplotypes[1].frequency_note,
                         "*2: CPIC publishes no allele frequency for it")

    def test_bundle_frequencies_are_fractions_by_population_group(self):
        """Why: a percentage stored as a fraction (or the reverse) would print 100-fold
        wrong; the shape is pinned here and the count in the header."""
        n = 0
        for g, e in RAW["genes"].items():
            for name, a in e["alleles"].items():
                f = a.get("frequency")
                if not f:
                    continue
                n += 1
                self.assertTrue(all(isinstance(v, float) and 0 <= v <= 1 for v in f.values()),
                                (g, name))
        self.assertEqual(n, RAW["counts"]["alleles_with_frequency"])
        self.assertGreater(n, 100)


# ─── D21: duplicate rows are a conflict, not a homozygote ────────────────────
class DuplicateRowTests(PgxCase):
    def test_two_identical_heterozygous_rows_conflict(self):
        """Why: a genome that lists the same variant twice (two callers merged, or a
        duplicated record) must not be read as homozygous: *2/*2 Poor at high confidence
        would be a confident invention."""
        r = row("CYP2C19", "rs4244285", "0/1")
        g = self.gene([r, r])
        self.assertEqual(self.site_of(g, "rs4244285").call, "conflicting")
        self.assertIsNone(g.phenotype)          # the site counts as unread, not homozygous
        self.assertEqual(g.drugs, [])
        self.assertIn("rs4244285 (conflicting)", g.drugs_note)
        self.assertEqual(g.confidence, "low")

    def test_two_spellings_of_one_repeat_allele_conflict(self):
        """Why: C>CAT and CAT>CATAT are the same TA8 allele written two ways; summing them
        would report *28/*28 from a single heterozygous insertion."""
        s = bsite("UGT1A1", "rs3064744")
        g = self.gene([(s["chrom"], s["pos37"], "C", "CAT", "0/1", 30, 50, "PASS"),
                       (s["chrom"], s["pos37"], "CAT", "CATAT", "0/1", 30, 50, "PASS")],
                      gene="UGT1A1")
        self.assertEqual(self.site_of(g, "rs3064744").call, "conflicting")
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.drugs, [])

    def test_distinct_alleles_and_reference_rows_still_combine(self):
        """A split reference row for a different ALT does not contradict a variant."""
        s = bsite("UGT1A1", "rs3064744")
        alts = [(s["chrom"], s["pos37"], "C", "CAT", "0/1", 30, 50, "PASS"),
                (s["chrom"], s["pos37"], "C", "CATAT", "0/1", 30, 50, "PASS")]
        sibling = row("UGT1A1", "rs3064744", "0/0", alt="<NON_REF>")
        for rows in (alts, alts + [sibling], [sibling] + alts[::-1]):
            g = self.gene(rows, gene="UGT1A1")
            self.assertEqual(self.site_of(g, "rs3064744").genotype, "CATAT/CATATAT")
            self.assertNotIn("repeated calls", " ".join(g.caveats))
        g = self.gene([(s["chrom"], s["pos37"], "C", "CAT", "0/1", 30, 50, "PASS"),
                       (s["chrom"], s["pos37"], "C", "CATAT", "0/0", 30, 50, "PASS")],
                      gene="UGT1A1")
        self.assertEqual(self.site_of(g, "rs3064744").genotype, "CAT/CATAT")

    def test_one_homozygous_row_is_still_homozygous(self):
        """Why: 1/1 in a single row is two copies from one piece of evidence, which is
        exactly what the rule allows."""
        g = self.gene([row("CYP2C19", "rs4244285", "1/1")])
        self.assertEqual(self.dips(g), ["*2/*2"])
        self.assertEqual(g.phenotype, "Poor Metabolizer")


# ─── D22 / D23: what the response says about itself ──────────────────────────
class WordingConstantTests(PgxCase):
    def test_classification_is_explained_wherever_it_is_shown(self):
        """Why: an all-reference genome shows clopidogrel "Strong" for *1/*1 and tacrolimus
        "Strong" for CYP3A5 *3/*3, where CPIC's actual advice is the standard dose. Without
        the explanation the label reads as "change this medicine"."""
        out = self.call()
        self.assertIn(pgx.CLASSIFICATION_NOTE, out.notes)
        self.assertIn("strength of that recommendation", pgx.CLASSIFICATION_NOTE)
        self.assertIn("`recommendation` is CPIC's own text", pgx.CLASSIFICATION_NOTE)
        self.assertIn("standard dose", pgx.CLASSIFICATION_NOTE)
        self.assertIn("guideline link", pgx.CLASSIFICATION_NOTE)
        for gene in ("CYP2C19", "CYP3A5"):
            one = self.call(gene=gene)
            self.assertTrue(any(d.classification for d in one.genes[0].drugs), gene)
            self.assertIn(pgx.CLASSIFICATION_NOTE, one.notes, gene)

    def test_no_response_calls_them_affected_drugs(self):
        """Why: "the affected drugs" tells the reader their medicines are affected; the
        response lists the drugs CPIC has guidance for."""
        text = self.call().model_dump_json().lower()
        self.assertNotIn("affected drug", text)
        self.assertNotIn("affected", " ".join(pharmacogenomics.__doc__.split()).lower())

    def test_a_bundle_cannot_bring_a_disclaimer_back(self):
        """Why: original-feel O10. A bundle built before the change still has a
        `disclaimer` key; whatever it holds must not reach the response."""
        self.local_bundle(lambda b: b.update(disclaimer="ask your dealer"))
        out = self.call()
        self.assertNotIn("dealer", out.model_dump_json())
        self.assertFalse(hasattr(pgx, "DISCLAIMER"))

    def test_docstring_asks_for_the_recommendation_itself(self):
        """O14 preserves attributed CPIC guidance and separates personal decisions."""
        d = " ".join(pharmacogenomics.__doc__.split())
        self.assertIn("`recommendation` (CPIC's text for that phenotype, dosing included)", d)
        self.assertIn("give CPIC's `recommendation` for the phenotype as returned", d)
        self.assertFalse(hasattr(pgx, "NEVER_ADVISE"))
        self.assertIn("Cite the guideline link and keep alternatives conditional", d)
        self.assertIn("Never tell someone to start, stop or change medication", d)
        self.assertIn("confirming medication decisions with a qualified clinician", d)
        self.assertIn("X-linked", d)                      # G6PD's real reason (D3)
        self.assertNotIn("HLA typing would be needed", d)
        self.assertIn("X-linked", pgx.NOT_CALLABLE["G6PD"])
        self.assertIn("no rsID", pgx.NOT_CALLABLE["G6PD"])


class CaveatWordingTests(PgxCase):
    def test_inverted_site_caveat_names_only_the_sole_defining_allele(self):
        """Why: G at CYP2C19 rs3758581 appears in 32 definitions but is the whole of *1
        only. Saying "it defines *1, *2, *3, *4 ... so a genome with no call there carries
        that allele" reads as if the person carried *2, *3 and *4."""
        g = self.gene(gene="CYP2C19")
        cav = next(c for c in g.caveats if "star-allele base" in c)
        self.assertIn("it is the only defining variant of *1", cav)
        self.assertIn("carries *1 rather than CPIC's reference allele *38", cav)
        self.assertIn("part of the definition of 31 other alleles", cav)
        for name in ("*2,", "*3,", "*4,"):
            self.assertNotIn(name, cav)
        c3 = next(c for c in self.gene(gene="CYP3A5").caveats if "star-allele base" in c)
        self.assertIn("the only defining variant of *3", c3)
        self.assertNotIn("other alleles", c3)

    def test_skew_caveat_does_not_promise_a_reference_call(self):
        """Why: a carrier of a skipped allele is reported as whatever its remaining
        positions match - a *44 carrier reads as *17, not as the reference allele."""
        cav = next(c for c in self.gene(gene="CYP2C19").caveats
                   if c.startswith("newer alleles"))
        self.assertIn("may be reported as a different allele", cav)
        self.assertNotIn("as the reference allele", cav)

    def test_fallback_caveat_distinguishes_pharmcats_rule_from_ours(self):
        """Why: PharmCAT falls back to rs4149056 only when no call can be determined.
        Saying "as PharmCAT does" when a star pair was found but CPIC gives it no
        phenotype would misattribute our own, further-reaching fallback."""
        no_fit = self.gene([row("SLCO1B1", "rs4149056", "0/1"),
                            row("SLCO1B1", "rs185905373", "0/1"),
                            row("SLCO1B1", "rs556524705", "0/1")], gene="SLCO1B1")
        cav = next(c for c in no_fit.caveats if "rs4149056 genotype alone" in c)
        self.assertIn("as PharmCAT does when no call can be determined", cav)
        no_phen = self.gene([row("SLCO1B1", "rs200331427", "0/1")], gene="SLCO1B1")
        cav = next(c for c in no_phen.caveats if "rs4149056 genotype alone" in c)
        self.assertIn("falls back further than PharmCAT would", cav)
        self.assertNotIn("as PharmCAT does", cav)

    def test_dpyd_phase_caveat_is_accurate_with_a_homozygous_variant(self):
        """Why: with c.2846A>T homozygous (0.5 each) and c.1679T>G heterozygous the score is
        phase-independent, but the old wording explained that as "one decreased/no-function
        variant, or all calls homozygous", and neither is true here."""
        g = self.gene([row("DPYD", "rs67376798", "1/1"), row("DPYD", "rs55886062", "0/1")],
                      gene="DPYD")
        self.assertEqual(g.activity_score, "0.5")
        self.assertEqual(len(g.variants_found), 2)
        cav = next(c for c in g.caveats if "phase" in c)
        self.assertEqual(cav, "unphased data, but the score does not depend on phase here "
                         "(at most one decreased/no-function variant is heterozygous)")
        two_het = self.gene([row("DPYD", "rs67376798", "0/1"), row("DPYD", "rs55886062", "0/1")],
                            gene="DPYD")
        self.assertTrue(any("taken to be on different copies" in c for c in two_het.caveats))
        self.assertFalse(any("does not depend on phase" in c for c in two_het.caveats))

    def test_caveats_that_must_always_be_there(self):
        """Why: each of these is the only place the response admits a limit, and each was
        removable without a single test failing."""
        wgs = self.gene(gene="CYP2C9")
        self.assertTrue(any("assumed to match the GRCh37 reference" in c and
                            f"{wgs.sites_assumed} of {wgs.sites_total}" in c
                            for c in wgs.caveats))
        self.assertTrue(any(c.startswith("alleles CPIC defines but this panel skips")
                            for c in self.gene(gene="CYP2C19").caveats))
        sv = self.gene(gene="VKORC1")
        self.assertTrue(any(c.startswith("only rs9923231 is read") for c in sv.caveats))
        thio = self.gene(gene="TPMT")
        self.assertTrue(any("also depends on NUDT15" in c and "see the NUDT15 result" in c
                            for c in thio.caveats))
        tca = self.gene(gene="CYP2C19")
        self.assertTrue(any("also depends on" in c and "CYP2D6 is not called by this tool" in c
                            for c in tca.caveats))
        out = self.call(wgs=False)
        self.assertTrue(any("does not look like a whole genome" in n for n in out.notes))
        self.assertFalse(any("does not look like a whole genome" in n
                             for n in self.call().notes))


# ─── point 10: paths no test could fail on before ────────────────────────────
class ScoringAndTrackEdgeTests(PgxCase):
    def test_dpyd_sums_the_two_lowest_activity_values(self):
        """Why: with three variant copies (c.2846A>T homozygous at 0.5 plus c.1679T>G
        heterozygous at 0) CPIC sums the two lowest, 0 + 0.5 = 0.5. Taking the highest two
        would give 1.0 (Intermediate) and taking the first two as they come would depend on
        site order; both would pass a test that only used two variants."""
        g = self.gene([row("DPYD", "rs67376798", "1/1"), row("DPYD", "rs55886062", "0/1")],
                      gene="DPYD")
        self.assertEqual([(v.allele, v.zygosity, v.activity) for v in g.variants_found],
                         [("c.2846A>T", "homozygous", "0.5"),
                          ("c.1679T>G (*13)", "heterozygous", "0.0")])
        self.assertEqual(g.activity_score, "0.5")
        self.assertEqual(g.phenotype, RAW["genes"]["DPYD"]["phenotypes"]["0.5"])
        self.assertEqual(g.phenotype, "Poor Metabolizer")

    def test_a_no_coverage_track_interval_is_not_reference(self):
        """Why: the track's two statuses mean opposite things. Treating a low/no-coverage
        interval as "sequenced and matching" would call a gene normal from exactly the
        evidence that says it was not read."""
        sites = RAW["genes"]["TPMT"]["sites"]
        track = [(s["chrom"], s["pos37"], s["pos37"] + len(s["ref37"]) - 1, "no_coverage")
                 for s in sites]
        g = self.gene(gene="TPMT", wgs=False, track=track)
        self.assertEqual(g.sites_measured, 0)
        self.assertEqual(g.sites_not_covered, g.sites_total)
        self.assertIsNone(g.phenotype)
        self.assertEqual(g.confidence, "not_determined")

    def test_non_numeric_activity_value_uses_cpics_na_key(self):
        """Why: CPIC gives *10 the activity "n/a" (uncertain function). Treating that as 0,
        or dropping it so the reference value is used, would report Normal (2.0) for a
        genotype CPIC calls Indeterminate."""
        al = RAW["genes"]["CYP2C9"]["alleles"]
        self.assertEqual(al["*10"]["activity"], "n/a")
        sid, base = next(iter(al["*10"]["defs"].items()))
        s = next(x for x in RAW["genes"]["CYP2C9"]["sites"] if x["id"] == sid)
        g = self.gene([(s["chrom"], s["pos37"], s["ref37"], base, "0/1", 30, 50, "PASS")],
                      gene="CYP2C9")
        self.assertEqual([(d.diplotype, d.activity_score) for d in g.diplotypes],
                         [("*1/*10", "n/a")])
        self.assertEqual(g.phenotype, "Indeterminate")
        self.assertNotEqual(g.phenotype, RAW["genes"]["CYP2C9"]["phenotypes"]["2.0"])
        self.assertTrue(any("no numeric CPIC activity value for *10" in c for c in g.caveats))


# ─── point 9: a type-corrupt bundle must not raise through the tool ──────────
class CorruptBundleTests(PgxCase):
    CORRUPTIONS = (
        ("skipped_alleles", lambda e: e.update(skipped_alleles=["x"])),
        ("display_notes", lambda e: e.update(display_notes=5)),
        ("guideline_url", lambda e: e["drugs"][0].update(guideline_url=7)),
        ("classification", lambda e: e["drugs"][0].update(
            classification={"Normal Metabolizer": 3})),
        ("activity", lambda e: e["alleles"]["*2"].update(activity=1.0)),
        ("frequency", lambda e: e["alleles"]["*2"].update(frequency={"European": "lots"})),
        ("site_rsid", lambda e: e.update(site_rsid=9)),
        ("grch38", lambda e: e["sites"][0].pop("grch38")),
    )

    def test_each_corrupt_field_drops_the_gene_with_a_reason(self):
        """Why: these all raised an unstructured ToolError (a crash the user sees as "tool
        failed"). A bad field must drop that gene with a named reason and leave the rest of
        the response usable."""
        for name, mutate in self.CORRUPTIONS:
            with self.subTest(field=name):
                self.local_bundle(lambda b: mutate(b["genes"]["CYP2C19"]))
                out = self.call()
                self.assertNotIn("CYP2C19", [g.gene for g in out.genes])
                self.assertTrue(any("CYP2C19" in n for n in out.notes))
                self.assertTrue(out.genes)              # the other genes still answer
                self.make_genome()
                res = self.call_mcp({"gene": "CYP2C19"})
                self.assertEqual(res["error_type"], "not_available")

    def test_an_unexpected_failure_becomes_a_structured_error(self):
        """Why: belt and braces for the same class of bug. Whatever goes wrong inside the
        worker, the tool answers with `not_available`, never a bare ToolError."""
        self.make_genome()
        with mock.patch.object(pgx, "call_gene", side_effect=TypeError("boom")):
            res = self.call_mcp({})
        self.assertEqual(res["error_type"], "not_available")
        self.assertIn("TypeError", res["message"])


if __name__ == "__main__":
    unittest.main()
