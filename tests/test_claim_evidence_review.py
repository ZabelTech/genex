"""Hermetic tests for the claim-evidence REVIEW ROUND (specs/claim-evidence/decisions.md
D21-D31): the CYP3A5 inversion, the serious hold-back on compound and carrier findings,
the medicine-wording check on free text, catalogs that are corrupt rather than absent, the
per-drug CPIC levels, the undetermined-pharmacogene notes, the smaller D30 fixes, and the
deck tests D29 asks for, which drive the REAL sources at the DEFAULT evidence bar.

The pharmacogenomics tests use the real checked-in bundle `mcp_server/pgx_panel.json` as
the oracle, as D23 requires, with small synthetic genomes selected through GENOME_DB. No
network, no genome, no catalog data, no skips.
"""

from __future__ import annotations

import asyncio
import os
import shutil
import sqlite3
import tempfile
import unittest
from unittest import mock

from mcp_server import config, pgx, tools
from mcp_server.errors import GenoscopeError
from mcp_server.schemas import DiscoverOut, Evidence, Insight
from mcp_server.server import mcp          # registers every tool
from mcp_server.tools import discover, genome_summary

try:
    from test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                     tool_result)
    from test_discover import _PRS_FULL, _PRS_MINI, build_world, use
    from test_pharmacogenomics import PgxCase, row
except ImportError:  # pragma: no cover: `python -m unittest tests.<module>`
    from tests.test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                           tool_result)
    from tests.test_discover import _PRS_FULL, _PRS_MINI, build_world, use
    from tests.test_pharmacogenomics import PgxCase, row


def run(coro):
    return asyncio.run(coro)


# ─── D23. the CYP3A5 inversion ───────────────────────────────────────────────
# The site is inverted on GRCh37: the reference base C defines *3 (No function), so a
# genome with NO row at rs776746 is *3/*3, Poor Metabolizer — the ordinary European result
# at 0.857 (specs/pharmacogenomics/research.md). A row carrying T makes *1, the expresser.
_CYP3A5_SITE = ("CYP3A5", "rs776746")


class TypicalPhenotypeTests(unittest.TestCase):
    """D23(a). The comparator is the gene's POPULATION-TYPICAL phenotype, read from the
    bundle's own CPIC allele frequencies — not the phenotype of the reference allele pair.
    The bundle is the oracle, so these assertions move only when CPIC's data moves."""

    @classmethod
    def setUpClass(cls):
        pgx._BUNDLE_CACHE = None
        cls.bundle = pgx.load_bundle()

    def typical(self, gene):
        return tools._pgx_typical_phenotype(self.bundle.genes[gene], pgx)

    def test_cyp3a5_is_typically_a_poor_metabolizer_not_a_normal_one(self):
        """The whole defect in one assertion. `*3` (No function) is the common allele —
        0.924 in Europeans in this bundle — so Poor Metabolizer is the ordinary CYP3A5
        result and Normal Metabolizer is the notable one. The reference-allele comparator
        said the exact opposite."""
        self.assertEqual(self.typical("CYP3A5"), ("Poor Metabolizer", None))
        self.assertEqual(pgx._normal_phenotype(self.bundle.genes["CYP3A5"]),
                         "Normal Metabolizer")        # what the old rule compared against
        freq = self.bundle.genes["CYP3A5"].freq
        self.assertGreater(freq["*3"]["European"], freq["*1"]["European"])

    def test_every_other_shipped_gene_is_typically_the_reference_phenotype(self):
        """The new comparator must not quietly change the other ten genes: for all of
        them the common allele IS the reference allele, so the two rules agree and only
        CYP3A5 moves."""
        for gene, gd in self.bundle.genes.items():
            typical, _why = self.typical(gene)
            if gene == "CYP3A5":
                continue
            self.assertEqual(typical, pgx._normal_phenotype(gd), gene)

    def test_a_gene_with_no_determinable_typical_phenotype_says_why(self):
        """D23(a), second clause. VKORC1 and CYP4F2 have no CPIC phenotype map, so no
        typical phenotype can be read and no insight may be emitted; the reason is
        carried, not swallowed, because the deck has to name the gap."""
        for gene in ("VKORC1", "CYP4F2"):
            typical, why = self.typical(gene)
            self.assertIsNone(typical, gene)
            self.assertIn("no phenotype", why, gene)

    def test_a_gene_with_no_frequencies_at_all_is_undeterminable(self):
        gd = self.bundle.genes["TPMT"]
        with mock.patch.object(gd, "freq", {}):
            typical, why = tools._pgx_typical_phenotype(gd, pgx)
        self.assertIsNone(typical)
        self.assertEqual(why, "the bundle carries no allele frequencies for it")

    def test_a_tie_is_not_resolved(self):
        """Two alleles each most common in the same number of populations means the deck
        cannot say which result is ordinary. Guessing one would reintroduce exactly the
        CYP3A5 failure in a gene where the data is genuinely split."""
        gd = self.bundle.genes["TPMT"]
        with mock.patch.object(gd, "freq", {"*1": {"European": 0.9},
                                            "*2": {"African": 0.9}}):
            typical, why = tools._pgx_typical_phenotype(gd, pgx)
        self.assertIsNone(typical)
        self.assertIn("tie", why)


class Cyp3a5InversionTests(PgxCase):
    """D23 end to end, through the REAL pharmacogenomics worker: the card the reviewer
    found, and the card that should have been there instead."""

    def deck(self, min_evidence="B"):
        return tools._discover_pgx(min_evidence)

    def by_id(self, result, gene):
        return next((i for i in result.insights if i.id == gene), None)

    def test_an_all_reference_genome_gets_no_cyp3a5_card(self):
        """The defect: no call at rs776746 was read as `*3/*3`, labelled Poor Metabolizer
        and shown as a grade-A "discuss with a clinician" card — the ordinary result for
        most Europeans, presented as something to raise with a prescriber, and built
        entirely from the absence of rows."""
        self.make_genome()
        g = next(x for x in pgx._pharmacogenomics(None).genes if x.gene == "CYP3A5")
        self.assertEqual(g.phenotype, "Poor Metabolizer")     # the call is still right
        self.assertEqual(g.sites_measured, 0)
        self.assertIsNone(self.by_id(self.deck("D"), "CYP3A5"))

    def test_the_expresser_does_get_a_card(self):
        """The other half: CPIC's tacrolimus guidance is about the expresser, and that
        genome got nothing at all before. A row carrying T at the inverted site makes
        `*1/*1`, Normal Metabolizer, which differs from the population-typical result."""
        self.make_genome([row(*_CYP3A5_SITE, "1/1", alt="T")])
        g = next(x for x in pgx._pharmacogenomics(None).genes if x.gene == "CYP3A5")
        self.assertEqual(g.phenotype, "Normal Metabolizer")
        i = self.by_id(self.deck("D"), "CYP3A5")
        self.assertIsNotNone(i, "the expresser must be the CYP3A5 insight")
        self.assertEqual(i.title, "CYP3A5: Normal Metabolizer")
        self.assertIn("tacrolimus", i.why)

    def test_a_phenotype_from_assumed_reference_only_is_never_grade_a_or_actionable(self):
        """D23(b). A phenotype read from the ABSENCE of variant rows must not be shown as
        grade A with "discuss with a clinician": that is the shape of the card the
        reviewer found, and the evidence under it is an assumption, not a measurement.

        Unit level on purpose. With the current bundle the state cannot be reached end to
        end — an all-reference call yields each gene's reference phenotype, which for
        every shipped gene (CYP3A5 included, now that the comparator is fixed) IS the
        population-typical one, so rule 2 returns before the grade is set. The guard
        exists because the comparator is read from CPIC frequency data: a future bundle
        where one gene's typical phenotype moves would make this reachable, and it must
        not come back as a grade-A action card. Compare `_LOWER_GRADE['D']`, pinned the
        same way in round one."""
        def gene(measured, assumed):
            g = pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")])
            g.sites_measured, g.sites_assumed = measured, assumed
            g.sites_total = measured + assumed
            return g

        with pgx_genes(gene(0, 7)):
            assumed = tools._discover_pgx("D").insights[0]
        self.assertEqual((assumed.evidence.grade, assumed.actionability),
                         ("B", "none"))
        self.assertIn(tools._PGX_ASSUMED_CAVEAT, assumed.caveats)
        self.assertNotIn(assumed.actionability, tools._ACTIONABLE_VALUES)
        with pgx_genes(gene(1, 6)):
            measured = tools._discover_pgx("D").insights[0]
        self.assertEqual((measured.evidence.grade, measured.actionability),
                         ("A", "discuss_with_clinician"))
        self.assertNotIn(tools._PGX_ASSUMED_CAVEAT, measured.caveats)

    def test_an_assumed_only_insight_cannot_reach_the_actionable_lens(self):
        """The consequence that matters: `actionable` keeps only the two action values, so
        an assumed-reference phenotype is structurally excluded from the lens whose whole
        promise is that there is something to do."""
        g = pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")])
        g.sites_measured, g.sites_assumed, g.sites_total = 0, 7, 7
        with pgx_genes(g):
            kept = [i for i in tools._discover_pgx("D").insights
                    if i.actionability in tools._ACTIONABLE_VALUES]
        self.assertEqual(kept, [])

    def test_every_shipped_gene_fires_only_for_a_non_typical_phenotype(self):
        """D23's "a test per shipped gene", with the bundle as the oracle: for each gene
        the typical phenotype produces NO insight and some other phenotype that has a
        qualifying pair DOES. Catches an inversion in any gene, not only CYP3A5."""
        bundle = pgx.load_bundle()
        checked = []
        for gene, gd in bundle.genes.items():
            typical, _why = tools._pgx_typical_phenotype(gd, pgx)
            if typical is None:
                continue
            with pgx_genes(pgene(gene, typical, [pdrug("a drug", "A")])):
                self.assertEqual(tools._discover_pgx("D").insights, [], gene)
            others = sorted({p for p in gd.phenotypes.values()
                             if p and p != typical and p != tools._PGX_INDETERMINATE})
            self.assertTrue(others, gene)
            with pgx_genes(pgene(gene, others[0], [pdrug("a drug", "A")])):
                got = tools._discover_pgx("D").insights
            self.assertEqual([i.id for i in got], [gene], (gene, others[0]))
            checked.append(gene)
        self.assertEqual(sorted(checked), ["ABCG2", "CYP2C19", "CYP2C9", "CYP3A5",
                                           "DPYD", "NUDT15", "SLCO1B1", "TPMT",
                                           "UGT1A1"])


# ─── D24. per-drug CPIC levels ───────────────────────────────────────────────
class PerDrugLevelTests(unittest.TestCase):
    """D24. "CPIC has prescribing guidance (level A) for amitriptyline, brivaracetam,
    citalopram ... and 10 more" was false for every level-B drug in that list, and the
    basis line repeated the claim."""

    def one(self, *drugs):
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", list(drugs))):
            got = tools._discover_pgx("D").insights
        self.assertEqual(len(got), 1, got)
        return got[0]

    def test_the_level_is_stated_per_drug(self):
        i = self.one(pdrug("clopidogrel", "A"), pdrug("doxepin", "B"),
                     pdrug("voriconazole", "A"))
        self.assertIn("at A for clopidogrel, voriconazole; B for doxepin", i.why)
        self.assertNotIn("A for doxepin", i.why)

    def test_the_basis_names_the_count_at_each_level(self):
        i = self.one(pdrug("clopidogrel", "A"), pdrug("doxepin", "B"),
                     pdrug("brivaracetam", "A/B"))
        self.assertEqual(i.evidence.basis,
                         "claim-level: CPIC guidance for 3 gene-drug pair(s) "
                         "(1 at level A, 1 at level A/B, 1 at level B); grades the "
                         "guideline, not this genotype call")

    def test_the_best_level_still_decides_the_grade(self):
        """The grade is about the strongest guidance behind the insight; what D24 forbids
        is applying that level to the drugs it does not describe."""
        self.assertEqual(self.one(pdrug("x", "A"), pdrug("y", "B")).evidence.grade, "A")
        self.assertEqual(self.one(pdrug("y", "B")).evidence.grade, "B")

    def test_levels_are_ordered_best_first_and_each_list_alphabetically(self):
        i = self.one(pdrug("z", "B"), pdrug("a", "B"), pdrug("m", "A"))
        self.assertIn("at A for m; B for a, z", i.why)

    def test_the_per_drug_wording_still_passes_the_cpic_template_check(self):
        """D14's machine check runs on the template, and D24 rewrote the template."""
        for text in (tools._PGX_TITLE, tools._PGX_WHY, tools._PGX_BASIS):
            bare = text
            for ph in tools._PGX_PLACEHOLDERS:
                bare = bare.replace(ph, "")
            self.assertEqual(tools._PGX_FORBIDDEN_RE.findall(bare), [], text)


# ─── D25. a pharmacogene that cannot be called says so ───────────────────────
class PgxGapNoteTests(PgxCase):
    def test_an_all_undetermined_upload_says_which_genes_and_why(self):
        """D25 / Rule 11. A non-whole-genome upload determines nothing, and the deck said
        "no candidates", which reads as "nothing to discuss"."""
        self.make_genome(wgs=False)
        r = tools._discover_pgx("D")
        self.assertEqual(r.insights, [])
        note = next((n for n in r.notes if "could not be determined" in n), None)
        self.assertIsNotNone(note, r.notes)
        self.assertIn("11 pharmacogene(s) could not be determined", note)
        self.assertNotIn("population-typical", "".join(r.notes))
        for gene in pgx.SUPPORTED_GENES:
            self.assertIn(gene, note)
        self.assertIn("pharmacogenomics()", note)

    def test_a_called_gene_with_nothing_to_compare_is_not_called_undetermined(self):
        """D25. VKORC1 and CYP4F2 ARE called from an all-reference genome; what they lack
        is a CPIC phenotype to compare. Reporting them as "could not be determined from
        this genome" names the wrong cause and sends the reader to re-upload."""
        self.make_genome()
        r = tools._discover_pgx("D")
        note = next((n for n in r.notes if "population-typical" in n), None)
        self.assertIsNotNone(note, r.notes)
        self.assertIn("2 pharmacogene(s) were called but have no", note)
        self.assertIn("CYP4F2", note)
        self.assertIn("VKORC1", note)
        self.assertFalse([n for n in r.notes if "could not be determined" in n],
                         r.notes)

    def test_the_two_reasons_are_never_merged(self):
        """The discriminator is the genome, not the phenotype being absent: an upload
        that determines nothing gets the genome note for all eleven genes and no
        bundle note at all."""
        self.make_genome(wgs=False)
        notes = tools._discover_pgx("D").notes
        self.assertTrue([n for n in notes if "could not be determined" in n])
        self.assertFalse([n for n in notes if "population-typical" in n], notes)

    def test_the_gap_note_count_is_read_from_the_not_callable_list(self):
        """D25: the "two pharmacogenes" sentence was hand-maintained. The count and the
        names now come from `pgx.NOT_CALLABLE`, so the note cannot go stale."""
        note = tools._pgx_gap_note()
        self.assertIn(f"{len(pgx.NOT_CALLABLE)} gene(s)", note)
        for gene in pgx.NOT_CALLABLE:
            self.assertIn(gene, note)
        with mock.patch.object(pgx, "NOT_CALLABLE", {"CYP2D6": "r", "G6PD": "r"}):
            self.assertIn("2 gene(s)", tools._pgx_gap_note())

    def test_the_gap_note_never_fails_a_call(self):
        import mcp_server
        with mock.patch.object(tools, "_log") as log:
            with mock.patch.object(mcp_server, "pgx", object()):
                self.assertEqual(tools._pgx_gap_note(), tools._PGX_GAP_FALLBACK)
            self.assertTrue(log.exception.called)

    def test_the_notes_survive_into_the_deck(self):
        """A note the deck drops is a note nobody reads: these are degrade notes, not
        shortfall notes, so `_deck_notes` must keep them."""
        self.make_genome(wgs=False)
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        paths = dict(build_world(os.path.join(d, "w")),
                     genome=os.environ["GENOME_DB"])
        with use(paths):
            out = run(discover(min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertTrue(any("pharmacogene(s) could not be determined" in n
                            for n in out.notes), out.notes)


# ─── D26. the medicine-wording check covers every source ─────────────────────
_ADVICE_SUMMARY = "Reduce warfarin dose; stop if bleeding"


class MedicineWordingTests(unittest.TestCase):
    """D26. A SNPedia summary that is a prescribing instruction was printed verbatim, in
    the same response that said VKORC1 is not covered. D14 is about what the person reads,
    not about which template produced it."""

    def ins(self, **kw):
        base = dict(id="rs1", kind="genotype", source="snpedia", title="t", why="w",
                    evidence=Evidence(grade="B", basis="claim-level: x", pmids=[]),
                    actionability="none", sensitivity="health")
        return Insight(**{**base, **kw})

    def test_the_measured_string_is_caught_wherever_it_is_rendered(self):
        for field in ("title", "why", "outcome", "self_check"):
            got = tools._medicine_advice(self.ins(**{field: _ADVICE_SUMMARY}))
            self.assertIsNotNone(got, field)
        self.assertIsNotNone(tools._medicine_advice(
            self.ins(caveats=["ok", _ADVICE_SUMMARY])))

    def test_both_word_orders_are_caught(self):
        """The pattern has two branches and each needs its own case, or dropping one
        survives: "Lower the clopidogrel dose" ends at the dose word, so only
        verb-then-dose matches it, and "dose should be reduced" only matches the other
        way round. (The reviewer's measured string, "Reduce warfarin dose; stop if
        bleeding", happens to match BOTH, which is why it cannot stand in for either.)"""
        for text in ("Lower the clopidogrel dose", "Halve the dose",
                     "consider a reduced starting dose"):
            self.assertIsNotNone(tools._medicine_advice(self.ins(why=text)), text)
        for text in ("the dose should be reduced", "dosing may need adjusting"):
            self.assertIsNotNone(tools._medicine_advice(self.ins(why=text)), text)

    def test_ordinary_genetics_wording_is_not_caught(self):
        """The reason the CPIC template check cannot simply be reused on free text:
        "increased risk" and "decreased function" are in most SNPedia summaries, and
        withholding every one of them would empty the deck and teach nobody anything."""
        for text in ("increased risk of type 2 diabetes", "decreased enzyme function",
                     "associated with increased drug clearance", "avoid alcohol",
                     "faster caffeine metabolism", "stop smoking"):
            self.assertIsNone(tools._medicine_advice(self.ins(why=text)), text)

    def test_a_failing_insight_is_withheld_and_counted_never_reworded(self):
        notes: list = []
        kept = tools._withhold_medicine_advice(
            [self.ins(id="a"), self.ins(id="b", why=_ADVICE_SUMMARY)], notes)
        self.assertEqual([i.id for i in kept], ["a"])
        self.assertEqual(len(notes), 1)
        self.assertIn("1 item(s) were withheld because the source text reads as advice "
                      "about a medicine (snpedia)", notes[0])
        self.assertNotIn("warfarin", notes[0])      # repeating it would defeat the point

    def test_the_cpic_insight_itself_is_never_withheld(self):
        """The check must not swallow the source it was written for: the CPIC template
        names a prescriber on purpose."""
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer",
                             [pdrug("clopidogrel", "A")])):
            insights = tools._discover_pgx("D").insights
        self.assertEqual(len(insights), 1)
        self.assertIsNone(tools._medicine_advice(insights[0]))

    def test_the_shipped_panel_has_no_item_that_would_be_withheld(self):
        """A false positive here silently removes a curated trait, so the whole shipped
        panel is checked rather than a sample."""
        panel = tools._load_panel()
        for entry in [*panel.traits, *panel.models]:
            texts = [entry["title"], entry.get("self_check") or ""]
            for out in (entry.get("outcomes") or {}).values():
                texts += [out["label"], out["sentence"]]
            for text in texts:
                self.assertIsNone(tools._MEDICINE_ADVICE_RE.search(text),
                                  (entry["id"], text))


class MedicineWordingEndToEndTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name):
        """A world whose rs101 SNPedia summary is a prescribing instruction."""
        import test_discover as td
        attrs = [(a[0], *a[1:5], _ADVICE_SUMMARY, a[6]) if a[0] == "rs101" else a
                 for a in td._ATTRS]
        with mock.patch.object(td, "_ATTRS", attrs):
            return build_world(os.path.join(self.tmp, name), prs=_PRS_MINI)

    def test_every_lens_withholds_it_with_a_note(self):
        paths = self.world("a")
        for lens in ("highlights", "actionable", "surprising", "good_news", "risks",
                     "fun", "polygenic_extremes"):
            with use(paths):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
            self.assertIsInstance(out, DiscoverOut, lens)
            for ins in out.insights:
                self.assertNotIn("Reduce warfarin dose", ins.title, lens)
                self.assertIsNone(tools._medicine_advice(ins), (lens, ins.id))

    def test_the_withholding_is_stated_not_silent(self):
        with use(self.world("b")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertNotIn("rs101", [i.id for i in out.insights])
        self.assertTrue(any("reads as advice about a medicine" in n for n in out.notes),
                        out.notes)


# ─── D27. a corrupt catalog degrades to a note ───────────────────────────────
class CorruptCatalogTests(unittest.TestCase):
    """D27. A zero-byte or corrupt prs.db raises `sqlite3.DatabaseError`, not
    `GenoscopeError`, and only the latter was caught: the DEFAULT call — the one an
    assistant makes without any parameter — came back as an opaque `ToolError`."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.paths = build_world(os.path.join(self.tmp, "w"), prs=_PRS_FULL)

    def corrupt(self, which, content=b""):
        with open(self.paths[which], "wb") as fh:
            fh.write(content)

    def test_the_default_call_degrades_to_a_source_note(self):
        for content in (b"", b"this is not a database"):
            self.corrupt("prs", content)
            with use(self.paths):
                res = tool_result("discover", {})
            self.assertFalse(res.get("error"), res)
            self.assertTrue(any("polygenic_extremes source unavailable" in n
                                for n in res["notes"]), res["notes"])
            self.assertTrue(res["insights"], "the other sources still work")

    def test_a_corrupt_snpedia_db_is_a_structured_error_not_a_toolerror(self):
        """snpedia.db is what the deck's PRELUDE reads to infer ancestry, so there is no
        source to degrade away and the deck genuinely cannot be built. D27 is about the
        shape of the failure: a message naming the problem, not a ToolError."""
        self.corrupt("snpedia", b"not a database")
        with use(self.paths):
            res = tool_result("discover", {})
        self.assertTrue(res.get("error"), res)
        self.assertIn("unreadable", res["message"])
        self.assertIn("DatabaseError", res["message"])
        self.assertIn("discover(lens='fun')", res["suggestion"])

    def test_a_single_lens_gives_a_structured_error_not_a_toolerror(self):
        """A single lens has nothing else to show, so it still fails — but with a message
        the model can act on rather than an opaque ToolError."""
        self.corrupt("prs", b"not a database")
        with use(self.paths):
            res = tool_result("discover", {"lens": "polygenic_extremes"})
        self.assertTrue(res.get("error"), res)
        self.assertIn("unreadable", res["message"])
        self.assertIn("polygenic_extremes", res["message"])

    def test_a_genoscope_error_keeps_its_own_message(self):
        """The new catch-all must not swallow the structured errors that already worked:
        an ABSENT prs.db is a documented `not_found`, not an "unreadable" surprise."""
        with use(dict(self.paths, prs=os.path.join(self.tmp, "gone.db"))):
            res = tool_result("discover", {"lens": "polygenic_extremes"})
        self.assertEqual(res["error_type"], "not_found")
        self.assertNotIn("unreadable", res["message"])


# ─── D30. the smaller findings ───────────────────────────────────────────────
class SmallerFindingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_the_withheld_count_is_distinct_ids_not_a_per_source_sum(self):
        """D30. `surprising` and `good_news` grade the SAME SNPedia candidates, so the
        plain sum reported one rsID twice and the deck claimed more was held back than
        existed."""
        shared = tools._LensResult([], 0, 2, [], withheld_ids=["rs1", "rs2"])
        other = tools._LensResult([], 0, 1, [], withheld_ids=["rs2"])
        self.assertEqual(tools._deck_withheld({"surprising": shared,
                                               "good_news": other}), 2)
        no_ids = tools._LensResult([], 0, 3, [])
        self.assertEqual(tools._deck_withheld({"a": shared, "b": no_ids}), 5)

    def test_each_source_reports_the_ids_it_withheld(self):
        paths = build_world(os.path.join(self.tmp, "w"), prs=_PRS_FULL)
        with use(paths):
            for name in ("surprising", "good_news", "risks"):
                r = tools._discover_genotype_lenses(name, "A", "EUR", True, 25, 0)
                self.assertEqual(len(r.withheld_ids or []),
                                 r.withheld_below_evidence, name)
            r = tools._discover_prs("EUR", "A", 25, 0)
            self.assertEqual(len(r.withheld_ids or []), r.withheld_below_evidence)
            r = tools._discover_fun("EUR", None, "A", 25, 0)
            self.assertEqual(len(r.withheld_ids or []), r.withheld_below_evidence)
        # The pharmacogene source too, and the ids must be the ones actually dropped:
        # reporting every candidate id would inflate the deck's distinct-id count.
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("a", "A")]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("b", "B")])):
            r = tools._discover_pgx("A")
        self.assertEqual([i.id for i in r.insights], ["CYP2C19"])
        self.assertEqual((r.withheld_below_evidence, r.withheld_ids), (1, ["TPMT"]))

    def test_a_degrade_note_shared_by_two_sources_appears_once(self):
        """D30. `surprising` and `good_news` read the same tables, so "citation tables
        unavailable" arrived twice in one response and read as two separate problems."""
        with use(build_world(os.path.join(self.tmp, "c"), citation_tables=False)):
            out = run(discover(min_evidence="D", limit=25))
        dupes = [n for n in set(out.notes) if out.notes.count(n) > 1]
        self.assertEqual(dupes, [], out.notes)
        self.assertTrue(any("citation tables unavailable" in n for n in out.notes))

    def test_the_deck_withheld_note_names_the_next_lower_grade(self):
        """D30 twice over: `_withheld_note` (single lenses) and `_deck_withheld_note`
        (the decks) are separate functions and each hard-coded `'C'`. At the default bar
        `'B'` the correct answer IS `'C'`, so only a run at `'A'` can tell them apart."""
        self.assertIn("pass min_evidence='B'", tools._deck_withheld_note(3, "A"))
        self.assertIn("pass min_evidence='C'", tools._deck_withheld_note(3, "B"))
        self.assertIn("pass min_evidence='D'", tools._deck_withheld_note(3, "C"))
        paths = build_world(os.path.join(self.tmp, "wn"), prs=_PRS_FULL)
        with use(paths):
            out = run(discover(min_evidence="A", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertGreater(out.withheld_below_evidence, 0)
        note = next(n for n in out.notes if "were withheld" in n)
        self.assertIn("pass min_evidence='B'", note)
        self.assertNotIn("min_evidence='C'", note)

    def test_the_single_lens_withheld_note_names_the_next_lower_grade(self):
        """D30. `_withheld_note` suggested `min_evidence='C'` whatever the bar: at 'A' it
        skipped 'B', and at 'C' it suggested the bar the caller already passed."""
        self.assertIn("pass min_evidence='B'", tools._withheld_note(3, "A"))
        self.assertIn("pass min_evidence='C'", tools._withheld_note(3, "B"))
        self.assertIn("pass min_evidence='D'", tools._withheld_note(3, "C"))

    def test_the_fallback_panel_note_reaches_the_deck(self):
        """D30. `polygenic_extremes` said which reference panel a percentile was against
        when ancestry could not be inferred; the deck shows polygenic insights too and
        said nothing."""
        paths = build_world(os.path.join(self.tmp, "d"), prs=_PRS_FULL, n_markers=19)
        with use(paths):
            out = run(discover(min_evidence="D", limit=25))
        self.assertIsNone(out.population)
        self.assertTrue(any(i.kind == "polygenic_score" for i in out.insights))
        self.assertIn(tools._FALLBACK_PANEL_NOTE, out.notes)

    def test_base_rate_does_not_survive_the_last_polygenic_insight(self):
        """D30. `base_rate` exists to be read AGAINST the percentiles on the page; left
        behind alone it is a statement about scores the response no longer shows."""
        paths = build_world(os.path.join(self.tmp, "e"), prs=_PRS_FULL)
        with use(paths):
            full = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
            self.assertIsNotNone(full.base_rate)
            out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        out.cap(len(out.model_dump_json()) // 4)
        self.assertTrue(out.truncated)
        if not any(i.kind == "polygenic_score" for i in out.insights):
            self.assertIsNone(out.base_rate)
        out.insights = []
        out.cap(10 ** 9)
        self.assertIsNone(out.base_rate)

    def test_a_pgx_caveat_never_points_at_a_result_in_this_response(self):
        """D30. `pharmacogenomics()` says "see the ABCG2 result in this response", true
        there and false on a deck that shows one pharmacogene per round."""
        caveat = ("the guideline for rosuvastatin also depends on ABCG2, SLCO1B1; see "
                  "the ABCG2 result in this response, so no per-phenotype "
                  "classification is given")
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")],
                             caveats=[caveat])):
            i = tools._discover_pgx("D").insights[0]
        got = next(c for c in i.caveats if "rosuvastatin" in c)
        self.assertNotIn("in this response", got)
        self.assertIn("ABCG2 is reported by pharmacogenomics()", got)


# ─── D29. the deck's own tests must exercise its real sources ────────────────
class RealSourceDeckTests(unittest.TestCase):
    """D29. The deck tests stubbed `_deck_run` and everything else ran at
    `min_evidence='D'`, so nothing checked what the deck passes to its sources: a deck
    that ignored `min_evidence` entirely passed the whole suite, and did show grade C and
    D items at the default bar. These tests drive the REAL sources at the DEFAULT bar."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_PRS_FULL)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def deck(self, **kw):
        with use(self.paths):
            out = run(discover(**kw))
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def test_the_default_bar_reaches_every_source(self):
        """The mutation D29 names: a deck that drops `min_evidence` on the floor. At the
        default bar no item may be graded below B, from any source, and the same call at
        'D' must show some — otherwise the assertion is vacuous."""
        default = self.deck(limit=25)
        self.assertTrue(default.insights)
        self.assertEqual(default.min_evidence, "B")
        for i in default.insights:
            self.assertIn(i.evidence.grade, ("A", "B", None), (i.id, i.source))
        loose = self.deck(min_evidence="D", limit=25)
        self.assertTrue([i for i in loose.insights
                         if i.evidence.grade in ("C", "D")],
                        "fixture must contain C/D items for this to mean anything")

    def test_the_bar_reaches_each_source_individually(self):
        """Per source, not just in aggregate: a deck that passed a hard-coded 'D' to one
        source would still look right overall."""
        seen = set()
        for bar in ("A", "B", "C", "D"):
            out = self.deck(min_evidence=bar, limit=25)
            allowed = ("A", "B", "C", "D")[:("A", "B", "C", "D").index(bar) + 1]
            for i in out.insights:
                self.assertIn(i.evidence.grade, (*allowed, None), (bar, i.id, i.source))
                seen.add(i.source)
        self.assertGreaterEqual(len(seen), 3, seen)

    def test_raising_the_bar_never_adds_an_item(self):
        ids = {bar: {i.id for i in self.deck(min_evidence=bar, limit=25).insights}
               for bar in ("A", "B", "C", "D")}
        for tighter, looser in (("A", "B"), ("B", "C"), ("C", "D")):
            self.assertTrue(ids[tighter] <= ids[looser], (tighter, looser))

    def test_the_withheld_count_and_note_are_real_at_the_default_bar(self):
        out = self.deck(limit=25)
        if out.withheld_below_evidence:
            self.assertTrue(any("were withheld" in n and "min_evidence='C'" in n
                                for n in out.notes), out.notes)
        loose = self.deck(min_evidence="D", limit=25)
        self.assertEqual(loose.withheld_below_evidence, 0)
        self.assertGreaterEqual(len(loose.insights), len(out.insights))

    def test_the_hold_back_runs_on_every_real_source(self):
        """D21/D22 are about what the DEFAULT deck shows, and the deck tests stubbed the
        sources away. Each source in turn is given a `serious` item by patching
        `_sensitivity` for that source only; its items must leave the deck, and the
        held-back note must appear for every id that no other source still shows (the
        twin rule: a panel item held back while the SNPedia item with the same id is
        shown is not "held back from this deck")."""
        real = tools._sensitivity
        base = self.deck(min_evidence="D", limit=25)
        self.assertTrue({i.source for i in base.insights} >=
                        {"snpedia", "curated_panel", "pgs_catalog"},
                        {i.source for i in base.insights})
        for source in ("snpedia", "curated_panel", "pgs_catalog"):
            def fake(src, *a, _s=source, **kw):
                return "serious" if src == _s else real(src, *a, **kw)
            with mock.patch.object(tools, "_sensitivity", fake):
                out = self.deck(min_evidence="D", limit=25)
            self.assertFalse([i for i in out.insights if i.source == source],
                             (source, [i.id for i in out.insights]))
            gone = ({i.id for i in base.insights if i.source == source}
                    - {i.id for i in out.insights})
            noted = any("serious item(s) held back" in n for n in out.notes)
            self.assertEqual(noted, bool(gone), (source, gone, out.notes))
            self.assertEqual(out.next, ["discover(lens=\'risks\')"] if gone else [],
                             source)

    def test_the_held_back_count_is_the_deck_s_own_not_a_source_sum(self):
        """A serious item still shown under another source counts zero: the deck must
        never say an item was held back while it is on the page."""
        real = tools._sensitivity
        with mock.patch.object(
                tools, "_sensitivity",
                lambda src, *a, **kw: "serious" if src == "snpedia"
                else real(src, *a, **kw)):
            out = self.deck(min_evidence="D", limit=25)
        shown = {i.id for i in out.insights}
        note = next((n for n in out.notes if "serious item(s) held back" in n), "")
        if note:
            k = int(note.split()[0])
            self.assertGreater(k, 0)
            self.assertLessEqual(k, 25)
        self.assertFalse([i for i in out.insights if i.sensitivity == "serious"], shown)

    def test_the_population_reaches_each_source_and_the_response(self):
        out = self.deck(population="EUR", limit=25)
        self.assertEqual((out.population, out.population_source), ("EUR", "caller"))
        # Per SOURCE, not in aggregate: polygenic insights get their population from
        # the genome's own precomputed ancestry, so they report EUR even when the deck
        # passes no population to its sources at all. Only the rsID-keyed sources prove
        # the argument arrived.
        for source in ("snpedia", "curated_panel"):
            rar = [i for i in out.insights
                   if i.source == source and i.rarity is not None]
            self.assertTrue(rar, f"no {source} item carries rarity")
            for i in rar:
                self.assertEqual(i.rarity.population, "EUR", i.id)
        prs = [i for i in out.insights if i.kind == "polygenic_score"]
        self.assertTrue(prs)
        for i in prs:
            self.assertIn("EUR", i.why)

    def test_an_inferred_population_is_reported_and_used(self):
        out = self.deck(limit=25)
        self.assertEqual((out.population, out.population_source), ("EUR", "inferred"))
        self.assertTrue(any("population inferred as EUR" in n for n in out.notes))

    def test_the_source_order_is_the_fixed_deck_order(self):
        """The first appearance of each source must follow `_HIGHLIGHT_SOURCES`; a deck
        that sorted by grade or magnitude across sources would reorder them."""
        out = self.deck(min_evidence="D", limit=25)
        order, first = [], {}
        for i in out.insights:
            if i.source not in first:
                first[i.source] = len(order)
                order.append(i.source)
        expected = {"curated_panel": 0, "snpedia": 1, "cpic": 2, "pgs_catalog": 4}
        ranked = sorted(order, key=lambda s: expected[s])
        self.assertEqual(order, ranked, order)

    def test_no_item_appears_twice_in_the_real_deck(self):
        """Five deck sources read overlapping catalogs — `surprising` and `good_news` are
        the same SNPedia table, and the curated panel and SNPedia share rsIDs — so the
        deck has to de-duplicate. (`Insight.source` is NOT the deck source: two SNPedia
        items in a row are two different deck sources, which is why the round-robin is
        pinned on the deck-source list instead, above.)"""
        out = self.deck(min_evidence="D", limit=25)
        ids = [i.id for i in out.insights]
        self.assertEqual(sorted(ids), sorted(set(ids)), ids)

    def test_the_actionable_lens_runs_its_real_sources_at_the_default_bar(self):
        """The grade assertion alone cannot fail here -- `actionable`'s two sources emit
        only A and B items -- so the bar is checked where it is observable: at
        `min_evidence='A'` the grade-B lifestyle entry must be WITHHELD and counted, and
        at 'B' it must come back."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        with adh1b_fixture():        # determines the grade-B lifestyle entry
            paths = build_world(os.path.join(d, "a"), prs=_PRS_FULL)
        with use(paths):
            out = run(discover(lens="actionable"))
            strict = run(discover(lens="actionable", min_evidence="A"))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertEqual(out.min_evidence, "B")
        for i in out.insights:
            self.assertIn(i.evidence.grade, ("A", "B"), i.id)
            self.assertIn(i.actionability, tools._ACTIONABLE_VALUES, i.id)
        self.assertEqual(out.next, ["clinical_variants()"])
        self.assertIsInstance(strict, DiscoverOut, strict)
        self.assertTrue([i for i in out.insights if i.evidence.grade == "B"],
                        "fixture must have a grade-B actionable item")
        self.assertEqual([i.evidence.grade for i in strict.insights],
                         ["A"] * len(strict.insights))
        self.assertGreater(strict.withheld_below_evidence, 0)
        self.assertLess(len(strict.insights), len(out.insights))

    def test_every_next_entry_of_the_default_deck_resolves(self):
        out = self.deck(limit=25)
        with use(self.paths):
            for i in out.insights:
                for call in i.next:
                    name = call.split("(")[0]
                    self.assertIn(name, {t.name for t in run(mcp.list_tools())},
                                  (i.id, call))
            for call in out.next:
                self.assertIn(call.split("(")[0],
                              {t.name for t in run(mcp.list_tools())}, call)

    def test_the_genome_summary_hook_offers_a_deck_that_really_works(self):
        """D29 names the hooks: `genome_summary` offers `discover()` when any deck source
        works, so the offer must be executable and non-empty on this world."""
        with use(self.paths):
            summary = run(genome_summary())
            self.assertIn("discover()", summary.next)
            out = run(discover())
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertTrue(out.insights)

    def test_the_hook_is_withdrawn_when_no_source_works(self):
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        paths = build_world(os.path.join(d, "x"), snpedia=False)
        panel, cache = tools._PANEL_PATH, tools._PANEL_CACHE
        self.addCleanup(lambda: setattr(tools, "_PANEL_CACHE", cache))
        tools._PANEL_PATH = os.path.join(d, "no-panel.json")
        tools._PANEL_CACHE = None
        try:
            with use(paths), mock.patch.object(tools, "_pgx_bundle_loads",
                                               return_value=False):
                self.assertNotIn("discover()", run(genome_summary()).next)
        finally:
            tools._PANEL_PATH = panel
            tools._PANEL_CACHE = None

    def test_paging_the_real_deck_is_stable(self):
        full = self.deck(min_evidence="D", limit=25)
        page1 = self.deck(min_evidence="D", limit=4, offset=0)
        page2 = self.deck(min_evidence="D", limit=4, offset=4)
        self.assertEqual([i.id for i in page1.insights + page2.insights],
                         [i.id for i in full.insights[:8]])
        self.assertEqual({page1.total_matches, page2.total_matches},
                         {full.total_matches})


if __name__ == "__main__":
    unittest.main()
