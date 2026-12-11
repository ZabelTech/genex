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
import dataclasses
import os
import shutil
import sqlite3
import tempfile
import unittest
from unittest import mock

import build_gwas
from mcp_server import config, pgx, tools
from mcp_server.errors import GenoscopeError
from mcp_server.schemas import DiscoverOut, Evidence, Insight
from mcp_server.server import mcp          # registers every tool
from mcp_server.tools import discover, genome_summary, query_findings

try:
    from test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                     resolve_next, tool_result)
    from test_discover import _PRS_FULL, _PRS_MINI, build_world, use
    from test_gwas_build import OBO, _Case as _GwasCase, row as grow
    from test_pharmacogenomics import PgxCase, bsite, row
except ImportError:  # pragma: no cover: `python -m unittest tests.<module>`
    from tests.test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                           resolve_next, tool_result)
    from tests.test_discover import _PRS_FULL, _PRS_MINI, build_world, use
    from tests.test_gwas_build import OBO, _Case as _GwasCase, row as grow
    from tests.test_pharmacogenomics import PgxCase, bsite, row


def run(coro):
    return asyncio.run(coro)


def wgs_world(path, *, pgx_rows=(("CYP2C19", "rs4244285", "1/1"),
                                 ("CYP2C19", "rs12248560", "0/0")), **kw):
    """D37. A fixture world whose genome LOOKS LIKE A WHOLE GENOME and carries real
    pharmacogene calls, so the deck's `pharmacogenomics` slot is observable.

    Three mutations survived round two only because the plain fixture world never produced
    a CPIC card: the genome has no `meta.total_variants` and no row on every autosome, so
    `_looks_like_wgs` is false, every pharmacogene comes back `not_determined`, and that
    deck slot, its evidence bar and its share of the withheld count could not be seen at
    all. The default rows make CYP2C19 `*2/*2` Poor Metabolizer with ONE MEASURED site, so
    the card is grade A and `discuss_with_clinician` rather than the assumed-reference
    form of D23(b)."""
    paths = build_world(path, **kw)
    c = sqlite3.connect(paths["genome"])
    try:
        c.executescript("CREATE TABLE IF NOT EXISTS meta (key TEXT, value TEXT);")
        c.execute("DELETE FROM meta WHERE key='total_variants'")
        c.execute("INSERT INTO meta VALUES ('total_variants', ?)",
                  (str(tools._WGS_MIN_VARIANTS),))
        for i in range(1, 23):           # `_looks_like_wgs` wants a row per autosome
            c.execute("INSERT INTO variants(chrom,pos,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES (?,5,'A','G',60,'PASS','0/1',40,99)", (f"chr{i}",))
        for gene, rsid, gt in pgx_rows:
            site = bsite(gene, rsid)
            c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq)"
                      " VALUES (?,?,?,?,?,60,'PASS',?,40,99)",
                      (site["chrom"], site["pos37"], rsid, site["ref37"],
                       site["alts37"][0], gt))
        c.commit()
    finally:
        c.close()
    return paths


# ─── D23. the CYP3A5 inversion ───────────────────────────────────────────────
# The site is inverted on GRCh37: the reference base C defines *3 (No function), so a
# genome with NO row at rs776746 is *3/*3, Poor Metabolizer — the ordinary European result
# at 0.857 (specs/pharmacogenomics/research.md). A row carrying T makes *1, the expresser.
_CYP3A5_SITE = ("CYP3A5", "rs776746")


class ModalAllelePhenotypeTests(unittest.TestCase):
    """D23(a)/D35. The comparator is the phenotype of the gene's MODAL ALLELE PAIRED WITH
    ITSELF, read from the bundle's own CPIC allele frequencies — not the phenotype of the
    reference allele pair, and NOT the population-typical phenotype (the modal homozygote
    can be a minority: UGT1A1 `*1/*1` is about 13 percent of Europeans). It is the right
    comparator because it coincides with CPIC's default comparator throughout THIS bundle,
    which is a fact about the data. That is exactly why these assertions pin all eleven
    genes against the bundle: a refresh that moved any of them must fail here."""

    @classmethod
    def setUpClass(cls):
        pgx._BUNDLE_CACHE = None
        cls.bundle = pgx.load_bundle()

    def typical(self, gene):
        return tools._pgx_modal_allele_phenotype(self.bundle.genes[gene], pgx)

    def test_cyp3a5_s_modal_homozygote_is_a_poor_metabolizer_not_a_normal_one(self):
        """The whole defect in one assertion. `*3` (No function) is the common allele —
        0.924 in Europeans in this bundle — so Poor Metabolizer is the ordinary CYP3A5
        result and Normal Metabolizer is the notable one. The reference-allele comparator
        said the exact opposite."""
        self.assertEqual(self.typical("CYP3A5"), ("Poor Metabolizer", None))
        self.assertEqual(pgx._normal_phenotype(self.bundle.genes["CYP3A5"]),
                         "Normal Metabolizer")        # what the old rule compared against
        freq = self.bundle.genes["CYP3A5"].freq
        self.assertGreater(freq["*3"]["European"], freq["*1"]["European"])

    def test_every_other_shipped_gene_agrees_with_the_reference_phenotype(self):
        """The new comparator must not quietly change the other ten genes: for all of
        them the common allele IS the reference allele, so the two rules agree and only
        CYP3A5 moves."""
        for gene, gd in self.bundle.genes.items():
            typical, _why = self.typical(gene)
            if gene == "CYP3A5":
                continue
            self.assertEqual(typical, pgx._normal_phenotype(gd), gene)

    def test_a_gene_with_no_determinable_comparator_says_why(self):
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
            typical, why = tools._pgx_modal_allele_phenotype(gd, pgx)
        self.assertIsNone(typical)
        self.assertEqual(why, "the bundle carries no allele frequencies for it")

    def test_a_tie_is_not_resolved(self):
        """Two alleles each most common in the same number of populations means the deck
        cannot say which result is ordinary. Guessing one would reintroduce exactly the
        CYP3A5 failure in a gene where the data is genuinely split."""
        gd = self.bundle.genes["TPMT"]
        with mock.patch.object(gd, "freq", {"*1": {"European": 0.9},
                                            "*2": {"African": 0.9}}):
            typical, why = tools._pgx_modal_allele_phenotype(gd, pgx)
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
            typical, _why = tools._pgx_modal_allele_phenotype(gd, pgx)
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
        self.assertNotIn("standard-care", "".join(r.notes))
        for gene in pgx.SUPPORTED_GENES:
            self.assertIn(gene, note)
        self.assertIn("pharmacogenomics()", note)

    def test_a_called_gene_with_nothing_to_compare_is_not_called_undetermined(self):
        """D25. VKORC1 and CYP4F2 ARE called from an all-reference genome; what they lack
        is a CPIC phenotype to compare. Reporting them as "could not be determined from
        this genome" names the wrong cause and sends the reader to re-upload."""
        self.make_genome()
        r = tools._discover_pgx("D")
        note = next((n for n in r.notes if "standard-care" in n), None)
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
        self.assertFalse([n for n in notes if "standard-care" in n], notes)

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


class MedicineListPinTests(unittest.TestCase):
    """D32. The filter's three lists were unpinned, which is why three mutations against
    them survived the suite: an unpinned list is a list that drifts, and every word
    removed from one is an instruction that reaches a user."""

    def test_the_advice_verbs_are_pinned(self):
        self.assertEqual(sorted(tools._ADVICE_VERBS), sorted({
            "reduc", "lower", "rais", "increas", "decreas", "adjust", "chang", "switch",
            "stop", "start", "discontinu", "avoid", "halv", "doubl", "titrat",
            "withhold", "omit", "tak", "us", "prescrib", "administer", "substitut",
            "replac", "requir", "need", "recommend", "consider", "begin", "cease",
            "limit", "restrict"}))
        self.assertEqual(len(set(tools._ADVICE_VERBS)), len(tools._ADVICE_VERBS))

    def test_the_dose_words_and_quantifiers_are_pinned(self):
        self.assertEqual(sorted(tools._DOSE_WORDS), sorted({
            "dose", "doses", "dosage", "dosing", "mg", "microgram", "micrograms",
            "milligram", "milligrams", "prescription", "tablet", "tablets", "capsule",
            "capsules", "infusion", "injection"}))
        self.assertEqual(sorted(tools._DOSE_QUANTIFIERS), sorted({
            "high", "low", "small", "larg", "great", "less", "lesser", "reduc",
            "increas", "standard", "usual", "normal", "initial", "starting", "maximum",
            "minimum", "half", "double", "alternative", "different", "full", "loading",
            "maintenance"}))

    def test_the_medicine_names_are_derived_from_the_shipped_bundle(self):
        """D32's point: not a hand-typed list. The test derives the same set the same way
        from the bundle on disk, so a name added to CPIC's panel is covered without any
        edit here, and a hand-typed addition to the code fails."""
        expected = {(d.get("drug") or "").strip().lower()
                    for gd in pgx.load_bundle().genes.values() for d in gd.drugs
                    if len((d.get("drug") or "").strip()) > 2}
        self.assertEqual(tools._medicine_names(), frozenset(expected))
        self.assertEqual(len(expected), 44)
        for name in ("warfarin", "clopidogrel", "simvastatin", "tacrolimus"):
            self.assertIn(name, tools._medicine_names())

    def test_a_bundle_that_cannot_be_read_weakens_the_filter_but_never_fails(self):
        """The filter runs on the way out of every `discover`, so it must not raise. With
        no bundle, clause 2 falls back to the stems and clauses 1 and 3 are untouched."""
        import mcp_server
        tools._MEDICINE_NAMES_CACHE = None
        self.addCleanup(setattr, tools, "_MEDICINE_NAMES_CACHE", None)
        with mock.patch.object(tools, "_log") as log:
            with mock.patch.object(mcp_server, "pgx", object()):
                self.assertEqual(tools._medicine_names(), frozenset())
            self.assertTrue(log.exception.called)
        self.assertIsNotNone(tools._medicine_advice_phrase("Avoid codeine"))
        self.assertIsNotNone(tools._medicine_advice_phrase("Halve the dose"))
        self.assertIsNotNone(tools._medicine_advice_phrase("may require a higher dose"))

    def test_the_inn_stems_are_pinned_and_hold_no_ordinary_word(self):
        """The stems are MORPHEMES, not drug names: they cover the drug families the
        bundle does not know (it has no CYP2D6, so no codeine). `purine`, `pyrimidine`,
        `idine` and `terol` are deliberately absent — they are biochemistry words, and
        `cholesterol` ends in `terol`."""
        self.assertEqual(len(set(tools._MEDICINE_STEMS)), len(tools._MEDICINE_STEMS))
        for absent in ("purine", "pyrimidine", "idine", "terol", "ine", "ol"):
            self.assertNotIn(absent, tools._MEDICINE_STEMS)
        for stem in ("statin", "codeine", "prazole", "caine", "azepam", "coumarol"):
            self.assertIn(stem, tools._MEDICINE_STEMS)
        self.assertEqual(tools._MEDICINE_MIN_LEN, 6)

    def test_the_stems_match_drugs_and_not_biochemistry(self):
        for text, want in (("codeine", ["codeine"]), ("oxycodone", ["oxycodone"]),
                           ("atenolol", ["atenolol"]), ("diazepam", ["diazepam"]),
                           ("simvastatin", ["simvastatin"]), ("statin", ["statin"]),
                           ("cholesterol", []), ("LDL cholesterol", []),
                           ("thiopurine methyltransferase", []),
                           ("pyrimidine metabolism", []), ("purine salvage", []),
                           ("in April 2026", []), ("crystalline lens", []),
                           ("nicotine dependence", []), ("caffeine metabolism", [])):
            self.assertEqual(tools._medicine_words(text), want, text)


class DoselessAdviceTests(unittest.TestCase):
    """D32. The filter required a dose word near the verb, so the plainest and most
    dangerous form of prescribing advice -- an imperative naming a drug -- went straight
    through. These are the reviewer's seven measured strings, each SHOWN before this
    change."""

    MEASURED = ("Avoid codeine",
                "Stop taking simvastatin",
                "Do not take clopidogrel; use an alternative antiplatelet",
                "Reduce warfarin by half",
                "higher dose of warfarin needed",
                "Half the usual dose is recommended",
                "may require a higher dose")

    def test_the_seven_measured_strings_are_all_caught(self):
        for text in self.MEASURED:
            self.assertIsNotNone(tools._medicine_advice_phrase(text), text)

    def test_each_clause_catches_something_the_others_do_not(self):
        """Three clauses, so three cases that isolate them: a drug with no dose word, a
        dose word with no drug, and a quantified dose phrase with neither a drug nor a
        verb beside the dose word."""
        self.assertIsNotNone(tools._medicine_advice_phrase("Avoid codeine"))
        self.assertIsNone(tools._MEDICINE_ADVICE_RE.search("Avoid codeine"))
        self.assertIsNotNone(tools._MEDICINE_ADVICE_RE.search("Halve the dose"))
        self.assertEqual(tools._medicine_words("Halve the dose"), [])
        phrase = "the maximum dose"
        self.assertIsNotNone(tools._medicine_advice_phrase(phrase))
        self.assertEqual(tools._medicine_words(phrase), [])

    def test_a_drug_the_bundle_knows_and_one_it_does_not_are_both_caught(self):
        """The bundle covers only the eleven genes this server calls, so it has no
        codeine, oxycodone or atenolol. The INN stems cover those families; without them
        "Avoid codeine" is shown."""
        self.assertIn("simvastatin", tools._medicine_names())
        self.assertNotIn("codeine", tools._medicine_names())
        for text in ("Stop taking simvastatin", "Avoid codeine",
                     "switch to oxycodone", "do not take atenolol"):
            self.assertIsNotNone(tools._medicine_advice_phrase(text), text)

    def test_the_lifestyle_and_genetics_negatives_still_pass(self):
        """The stricter filter must not start eating ordinary wording: these are what
        keep it usable on free text."""
        for text in ("increased risk of type 2 diabetes", "decreased enzyme function",
                     "associated with increased drug clearance", "avoid alcohol",
                     "stop smoking", "faster caffeine metabolism",
                     "carriers have reduced enzyme activity", "lower LDL cholesterol",
                     "reduced HDL cholesterol", "lower total cholesterol levels",
                     "higher risk of oesophageal cancer", "changed codon usage",
                     "thiopurine methyltransferase activity", "starting weight",
                     "this raises the chance of a flush reaction"):
            self.assertIsNone(tools._medicine_advice_phrase(text), text)

    def test_the_cpic_insight_is_exempt_in_its_templates_but_not_its_caveats(self):
        """D32's one exemption, and the reason it is narrow. The CPIC `why` must name
        drugs and must name a prescriber -- that is what D14 asks of it -- so clause 2
        fires on it and would delete the one insight the decision designed. Its caveats
        come verbatim from the bundle and are NOT template-checked, so they are still
        scanned."""
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer",
                             [pdrug("clopidogrel", "A"), pdrug("doxepin", "B")])):
            ins = tools._discover_pgx("D").insights[0]
        self.assertIn("clopidogrel", ins.why)
        self.assertIsNotNone(tools._medicine_advice_text(ins.why),
                             "the template does name a drug beside a verb")
        self.assertIsNone(tools._medicine_advice(ins))
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")],
                             caveats=["Reduce the warfarin dose"])):
            kept = tools._discover_pgx("D").insights
        self.assertEqual(kept, [], "a bundle caveat that reads as advice is withheld")

    def test_no_shipped_string_trips_the_stricter_filter(self):
        """D32 asks for this explicitly. Every string in the curated panel, the CPIC
        bundle and the ACMG list, plus every rendered CPIC template: none may match, or
        the stricter filter silently removes shipped content."""
        panel = tools._load_panel()
        for entry in [*panel.traits, *panel.models]:
            texts = [entry["title"], entry.get("self_check") or "",
                     *(entry.get("caveats") or [])]
            for out in (entry.get("outcomes") or {}).values():
                texts += [out["label"], out["sentence"]]
            for text in texts:
                self.assertIsNone(tools._medicine_advice_phrase(text),
                                  (entry["id"], text))
        for gene, gd in pgx.load_bundle().genes.items():
            for c in (gd.skipped or []):
                self.assertIsNone(tools._medicine_advice_phrase(str(c)), gene)
        rendered = (
            tools._PGX_TITLE.format(gene="CYP2C19", phenotype="Poor Metabolizer"),
            tools._PGX_BASIS.format(n=2, counts="1 at level A, 1 at level B"),
            tools._PGX_ASSUMED_CAVEAT, tools._PGX_NOT_A_PRESCRIPTION,
            tools._PGX_GAP_FALLBACK, tools._FALLBACK_PANEL_NOTE,
            tools._pgx_gap_note())
        for text in rendered:
            self.assertIsNone(tools._medicine_advice_phrase(text), text)


class FilterBeforePagingTests(unittest.TestCase):
    """D34. Withholding after the page was cut left a short page while `total_matches`
    still counted the withheld item: a caller asking for 8 got 7 and was told 8 matched,
    so it could not tell a filtered response from a shortfall."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, rsid="rs101"):
        import test_discover as td
        attrs = [(a[0], *a[1:5], "Reduce warfarin dose; stop if bleeding", a[6])
                 if a[0] == rsid else a for a in td._ATTRS]
        with mock.patch.object(td, "_ATTRS", attrs):
            return build_world(os.path.join(self.tmp, name), prs=_PRS_MINI)

    def test_the_page_is_full_and_the_count_excludes_the_withheld_item(self):
        clean = build_world(os.path.join(self.tmp, "clean"), prs=_PRS_MINI)
        with use(clean):
            base = run(discover(lens="good_news", min_evidence="D", limit=25))
        with use(self.world("w")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertNotIn("rs101", [i.id for i in out.insights])
        self.assertEqual(out.total_matches, base.total_matches - 1,
                         "the withheld item must not be counted")
        self.assertEqual(out.total_matches, len(out.insights))

    def test_a_short_page_is_not_left_behind(self):
        """The observable half of D34: with a limit smaller than the candidate list, the
        page must still be full after an item is withheld."""
        with use(self.world("p")):
            out = run(discover(lens="good_news", min_evidence="D", limit=3))
        self.assertEqual(len(out.insights), 3, [i.id for i in out.insights])
        self.assertNotIn("rs101", [i.id for i in out.insights])

    def test_paging_past_the_withheld_item_stays_consistent(self):
        with use(self.world("g")) as _:
            pass
        paths = self.world("g2")
        with use(paths):
            full = run(discover(lens="good_news", min_evidence="D", limit=25))
            p1 = run(discover(lens="good_news", min_evidence="D", limit=2, offset=0))
            p2 = run(discover(lens="good_news", min_evidence="D", limit=2, offset=2))
        self.assertEqual([i.id for i in p1.insights + p2.insights],
                         [i.id for i in full.insights[:4]])
        self.assertEqual({p1.total_matches, p2.total_matches}, {full.total_matches})

    def test_the_deck_count_excludes_it_too(self):
        clean = build_world(os.path.join(self.tmp, "dc"), prs=_PRS_MINI)
        with use(clean):
            base = run(discover(min_evidence="D", limit=25))
        with use(self.world("d")):
            out = run(discover(min_evidence="D", limit=25))
        self.assertLess(out.total_matches, base.total_matches)
        self.assertEqual(len(out.insights), out.total_matches)
        self.assertTrue(any("reads as advice about a medicine" in n
                            for n in out.notes), out.notes)

    def test_the_fun_panel_filters_before_it_counts_and_pages(self):
        """D34 for `_discover_fun`, which was unobservable: the SNPedia tests cover the
        genotype lenses and the PRS tests cover scores, but no test drove the panel's own
        filter, and removing it passed. The matcher is forced onto one panel trait's text
        — the shipped panel contains no medicine advice, which is itself asserted
        elsewhere — and the lens must then count and page without it."""
        paths = build_world(os.path.join(self.tmp, "fun"), prs=_PRS_MINI)
        with use(paths):
            base = run(discover(lens="fun", min_evidence="D", limit=25))
        self.assertGreater(len(base.insights), 3, [i.id for i in base.insights])
        victim = base.insights[1]
        real = tools._medicine_advice_text

        def only_the_victim(*texts):
            return ("x" if any(t and victim.title in t for t in texts)
                    else real(*texts))
        with use(paths), mock.patch.object(tools, "_medicine_advice_text",
                                           only_the_victim):
            out = run(discover(lens="fun", min_evidence="D", limit=25))
            page = run(discover(lens="fun", min_evidence="D", limit=2))
        self.assertNotIn(victim.id, [i.id for i in out.insights])
        self.assertEqual(out.total_matches, base.total_matches - 1,
                         "the count must drop with the item")
        self.assertEqual(out.total_matches, len(out.insights))
        self.assertEqual(len(page.insights), 2, "and the short page must still fill")
        self.assertNotIn(victim.id, [i.id for i in page.insights])
        self.assertTrue(any("reads as advice about a medicine" in n
                            for n in out.notes), out.notes)

    def test_a_filtered_item_is_not_also_counted_below_the_evidence_bar(self):
        """D34. The two hold-backs have separate notes and must have separate counts: an
        item the medicine filter removes is not "withheld below the evidence bar", and
        counting it in both makes the two notes disagree about the same card. Asserted on
        the pharmacogene source, where the bar filter and the medicine filter sit next to
        each other, and on the SNPedia source for the same reason."""
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")],
                             caveats=["Reduce the warfarin dose"]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("azathioprine", "B")])):
            out = tools._discover_pgx("A")
        self.assertEqual([i.id for i in out.insights], [],
                         "CYP2C19 filtered, TPMT below the bar")
        self.assertEqual((out.withheld_below_evidence, out.withheld_ids),
                         (1, ["TPMT"]), "only the bar's own item is counted here")
        self.assertTrue(any("reads as advice about a medicine" in n
                            for n in out.notes), out.notes)
        # the SNPedia source: the filtered candidate is in neither the count nor the ids
        # (`withheld_ids` is internal to `_LensResult`, so the source is called directly)
        with use(self.world("bar")):
            res = tools._discover_genotype_lenses("good_news", "A", None, True, 25, 0)
        self.assertNotIn("rs101", res.withheld_ids or [])
        self.assertNotIn("rs101", [i.id for i in res.insights])
        self.assertEqual(res.withheld_below_evidence, len(res.withheld_ids or []))

    def test_the_note_appears_once_even_though_two_sources_read_the_table(self):
        """`surprising` and `good_news` grade the same SNPedia candidates, so both
        withhold the same rsID; the deck de-duplicates identical degrade notes."""
        with use(self.world("n")):
            out = run(discover(min_evidence="D", limit=25))
        notes = [n for n in out.notes if "reads as advice about a medicine" in n]
        self.assertEqual(len(notes), 1, out.notes)

    def test_base_rate_goes_when_the_filter_removes_the_last_polygenic_item(self):
        """D40. `base_rate` is read against the percentiles on the page; if the filter
        leaves none, the statement is about scores the response no longer shows."""
        real = tools._medicine_advice_text

        def fake(*texts):
            # The fixture's trait names are "A" and "B", so the filter is forced rather
            # than fed a string: what is under test is what happens to `base_rate` when
            # the filter empties the page, not which strings the filter matches.
            return "x" if any(t for t in texts) else None
        paths = build_world(os.path.join(self.tmp, "br"), prs=_PRS_FULL)
        with use(paths):
            before = run(discover(lens="polygenic_extremes", min_evidence="D",
                                  limit=25))
            self.assertIsNotNone(before.base_rate)
            with mock.patch.object(tools, "_medicine_advice_text", fake):
                after = run(discover(lens="polygenic_extremes", min_evidence="D",
                                     limit=25))
        self.assertEqual(after.insights, [])
        self.assertIsNone(after.base_rate)
        self.assertEqual(after.total_matches, 0)
        self.assertEqual(tools._medicine_advice_text, real)

    def test_base_rate_SURVIVES_an_empty_page_for_any_other_reason(self):
        """D40, the other half, and the reason the rule sits next to the filter rather than
        at the end of `_discover`: an empty page is not by itself a reason to drop the base
        rate, which describes the evaluated set and not the page. A tightened bar and an
        out-of-range `offset` both keep it (`test_discover.DiscoverPrsTests.
        test_afr_on_eur_only_panel_is_all_mismatch_grade_c` asserts the bar case on the
        real fixture); a first attempt that nulled `base_rate` whenever the page held no
        polygenic item broke exactly that test."""
        paths = build_world(os.path.join(self.tmp, "br2"), prs=_PRS_FULL)
        with use(paths):
            full = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
            paged = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25,
                                 offset=10_000))
            strict = run(discover(lens="polygenic_extremes", min_evidence="A", limit=25))
        self.assertIsNotNone(full.base_rate)
        self.assertEqual(paged.insights, [])
        self.assertEqual(paged.base_rate, full.base_rate, "paging keeps it")
        if not strict.insights:
            self.assertEqual(strict.base_rate, full.base_rate, "the bar keeps it")


class ComparatorNamingTests(unittest.TestCase):
    """D35. The comparator was documented as the population-typical phenotype. It is not:
    it is the phenotype of the modal allele paired with itself, and the modal homozygote
    can be a minority of people. The name and the docstring now say so."""

    @classmethod
    def setUpClass(cls):
        pgx._BUNDLE_CACHE = None
        cls.bundle = pgx.load_bundle()

    def test_the_old_name_is_gone(self):
        self.assertFalse(hasattr(tools, "_pgx_typical_phenotype"))
        self.assertTrue(callable(tools._pgx_modal_allele_phenotype))

    def test_the_docstring_does_not_claim_to_be_population_typical(self):
        doc = tools._pgx_modal_allele_phenotype.__doc__ or ""
        self.assertIn("NOT the population-typical phenotype", doc)
        self.assertIn("modal", doc.lower())

    def test_the_modal_homozygote_can_be_a_minority_of_people(self):
        """The measured case from D35: UGT1A1 `*1` is 0.361 in Europeans, so `*1/*1` is
        about 13 percent of them, and the comparator is still `*1/*1`'s phenotype. A
        comparator that really were population-typical would need diplotype frequencies
        the bundle does not carry."""
        gd = self.bundle.genes["UGT1A1"]
        eur = gd.freq["*1"]["European"]
        self.assertLess(eur, 0.5)
        self.assertLess(eur * eur, 0.2)
        self.assertEqual(tools._pgx_modal_allele_phenotype(gd, pgx),
                         ("Normal Metabolizer", None))

    def test_the_dpyd_vote_does_not_reach_the_reference_allele(self):
        """D35's second measured case. The bundle carries `Reference` as a key of
        `gd.freq` with an EMPTY map, so the reference allele gets no votes at all; the
        winner is `c.85T>C (*9A)` over `c.1627A>G (*5)`, and both are normal-function
        alleles, so the answer is right by luck. A refresh that gave DPYD reference a
        frequency, or made a reduced-function allele modal, moves the comparator -- and
        `ModalAllelePhenotypeTests` is what fails when it does."""
        gd = self.bundle.genes["DPYD"]
        self.assertIn("Reference", gd.freq)
        self.assertEqual(gd.freq["Reference"], {})
        votes: dict = {}
        for pop in sorted({p for f in gd.freq.values() for p in f}):
            best, best_f = None, -1.0
            for allele in gd.alleles:
                f = gd.freq.get(allele, {}).get(pop)
                if f is not None and f > best_f:
                    best, best_f = allele, f
            votes[best] = votes.get(best, 0) + 1
        self.assertEqual(votes, {"c.85T>C (*9A)": 4, "c.1627A>G (*5)": 2})
        self.assertNotIn("Reference", votes)
        self.assertEqual(pgx._phenotype_of(gd, "c.85T>C (*9A)",
                                           "c.85T>C (*9A)")[2], "Normal Metabolizer")
        self.assertEqual(tools._pgx_modal_allele_phenotype(gd, pgx),
                         ("Normal Metabolizer", None))


class ReportVersusInstructionTests(unittest.TestCase):
    """D41. Measured against the REAL SNPedia vocabulary on the deployment, the three-clause
    filter withheld four candidates and two of them were plain risk statements a user should
    see — including the SLCO1B1 statin-myopathy association, which is one of the most useful
    pharmacogenomic facts there is. A string that reports a risk, an association, a response
    or a level, and gives the reader no instruction, is not advice however many medicines it
    names."""

    # (rsid, the real source text, the orchestrator's verdict)
    MEASURED = (("rs1057910", "reduction in warfarin", "withhold"),
                ("rs2279343", "Lower doses", "withhold"),
                ("rs4363657", "increased myopathy risk for statin", "show"),
                ("rs16969968", "lower risk for cocaine", "show"))

    def verdict(self, text):
        return "withhold" if tools._medicine_advice_phrase(text) else "show"

    def test_the_four_measured_strings_get_their_measured_verdicts(self):
        """The four real withholdings from the deployment run, each with the verdict the
        orchestrator gave it. These are the only strings in this file that came from the
        real catalog rather than from a spec or a fixture.

        D46 (owner) withdrew the dose veto and asked for this to be PROVED rather than
        assumed: the two withholdings survive it because neither names a risk, an
        association, a response or a level, so `_reports_rather_than_instructs` refuses
        them at its first clause and never reaches the question of a dose."""
        for rsid, text, want in self.MEASURED:
            self.assertEqual(self.verdict(text), want, (rsid, text))

    def test_the_statin_myopathy_association_survives_end_to_end(self):
        """The costliest false positive, through the real lens rather than the matcher: a
        SNPedia summary carrying the SLCO1B1 wording must reach the page, with its own
        rsID, and no withholding note."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        import test_discover as td
        attrs = [(a[0], *a[1:5], "increased myopathy risk for statin", a[6])
                 if a[0] == "rs101" else a for a in td._ATTRS]
        with mock.patch.object(td, "_ATTRS", attrs):
            paths = build_world(os.path.join(d, "w"), prs=_PRS_MINI)
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertIn("rs101", [i.id for i in out.insights])
        self.assertFalse([n for n in out.notes
                          if "advice about a medicine" in n], out.notes)

    def test_a_risk_statement_naming_a_medicine_is_shown(self):
        """The general form of both false positives, across the reporting idioms D41
        names. Each of these names a medicine (or a quantifier) beside a word the advice
        lists contain, and each is a report."""
        for text in ("increased myopathy risk for statin",
                     "lower risk for cocaine",
                     "increased risk of myopathy with simvastatin",
                     "reduced risk of bleeding on warfarin",
                     "associated with increased clopidogrel clearance",
                     "poor response to clopidogrel",
                     "higher warfarin levels of the drug in carriers",
                     "variant associated with lower codeine metabolism"):
            self.assertIsNone(tools._medicine_advice_phrase(text), text)

    def test_an_instruction_still_withholds_however_it_is_framed(self):
        """The other side, and the reason the reporting test is not a blanket veto: an
        imperative aimed at the reader is advice even in a sentence that also reports a
        risk. D46 withdrew the dose half of this test (see
        `test_naming_a_dose_no_longer_vetoes_a_report`); the imperative half is
        untouched, which is why these strings read the same before and after it."""
        for text in ("Avoid codeine; increased risk of respiratory depression",
                     "Increased risk of myopathy; stop simvastatin",
                     "Do not take clopidogrel: the risk of stent thrombosis is higher",
                     "Never prescribe codeine; risk of apnoea",
                     "Reduce the dose; risk of bleeding",
                     "reduction in warfarin", "Lower doses"):
            self.assertIsNotNone(tools._medicine_advice_phrase(text), text)

    def test_an_inflected_verb_is_not_an_imperative(self):
        """How "increased myopathy risk" is told apart from "Reduce the dose": an English
        imperative is the BARE verb form. This is the whole mechanism, so it is asserted
        directly — an implementation that matched the stem instead would re-block the
        association D41 was raised for."""
        for bare in ("Avoid simvastatin; risk of myopathy",
                     "Stop warfarin: risk of bleeding",
                     "Reduce warfarin; risk of bleeding"):
            self.assertTrue(tools._IMPERATIVE_RE.search(bare), bare)
        for inflected in ("increased myopathy risk for statin",
                          "reduction in bleeding risk on warfarin",
                          "lowering of warfarin levels of the drug",
                          "avoided statin use was associated with risk",
                          "reduced risk on warfarin"):
            self.assertFalse(tools._IMPERATIVE_RE.search(inflected), inflected)

    def test_a_verb_whose_object_is_a_reporting_word_is_not_an_imperative(self):
        """"lower risk for cocaine" opens with a bare verb form, so the imperative test
        needs the second half of the rule: a verb followed by a reporting word is not an
        instruction. Without it the costliest false positive comes straight back."""
        self.assertFalse(tools._IMPERATIVE_RE.search("lower risk for cocaine"))
        self.assertFalse(tools._IMPERATIVE_RE.search("increase levels of warfarin"))
        self.assertTrue(tools._IMPERATIVE_RE.search("lower the warfarin dose"))

    def test_the_reporting_idioms_are_pinned(self):
        """The four idioms D41 names, and no invented extras: the real vocabulary is the
        only thing that can justify adding to this list, and only the deployment can
        measure it."""
        for idiom in ("risk", "risks", "associated with", "association",
                      "response to", "levels of", "level of"):
            self.assertTrue(tools._DESCRIPTIVE_RE.search(f"x {idiom} y"), idiom)
        for other in ("chance of", "likelihood", "probability", "odds", "correlates",
                      "predisposition"):
            self.assertFalse(tools._DESCRIPTIVE_RE.search(f"x {other} y"), other)
        self.assertEqual(sorted(tools._IMPERATIVE_VERBS), sorted({
            "avoid", "stop", "start", "take", "use", "reduce", "lower", "raise",
            "increase", "decrease", "halve", "double", "switch", "discontinue",
            "withhold", "omit", "adjust", "change", "titrate", "substitute", "replace",
            "limit", "restrict", "begin", "cease", "consider", "prescribe",
            "administer"}))

    def test_naming_a_dose_no_longer_vetoes_a_report(self):
        """D46 (owner). D41's conservative half -- a matched phrase containing a dose word
        withholds even in a sentence that reports -- is WITHDRAWN: "higher doses are
        associated with increased myopathy risk" is a fact about a published association,
        not an instruction, and it was the half the spec flagged for this revisit. What
        decides is now the reporting idiom and the imperative, and nothing else: a
        sentence with no reporting idiom, or one carrying an instruction to the reader,
        still withholds however it mentions a dose."""
        for report in ("increased myopathy risk for statin",
                       "higher doses are associated with increased myopathy risk",
                       "higher doses carry increased risk",
                       "a lower dose is associated with the same response",
                       "increased risk of myopathy at higher doses"):
            self.assertTrue(tools._reports_rather_than_instructs(report), report)
            self.assertIsNone(tools._medicine_advice_phrase(report), report)
        for advice in ("Reduce the warfarin dose",       # no reporting idiom at all
                       "Lower doses",
                       "may require a higher dose",
                       "Halve the dose; risk of bleeding"):   # an imperative, and a report
            self.assertFalse(tools._reports_rather_than_instructs(advice), advice)
            self.assertIsNotNone(tools._medicine_advice_phrase(advice), advice)

    # A RECORDED LIMIT, not an endorsement: these are genuine prescribing instructions
    # that D46's withdrawal lets through, because each also reports and none opens a
    # clause with a bare verb form. They are kept here the way D44's genoset gap was kept
    # -- pinned so the state is visible and a later decision has somewhere to land --
    # rather than fixed by inventing a rule the owner did not ask for. Telling "should
    # take a lower dose" from "dose requirement is associated with this genotype" is a
    # judgement about the decision's scope, so it is the owner's to make.
    LEAKED = ("Patients at risk should take a lower dose",
              "The dose should be reduced in carriers at risk of toxicity",
              "Half the usual dose is recommended for patients at risk of bleeding",
              "Carriers need a lower warfarin dose; risk of bleeding",
              "This genotype requires a higher warfarin dose; levels of INR vary")

    def test_a_dose_instruction_that_also_reports_is_shown_a_recorded_limit(self):
        """D46's measured cost. None of these is in the offline corpus or in shipped data,
        so only the real `snpedia.db` can say whether the catalog words anything this way;
        the deploy list carries that re-measurement. An instruction in the bare verb form
        is still caught, which is what keeps the plainest and most dangerous forms out."""
        for text in self.LEAKED:
            self.assertIsNone(tools._medicine_advice_phrase(text),
                              f"{text!r}: the limit this test records has changed; if "
                              "that was deliberate, the spec's D46 table changes with it")
        self.assertIsNotNone(
            tools._medicine_advice_phrase("Consider a lower dose: risk of adverse "
                                          "response"),
            "the same sentence in the bare verb form is still withheld")

    def test_cocaine_is_not_a_medicine_and_the_caine_stem_stays(self):
        """D41's second half. Measured over 80 recreational, dietary and biochemical
        substances: cocaine is the ONLY non-prescription substance any stem reaches, and
        the other four `-caine` words are prescription local anaesthetics. So the stem
        stays and cocaine is excluded by name — "avoid cocaine" belongs with "avoid
        alcohol" and "stop smoking", which this filter deliberately passes."""
        self.assertEqual(sorted(tools._NOT_MEDICINES), ["cocaine"])
        self.assertIn("caine", tools._MEDICINE_STEMS)
        self.assertEqual(tools._medicine_words("lower risk for cocaine"), [])
        self.assertEqual(tools._medicine_words("avoid cocaine"), [])
        self.assertIsNone(tools._medicine_advice_phrase("avoid cocaine"))
        for anaesthetic in ("lidocaine", "benzocaine", "procaine", "bupivacaine"):
            self.assertEqual(tools._medicine_words(f"avoid {anaesthetic}"),
                             [anaesthetic], anaesthetic)
            self.assertIsNotNone(
                tools._medicine_advice_phrase(f"avoid {anaesthetic}"), anaesthetic)
        # The exclusion is applied on the BUNDLE path too, not only to the stem words.
        # The shipped bundle does not list cocaine, so that half of the code is
        # unreachable with this data and asserting `"cocaine" not in _medicine_names()`
        # proves nothing — it holds whether the exclusion is there or not. A stub bundle
        # that DOES list it is the only way to see the code work, and a bundle refresh
        # adding a recreational substance is exactly the case it guards.
        self.assertNotIn("cocaine", tools._medicine_names())
        bundle = pgx.load_bundle()
        gene = next(iter(bundle.genes))
        patched = dataclasses.replace(
            bundle.genes[gene],
            drugs=[{"drug": "cocaine", "level": "A", "guideline_name": "x",
                    "guideline_url": "x", "other_genes": [], "rxnorm": None},
                   {"drug": "warfarin", "level": "A", "guideline_name": "x",
                    "guideline_url": "x", "other_genes": [], "rxnorm": None}])
        stub = dataclasses.replace(bundle, genes={gene: patched})
        tools._MEDICINE_NAMES_CACHE = None
        self.addCleanup(setattr, tools, "_MEDICINE_NAMES_CACHE", None)
        with mock.patch.object(pgx, "load_bundle", return_value=stub):
            got = tools._medicine_names()
        self.assertEqual(got, frozenset({"warfarin"}),
                         "a bundle that lists cocaine must not make it a medicine, and "
                         "must still yield the medicines beside it")

    def test_the_substance_measurement_is_kept_as_a_test(self):
        """The measurement D41 asked for, kept so a new stem cannot quietly make a
        non-prescription substance into a medicine."""
        substances = (
            "cocaine caffeine nicotine alcohol ethanol cannabis cannabinoid marijuana "
            "heroin amphetamine methamphetamine ketamine psilocybin mescaline khat "
            "kratom betel tobacco toluene chocolate theobromine tyramine histamine "
            "capsaicin gluten lactose fructose creatine carnitine taurine melatonin "
            "glucosamine curcumin resveratrol quercetin cholesterol oestrogen estrogen "
            "testosterone cortisol adrenaline noradrenaline dopamine serotonin "
            "histidine cysteine methionine threonine glutamine asparagine thiopurine "
            "pyrimidine purine adenine guanine thymine uracil cytosine haemoglobin "
            "albumin globulin fibrin thrombin keratin elastin").split()
        for word in substances:
            self.assertEqual(tools._medicine_words(word), [],
                             f"{word} must not be read as a medicine")

    def test_no_shipped_string_is_affected_by_the_new_test(self):
        """The reporting test can only ever SHOW more, never withhold more, so the shipped
        content checks still hold — asserted rather than assumed."""
        panel = tools._load_panel()
        for entry in [*panel.traits, *panel.models]:
            texts = [entry["title"], entry.get("self_check") or "",
                     *(entry.get("caveats") or [])]
            for out in (entry.get("outcomes") or {}).values():
                texts += [out["label"], out["sentence"]]
            for text in texts:
                self.assertIsNone(tools._medicine_advice_phrase(text),
                                  (entry["id"], text))


class WithheldIdsAreNamedTests(unittest.TestCase):
    """D42. The four withholdings measured on the deployment appeared only in the server
    log: the response gave a count and no sites, so a user could not tell that a finding at
    a site they had asked about existed but was held back. Withholding the advice is right;
    hiding the existence of the finding is not."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, text="Reduce warfarin dose; stop if bleeding", rsid="rs101"):
        import test_discover as td
        attrs = [(a[0], *a[1:5], text, a[6]) if a[0] == rsid else a for a in td._ATTRS]
        with mock.patch.object(td, "_ATTRS", attrs):
            return build_world(os.path.join(self.tmp, name), prs=_PRS_MINI)

    def test_the_single_lens_names_the_withheld_rsid(self):
        with use(self.world("one")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertNotIn("rs101", [i.id for i in out.insights])
        named = [n for n in out.notes if "the withheld item(s) are at" in n]
        self.assertEqual(len(named), 1, out.notes)
        self.assertIn("rs101", named[0])
        # D43: the note names the SAME call `next` carries, concrete and runnable
        self.assertIn("query_findings(rsid='rs101')", named[0])
        self.assertIn("no medicine-advice filter", named[0])

    def test_the_count_note_is_still_there_beside_it(self):
        """D42 keeps the aggregate note and ADDS the sites; a response that replaced one
        with the other would lose the reason."""
        with use(self.world("two")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual(len([n for n in out.notes
                              if "advice about a medicine" in n]), 1, out.notes)
        self.assertEqual(len([n for n in out.notes
                              if "the withheld item(s) are at" in n]), 1, out.notes)

    def test_nothing_is_named_when_nothing_was_withheld(self):
        clean = build_world(os.path.join(self.tmp, "clean"), prs=_PRS_MINI)
        with use(clean):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertFalse([n for n in out.notes
                          if "the withheld item(s) are at" in n], out.notes)

    def test_the_deck_does_not_name_them_and_its_note_still_appears_once(self):
        """The decks deliberately do NOT name the sites: `surprising` and `good_news` read
        the same candidates, so a note carrying ids would differ between the two sources
        and `_deck_notes` would print the hold-back twice. The deck keeps its single
        aggregate note; the lens the deck points at names the sites."""
        with use(self.world("deck")):
            out = run(discover(min_evidence="D", limit=25))
        self.assertEqual(len([n for n in out.notes
                              if "advice about a medicine" in n]), 1, out.notes)
        self.assertFalse([n for n in out.notes
                          if "the withheld item(s) are at" in n], out.notes)

    def test_every_source_reports_its_own_withheld_ids(self):
        """Not just SNPedia: the polygenic, panel and pharmacogene sources each carry
        their own ids, or three quarters of the response would stay silent."""
        paths = build_world(os.path.join(self.tmp, "src"), prs=_PRS_FULL)
        real = tools._medicine_advice_text
        with use(paths):
            prs = tools._discover_prs(None, "D", 25, 0)
            self.assertTrue(prs.insights)
            victim = prs.insights[0].id
            with mock.patch.object(
                    tools, "_medicine_advice_text",
                    lambda *t: "x" if any(x for x in t) else real(*t)):
                got = tools._discover_prs(None, "D", 25, 0)
            self.assertEqual(got.insights, [])
            self.assertTrue(got.medicine_withheld_ids)
            self.assertIn(victim, got.medicine_withheld_ids)
            fun = tools._discover_fun(None, None, "D", 25, 0)
            with mock.patch.object(
                    tools, "_medicine_advice_text",
                    lambda *t: "x" if any(x for x in t) else real(*t)):
                got = tools._discover_fun(None, None, "D", 25, 0)
            self.assertTrue(fun.insights)
            self.assertEqual(sorted(got.medicine_withheld_ids),
                             sorted(i.id for i in fun.insights))
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")],
                             caveats=["Reduce the warfarin dose"])):
            pgx_res = tools._discover_pgx("D")
        self.assertEqual(pgx_res.medicine_withheld_ids, ["CYP2C19"])

    def test_a_long_withheld_list_is_bounded_and_the_response_stays_in_budget(self):
        """The note costs response budget, so it names at most
        `_MEDICINE_WITHHELD_IDS_MAX` sites and counts the rest. The worst case — a full
        page plus a full withheld list — must still serialise inside the budget."""
        self.assertEqual(tools._MEDICINE_WITHHELD_IDS_MAX, 10)
        many = [f"rs{9000000 + i}" for i in range(40)]
        pointer = tools._withheld_next(many, "good_news")[0]      # the longest form
        note = tools._medicine_withheld_ids_note(many, pointer)
        self.assertIn("rs9000000", note)
        self.assertIn("and 30 more", note)
        self.assertEqual(note.count("rs"), 12)   # 10 named + the 2 in the pointer call
        # the worst case this note can reach: a full page of long-trait SNPedia insights
        # carrying three GWAS statements each, plus the note at its maximum length
        import test_discover as td
        trait = "a" * 120
        pairs = [(r[0], f"EFO_{k}", f"{trait} {k}", 9 - k, 40.0 - k, "1E-40")
                 for r in td._GENOME_ROWS for k in range(4)]
        paths = build_world(os.path.join(self.tmp, "budget"), prs=_PRS_FULL,
                            gwas=pairs)
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        out.notes = list(out.notes) + [note]
        out.next = [pointer]        # D43: `next` costs budget on the same response
        self.assertLessEqual(len(out.model_dump_json()),
                             config.max_response_chars())
        self.assertFalse(out.truncated)

    def test_the_named_ids_are_distinct_and_sorted(self):
        """Two SNPedia lenses can withhold the same id; a note listing it twice reads as
        two findings."""
        note = tools._medicine_withheld_ids_note(["rs2", "rs1", "rs2"])
        self.assertIn("rs1, rs2", note)
        self.assertEqual(note.count("rs2"), 1)
        self.assertNotIn("more", note)


class WithheldIsReachableByNextTests(unittest.TestCase):
    """D43. D42 made the withheld sites discoverable by READING the note, but a client that
    follows `next` mechanically -- the whole point of having `next` -- never reached them,
    because D40 pinned `next` empty on every lens. When a lens withholds, `next` now
    carries the call that reaches the first withheld item, and nothing else."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, text="Reduce warfarin dose; stop if bleeding", rsid="rs101",
              **kw):
        import test_discover as td
        attrs = [(a[0], *a[1:5], text, a[6]) if a[0] == rsid else a for a in td._ATTRS]
        with mock.patch.object(td, "_ATTRS", attrs):
            return build_world(os.path.join(self.tmp, name), prs=_PRS_MINI, **kw)

    def test_a_withholding_lens_points_at_the_site_through_next(self):
        with use(self.world("one")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertNotIn("rs101", [i.id for i in out.insights])
        self.assertEqual(out.next, ["query_findings(rsid='rs101')"], out.next)

    def test_next_and_the_note_can_never_name_different_calls(self):
        """The reason `next` and the note are rendered from one string: a client that reads
        the prose and a client that follows `next` must land in the same place, or one of
        them is being sent somewhere the other knows is wrong."""
        with use(self.world("agree")):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        named = [n for n in out.notes if "the withheld item(s) are at" in n]
        self.assertEqual(len(named), 1, out.notes)
        self.assertEqual(len(out.next), 1, out.next)
        self.assertIn(out.next[0], named[0])

    def test_a_lens_that_withheld_nothing_offers_nothing(self):
        """The amended D40 pin: a withholding is the ONLY thing that puts an entry in a
        lens's `next`. A lens that grew a page-level offer for any other reason would be a
        change to the response shape."""
        clean = build_world(os.path.join(self.tmp, "clean"), prs=_PRS_MINI)
        with use(clean):
            for lens in ("surprising", "good_news", "risks", "fun",
                         "polygenic_extremes"):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertEqual(out.next, [], lens)

    def test_the_polygenic_lens_points_at_the_score_not_at_a_bogus_rsid(self):
        """A score id is not a site. `query_findings(rsid='PGS000018')` does not fail
        loudly -- `_norm_rsid` reads the trailing digits and queries an unrelated variant --
        so a blanket `query_findings(rsid=...)` would send the caller somewhere wrong and
        look like it worked. That is why the call is chosen per id kind."""
        self.assertEqual(tools._norm_rsid("PGS000018"), "rs18")   # silently wrong
        self.assertEqual(tools._withheld_next(["PGS000018"], "polygenic_extremes"),
                         ["polygenic_scores(score_id='PGS000018')"])

    def test_the_polygenic_lens_points_at_the_score_end_to_end(self):
        paths = build_world(os.path.join(self.tmp, "prs"), prs=_PRS_FULL)
        real = tools._medicine_advice_text
        with use(paths):
            kept = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
            self.assertTrue(kept.insights)
            self.assertEqual(kept.next, [])
            with mock.patch.object(
                    tools, "_medicine_advice_text",
                    lambda *t: "x" if any(x for x in t) else real(*t)):
                out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        self.assertEqual(out.insights, [])
        self.assertEqual(len(out.next), 1, out.next)
        self.assertTrue(out.next[0].startswith("polygenic_scores(score_id="), out.next)
        self.assertIn(out.next[0], [n for n in out.notes
                                    if "the withheld item(s) are at" in n][0])

    def test_a_withheld_genoset_is_offered_through_the_genoset_parameter(self):
        """D47 (owner) closes D44's gap, so this test's predecessor -- which pinned "no
        offer for a genoset" -- encoded a limit that no longer exists. What it was really
        guarding is still guarded, and is the whole reason the parameter is strict: the
        permissive rsID normaliser must never be the route, because `rsid='gs1'` returns
        a confident answer about rs1. Every withheld id kind now has a pointer or
        honestly has none."""
        self.assertEqual(tools._norm_rsid("gs1"), "rs1")          # still silently wrong
        self.assertEqual(tools._withheld_next(["gs1"], "good_news"),
                         ["query_findings(genoset='gs1')"])
        note = tools._medicine_withheld_ids_note(
            ["gs1"], tools._withheld_next(["gs1"], "good_news")[0])
        self.assertIn("gs1", note)
        self.assertIn("query_findings(genoset='gs1')", note)
        self.assertNotIn("rsid=", note)
        # a gene name (the pharmacogenomics source) is still not a site, and the note
        # falls back to the whole-genome query for it
        self.assertEqual(tools._withheld_next(["CYP2C19"], "actionable"), [])
        self.assertIn("query_findings()",
                      tools._medicine_withheld_ids_note(["CYP2C19"], None))

    def test_a_withheld_genoset_is_reachable_by_following_next(self):
        """D43 end to end for the id kind that could not be reached before D47: the lens
        withholds the genoset, names it, offers a call, and the call -- parsed and run
        through `mcp.call_tool`, never eval'd -- returns that genoset with the source text
        the note promises. A pointer that did not resolve would be worse than none."""
        import test_discover as td
        gsets = [(gs, mag, rep,
                  "Reduce warfarin dose; stop if bleeding" if gs == "gs1" else summ,
                  crit, p) for gs, mag, rep, summ, crit, p in td._GENOSETS]
        with mock.patch.object(td, "_GENOSETS", gsets):
            paths = build_world(os.path.join(self.tmp, "gs"), prs=_PRS_MINI)
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
            self.assertIsInstance(out, DiscoverOut, out)
            self.assertNotIn("gs1", [i.id for i in out.insights])
            self.assertEqual(out.next, ["query_findings(genoset='gs1')"], out.next)
            named = [n for n in out.notes if "the withheld item(s) are at" in n]
            self.assertEqual(len(named), 1, out.notes)
            self.assertIn(out.next[0], named[0])
            name, got = resolve_next(out.next[0])
        self.assertEqual(name, "query_findings")
        self.assertFalse(got.get("error"), got)
        self.assertEqual([(f["type"], f["id"]) for f in got["findings"]],
                         [("genoset", "gs1")])
        self.assertIn("warfarin", got["findings"][0]["summary"])
        self.assertTrue(got["findings"][0]["content"], "the source text itself")

    def test_the_first_site_named_is_the_first_site_offered(self):
        """Two withholdings: the note lists them sorted and `next` takes the first of
        those, so the offer is stable under paging and does not depend on which source
        dropped its candidate first. Since D47 that is literally the first id named --
        `gs2` here, which the old code skipped for want of a parameter."""
        self.assertEqual(
            tools._withheld_next(["rs999", "rs101", "gs2", "rs999"], "risks"),
            ["query_findings(genoset='gs2')"])
        self.assertEqual(
            tools._withheld_next(["rs999", "rs101", "CYP2C19"], "risks"),
            ["query_findings(rsid='rs101')"], "a gene is skipped, not offered")

    def test_the_deck_offers_no_withheld_pointer(self):
        """The decks still do not name ids (naming them breaks `_deck_notes`'s
        de-duplication, D42), so the deck points at the lens and the lens points at the
        site. A deck `next` naming a withheld site would reintroduce the double note --
        by rsID, and since D47 by genoset too."""
        with use(self.world("deck")):
            out = run(discover(min_evidence="D", limit=25))
        self.assertFalse([x for x in out.next if "query_findings(rsid=" in x
                          or "query_findings(genoset=" in x], out.next)


class GenosetParameterTests(unittest.TestCase):
    """D47 (owner). `query_findings` had no parameter that named a genoset, so a withheld
    genoset had no pointer (D44) and a genoset reached a caller only through a whole-genome
    query. The parameter closes that, and its whole design problem is the one D45 names:
    `_norm_rsid` is a permissive search, so `gs1` becomes `rs1` and a caller sent down that
    route gets a confident answer about an unrelated variant. So this parameter is strict
    where that one is permissive, and refuses rather than reinterprets."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        # gs9 is in the catalog and cannot fire (no genome row carries rs999); gs8 is in
        # the catalog with no criteria at all.
        import test_discover as td
        gsets = list(td._GENOSETS) + [
            ("gs9", 1.0, "Good", "gs nine never fires", "rs999(A;A)", []),
            ("gs8", 1.0, "Good", "gs eight has no rule", "", [])]
        with mock.patch.object(td, "_GENOSETS", gsets):
            cls.paths = build_world(os.path.join(cls.tmp, "w"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def find(self, **kw):
        with use(self.paths):
            return run(query_findings(**kw))

    def err(self, **kw):
        return tool_result("query_findings", kw)

    def test_the_prefix_is_required_because_the_rsid_route_is_silently_wrong(self):
        """The trap D47 points at, asserted on both normalisers side by side. Bare digits
        are refused too: a pasted rsID's digits would otherwise resolve to a real but
        unrelated genoset, which is the same silent wrongness pointing the other way."""
        self.assertEqual(tools._norm_rsid("gs1"), "rs1")           # permissive: a SEARCH
        for good, want in (("gs1", "gs1"), ("GS1", "gs1"), ("Gs123", "gs123"),
                           ("  gs7 ", "gs7"), ("gs007", "gs7")):
            self.assertEqual(tools._norm_genoset(good), want, good)
        for bad in ("1", "123", "rs1", "rs1815739", "gs", "gs1x", "x gs1", "gs1 and gs2",
                    "PGS000018", "CYP2C19", "", None):
            self.assertIsNone(tools._norm_genoset(bad), bad)

    def test_a_genoset_query_returns_that_genoset_with_its_source_text(self):
        out = self.find(genoset="gs1")
        self.assertEqual([(f.type, f.id, f.magnitude, f.repute) for f in out.findings],
                         [("genoset", "gs1", 3.0, "Good")])
        self.assertEqual(out.total_matches, 1)
        self.assertTrue(out.findings[0].content, "the genoset page as plain text")
        self.assertEqual(out.findings[0].pmids, ["1005"])
        self.assertEqual([f.id for f in self.find(genoset="GS1").findings], ["gs1"])

    def test_it_returns_nothing_else_beside_the_genoset(self):
        """A caller naming a genoset asked for that rule, not for the page of SNPedia
        genotypes a bare query returns: the whole point of the parameter is that the
        withheld-pointer call lands on the one item the note named."""
        self.assertEqual([f.type for f in self.find(genoset="gs1").findings], ["genoset"])
        bare = self.find(limit=100)
        self.assertGreater(len([f for f in bare.findings if f.type == "snpedia"]), 1)
        self.assertEqual(sorted(f.id for f in bare.findings if f.type == "genoset"),
                         ["gs1", "gs2", "gs3"])

    def test_a_genoset_in_the_catalog_that_does_not_fire_is_empty_not_an_error(self):
        """The honest distinction: the rule exists and is not true of this genome, which
        is a result and not a failure. An id the catalog does not carry IS a failure --
        the next test -- because answering "nothing" for a typo is the silence Rule 11
        forbids."""
        out = self.find(genoset="gs9")
        self.assertEqual((out.total_matches, out.findings), (0, []))

    def test_an_unknown_genoset_is_a_structured_not_found_through_call_tool(self):
        with use(self.paths):
            err = self.err(genoset="gs4242")
        self.assertTrue(err["error"], err)
        self.assertEqual(err["error_type"], "not_found")
        self.assertEqual(err["entity"], "genoset")
        self.assertIn("gs4242", err["message"])
        self.assertIn("query_findings()", err["suggestion"])

    def test_a_genoset_with_no_criteria_says_that_rather_than_unknown(self):
        """Two different states, two different messages: the catalog knows this id but
        carries no rule for it, so it can never fire and "not in this catalog" would be a
        lie."""
        with use(self.paths):
            err = self.err(genoset="gs8")
        self.assertEqual(err["error_type"], "not_found")
        self.assertIn("no criteria", err["message"])

    def test_a_malformed_genoset_is_a_structured_error_through_call_tool(self):
        """Annotated `-> FindingsOut | ErrorOut`, so the structured error survives the MCP
        edge instead of becoming an opaque ToolError."""
        with use(self.paths):
            for bad in ("gs1x", "1", "rs1815739"):
                err = self.err(genoset=bad)
                self.assertTrue(err["error"], bad)
                self.assertIn("'gs' and digits", err["message"])
                self.assertIn("gs123", err["suggestion"])

    def test_a_genoset_is_refused_beside_a_site_filter_rather_than_reinterpreted(self):
        """A genoset is a rule over several variants, so `rsid`/`gene`/`chrom` and
        `genoset` cannot both be honoured. Silently dropping one of them is how a caller
        ends up reading an answer to a question it did not ask."""
        with use(self.paths):
            for site in ({"rsid": "rs101"}, {"gene": "ACTN3"}, {"chrom": "1"}):
                err = self.err(genoset="gs1", **site)
                self.assertTrue(err["error"], site)
                self.assertIn("cannot be combined", err["message"])
                self.assertIn("query_findings(genoset='gs1')", err["suggestion"])

    def test_the_genoset_is_still_filtered_by_magnitude_repute_and_keyword(self):
        """Those filters describe the genoset itself, so they keep working; only the
        single-site filters conflict. A genoset that fires but fails one of them is an
        empty result, exactly as it is in a whole-genome query."""
        self.assertEqual(self.find(genoset="gs1", repute="Bad").total_matches, 0)
        self.assertEqual(self.find(genoset="gs1", min_magnitude=5.0).total_matches, 0)
        self.assertEqual(self.find(genoset="gs1", max_magnitude=3.0).total_matches, 1)
        self.assertEqual([f.id for f in self.find(genoset="gs1",
                                                  keyword="one good").findings], ["gs1"])
        self.assertEqual(self.find(genoset="gs1", keyword="zebrafishword").total_matches,
                         0)

    def test_the_fetch_is_cap_exempt_and_offers_no_whole_genome_next(self):
        """It is the same kind of call as a bare `rsid` fetch -- one item the caller named
        -- and D43's withheld pointer leads here, so the source text it promises must
        arrive whole. `discover()` is offered to a whole-genome query only."""
        out = self.find(genoset="gs1")
        self.assertTrue(out._cap_exempt)
        self.assertNotIn("discover()", out.next)
        self.assertIn("discover()", self.find(limit=100).next)
        self.assertFalse(self.find(genoset="gs1", keyword="one good")._cap_exempt,
                         "a keyword query is a search, not a by-id fetch")

    def test_clumping_a_genoset_query_is_a_no_op_not_a_crash(self):
        """Clumping is a SNPedia odds-ratio concept over genotypes; a genoset has no
        locus, so `clump=True` must neither drop it nor fail."""
        out = self.find(genoset="gs1", clump=True)
        self.assertEqual([f.id for f in out.findings], ["gs1"])
        self.assertTrue(out.clumped)

    def test_a_missing_genoset_table_says_so_rather_than_returning_nothing(self):
        """The same treatment `gene` gets when `gene_lookup` is absent: a filter that
        cannot be honoured because its table was never built is a loud error, not an
        empty page that reads as "this genome does not have it"."""
        d = os.path.join(self.tmp, "nogs")
        import test_discover as td
        with mock.patch.object(td, "_GENOSETS", []):
            paths = build_world(d)
        c = sqlite3.connect(paths["snpedia"])
        try:
            c.execute("DROP TABLE genoset_attrs")
            c.commit()
        finally:
            c.close()
        with use(paths):
            err = self.err(genoset="gs1")
            self.assertEqual(run(query_findings(limit=100)).total_matches > 0, True,
                             "the rest of the tool still works")
        self.assertEqual(err["error_type"], "not_found")
        self.assertEqual(err["entity"], "genoset_attrs")

    def test_a_by_id_genoset_fetch_without_a_genome_is_not_silence(self):
        """`_genoset_findings` swallows a missing genome because a whole-genome query has
        other sources to report; an explicit by-id fetch has none, so the same condition
        must reach the caller."""
        with use(dict(self.paths, genome=os.path.join(self.tmp, "absent.db"))):
            err = self.err(genoset="gs1")
        self.assertTrue(err["error"], err)


class SeriousExceptionTests(unittest.TestCase):
    """D33. Substring matching fixed the compounds and introduced its own errors: a light
    finding read as `serious` is hidden from the default deck, so each of these was a real
    trait the reader stopped seeing."""

    MEASURED = ("stroke volume", "heat stroke", "bipolar cell", "lethal dose",
                "prion protein levels")

    def test_the_five_measured_false_positives_are_light_again(self):
        for text in self.MEASURED:
            self.assertEqual(tools._sensitivity("snpedia", title=text), "health", text)

    def test_the_families_they_belong_to_are_covered_not_just_the_strings(self):
        """D33 asks for the rule, not the examples: `stroke volume` is one of a family of
        cardiac output measures, and enumerating them one at a time is how the list goes
        stale."""
        for text in ("stroke index", "stroke work", "stroke rate", "stroke count",
                     "heatstroke", "sun stroke", "bipolar cells", "bipolar neuron",
                     "median lethal dose", "prion protein concentration"):
            self.assertEqual(tools._sensitivity("snpedia", title=text), "health", text)

    def test_the_real_conditions_are_still_serious(self):
        """The direction that matters: an exception must not swallow the condition it
        sits beside."""
        for text in ("ischaemic stroke", "haemorrhagic stroke", "stroke",
                     "small vessel stroke", "bipolar disorder", "bipolar I disorder",
                     "prion disease", "lethal skeletal dysplasia",
                     "stroke volume and ischaemic stroke"):
            self.assertEqual(tools._sensitivity("snpedia", title=text), "serious", text)

    def test_a_prnp_variant_is_still_serious_through_the_gene_rule(self):
        """The `prion protein` exception is safe because the gene rule runs first: PRNP is
        in the fixed serious-gene list, so a PRNP finding is serious however its trait is
        worded."""
        self.assertIn("PRNP", tools._SERIOUS_GENES)
        self.assertEqual(tools._sensitivity("snpedia", title="prion protein levels",
                                            gene="PRNP"), "serious")

    def test_the_exception_list_is_pinned(self):
        self.assertEqual(sorted(tools._SERIOUS_EXCEPTIONS), sorted({
            r"anti-tumou?r necrosis factor", r"tumou?r necrosis factor",
            r"(?:heat|sun) ?stroke", r"stroke (?:volume|index|work|rate|count)",
            r"bipolar (?:cell|neuron|interneuron)",
            r"lethal dose", r"median lethal", r"prion protein"}))

    def test_the_offline_corpus_has_no_other_false_positive(self):
        """D33 asks that the list rest on a measurement. This is that measurement, kept as
        a test so a new shipped string cannot introduce a false positive unnoticed: no
        title, outcome label, sentence or self-check of the shipped panel, and no CPIC
        phenotype name, may read as `serious` by keyword. (The panel's `caveats` and
        `curator_note` DO contain keywords -- "oesophageal cancer", "melanoma" -- and are
        deliberately not scanned: `_sensitivity` reads title and summary only, and panel
        items are `light` by rule 3 regardless.)"""
        panel = tools._load_panel()
        for entry in [*panel.traits, *panel.models]:
            texts = [entry["title"], entry.get("self_check") or ""]
            for out in (entry.get("outcomes") or {}).values():
                texts += [out["label"], out["sentence"]]
            for text in texts:
                self.assertFalse(tools._serious_keyword(text), (entry["id"], text))
        for gd in pgx.load_bundle().genes.values():
            for phenotype in (gd.phenotypes or {}).values():
                self.assertFalse(tools._serious_keyword(phenotype or ""), phenotype)


class SeriousGeneTests(unittest.TestCase):
    """D38. `_SERIOUS_GENES` was unpinned, so removing a gene from it — the one edit that
    puts a BRCA1 or an HTT finding into the default deck — failed no test. And nothing
    exercised either rule end to end on a fixture: a candidate that is serious by GENE
    alone, and one that is serious by RSID alone."""

    def test_the_serious_gene_list_is_pinned(self):
        self.assertEqual(sorted(tools._SERIOUS_GENES), sorted({
            "BRCA1", "BRCA2", "PALB2", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "APC",
            "MUTYH", "TP53", "PTEN", "CDH1", "STK11", "LRRK2", "GBA", "GBA1", "SNCA",
            "PSEN1", "PSEN2", "APP", "MAPT", "GRN", "C9orf72", "HTT", "SOD1", "PRNP",
            "KCNQ1", "KCNH2", "SCN5A", "MYH7", "MYBPC3", "RYR2", "PKP2", "DSP", "TTN",
            "LMNA", "FBN1"}))
        self.assertEqual(len(tools._SERIOUS_GENES), 38)
        self.assertEqual(sorted(tools._SERIOUS_RSIDS), ["rs429358"])

    def test_the_acmg_list_is_read_as_well_as_the_fixed_one(self):
        """Rule 1 is two sets, and the fixed list is the SHORTER one: most of the serious
        genes come from the bundled ACMG SF list, so a test that pins only the fixed list
        would miss a change to the other half."""
        acmg = tools._acmg_genes()
        self.assertGreater(len(acmg), 50)
        for gene in ("BRCA1", "TP53", "LMNA"):
            self.assertIn(gene, acmg)
        only_fixed = sorted(tools._SERIOUS_GENES - acmg)
        only_acmg = sorted(acmg - tools._SERIOUS_GENES)
        self.assertTrue(only_fixed, "the fixed list must add something")
        self.assertTrue(only_acmg, "the ACMG list must add something")
        # BOTH halves, or dropping either set from the union passes
        for gene in only_fixed:
            self.assertEqual(tools._sensitivity("snpedia", title="a light trait",
                                                gene=gene), "serious",
                             f"{gene} is serious only via the fixed list")
        for gene in only_acmg:
            self.assertEqual(tools._sensitivity("snpedia", title="a light trait",
                                                gene=gene), "serious",
                             f"{gene} is serious only via the ACMG list")

    def test_a_finding_serious_by_gene_alone_leaves_the_default_deck(self):
        """The fixture case D38 asks for: a title with no keyword in it at all, held back
        purely because of its gene. Dropping the gene argument, or removing that gene from
        either set, puts it back on the page."""
        self.assertFalse(tools._serious_keyword("Muscle performance variant"))
        for gene in ("BRCA1", "HTT", "PRNP"):
            self.assertEqual(
                tools._sensitivity("snpedia", title="Muscle performance variant",
                                   gene=gene), "serious", gene)
            self.assertEqual(
                tools._sensitivity("snpedia", title="Muscle performance variant"),
                "health", "without the gene it is not serious")

    def test_a_finding_serious_by_rsid_alone_leaves_the_default_deck(self):
        """The APOE e4 marker. Its SNPedia wording names no keyword and its gene field is
        not in either set, so the rsID rule is the only thing holding it back."""
        self.assertFalse(tools._serious_keyword("APOE variant"))
        self.assertNotIn("APOE", tools._SERIOUS_GENES)
        self.assertNotIn("APOE", tools._acmg_genes())
        self.assertEqual(tools._sensitivity("snpedia", title="APOE variant",
                                            gene="APOE", rsid="rs429358"), "serious")
        self.assertEqual(tools._sensitivity("snpedia", title="APOE variant",
                                            gene="APOE", rsid="rs7412"), "health")

    def test_both_rules_beat_the_curated_panel_light_rule(self):
        """Rule 3 makes every panel item `light`, and rules 1 and 2 run BEFORE it. A panel
        item on a serious gene or on rs429358 must still be held back, or the panel
        becomes a way round the hold-back."""
        self.assertEqual(tools._sensitivity("curated_panel", title="eye colour",
                                            gene="BRCA1"), "serious")
        self.assertEqual(tools._sensitivity("curated_panel", title="eye colour",
                                            rsid="rs429358"), "serious")
        self.assertEqual(tools._sensitivity("curated_panel", title="eye colour",
                                            gene="HERC2/OCA2"), "light")

    def test_the_gene_rules_hold_back_a_real_fixture_item_in_the_deck(self):
        """End to end on the real sources: the fixture's own rs1815739 (ACTN3, a light
        muscle trait) is re-labelled onto a serious gene, and must leave the default deck
        and be counted — with no keyword anywhere in its text."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        paths = wgs_world(os.path.join(d, "w"), prs=_PRS_MINI)
        with use(paths):
            before = run(discover(min_evidence="D", limit=25))
        self.assertIn("rs1815739", [i.id for i in before.insights])
        real = tools._gene_tokens
        with mock.patch.object(tools, "_gene_tokens",
                               lambda g: ["BRCA1"] if g == "ACTN3" else real(g)):
            with use(paths):
                after = run(discover(min_evidence="D", limit=25))
        self.assertNotIn("rs1815739", [i.id for i in after.insights])
        self.assertTrue(any("serious item(s) held back" in n for n in after.notes),
                        after.notes)


class GwasFixtureCoverageTests(unittest.TestCase):
    """D39. The GWAS fixtures did not contain the cases the rules describe, so several
    mutations against the statement were invisible: no pair had ten or more publications,
    none had tied publication counts, none was asserted under `risks`, and every pair had
    exactly two PMIDs so an off-by-one in the count could not show."""

    # (rsid, efo_id, trait, n_pmids, best_mlog, best_p)
    MANY = ("rs101", "EFO_0000270", "asthma", 14, 31.0, "1E-31")
    # The EFO ids are chosen so the PRIMARY-KEY order the rows come out of the mirror in
    # (gwas_assoc is WITHOUT ROWID on (rsid, efo_id), and the query has no ORDER BY)
    # CONTRADICTS the sorted order. With ids that happened to agree, dropping either
    # tiebreak left the list unchanged and the mutation survived.
    TIE_A = ("rs101", "EFO_0000001", "a weaker trait", 5, 20.0, "1E-20")
    TIE_B = ("rs101", "EFO_0004339", "body height", 5, 25.0, "1E-25")
    TIE_C = ("rs101", "EFO_9999999", "a third trait", 5, 25.0, "1E-25")
    THREE = ("rs101", "MONDO_0005148", "type 2 diabetes mellitus", 3, 44.15, "7E-45")
    BAD = ("rs102", "EFO_0004193", "basal cell carcinoma", 9, 30.0, "1E-30")

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, **kw):
        return build_world(os.path.join(self.tmp, name), **kw)

    def statements(self, paths, rsid="rs101", lens="good_news"):
        with use(paths):
            out = run(discover(lens=lens, min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut, out)
        ins = next((i for i in out.insights if i.id == rsid), None)
        self.assertIsNotNone(ins, [i.id for i in out.insights])
        return ins, ins.evidence.associations

    def test_a_pair_with_fourteen_publications_is_still_grade_B(self):
        """D39. Every fixture pair had a small publication count, so a mutation that
        raised the statement's grade with the count — the most tempting change, since more
        replication really is better evidence — changed nothing a test could see. The
        statement's grade is FIXED at B by D2: it grades the catalog's claim, not this
        person's genotype, and no amount of replication changes what it says about them."""
        ins, got = self.statements(self.world("many", gwas=[self.MANY]))
        self.assertEqual(len(got), 1)
        self.assertEqual(got[0].publications, 14)
        self.assertEqual(got[0].grade, "B")
        # the SNPedia claim's own grade is untouched by the catalog's replication count
        self.assertEqual(ins.evidence.grade, "A")
        bare, _ = self.statements(self.world("bare"))
        self.assertEqual(bare.evidence.grade, ins.evidence.grade)
        self.assertEqual(bare.evidence.basis, ins.evidence.basis)
        self.assertEqual(bare.evidence.associations, [])
        self.assertNotIn("14", ins.evidence.basis)

    def test_both_tiebreaks_are_exercised(self):
        """The order is `publications` desc, then `best_mlog` desc, then trait asc. With
        every fixture pair having a distinct publication count only the first key was
        tested; these three tie on publications, and two of them tie on p as well."""
        _ins, got = self.statements(
            self.world("tie", gwas=[self.TIE_A, self.TIE_B, self.TIE_C]))
        self.assertEqual([g.publications for g in got], [5, 5, 5])
        # All three tie on publications. TIE_B and TIE_C tie on p as well, so the trait
        # name decides between them, and TIE_A's weaker p puts it last whatever its name.
        # Dropping EITHER tiebreak changes this list.
        self.assertEqual([g.trait for g in got],
                         ["a third trait", "body height", "a weaker trait"])
        self.assertEqual([g.best_p for g in got], ["1E-25", "1E-25", "1E-20"])
        # why each key is load-bearing on exactly this fixture:
        self.assertLess(self.TIE_A[4], self.TIE_B[4], "A loses on p")
        self.assertEqual(self.TIE_B[4], self.TIE_C[4], "B and C tie on p")
        self.assertLess(self.TIE_C[2], self.TIE_B[2], "C wins on trait name")
        self.assertLess(self.TIE_A[2], self.TIE_B[2],
                        "A's NAME sorts first, so dropping the p key moves it up")
        self.assertLess(self.TIE_B[1], self.TIE_C[1],
                        "B's efo_id sorts first, so dropping the name key moves it up")

    def test_a_three_pmid_pair_reports_three(self):
        """An off-by-one in the publication count passed before, because the only pairs in
        the fixtures had counts a `+1` or `-1` could not be distinguished from."""
        _ins, got = self.statements(self.world("three", gwas=[self.THREE]))
        self.assertEqual(got[0].publications, 3)
        self.assertIn("in 3 distinct publications", got[0].basis)
        self.assertNotIn("in 2 distinct publications", got[0].basis)
        self.assertNotIn("in 4 distinct publications", got[0].basis)

    def test_a_statement_is_attached_under_the_risks_lens_too(self):
        """D39. Every statement assertion ran under `good_news` or `surprising`. `risks`
        selects by repute, a different code path to the same insight builder, and nothing
        checked that a statement arrives there."""
        paths = self.world("risks", gwas=[self.BAD])
        ins, got = self.statements(paths, rsid="rs102", lens="risks")
        self.assertEqual(ins.direction, "bad")
        self.assertEqual([g.trait for g in got], ["basal cell carcinoma"])
        self.assertEqual(got[0].publications, 9)
        self.assertTrue(got[0].basis.startswith("claim-level: GWAS Catalog"),
                        got[0].basis)

    def test_a_statement_under_risks_can_make_the_item_serious(self):
        """And the consequence: `_sensitivity` reads the attached trait, so a carcinoma
        statement moves the item to `serious` — which `risks` shows (that is the lens's
        purpose) while every deck source would hold it back. Only `surprising` and
        `good_news` are deck sources, so this is asserted on the sensitivity itself and on
        the lens that would carry it, not on a deck note."""
        bare = self.world("bare")
        with_stmt = self.world("withstmt", gwas=[self.BAD])
        with use(bare):
            before = run(discover(lens="risks", min_evidence="D", limit=25))
        with use(with_stmt):
            after = run(discover(lens="risks", min_evidence="D", limit=25))
        b = next(i for i in before.insights if i.id == "rs102")
        a = next(i for i in after.insights if i.id == "rs102")
        self.assertEqual(b.sensitivity, "health", "no statement, no keyword")
        self.assertEqual(a.sensitivity, "serious", "the carcinoma statement decides it")
        self.assertTrue(a.evidence.associations)
        # and a deck source carrying it would hold it back
        with use(with_stmt):
            res = tools._discover_genotype_lenses("surprising", "D", None, True, 25, 0)
        held = [i for i in res.insights if i.id == "rs102"]
        if held:
            self.assertEqual(held[0].sensitivity, "serious")


class GwasBuildCoverageTests(_GwasCase):
    """D39 for the builder: the cases the R2 rule describes but no fixture contained."""

    def test_a_pmid_whose_rows_go_non_ukb_then_ukb_is_ukb_for_that_pair(self):
        """The AND-accumulation in `scan_associations`, which no fixture exercised in this
        ORDER. A PMID stays non-UKB only while EVERY one of its rows for the pair is
        non-UKB, so a later UK Biobank row must take the flag away again — an `or` would
        keep it and store the pair."""
        self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_OTHER"),
                    grow("1", "rs1", 8.5, "3E-9", OBO + "A", "GCST_UKB"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_UKB")],
                   studies=(("GCST_UKB", "UK Biobank"), ("GCST_OTHER", "FinnGen")))
        with self.assertRaises(build_gwas.BuildError):
            self.build()
        # and the other order, which must behave identically
        self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_UKB"),
                    grow("1", "rs1", 8.5, "3E-9", OBO + "A", "GCST_OTHER"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_UKB")],
                   studies=(("GCST_UKB", "UK Biobank"), ("GCST_OTHER", "FinnGen")))
        with self.assertRaises(build_gwas.BuildError):
            self.build()

    def test_a_study_accession_repeated_across_rows_is_read_once_per_row(self):
        """A repeated accession is the normal case in the real file (one study reports many
        variants); the fixtures only ever used an accession once per pair."""
        self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A"),
                    grow("1", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    grow("2", "rs2", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(c["pairs"], 2)
        self.assertEqual(sorted(k[0] for k in self.pairs()), ["rs1", "rs2"])

    def test_a_trailing_slash_efo_uri_still_yields_its_id(self):
        """`_efo_id` takes the text after the last `/`; a trailing slash makes that the
        empty string, and the pair key would be `(rsid, "")`."""
        self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "MONDO_1/", "GCST_A"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "MONDO_1/", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(list(self.pairs()), [("rs1", "MONDO_1")])

    def test_the_build_report_states_the_rsid_count(self):
        """The report's rsID count had no test, so a mutation that printed the pair count
        twice passed."""
        self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A"),
                    grow("1", "rs1", 9.0, "1E-9", OBO + "B", "GCST_A"),
                    grow("2", "rs1", 8.0, "1E-8", OBO + "B", "GCST_A"),
                    grow("1", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    grow("2", "rs2", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual((c["pairs"], c["rsids"]), (3, 2))
        text = "\n".join(self.log)
        self.assertIn("after R2 3", text)
        self.assertIn("over 2 rsIDs", text)
        self.assertEqual(self.meta()["rsids"], "2")

    def test_the_new_cohort_spellings_are_all_the_same_cohort(self):
        """D39 names six spellings that still counted as independent cohorts: `UKB_PPP`
        and `UKBB_EUR` (underscore is a word character, so `\\b` never fired), `UKB2`
        (a digit, same reason), `UK-BB`, `U.K. Biobank` and `the UK Biobank`."""
        for label in ("UKB_PPP", "UKBB_EUR", "UKB2", "UK-BB", "U.K. Biobank",
                      "the UK Biobank", "UKBiobankWES", "UKB-PPP"):
            self.assertTrue(build_gwas._is_ukb_cohort(label), label)
            self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                       studies=(("GCST_A", "UKB"), ("GCST_B", label)))
            with self.assertRaises(build_gwas.BuildError, msg=label):
                self.build()

    def test_the_separator_stripped_match_is_still_refused(self):
        """The reason the pattern keeps separators: these are different cohorts whose
        stripped form starts with `UKB`, and dropping a genuine replication is as wrong as
        inventing one. `UKBEC` and `UKBS` are refused because the letter after `UKB` is
        not `B`."""
        for label in ("UK Blood Donors", "UKBEC", "UKBS", "UK Blood Service",
                      "UK Household Longitudinal Study", "UKTwins"):
            self.assertFalse(build_gwas._is_ukb_cohort(label), label)
            self.write([grow("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        grow("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                       studies=(("GCST_A", "UKB"), ("GCST_B", label)))
            self.assertEqual(self.build()["pairs"], 1, label)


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
        # D37: whole-genome-like and carrying pharmacogene calls, so the deck's CPIC slot
        # exists at all. The plain world produced no CPIC card, which is why three
        # mutations against that slot survived round two.
        cls.paths = wgs_world(os.path.join(cls.tmp, "w"), prs=_PRS_FULL)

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

    def test_raising_the_bar_never_adds_an_item_to_a_source(self):
        """Per SOURCE, not on the paged deck: the deck's page is a fixed 25-item
        round-robin, so a looser bar can push an item that was on the page off it. That is
        paging, not a bar violation — asserting it on the deck made this test fail for the
        wrong reason once the fixture had enough candidates to fill the page."""
        with use(self.paths):
            for lens in ("surprising", "good_news", "risks", "fun",
                         "polygenic_extremes"):
                ids = {}
                for bar in ("A", "B", "C", "D"):
                    out = run(discover(lens=lens, min_evidence=bar, limit=25))
                    self.assertIsInstance(out, DiscoverOut, (lens, bar))
                    ids[bar] = {i.id for i in out.insights}
                for tighter, looser in (("A", "B"), ("B", "C"), ("C", "D")):
                    self.assertTrue(ids[tighter] <= ids[looser],
                                    (lens, tighter, looser,
                                     ids[tighter] - ids[looser]))

    def test_raising_the_bar_never_grows_the_decks_count(self):
        """The deck-level invariant that IS true: `total_matches` cannot rise as the bar
        tightens, and nothing below the bar is ever on the page."""
        last = None
        for bar in ("D", "C", "B", "A"):
            out = self.deck(min_evidence=bar, limit=25)
            if last is not None:
                self.assertLessEqual(out.total_matches, last, bar)
            last = out.total_matches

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
        # Per SOURCE, not in aggregate: polygenic insights get their population from the
        # genome's own precomputed ancestry, so they report EUR even when the deck passes
        # no population to its sources at all. The SNPedia source is the one that proves
        # the argument arrived, because its rarity comes from the `pop_freq` lookup the
        # population selects. (The fixture's panel traits have no `pop_freq` rows, so
        # `curated_panel` carries no rarity here; `test_the_ancestry_gate_population_...`
        # covers what the panel source does with a population.)
        rar = [i for i in out.insights if i.source == "snpedia" and i.rarity is not None]
        self.assertTrue(rar, "no snpedia item carries rarity")
        for i in rar:
            self.assertEqual(i.rarity.population, "EUR", i.id)
        for i in out.insights:
            if i.rarity is not None:
                self.assertEqual(i.rarity.population, "EUR", (i.id, i.source))
        prs = [i for i in out.insights if i.kind == "polygenic_score"]
        self.assertTrue(prs)
        for i in prs:
            self.assertIn("EUR", i.why)

    def test_an_inferred_population_is_reported_and_used(self):
        out = self.deck(limit=25)
        self.assertEqual((out.population, out.population_source), ("EUR", "inferred"))
        self.assertTrue(any("population inferred as EUR" in n for n in out.notes))

    def test_the_source_order_distinguishes_the_LENSES_not_just_the_sources(self):
        """D37. The old version of this read `Insight.source`, where `surprising` and
        `good_news` both say `snpedia`, so swapping those two deck sources changed nothing
        it could see. This asks each lens what its own first item is, then checks the
        deck's first round is exactly those five in `_HIGHLIGHT_SOURCES` order — which
        tells the two SNPedia lenses apart, because they rank the same candidates
        differently (`surprising` leads with rs101, `good_news` with rs1815739)."""
        firsts = {}
        with use(self.paths):
            for lens, source in (("fun", "fun"), ("surprising", "surprising"),
                                 ("good_news", "good_news"),
                                 ("polygenic_extremes", "polygenic_extremes")):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertIsInstance(out, DiscoverOut, lens)
                self.assertTrue(out.insights, lens)
                firsts[source] = [i.id for i in out.insights]
            firsts["pharmacogenomics"] = [i.id for i in
                                          tools._discover_pgx("D").insights]
        self.assertTrue(firsts["pharmacogenomics"], "D37: the CPIC slot must exist")
        self.assertEqual(firsts["surprising"][0], "rs101")
        self.assertEqual(firsts["good_news"][0], "rs1815739")
        self.assertNotEqual(firsts["surprising"][0], firsts["good_news"][0],
                            "the two SNPedia lenses must be distinguishable")
        deck = [i.id for i in self.deck(min_evidence="D", limit=25).insights]
        # The source order is PINNED here, not read back out of `_HIGHLIGHT_SOURCES`:
        # deriving it from the tuple under test made this assertion self-consistent under
        # a mutation that reordered the tuple, which is exactly the change it must catch.
        order = ("fun", "surprising", "pharmacogenomics", "good_news",
                 "polygenic_extremes")
        self.assertEqual(tools._HIGHLIGHT_SOURCES, order)
        # the deck de-duplicates, so each source contributes its first id not already in
        # an earlier slot of the same round
        expected, taken = [], set()
        for name in order:
            nxt = next((i for i in firsts[name] if i not in taken), None)
            if nxt is not None:
                expected.append(nxt)
                taken.add(nxt)
        self.assertEqual(deck[:len(expected)], expected, deck[:6])
        self.assertEqual(expected[:4], ["rs17822931", "rs101", "CYP2C19",
                                        "rs1815739"])

    def test_the_pharmacogene_slot_is_in_the_deck_and_obeys_the_bar(self):
        """D37. The slot, its evidence bar and its hold-back are all unobservable without
        a CPIC card in the fixture."""
        out = self.deck(min_evidence="B", limit=25)
        cpic = [i for i in out.insights if i.source == "cpic"]
        self.assertEqual([i.id for i in cpic], ["CYP2C19"], [i.id for i in out.insights])
        self.assertEqual((cpic[0].evidence.grade, cpic[0].actionability),
                         ("A", "discuss_with_clinician"))
        self.assertEqual(cpic[0].kind, "pharmacogene")
        # it survives the strictest bar, and the deck's own position for it is third
        strict = self.deck(min_evidence="A", limit=25)
        self.assertIn("CYP2C19", [i.id for i in strict.insights])

    def test_the_pharmacogene_card_is_held_back_when_it_is_serious(self):
        """The hold-back reaching the CPIC source specifically: patch `_sensitivity` for
        `cpic` alone, and the card must leave the deck and be counted."""
        real = tools._sensitivity
        with mock.patch.object(
                tools, "_sensitivity",
                lambda src, *a, **kw: "serious" if src == "cpic"
                else real(src, *a, **kw)):
            out = self.deck(min_evidence="B", limit=25)
        self.assertFalse([i for i in out.insights if i.source == "cpic"],
                         [i.id for i in out.insights])
        self.assertTrue(any("serious item(s) held back" in n for n in out.notes),
                        out.notes)
        self.assertEqual(out.next, ["discover(lens='risks')"])

    def test_the_pharmacogene_source_contributes_to_the_withheld_count(self):
        """D37's third mutation. Measured first: **no gene-phenotype pair in the shipped
        bundle yields a grade-B card** — all 27 that produce an insight are grade A,
        because every qualifying drug set contains a level-A pair. So with real data this
        source can never contribute to `withheld_below_evidence` at any bar, and a
        fixture cannot reach the state however it is built. The stub is the only route,
        and the measurement is pinned here so that a bundle refresh which introduces a
        B-only pair turns this into a reachable case rather than passing quietly."""
        bundle = pgx.load_bundle()
        grades = []
        for gene, gd in bundle.genes.items():
            typical, _why = tools._pgx_modal_allele_phenotype(gd, pgx)
            if typical is None:
                continue
            drugs = [pgx.PgxDrug(**{k: v for k, v in d.items()
                                    if k in pgx.PgxDrug.model_fields})
                     for d in gd.drugs]
            for ph in sorted({p for p in (gd.phenotypes or {}).values()
                              if p and p != typical and p != tools._PGX_INDETERMINATE}):
                with pgx_genes(pgene(gene, ph, drugs)):
                    got = tools._discover_pgx("D").insights
                if got:
                    grades.append((got[0].evidence.grade, gene, ph))
        self.assertEqual(len(grades), 27)
        self.assertEqual({g for g, _, _ in grades}, {"A"},
                         [x for x in grades if x[0] != "A"])
        # the state itself, through the only route that reaches it
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("azathioprine", "B")])):
            strict = tools._discover_pgx("A")
        self.assertEqual([i.id for i in strict.insights], ["CYP2C19"])
        self.assertEqual((strict.withheld_below_evidence, strict.withheld_ids),
                         (1, ["TPMT"]))

    def test_the_ancestry_gate_population_reaches_the_fun_source(self):
        """D37. Nothing exercised `gate_pop`, the population an ancestry gate may rely on:
        it is the caller's value, or an inferred one only when `_ancestry_decisive`. The
        fun panel is the only consumer (`_determine_model`), so it is where the gate shows.
        A deck that passed the DISPLAY population instead would not be caught by the
        population tests, which assert on the display value."""
        seen = []
        real = tools._discover_fun

        def spy(pop, gate_pop, *a, **kw):
            seen.append((pop, gate_pop))
            return real(pop, gate_pop, *a, **kw)
        with mock.patch.object(tools, "_discover_fun", spy):
            self.deck(population="AFR", limit=25)
            self.deck(limit=25)
        self.assertEqual(seen[0], ("AFR", "AFR"), "a caller value opens the gate")
        display, gate = seen[1]
        self.assertEqual(display, "EUR", "inferred and reported")
        # In THIS fixture the inference is decisive (20 concordant markers), so the gate
        # opens on the inferred value too. Both branches of `_discover_population` are
        # therefore exercised; which one applies is asserted against the gate rule itself
        # rather than assumed.
        with use(self.paths):
            anc = tools._infer_ancestry()
        self.assertTrue(tools._ancestry_decisive(anc))
        self.assertEqual(gate, "EUR")
        self.assertEqual(gate, display)

    def test_an_indecisive_inference_closes_the_gate(self):
        """The other branch, and the one that matters: an inferred population that is not
        decisive must reach the DISPLAY but not the gate, or an ancestry-gated model would
        resolve on a guess."""
        seen = []
        real = tools._discover_fun

        def spy(pop, gate_pop, *a, **kw):
            seen.append((pop, gate_pop))
            return real(pop, gate_pop, *a, **kw)
        with use(self.paths):
            anc = tools._infer_ancestry()
        weak = anc.model_copy(update={"confidence": 0.5})
        with mock.patch.object(tools, "_infer_ancestry", return_value=weak), \
                mock.patch.object(tools, "_discover_fun", spy):
            out = self.deck(limit=25)
        self.assertEqual(out.population, "EUR")
        self.assertEqual(out.population_source, "inferred")
        self.assertEqual(seen[0], ("EUR", None))

    def test_the_gate_population_changes_what_the_fun_source_determines(self):
        """The gate is not just plumbing: with it open, an ancestry-gated model resolves,
        and the two calls must differ somewhere observable."""
        with use(self.paths):
            gated = run(discover(lens="fun", min_evidence="D", limit=25,
                                 population="AFR"))
            ungated = run(discover(lens="fun", min_evidence="D", limit=25))
        self.assertIsInstance(gated, DiscoverOut)
        self.assertIsInstance(ungated, DiscoverOut)
        self.assertNotEqual([i.id for i in gated.insights],
                            [i.id for i in ungated.insights])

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

    def test_the_hook_is_offered_per_SOURCE_not_only_all_or_nothing(self):
        """D40. The two hook tests were all-sources-present and all-sources-absent, so
        every per-source clause in `_any_highlights_source` and in the lens offers was
        untested: dropping the panel clause, or the PRS clause, or swapping one source's
        test for another's, passed. Each source is switched off on a REAL fixture world —
        `_any_highlights_source` is never patched, because patching the function under
        test is what let these clauses go unchecked in the first place."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        panel_path, cache = tools._PANEL_PATH, tools._PANEL_CACHE
        self.addCleanup(lambda: (setattr(tools, "_PANEL_PATH", panel_path),
                                 setattr(tools, "_PANEL_CACHE", None)))

        def hook(name, *, panel=True, pgx_ok=True, **kw):
            paths = build_world(os.path.join(d, name), **kw)
            tools._PANEL_PATH = (panel_path if panel
                                 else os.path.join(d, "no-panel.json"))
            tools._PANEL_CACHE = None
            with use(paths), mock.patch.object(tools, "_pgx_bundle_loads",
                                               return_value=pgx_ok):
                return run(genome_summary()).next

        # SNPedia alone
        got = hook("snp", prs=None, panel=False, pgx_ok=False)
        self.assertEqual(got, ["discover()", "discover(lens='good_news')"])
        # the panel alone — the only source the `fun` offer may rest on
        got = hook("pan", prs=None, snpedia=False, pgx_ok=False)
        self.assertEqual(got, ["discover()", "discover(lens='fun')"])
        # polygenic scores alone
        got = hook("prs", prs=_PRS_FULL, snpedia=False, panel=False, pgx_ok=False)
        self.assertEqual(got, ["discover()",
                               "discover(lens='polygenic_extremes')"])
        # the CPIC bundle alone: it opens the deck but has no lens of its own
        got = hook("pgx", prs=None, snpedia=False, panel=False, pgx_ok=True)
        self.assertEqual(got, ["discover()"])
        # and nothing at all
        got = hook("none", prs=None, snpedia=False, panel=False, pgx_ok=False)
        self.assertEqual(got, [])

    def test_the_hook_list_is_capped_at_three_in_the_documented_order(self):
        """With every source working there are four offers and `next` holds three, so the
        last one is dropped — and which one that is depends on the order being the one
        `_genome_summary` writes. Reordering the clauses changes the response."""
        with use(self.paths):
            summary = run(genome_summary())
            got = summary.next
        # all four clauses fire in this world — asserted, so the cap is not vacuous
        self.assertIsNotNone(summary.annotation.snpedia)
        self.assertGreater(summary.annotation.polygenic_scores_evaluated, 0)
        self.assertTrue(tools._load_panel().traits)
        self.assertEqual(got, ["discover()", "discover(lens='fun')",
                               "discover(lens='good_news')"])
        self.assertEqual(len(got), 3)
        self.assertNotIn("discover(lens='polygenic_extremes')", got,
                         "the fourth offer is the one the cap drops")
        with use(self.paths):
            for call in got:
                lens = (call.split("'")[1] if "'" in call else "highlights")
                out = run(discover(lens=lens))
                self.assertIsInstance(out, DiscoverOut, call)
                self.assertTrue(out.insights, call)

    def test_the_truncation_note_boundary_is_exactly_the_source_limit(self):
        """D40. `_DECK_SOURCE_LIMIT` items is NOT truncated; one more is. The fixture
        never reached the limit, so `>=` in place of `>` passed."""
        n = tools._DECK_SOURCE_LIMIT
        self.assertEqual(n, 25)
        for count, expect in ((n - 1, False), (n, False), (n + 1, True)):
            res = tools._LensResult(
                insights=[], total_matches=count, withheld_below_evidence=0,
                notes=[], shortfall_notes=[], unavailable=[], gwas_note=None,
                withheld_ids=[])
            with mock.patch.object(tools, "_deck_sources",
                                   return_value=({"fun": res}, [])):
                out = self.deck(min_evidence="D", limit=25)
            note = [x for x in out.notes if "more than" in x]
            self.assertEqual(bool(note), expect, (count, out.notes))
            if expect:
                self.assertIn(f"more than {n} eligible", note[0])

    def test_the_old_lenses_offer_nothing_next(self):
        """D40, as amended by D43. `next` is `[]` on every lens but the two decks — the
        per-insight `next` carries the follow-ups there. A lens that grew a page-level
        offer would be a change to the response shape and nothing asserted its absence.
        D43 allows exactly ONE exception and no other: a lens that withheld an item
        carries the call that reaches it (`WithheldIsReachableByNextTests`). This fixture
        withholds nothing, so the pin still reads `[]` here."""
        with use(self.paths):
            for lens in ("surprising", "good_news", "risks", "fun",
                         "polygenic_extremes"):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertIsInstance(out, DiscoverOut, lens)
                self.assertEqual(out.next, [], lens)
            for lens in ("highlights", "actionable"):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertIsInstance(out.next, list, lens)

    def test_a_genoset_carries_an_evidence_basis_prefix_of_its_own(self):
        """D40. The fixture's `gs1` is a genoset, graded by a different branch to a single
        rsID, and no test asserted which of D5's three prefixes it gets. Measured: the
        proxy one, because a genoset is graded from the papers its SNPedia page cites and
        has no claim-level grade of its own. The loop then holds every item on the page to
        the same contract — a grade with no stated basis is the thing D5 forbids."""
        with use(self.paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        gs = next((i for i in out.insights if i.id == "gs1"), None)
        self.assertIsNotNone(gs, [i.id for i in out.insights])
        self.assertEqual(gs.kind, "genoset")
        self.assertTrue(gs.evidence.basis.startswith("paper-type proxy: "),
                        gs.evidence.basis)
        with use(self.paths):
            pages = [run(discover(lens=lens, min_evidence="D", limit=25))
                     for lens in ("good_news", "surprising", "risks", "fun",
                                  "polygenic_extremes")]
            pages.append(run(discover(min_evidence="D", limit=25)))
        seen = set()
        for page in pages:
            for i in page.insights:
                prefix = next((p for p in ("claim-level: ", "paper-type proxy: ",
                                           "score-level: ")
                               if i.evidence.basis.startswith(p)), None)
                self.assertIsNotNone(prefix, (i.id, i.evidence.basis))
                seen.add(prefix)
        self.assertEqual(seen, {"claim-level: ", "paper-type proxy: ",
                                "score-level: "}, "all three must be reachable")

    def test_the_actionable_withheld_note_appears_on_a_short_page(self):
        """D40. The note is written only when the page is SHORT (`len(page) < limit`),
        because a full page's withheld items are already implied by `total_matches`. Both
        sides were untested: measured here, three items are shown and one is withheld at
        the top bar, so limit 5 gets the note and limit 1 — a full page of the same
        response — must not."""
        with use(self.paths):
            short = run(discover(lens="actionable", min_evidence="A", limit=5))
            full = run(discover(lens="actionable", min_evidence="A", limit=1))
        self.assertEqual((len(short.insights), short.withheld_below_evidence), (3, 1))
        self.assertEqual((len(full.insights), full.withheld_below_evidence), (1, 1))
        note = "1 more candidate(s) graded below A were withheld"
        self.assertTrue(any(n.startswith(note) for n in short.notes), short.notes)
        self.assertFalse([n for n in full.notes if n.startswith(note)], full.notes)
        self.assertEqual(full.total_matches, short.total_matches)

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
