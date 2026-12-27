"""Hermetic tests for the claim-evidence REVIEW ROUND (specs/claim-evidence/decisions.md
D21-D31): the CYP3A5 inversion, the `serious` label on compound and carrier findings,
catalogs that are corrupt rather than absent, the per-drug CPIC levels, the
undetermined-pharmacogene notes, the smaller D30 fixes, and the deck tests D29 asks for,
which drive the REAL sources at the DEFAULT evidence bar.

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

import build_gwas
from tests.interface_contract import next_args
from mcp_server import findings
from mcp_server import genome_summary as summary_feature
from mcp_server import ancestry_inference, coordinates, genome_context, trait_panel
from mcp_server import discovery, pgx
from mcp_server.errors import GenoscopeError
from mcp_server.schemas import DiscoverOut
from mcp_server.server import mcp          # registers every tool
from mcp_server.tools import discover, genome_summary, query_findings

try:
    from test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                     tool_result)
    import test_discover as td
    from test_discover import _PRS_FULL, _PRS_MINI, build_world, use
    from test_gwas_build import OBO, _Case as _GwasCase, row as grow
    from test_pharmacogenomics import PgxCase, bsite, row
except ImportError:  # pragma: no cover: `python -m unittest tests.<module>`
    from tests.test_claim_evidence import (adh1b_fixture, pdrug, pgene, pgx_genes,
                                           tool_result)
    from tests import test_discover as td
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
    the card is grade A and `prescribing` rather than the assumed-reference
    form of D23(b)."""
    paths = build_world(path, **kw)
    c = sqlite3.connect(paths["genome"])
    try:
        c.executescript("CREATE TABLE IF NOT EXISTS meta (key TEXT, value TEXT);")
        c.execute("DELETE FROM meta WHERE key='total_variants'")
        c.execute("INSERT INTO meta VALUES ('total_variants', ?)",
                  (str(genome_context.WGS_MIN_VARIANTS),))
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
        return discovery._pgx_modal_allele_phenotype(self.bundle.genes[gene], pgx)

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
            typical, why = discovery._pgx_modal_allele_phenotype(gd, pgx)
        self.assertIsNone(typical)
        self.assertEqual(why, "the bundle carries no allele frequencies for it")

    def test_a_tie_is_not_resolved(self):
        """Two alleles each most common in the same number of populations means the deck
        cannot say which result is ordinary. Guessing one would reintroduce exactly the
        CYP3A5 failure in a gene where the data is genuinely split."""
        gd = self.bundle.genes["TPMT"]
        with mock.patch.object(gd, "freq", {"*1": {"European": 0.9},
                                            "*2": {"African": 0.9}}):
            typical, why = discovery._pgx_modal_allele_phenotype(gd, pgx)
        self.assertIsNone(typical)
        self.assertIn("tie", why)


class Cyp3a5InversionTests(PgxCase):
    """D23 end to end, through the REAL pharmacogenomics worker: the card the reviewer
    found, and the card that should have been there instead."""

    def deck(self, min_evidence="B"):
        return discovery._discover_pgx(min_evidence)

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
            assumed = discovery._discover_pgx("D").insights[0]
        self.assertEqual((assumed.evidence.grade, assumed.actionability),
                         ("B", "none"))
        self.assertIn(discovery._PGX_ASSUMED_CAVEAT, assumed.caveats)
        self.assertNotIn(assumed.actionability, ("prescribing", "lifestyle"))
        with pgx_genes(gene(1, 6)):
            measured = discovery._discover_pgx("D").insights[0]
        self.assertEqual((measured.evidence.grade, measured.actionability),
                         ("A", "prescribing"))
        self.assertNotIn(discovery._PGX_ASSUMED_CAVEAT, measured.caveats)

    def test_both_decks_require_direct_support_for_a_prescribing_card(self):
        paths = build_world(self.tmpdir())
        for measured, supplied, assumed in ((0, 7, 0), (0, 0, 7), (0, 3, 4), (1, 6, 0), (7, 0, 0)):
            g = pgene("CYP2C19", "Poor Metabolizer", [pdrug("synthetic", "A")])
            g.sites_total, g.sites_measured, g.sites_assumed = 7, measured, assumed
            # Deliberately pass this through validation like a serialized tool result.
            g = pgx.PgxGene.model_validate(dict(g.model_dump(), sites_supplied_reference=supplied,
                                                sites_supplied_explicit=supplied))
            for lens in ("highlights", "actionable"):
                with self.subTest(direct=measured, supplied=supplied, lens=lens), use(paths), pgx_genes(g):
                    def card(bar):
                        return self.by_id(run(discover(lens=lens, population="EUR",
                                                       min_evidence=bar, limit=25)), g.gene)
                    insight = card("D")
                    if measured:
                        self.assertEqual((insight.evidence.grade, insight.actionability),
                                         ("A", "prescribing"))
                        self.assertIsNotNone(card("A"))
                    elif lens == "actionable":
                        self.assertIsNone(insight)
                    else:
                        self.assertEqual((insight.evidence.grade, insight.actionability), ("B", "none"))
                        self.assertIn("inferred", insight.why)
                        self.assertIn("call_confidence:moderate", insight.caveats)
                        self.assertIsNone(card("A"))
                    if insight and supplied:
                        self.assertIn("supplied", " ".join(insight.caveats))

    def test_missing_and_inconsistent_evidence_cannot_authorize_discovery(self):
        for total, measured, assumed in ((0, 0, 0), (7, 0, 0), (7, 1, 7), (7, -1, 8)):
            g = pgene("CYP2C19", "Poor Metabolizer", [pdrug("synthetic", "A")])
            g.sites_total, g.sites_measured, g.sites_assumed = total, measured, assumed
            with self.subTest(total=total, measured=measured), pgx_genes(g):
                self.assertEqual(self.deck("D").insights, [])

    def test_an_assumed_only_insight_cannot_reach_the_actionable_lens(self):
        """The consequence that matters: `actionable` keeps only the two action values, so
        an assumed-reference phenotype is structurally excluded from the lens whose whole
        promise is that there is something to do."""
        g = pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")])
        g.sites_measured, g.sites_assumed, g.sites_total = 0, 7, 7
        with pgx_genes(g):
            kept = [i for i in discovery._discover_pgx("D").insights
                    if i.actionability in ("prescribing", "lifestyle")]
        self.assertEqual(kept, [])

    def test_every_shipped_gene_fires_only_for_a_non_typical_phenotype(self):
        """D23's "a test per shipped gene", with the bundle as the oracle: for each gene
        the typical phenotype produces NO insight and some other phenotype that has a
        qualifying pair DOES. Catches an inversion in any gene, not only CYP3A5."""
        bundle = pgx.load_bundle()
        checked = []
        for gene, gd in bundle.genes.items():
            typical, _why = discovery._pgx_modal_allele_phenotype(gd, pgx)
            if typical is None:
                continue
            with pgx_genes(pgene(gene, typical, [pdrug("a drug", "A")])):
                self.assertEqual(discovery._discover_pgx("D").insights, [], gene)
            others = sorted({p for p in gd.phenotypes.values()
                             if p and p != typical and p != discovery._PGX_INDETERMINATE})
            self.assertTrue(others, gene)
            with pgx_genes(pgene(gene, others[0], [pdrug("a drug", "A")])):
                got = discovery._discover_pgx("D").insights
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
            got = discovery._discover_pgx("D").insights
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
        for text in (discovery._PGX_TITLE, discovery._PGX_WHY, discovery._PGX_BASIS):
            bare = text
            for ph in discovery._PGX_PLACEHOLDERS:
                bare = bare.replace(ph, "")
            self.assertEqual(discovery._PGX_FORBIDDEN_RE.findall(bare), [], text)


# ─── D25. a pharmacogene that cannot be called says so ───────────────────────
class PgxGapNoteTests(PgxCase):
    def test_an_all_undetermined_upload_says_which_genes_and_why(self):
        """D25 / Rule 11. A non-whole-genome upload determines nothing, and the deck said
        "no candidates", which reads as "nothing to discuss"."""
        self.make_genome(wgs=False)
        r = discovery._discover_pgx("D")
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
        r = discovery._discover_pgx("D")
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
        notes = discovery._discover_pgx("D").notes
        self.assertTrue([n for n in notes if "could not be determined" in n])
        self.assertFalse([n for n in notes if "standard-care" in n], notes)

    def test_the_gap_note_count_is_read_from_the_not_callable_list(self):
        """D25: the "two pharmacogenes" sentence was hand-maintained. The count and the
        names now come from `pgx.NOT_CALLABLE`, so the note cannot go stale."""
        note = discovery._pgx_gap_note()
        self.assertIn(f"{len(pgx.NOT_CALLABLE)} gene(s)", note)
        for gene in pgx.NOT_CALLABLE:
            self.assertIn(gene, note)
        with mock.patch.object(pgx, "NOT_CALLABLE", {"CYP2D6": "r", "G6PD": "r"}):
            self.assertIn("2 gene(s)", discovery._pgx_gap_note())

    def test_the_gap_note_never_fails_a_call(self):
        import mcp_server
        with mock.patch.object(discovery, "_log") as log:
            with mock.patch.object(mcp_server, "pgx", object()):
                self.assertEqual(discovery._pgx_gap_note(), discovery._PGX_GAP_FALLBACK)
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


class ComparatorNamingTests(unittest.TestCase):
    """D35. The comparator was documented as the population-typical phenotype. It is not:
    it is the phenotype of the modal allele paired with itself, and the modal homozygote
    can be a minority of people. The name and the docstring now say so."""

    @classmethod
    def setUpClass(cls):
        pgx._BUNDLE_CACHE = None
        cls.bundle = pgx.load_bundle()

    def test_the_old_name_is_gone(self):
        self.assertFalse(hasattr(discovery, "_pgx_typical_phenotype"))
        self.assertTrue(callable(discovery._pgx_modal_allele_phenotype))

    def test_the_docstring_does_not_claim_to_be_population_typical(self):
        doc = discovery._pgx_modal_allele_phenotype.__doc__ or ""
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
        self.assertEqual(discovery._pgx_modal_allele_phenotype(gd, pgx),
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
        self.assertEqual(discovery._pgx_modal_allele_phenotype(gd, pgx),
                         ("Normal Metabolizer", None))


class GenosetParameterTests(unittest.TestCase):
    """D47 (owner). `query_findings` had no parameter that named a genoset, so a genoset
    reached a caller only through a whole-genome query. The parameter closes that (D48
    kept it: addressing a rule by id is useful whatever it was added for), and its whole
    design problem is the one D45 names: `_norm_rsid` is a permissive search, so `gs1`
    becomes `rs1` and a caller sent down that route gets a confident answer about an
    unrelated variant. So this parameter is strict where that one is permissive, and
    refuses rather than reinterprets."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        # gs9 is in the catalog and cannot fire (no genome row carries rs999); gs8 is in
        # the catalog with no criteria at all.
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
        self.assertEqual(coordinates.norm_rsid("gs1"), "rs1")           # permissive: a SEARCH
        for good, want in (("gs1", "gs1"), ("GS1", "gs1"), ("Gs123", "gs123"),
                           ("  gs7 ", "gs7"), ("gs007", "gs7")):
            self.assertEqual(findings._norm_genoset(good), want, good)
        for bad in ("1", "123", "rs1", "rs1815739", "gs", "gs1x", "x gs1", "gs1 and gs2",
                    "PGS000018", "CYP2C19", "", None):
            self.assertIsNone(findings._norm_genoset(bad), bad)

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
        genotypes a bare query returns: the whole point of the parameter is that a call
        naming one id answers about that id and nothing else."""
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
        """`findings.genoset_findings` swallows a missing genome because a whole-genome query has
        other sources to report; an explicit by-id fetch has none, so the same condition
        must reach the caller."""
        with use(dict(self.paths, genome=os.path.join(self.tmp, "absent.db"))):
            err = self.err(genoset="gs1")
        self.assertTrue(err["error"], err)


class SeriousExceptionTests(unittest.TestCase):
    """D33. Substring matching fixed the compounds and introduced its own errors: each of
    these is a light trait that read as `serious`, so a reader was told a cardiac output
    measure or a toxicology figure as though it were a disease risk. (When D33 was written
    the mislabel also hid the trait from the default deck; D49 removed that hold-back, so
    the cost is now the wording alone.)"""

    MEASURED = ("stroke volume", "heat stroke", "bipolar cell", "lethal dose",
                "prion protein levels")

    def test_the_five_measured_false_positives_are_light_again(self):
        for text in self.MEASURED:
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "health", text)

    def test_the_families_they_belong_to_are_covered_not_just_the_strings(self):
        """D33 asks for the rule, not the examples: `stroke volume` is one of a family of
        cardiac output measures, and enumerating them one at a time is how the list goes
        stale."""
        for text in ("stroke index", "stroke work", "stroke rate", "stroke count",
                     "heatstroke", "sun stroke", "bipolar cells", "bipolar neuron",
                     "median lethal dose", "prion protein concentration"):
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "health", text)

    def test_the_real_conditions_are_still_serious(self):
        """The direction that matters: an exception must not swallow the condition it
        sits beside."""
        for text in ("ischaemic stroke", "haemorrhagic stroke", "stroke",
                     "small vessel stroke", "bipolar disorder", "bipolar I disorder",
                     "prion disease", "lethal skeletal dysplasia",
                     "stroke volume and ischaemic stroke"):
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "serious", text)

    def test_a_prnp_variant_is_still_serious_through_the_gene_rule(self):
        """The `prion protein` exception is safe because the gene rule runs first: PRNP is
        in the fixed serious-gene list, so a PRNP finding is serious however its trait is
        worded."""
        self.assertIn("PRNP", discovery._SERIOUS_GENES)
        self.assertEqual(discovery._sensitivity("snpedia", title="prion protein levels",
                                            gene="PRNP"), "serious")

    def test_the_exception_list_is_pinned(self):
        self.assertEqual(sorted(discovery._SERIOUS_EXCEPTIONS), sorted({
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
        panel = trait_panel.load_panel()
        for entry in [*panel.traits, *panel.models]:
            texts = [entry["title"], entry.get("self_check") or ""]
            for out in (entry.get("outcomes") or {}).values():
                texts += [out["label"], out["sentence"]]
            for text in texts:
                self.assertFalse(discovery._serious_keyword(text), (entry["id"], text))
        for gd in pgx.load_bundle().genes.values():
            for phenotype in (gd.phenotypes or {}).values():
                self.assertFalse(discovery._serious_keyword(phenotype or ""), phenotype)


class SeriousGeneTests(unittest.TestCase):
    """D38. `_SERIOUS_GENES` was unpinned, so removing a gene from it — the one edit that
    makes a BRCA1 or an HTT finding read `light` — failed no test. And nothing exercised
    either rule end to end on a fixture: a candidate that is serious by GENE alone, and
    one that is serious by RSID alone."""

    def test_the_serious_gene_list_is_pinned(self):
        self.assertEqual(sorted(discovery._SERIOUS_GENES), sorted({
            "BRCA1", "BRCA2", "PALB2", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "APC",
            "MUTYH", "TP53", "PTEN", "CDH1", "STK11", "LRRK2", "GBA", "GBA1", "SNCA",
            "PSEN1", "PSEN2", "APP", "MAPT", "GRN", "C9orf72", "HTT", "SOD1", "PRNP",
            "KCNQ1", "KCNH2", "SCN5A", "MYH7", "MYBPC3", "RYR2", "PKP2", "DSP", "TTN",
            "LMNA", "FBN1"}))
        self.assertEqual(len(discovery._SERIOUS_GENES), 38)
        self.assertEqual(sorted(discovery._SERIOUS_RSIDS), ["rs429358"])

    def test_the_acmg_list_is_read_as_well_as_the_fixed_one(self):
        """Rule 1 is two sets, and the fixed list is the SHORTER one: most of the serious
        genes come from the bundled ACMG SF list, so a test that pins only the fixed list
        would miss a change to the other half."""
        acmg = discovery._acmg_genes()
        self.assertGreater(len(acmg), 50)
        for gene in ("BRCA1", "TP53", "LMNA"):
            self.assertIn(gene, acmg)
        only_fixed = sorted(discovery._SERIOUS_GENES - acmg)
        only_acmg = sorted(acmg - discovery._SERIOUS_GENES)
        self.assertTrue(only_fixed, "the fixed list must add something")
        self.assertTrue(only_acmg, "the ACMG list must add something")
        # BOTH halves, or dropping either set from the union passes
        for gene in only_fixed:
            self.assertEqual(discovery._sensitivity("snpedia", title="a light trait",
                                                gene=gene), "serious",
                             f"{gene} is serious only via the fixed list")
        for gene in only_acmg:
            self.assertEqual(discovery._sensitivity("snpedia", title="a light trait",
                                                gene=gene), "serious",
                             f"{gene} is serious only via the ACMG list")

    def test_a_finding_serious_by_gene_alone(self):
        """The fixture case D38 asks for: a title with no keyword in it at all, labelled
        `serious` purely because of its gene. Dropping the gene argument, or removing
        that gene from either set, makes it read `health`."""
        self.assertFalse(discovery._serious_keyword("Muscle performance variant"))
        for gene in ("BRCA1", "HTT", "PRNP"):
            self.assertEqual(
                discovery._sensitivity("snpedia", title="Muscle performance variant",
                                   gene=gene), "serious", gene)
            self.assertEqual(
                discovery._sensitivity("snpedia", title="Muscle performance variant"),
                "health", "without the gene it is not serious")

    def test_a_finding_serious_by_rsid_alone(self):
        """The APOE e4 marker. Its SNPedia wording names no keyword and its gene field is
        not in either set, so the rsID rule is the only thing labelling it."""
        self.assertFalse(discovery._serious_keyword("APOE variant"))
        self.assertNotIn("APOE", discovery._SERIOUS_GENES)
        self.assertNotIn("APOE", discovery._acmg_genes())
        self.assertEqual(discovery._sensitivity("snpedia", title="APOE variant",
                                            gene="APOE", rsid="rs429358"), "serious")
        self.assertEqual(discovery._sensitivity("snpedia", title="APOE variant",
                                            gene="APOE", rsid="rs7412"), "health")

    def test_both_rules_beat_the_curated_panel_light_rule(self):
        """Rule 3 makes every panel item `light`, and rules 1 and 2 run BEFORE it. A panel
        item on a serious gene or on rs429358 must still read `serious`, or a curated
        entry becomes a way to label a heavy finding light."""
        self.assertEqual(discovery._sensitivity("curated_panel", title="eye colour",
                                            gene="BRCA1"), "serious")
        self.assertEqual(discovery._sensitivity("curated_panel", title="eye colour",
                                            rsid="rs429358"), "serious")
        self.assertEqual(discovery._sensitivity("curated_panel", title="eye colour",
                                            gene="HERC2/OCA2"), "light")

    def test_the_gene_rule_reaches_a_real_fixture_item_in_the_deck(self):
        """End to end on the real sources: the fixture's own rs1815739 (ACTN3, a light
        muscle trait) is re-labelled onto a serious gene — with no keyword anywhere in its
        text — and its `sensitivity` in the DEFAULT DECK must change with it. The item
        itself stays on the page both times: D49 removed the hold-back, so this
        asserts that the gene rule reaches the deck's labels, which is the only thing it
        still decides."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        paths = wgs_world(os.path.join(d, "w"), prs=_PRS_MINI)
        with use(paths):
            before = run(discover(min_evidence="D", limit=25))
        was = [i for i in before.insights if i.id == "rs1815739"]
        self.assertEqual([i.sensitivity for i in was], ["health"],
                         [i.id for i in before.insights])
        real = discovery._gene_tokens
        with mock.patch.object(discovery, "_gene_tokens",
                               lambda g: ["BRCA1"] if g == "ACTN3" else real(g)):
            with use(paths):
                after = run(discover(min_evidence="D", limit=25))
        now = [i for i in after.insights if i.id == "rs1815739"]
        self.assertEqual([i.sensitivity for i in now], ["serious"],
                         [i.id for i in after.insights])
        self.assertFalse([n for n in after.notes if "held back" in n], after.notes)
        self.assertEqual(after.next, [])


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
        statement moves the item to `serious`. Every lens shows it either way (the owner
        removed the one hold-back there was), so what is asserted is the LABEL, on the
        `risks` lens and on the deck source `surprising` that carries the same item."""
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
            res = discovery._discover_genotype_lenses("surprising", "D", None, True, 25, 0)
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
        """A missing catalog lets the deck use other sources. An unreadable prelude fails."""
        with use(dict(self.paths, snpedia=os.path.join(self.tmp, "absent.db"))):
            absent = tool_result("discover", {})
        self.assertFalse(absent.get("error"), absent)
        self.assertTrue(absent["insights"])

        self.corrupt("snpedia", b"not a database")
        with use(self.paths):
            res = tool_result("discover", {})
        self.assertTrue(res.get("error"), res)
        self.assertEqual((res["error_type"], res["entity"]), ("error", "snpedia"))
        self.assertIn("unreadable", res["message"])
        self.assertIn("rebuild or restore the SNPedia catalog", res["suggestion"])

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
        shared = discovery._LensResult([], 0, 2, [], withheld_ids=["rs1", "rs2"])
        other = discovery._LensResult([], 0, 1, [], withheld_ids=["rs2"])
        self.assertEqual(discovery._deck_withheld({"surprising": shared,
                                               "good_news": other}), 2)
        no_ids = discovery._LensResult([], 0, 3, [])
        self.assertEqual(discovery._deck_withheld({"a": shared, "b": no_ids}), 5)

    def test_each_source_reports_the_ids_it_withheld(self):
        paths = build_world(os.path.join(self.tmp, "w"), prs=_PRS_FULL)
        with use(paths):
            for name in ("surprising", "good_news", "risks"):
                r = discovery._discover_genotype_lenses(name, "A", "EUR", True, 25, 0)
                self.assertEqual(len(r.withheld_ids or []),
                                 r.withheld_below_evidence, name)
            r = discovery._discover_prs("EUR", "A", 25, 0)
            self.assertEqual(len(r.withheld_ids or []), r.withheld_below_evidence)
            r = discovery._discover_fun("EUR", None, "A", 25, 0)
            self.assertEqual(len(r.withheld_ids or []), r.withheld_below_evidence)
        # The pharmacogene source too, and the ids must be the ones actually dropped:
        # reporting every candidate id would inflate the deck's distinct-id count.
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("a", "A")]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("b", "B")])):
            r = discovery._discover_pgx("A")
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
        self.assertIn("pass min_evidence='B'", discovery._deck_withheld_note(3, "A"))
        self.assertIn("pass min_evidence='C'", discovery._deck_withheld_note(3, "B"))
        self.assertIn("pass min_evidence='D'", discovery._deck_withheld_note(3, "C"))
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
        self.assertIn("pass min_evidence='B'", discovery._withheld_note(3, "A"))
        self.assertIn("pass min_evidence='C'", discovery._withheld_note(3, "B"))
        self.assertIn("pass min_evidence='D'", discovery._withheld_note(3, "C"))

    def test_the_fallback_panel_note_reaches_the_deck(self):
        """D30. `polygenic_extremes` said which reference panel a percentile was against
        when ancestry could not be inferred; the deck shows polygenic insights too and
        said nothing."""
        paths = build_world(os.path.join(self.tmp, "d"), prs=_PRS_FULL, n_markers=19)
        with use(paths):
            out = run(discover(min_evidence="D", limit=25))
        self.assertIsNone(out.population)
        self.assertTrue(any(i.kind == "polygenic_score" for i in out.insights))
        self.assertIn(discovery._FALLBACK_PANEL_NOTE, out.notes)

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

    def test_base_rate_SURVIVES_an_empty_page_for_any_other_reason(self):
        """D40, the other half of the rule above: an empty page is not by itself a reason
        to drop the base rate, which describes the evaluated set and not the page. A
        tightened bar and an out-of-range `offset` both keep it (`test_discover.
        DiscoverPrsTests.test_afr_on_eur_only_panel_is_all_mismatch_grade_c` asserts the
        bar case on the real fixture); a first attempt that nulled `base_rate` whenever
        the page held no polygenic item broke exactly that test."""
        paths = build_world(os.path.join(self.tmp, "br2"), prs=_PRS_FULL)
        with use(paths):
            full = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
            paged = run(discovery.discover(lens="polygenic_extremes", min_evidence="D", limit=25,
                                 offset=10_000))
            strict = run(discover(lens="polygenic_extremes", min_evidence="A", limit=25))
        self.assertIsNotNone(full.base_rate)
        self.assertEqual(paged.insights, [])
        self.assertEqual(paged.base_rate, full.base_rate, "paging keeps it")
        if not strict.insights:
            self.assertEqual(strict.base_rate, full.base_rate, "the bar keeps it")

    def test_a_pgx_caveat_never_points_at_a_result_in_this_response(self):
        """D30. `pharmacogenomics()` says "see the ABCG2 result in this response", true
        there and false on a deck that shows one pharmacogene per round."""
        caveat = ("the guideline for rosuvastatin also depends on ABCG2, SLCO1B1; see "
                  "the ABCG2 result in this response, so no per-phenotype "
                  "classification is given")
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")],
                             caveats=[caveat])):
            i = discovery._discover_pgx("D").insights[0]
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

    def test_the_callers_bar_reaches_every_source(self):
        """The mutation D29 names: a deck that drops `min_evidence` on the floor. The bar
        is passed explicitly because since 2026-12-13 the default IS the floor ('D', owner
        decision): asserted against the default, this test could no longer tell a deck
        that honoured the caller from one that ignored them. At 'B' no item may be graded
        below B, from any source, and the same call at 'D' must show some — otherwise the
        assertion is vacuous. The default's own value is pinned here too, so a default
        that crept back above the floor fails this test."""
        at_b = self.deck(min_evidence="B", limit=25)
        self.assertTrue(at_b.insights)
        self.assertEqual(at_b.min_evidence, "B")
        for i in at_b.insights:
            self.assertIn(i.evidence.grade, ("A", "B", None), (i.id, i.source))
        loose = self.deck(limit=25)
        self.assertEqual(loose.min_evidence, "D")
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

    def test_no_real_source_loses_an_item_to_sensitivity(self):
        """The inverse of the withdrawn D21/D22 deck rule, on the REAL sources rather
        than stubs (the deck tests used to stub them away, which is why the rule went
        unobserved). Each source in turn is made entirely `serious` by patching
        `_sensitivity` for that source only: every item it contributed before must still
        be on the page, now labelled `serious`, with no held-back note and no pointer."""
        real = discovery._sensitivity
        base = self.deck(min_evidence="D", limit=25)
        self.assertTrue({i.source for i in base.insights} >=
                        {"snpedia", "curated_panel", "pgs_catalog"},
                        {i.source for i in base.insights})
        for source in ("snpedia", "curated_panel", "pgs_catalog"):
            def fake(src, *a, _s=source, **kw):
                return "serious" if src == _s else real(src, *a, **kw)
            with mock.patch.object(discovery, "_sensitivity", fake):
                out = self.deck(min_evidence="D", limit=25)
            was = {i.id for i in base.insights if i.source == source}
            self.assertTrue(was, source)
            self.assertTrue(was <= {i.id for i in out.insights},
                            (source, was - {i.id for i in out.insights}))
            self.assertEqual({i.sensitivity for i in out.insights
                              if i.source == source}, {"serious"}, source)
            self.assertEqual(out.total_matches, base.total_matches, source)
            self.assertFalse([n for n in out.notes if "held back" in n],
                             (source, out.notes))
            self.assertEqual(out.next, [], source)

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
                                          discovery._discover_pgx("D").insights]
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
        self.assertEqual(discovery._HIGHLIGHT_SOURCES, order)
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
        """D37. The slot, its evidence bar and its `sensitivity` are all unobservable
        without a CPIC card in the fixture."""
        out = self.deck(min_evidence="B", limit=25)
        cpic = [i for i in out.insights if i.source == "cpic"]
        self.assertEqual([i.id for i in cpic], ["CYP2C19"], [i.id for i in out.insights])
        self.assertEqual((cpic[0].evidence.grade, cpic[0].actionability),
                         ("A", "prescribing"))
        self.assertEqual(cpic[0].kind, "pharmacogene")
        # it survives the strictest bar, and the deck's own position for it is third
        strict = self.deck(min_evidence="A", limit=25)
        self.assertIn("CYP2C19", [i.id for i in strict.insights])

    def test_the_pharmacogene_card_stays_in_the_deck_when_it_is_serious(self):
        """The CPIC source specifically (D37 gave the fixture world a pharmacogene card
        so this slot is observable at all): patch `_sensitivity` for `cpic` alone, and
        the card must stay on the page carrying the label, not be counted in a note."""
        real = discovery._sensitivity
        plain = self.deck(min_evidence="B", limit=25)
        self.assertTrue([i for i in plain.insights if i.source == "cpic"],
                        [i.id for i in plain.insights])
        with mock.patch.object(
                discovery, "_sensitivity",
                lambda src, *a, **kw: "serious" if src == "cpic"
                else real(src, *a, **kw)):
            out = self.deck(min_evidence="B", limit=25)
        cards = [i for i in out.insights if i.source == "cpic"]
        self.assertEqual([i.id for i in cards],
                         [i.id for i in plain.insights if i.source == "cpic"])
        self.assertEqual({i.sensitivity for i in cards}, {"serious"})
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)
        self.assertEqual(out.next, [])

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
            typical, _why = discovery._pgx_modal_allele_phenotype(gd, pgx)
            if typical is None:
                continue
            drugs = [pgx.PgxDrug(**{k: v for k, v in d.items()
                                    if k in pgx.PgxDrug.model_fields})
                     for d in gd.drugs]
            for ph in sorted({p for p in (gd.phenotypes or {}).values()
                              if p and p != typical and p != discovery._PGX_INDETERMINATE}):
                with pgx_genes(pgene(gene, ph, drugs)):
                    got = discovery._discover_pgx("D").insights
                if got:
                    grades.append((got[0].evidence.grade, gene, ph))
        self.assertEqual(len(grades), 27)
        self.assertEqual({g for g, _, _ in grades}, {"A"},
                         [x for x in grades if x[0] != "A"])
        # the state itself, through the only route that reaches it
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("azathioprine", "B")])):
            strict = discovery._discover_pgx("A")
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
        real = discovery._discover_fun

        def spy(pop, gate_pop, *a, **kw):
            seen.append((pop, gate_pop))
            return real(pop, gate_pop, *a, **kw)
        with mock.patch.object(discovery, "_discover_fun", spy):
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
            anc = ancestry_inference.infer_population()
        self.assertTrue(discovery._ancestry_decisive(anc))
        self.assertEqual(gate, "EUR")
        self.assertEqual(gate, display)

    def test_an_indecisive_inference_closes_the_gate(self):
        """The other branch, and the one that matters: an inferred population that is not
        decisive must reach the DISPLAY but not the gate, or an ancestry-gated model would
        resolve on a guess."""
        seen = []
        real = discovery._discover_fun

        def spy(pop, gate_pop, *a, **kw):
            seen.append((pop, gate_pop))
            return real(pop, gate_pop, *a, **kw)
        with use(self.paths):
            anc = ancestry_inference.infer_population()
        weak = anc.model_copy(update={"confidence": 0.5})
        with mock.patch.object(ancestry_inference, "infer_population", return_value=weak), \
                mock.patch.object(discovery, "_discover_fun", spy):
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

    def test_the_actionable_lens_runs_its_real_sources_at_grade_b(self):
        """The grade assertion alone cannot fail here -- `actionable`'s two sources emit
        only A and B items -- so the bar is checked where it is observable: at
        `min_evidence='A'` the grade-B lifestyle entry must be WITHHELD and counted, and
        at 'B' it must come back. 'B' is passed explicitly: the default is the floor
        since 2026-12-13."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        with adh1b_fixture():        # determines the grade-B lifestyle entry
            paths = build_world(os.path.join(d, "a"), prs=_PRS_FULL)
        with use(paths):
            out = run(discover(lens="actionable", min_evidence="B"))
            strict = run(discover(lens="actionable", min_evidence="A"))
        self.assertIsInstance(out, DiscoverOut, out)
        self.assertEqual(out.min_evidence, "B")
        for i in out.insights:
            self.assertIn(i.evidence.grade, ("A", "B"), i.id)
            self.assertIn(i.actionability, ("prescribing", "lifestyle"), i.id)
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
        panel, cache = trait_panel.PANEL_PATH, trait_panel._PANEL_CACHE
        self.addCleanup(lambda: setattr(trait_panel, "_PANEL_CACHE", cache))
        trait_panel.PANEL_PATH = os.path.join(d, "no-panel.json")
        trait_panel._PANEL_CACHE = None
        try:
            with use(paths), mock.patch.object(
                    summary_feature, "_pgx_bundle_loads", return_value=False) as bundle:
                self.assertNotIn("discover()", run(genome_summary()).next)
            bundle.assert_called_once_with()
        finally:
            trait_panel.PANEL_PATH = panel
            trait_panel._PANEL_CACHE = None

    def test_the_hook_is_offered_per_SOURCE_not_only_all_or_nothing(self):
        """D40. The two hook tests were all-sources-present and all-sources-absent, so
        every per-source clause in `_any_highlights_source` and in the lens offers was
        untested: dropping the panel clause, or the PRS clause, or swapping one source's
        test for another's, passed. Each source is switched off on a REAL fixture world —
        `_any_highlights_source` is never patched, because patching the function under
        test is what let these clauses go unchecked in the first place."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        panel_path, cache = trait_panel.PANEL_PATH, trait_panel._PANEL_CACHE
        self.addCleanup(lambda: (setattr(trait_panel, "PANEL_PATH", panel_path),
                                 setattr(trait_panel, "_PANEL_CACHE", None)))

        def hook(name, *, panel=True, pgx_ok=True, **kw):
            paths = build_world(os.path.join(d, name), **kw)
            trait_panel.PANEL_PATH = (panel_path if panel
                                 else os.path.join(d, "no-panel.json"))
            trait_panel._PANEL_CACHE = None
            with use(paths), mock.patch.object(
                    summary_feature, "_pgx_bundle_loads", return_value=pgx_ok) as bundle:
                hints = run(genome_summary()).next
            if name in {"pgx", "none"}:
                bundle.assert_called_once_with()
            else:
                bundle.assert_not_called()
            return hints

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
        self.assertTrue(trait_panel.load_panel().traits)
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
        n = discovery._DECK_SOURCE_LIMIT
        self.assertEqual(n, 25)
        for count, expect in ((n - 1, False), (n, False), (n + 1, True)):
            res = discovery._LensResult(
                insights=[], total_matches=count, withheld_below_evidence=0,
                notes=[], shortfall_notes=[], unavailable=[], gwas_note=None,
                withheld_ids=[])
            with mock.patch.object(discovery, "_deck_sources",
                                   return_value=({"fun": res}, [])):
                out = self.deck(min_evidence="D", limit=25)
            note = [x for x in out.notes if "more than" in x]
            self.assertEqual(bool(note), expect, (count, out.notes))
            if expect:
                self.assertIn(f"more than {n} eligible", note[0])

    def test_the_old_lenses_offer_nothing_next(self):
        """D40. `next` is `[]` on every lens but the two decks — the per-insight `next`
        carries the follow-ups there. A lens that grew a page-level offer would be a
        change to the response shape and nothing asserted its absence. D48 removed the
        one exception D43 had added, so the pin is unconditional again."""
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
        page2 = self.deck(**next_args(page1))
        self.assertEqual([i.id for i in page1.insights + page2.insights],
                         [i.id for i in full.insights[:8]])
        self.assertEqual({page1.total_matches, page2.total_matches},
                         {full.total_matches})


if __name__ == "__main__":
    unittest.main()
