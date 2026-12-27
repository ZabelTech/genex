"""Hermetic tests for the claim-evidence stream (specs/claim-evidence/spec.md, D1-D20):
claim-level `evidence.basis` prefixes, `actionability`, `sensitivity`, GWAS statements on
SNPedia insights, pharmacogenomics as a `discover` source, and the `highlights` and
`actionable` lenses.

Everything is built from the synthetic world in `tests/test_discover.py` plus tiny
synthetic GWAS mirrors; the pharmacogenomics source is driven by `PgxOut` objects fed to
`_discover_pgx`, with the REAL `mcp_server/pgx_panel.json` supplying the normal-phenotype
comparator, so the inclusion rules are tested against the bundle that ships. No network,
no real genome, no skips.
"""

from __future__ import annotations

import ast
import asyncio
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import contextmanager
from unittest import mock

from tests.interface_contract import next_args
from mcp_server import trait_panel
from mcp_server import clinical, config, discovery, discovery_ranking, pgx
from mcp_server.errors import GenoscopeError, NotFound
from mcp_server.schemas import DiscoverOut, ErrorOut, Evidence, GwasStatement, Insight
from mcp_server.server import mcp          # registers every tool
from mcp_server.tools import discover

try:
    import test_discover as td
    from test_discover import (_PRS_FULL, _PRS_MINI, _spec, build_gwas_mirror,
                               build_world, budget, use)
except ImportError:  # pragma: no cover: `python -m unittest tests.test_claim_evidence`
    from tests import test_discover as td
    from tests.test_discover import (_PRS_FULL, _PRS_MINI, _spec, build_gwas_mirror,
                                     build_world, budget, use)


def run(coro):
    return asyncio.run(coro)


def tool_result(name, args):
    """Call a tool through the MCP edge and return its structured payload. A structured
    error only survives this path when the tool is annotated `-> X | ErrorOut`; otherwise
    FastMCP turns it into an opaque ToolError."""
    r = run(mcp.call_tool(name, args))
    s = r[1] if isinstance(r, tuple) else r
    return s.get("result", s)


def resolve_next(s):
    """Parse a `next` string and run it through `mcp.call_tool` (no eval)."""
    call = ast.parse(s, mode="eval").body
    assert not call.args, s
    kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    return call.func.id, tool_result(call.func.id, kwargs)


# ─── 1. the pure rules: actionability and sensitivity ────────────────────────
class SensitivityTests(unittest.TestCase):
    """`sensitivity` is the label that tells a caller how heavy a finding is, so each
    rule and the ORDER of the rules is pinned separately."""

    def test_acmg_gene_is_serious(self):
        self.assertIn("BRCA1", discovery._acmg_genes())
        self.assertEqual(discovery._sensitivity("snpedia", title="a thing", gene="BRCA1"),
                         "serious")

    def test_fixed_list_gene_not_on_the_acmg_list_is_serious(self):
        """D12 adds genes ACMG SF does not report but whose mention is still heavy."""
        self.assertNotIn("LRRK2", discovery._acmg_genes())
        self.assertEqual(discovery._sensitivity("snpedia", title="x", gene="LRRK2"), "serious")

    def test_composite_gene_strings_are_tokenised(self):
        """Panel gene fields are prose-ish (`LCT (MCM6 enhancer)`, `HERC2/OCA2`); a plain
        set membership test on the whole string would miss every one of them."""
        self.assertEqual(discovery._gene_tokens("LCT (MCM6 enhancer)"),
                         ["LCT", "MCM6", "enhancer"])
        self.assertEqual(discovery._gene_tokens("HERC2/OCA2"), ["HERC2", "OCA2"])
        self.assertEqual(discovery._sensitivity("snpedia", title="x", gene="TTN/OCA2"),
                         "serious")           # TTN is on the fixed list
        self.assertEqual(discovery._sensitivity("snpedia", title="x", gene="HERC2/OCA2"),
                         "health")

    def test_gene_tokens_are_matched_case_sensitively(self):
        """`app` in a prose gene field must not match the APP gene."""
        self.assertEqual(discovery._sensitivity("snpedia", title="x", gene="the app locus"),
                         "health")
        self.assertEqual(discovery._sensitivity("snpedia", title="x", gene="APP"), "serious")

    def test_rs429358_is_serious_whatever_the_wording(self):
        """The APOE e4 marker: its SNPedia summary need not say "Alzheimer" at all."""
        self.assertEqual(discovery._sensitivity("snpedia", title="APOE (C;T): a variant",
                                            rsid="rs429358"), "serious")

    def test_curated_panel_item_with_a_keyword_in_its_own_title_stays_light(self):
        """Rule 3 sits BEFORE the keyword rule: the panel is hand-curated and its
        classification is trusted over a keyword guess. The identical title on a SNPedia
        insight is `serious`, so this test fails if rule 3 is moved after rule 4."""
        title = "Skin pigmentation and basal cell carcinoma risk"
        self.assertEqual(discovery._sensitivity("curated_panel", title=title), "light")
        self.assertEqual(discovery._sensitivity("snpedia", title=title), "serious")

    def test_a_panel_item_in_a_serious_gene_is_still_serious(self):
        """Rules 1 and 2 are checked BEFORE the panel rule, so the panel cannot make a
        BRCA1 or APOE item light."""
        self.assertEqual(discovery._sensitivity("curated_panel", title="x", gene="BRCA1"),
                         "serious")
        self.assertEqual(discovery._sensitivity("curated_panel", title="x", rsid="rs429358"),
                         "serious")

    def test_lineage_items_are_light(self):
        """D7 lists lineage beside the curated panel. No `discover` source emits it yet,
        so the rule is only reachable here; it is pinned so a lineage source lands light."""
        self.assertEqual(discovery._sensitivity("lineage", title="x"), "light")

    def test_keyword_in_title_summary_or_gwas_trait(self):
        for kwargs in ({"title": "something about leukaemia"},
                       {"title": "neutral", "summary": "raises dementia risk"},
                       {"title": "neutral", "gwas_traits": ["basal cell carcinoma"]}):
            self.assertEqual(discovery._sensitivity("snpedia", **kwargs), "serious", kwargs)

    def test_plural_and_possessive_keywords_match(self):
        for text in ("two cancers", "several tumors", "many carcinomas", "lymphomas",
                     "Parkinsonism", "Alzheimer's disease", "sudden cardiac deaths",
                     "long QT syndrome", "an aortic aneurysm"):
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "serious", text)

    def test_compound_condition_names_are_serious(self):
        """D21. The whole-word match this replaces let every compound through as `light`:
        a deck built from real polygenic scores showed "lung adenocarcinoma" and "glioma"
        while holding back only the third cancer. These are the measured cases."""
        for text in ("lung adenocarcinoma", "cholangiocarcinoma", "glioma",
                     "glioblastoma multiforme", "multiple myeloma", "neuroblastoma",
                     "osteosarcoma", "meningioma", "mesothelioma",
                     "malignant neoplasm of the breast", "motor neuron disease",
                     "Lewy body disease", "sudden infant death syndrome",
                     "suicidal ideation", "heart failure", "stroke",
                     "cystic fibrosis", "cancerous tissue study"):
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "serious", text)

    def test_the_measured_false_positives_stay_health(self):
        """The other half of D21: substring matching needs an exception list, or the
        cytokine-level traits that contain "tumour necrosis factor" would all be held
        back as cancer findings. A string that names BOTH an exception and a real
        condition is still serious."""
        for text in ("tumour necrosis factor levels", "tumor necrosis factor levels",
                     "anti-tumour necrosis factor response",
                     "anti-tumor necrosis factor response"):
            self.assertEqual(discovery._sensitivity("snpedia", title=text), "health", text)
        self.assertEqual(
            discovery._sensitivity("snpedia",
                               title="tumour necrosis factor levels and glioma"),
            "serious")

    def test_the_keyword_and_exception_lists_are_pinned(self):
        """D21 asks for both lists to be pinned so neither can drift silently: adding a
        keyword makes more findings read `serious`, and removing an exception makes a
        light trait read `serious` wrongly. Both numbers and both contents are
        asserted."""
        self.assertEqual(len(set(discovery._SERIOUS_KEYWORDS)),
                         len(discovery._SERIOUS_KEYWORDS) - 1)   # "Huntington" twice
        self.assertEqual(sorted(set(discovery._SERIOUS_KEYWORDS)), sorted({
            "cancer", "carcinoma", "sarcoma", "tumor", "tumour", "lymphoma", "leukemia",
            "leukaemia", "melanoma", "myeloma", "blastoma", "glioma", "mesotheli",
            "meningioma", "neoplasm", "malignan", "metasta",
            "Alzheimer", "dementia", "Parkinson", "Huntington", "amyotrophic",
            "motor neuron disease", "motor neurone disease", "frontotemporal", "prion",
            "Creutzfeldt", "Lewy body", "multiple sclerosis", "muscular dystrophy",
            "spinal muscular atrophy", "ataxia",
            "sudden cardiac", "sudden death", "long QT", "Brugada", "cardiomyopathy",
            "arrhythmogenic", "aortic aneurysm", "heart failure", "stroke", "Marfan",
            "schizophrenia", "bipolar", "suicid", "infertility", "stillbirth",
            "sudden infant death", "lethal", "fatal",
            "cystic fibrosis", "sickle cell", "thalassemia", "thalassaemia",
            "Tay-Sachs", "phenylketonuria", "Canavan", "Niemann-Pick", "Gaucher",
            "haemophilia", "hemophilia", "Duchenne", "fragile X"}))
        # The exception list moved to regex entries and grew under D33; it is pinned in
        # `test_claim_evidence_review.SeriousExceptionTests.test_the_exception_list_is_pinned`,
        # beside the measurement that produced it. Here only the invariant that matters
        # to THIS test: every entry must still remove its own text before matching.
        for pattern, text in ((r"tumou?r necrosis factor",
                               "tumour necrosis factor levels"),
                              (r"stroke (?:volume|index|work|rate|count)",
                               "stroke volume")):
            self.assertIn(pattern, discovery._SERIOUS_EXCEPTIONS)
            self.assertFalse(discovery._serious_keyword(text), text)

    def test_a_carrier_finding_for_a_severe_recessive_condition_is_serious(self):
        """D22, with the two titles the reviewer found in the default deck at slots 5
        and 2 labelled `light`. Carrier status for a severe condition is reproductive
        information with real consequences, so it gets the condition's own label."""
        for title in ("CFTR: Cystic fibrosis carrier",
                      "HBB: Sickle cell trait carrier; 1 in 4 children affected if "
                      "partner is a carrier",
                      "HBB: Beta thalassaemia carrier",
                      "SMN1: Spinal muscular atrophy carrier",
                      "HEXA: Tay-Sachs disease carrier"):
            self.assertEqual(discovery._sensitivity("snpedia", title=title), "serious",
                             title)

    def test_als_matches_only_as_the_uppercase_word(self):
        """Case-insensitively `ALS` collides with ordinary text; `als` in another language
        or an abbreviation must not make a finding serious."""
        self.assertEqual(discovery._sensitivity("snpedia", title="risk of ALS"), "serious")
        self.assertEqual(discovery._sensitivity("snpedia", title="the als gene region"),
                         "health")

    def test_a_polygenic_score_for_a_keyword_condition_is_serious(self):
        """A PRS title is the catalog's reported trait, so the keyword rule is the only
        thing standing between "your breast cancer percentile is 99" and the default
        deck. `pgs_catalog` is NOT a light source, so the rule reaches it."""
        self.assertNotIn("pgs_catalog", discovery._LIGHT_SOURCES)
        self.assertEqual(discovery._sensitivity("pgs_catalog", title="breast cancer"),
                         "serious")
        self.assertEqual(discovery._sensitivity("pgs_catalog", title="body height"), "health")

    def test_default_is_health(self):
        self.assertEqual(discovery._sensitivity("snpedia", title="earwax type",
                                            gene="ABCC11"), "health")

    def test_closed_value_set(self):
        self.assertEqual(set(discovery._SENSITIVITIES), {"light", "health", "serious"})


class ActionabilityTests(unittest.TestCase):
    def test_pharmacogene_insight_is_prescribing(self):
        self.assertEqual(discovery._actionability("cpic"), "prescribing")

    def test_the_three_lifestyle_panel_ids(self):
        for pid in ("lactase_persistence", "alcohol_flush_aldh2", "alcohol_flush_adh1b"):
            self.assertEqual(discovery._actionability("curated_panel", pid), "lifestyle")

    def test_another_panel_entry_is_none(self):
        self.assertEqual(discovery._actionability("curated_panel", "earwax_type"), "none")

    def test_snpedia_and_prs_are_none(self):
        """SNPedia, the PGS Catalog and the GWAS Catalog carry no action data at all, so
        `none` here means "no source-backed action", not "nothing can be done"."""
        self.assertEqual(discovery._actionability("snpedia"), "none")
        self.assertEqual(discovery._actionability("pgs_catalog"), "none")

    def test_lifestyle_ids_exist_in_the_shipped_panel(self):
        """A typo in the code-side list would silently make the lens empty."""
        panel = trait_panel.load_panel()
        ids = {t["id"] for t in panel.traits} | {m["id"] for m in panel.models}
        self.assertTrue(discovery._LIFESTYLE_PANEL_IDS <= ids,
                        discovery._LIFESTYLE_PANEL_IDS - ids)


class AcmgLoadFailureTests(unittest.TestCase):
    """A broken `acmg_sf.json` must fail the CALL. `_sensitivity` is called inside every
    source, so a per-source `except GenoscopeError` would turn it into five "source
    unavailable" notes and a cheerful, empty, light-looking deck."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.paths = build_world(os.path.join(self.tmp, "w"), prs=_PRS_MINI)
        self._path, self._cache = clinical.ACMG_PATH, discovery._ACMG_GENES_CACHE
        self.addCleanup(self._restore)

    def _restore(self):
        clinical.ACMG_PATH = self._path
        discovery._ACMG_GENES_CACHE = self._cache

    def _break(self, kind):
        p = os.path.join(self.tmp, "acmg.json")
        if kind == "garbage":
            with open(p, "w", encoding="utf-8") as fh:
                fh.write("{not json")
        clinical.ACMG_PATH = p
        discovery._ACMG_GENES_CACHE = None

    def test_every_lens_errors_rather_than_guessing_not_serious(self):
        for kind in ("missing", "garbage"):
            for lens in ("highlights", "actionable", "good_news"):
                self._break(kind)
                with use(self.paths):
                    res = tool_result("discover", {"lens": lens, "min_evidence": "D"})
                self.assertTrue(res.get("error"), (kind, lens, res))
                self.assertIn("ACMG", res["message"])

    def test_a_working_list_is_cached_by_path_and_mtime(self):
        discovery._ACMG_GENES_CACHE = None
        first = discovery._acmg_genes()
        self.assertIs(discovery._acmg_genes(), first)


# ─── 2. evidence.basis prefixes (spec §3) ────────────────────────────────────
class BasisPrefixTests(unittest.TestCase):
    LENSES = ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
              "highlights", "actionable")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_PRS_FULL)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_exactly_three_prefixes_exist(self):
        self.assertEqual(discovery._BASIS_PREFIXES,
                         ("claim-level: ", "paper-type proxy: ", "score-level: "))

    def test_every_insight_of_every_lens_carries_one_prefix(self):
        """D5 puts the evidence LEVEL in the first word of `basis` instead of a new field.
        That only works if it is there on every insight, from every source."""
        seen = set()
        with use(self.paths):
            for lens in self.LENSES:
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertIsInstance(out, DiscoverOut, lens)
                for i in out.insights:
                    hits = [p for p in discovery._BASIS_PREFIXES
                            if i.evidence.basis.startswith(p)]
                    self.assertEqual(len(hits), 1, (lens, i.id, i.evidence.basis))
                    seen.add((i.source, hits[0]))
        self.assertEqual(dict(seen), {"snpedia": "paper-type proxy: ",
                                      "curated_panel": "claim-level: ",
                                      "pgs_catalog": "score-level: "})

    def test_the_degraded_snpedia_path_also_carries_the_prefix(self):
        """When the citation tables are absent the grade is null and `basis` is built by
        another code path; without the prefix there the closed set above would be false."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        with use(build_world(os.path.join(d, "w"), citation_tables=False)):
            out = run(discover(lens="good_news", limit=25))
            self.assertTrue(out.insights)
            for i in out.insights:
                self.assertIsNone(i.evidence.grade)
                self.assertTrue(i.evidence.basis.startswith("paper-type proxy: "), i.id)

    def test_gwas_statement_basis_is_claim_level(self):
        s = discovery._gwas_basis("type 2 diabetes mellitus", 7, "7E-45", "2026-12-08")
        self.assertTrue(s.startswith("claim-level: GWAS Catalog (release 2026-12-08)"))
        self.assertIn("in 7 distinct publications (best p 7E-45)", s)
        # the two disclaimers that keep the statement from being read as the SNPedia
        # claim's grade, or as a statement about the person's own allele
        self.assertIn("not the SNPedia summary above", s)
        self.assertIn("the reported allele and direction are not used", s)


# ─── 3. GWAS statements on SNPedia insights (spec §1.3, §9; D2, D15) ─────────
_T2D = ("rs101", "MONDO_0005148", "type 2 diabetes mellitus", 7, 44.15, "7E-45")
_BMI = ("rs101", "EFO_0004340", "body mass index", 4, 20.0, "1E-20")
_HEIGHT = ("rs101", "EFO_0004339", "body height", 3, 12.0, "1E-12")
_FOURTH = ("rs101", "EFO_0000001", "a fourth trait", 2, 8.0, "1E-8")
_CARCINOMA = ("rs107", "EFO_0004193", "basal cell carcinoma", 5, 30.0, "1E-30")


class GwasStatementTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, **kw):
        return build_world(os.path.join(self.tmp, name), **kw)

    def insight(self, out, rsid):
        return next(i for i in out.insights if i.id == rsid)

    def test_statements_are_attached_with_grade_b_and_the_release(self):
        with use(self.world("a", gwas=[_T2D, _BMI])):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        i = self.insight(out, "rs101")
        self.assertEqual([(a.trait, a.publications, a.best_p, a.grade, a.release)
                          for a in i.evidence.associations],
                         [("type 2 diabetes mellitus", 7, "7E-45", "B", "2026-12-08"),
                          ("body mass index", 4, "1E-20", "B", "2026-12-08")])

    def test_never_grade_a_from_gwas(self):
        """D2: a replicated GWAS association is a separate statement at grade B, always.
        No count of publications promotes it, and it never changes the insight's grade."""
        with use(self.world("b", gwas=[_T2D])):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual({a.grade for a in self.insight(out, "rs101")
                          .evidence.associations}, {"B"})

    def test_at_most_three_ordered_by_publications_then_p_then_trait(self):
        with use(self.world("c", gwas=[_FOURTH, _HEIGHT, _T2D, _BMI])):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual([a.trait for a in self.insight(out, "rs101").evidence.associations],
                         ["type 2 diabetes mellitus", "body mass index", "body height"])

    def test_the_snpedia_grade_basis_why_and_order_are_identical_with_and_without(self):
        """D2's whole point: the statement sits BESIDE the SNPedia claim and changes
        nothing about it. Without this, attaching GWAS data could silently re-rank or
        re-word every SNPedia insight."""
        def fields(out):
            return [(i.id, i.evidence.grade, i.evidence.basis, i.why, i.title)
                    for i in out.insights]
        with use(self.world("d1")):
            without = run(discover(lens="good_news", min_evidence="D", limit=25))
        with use(self.world("d2", gwas=[_T2D, _BMI, _HEIGHT, _FOURTH])):
            with_mirror = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual(fields(without), fields(with_mirror))
        self.assertTrue(self.insight(with_mirror, "rs101").evidence.associations)
        self.assertEqual(self.insight(without, "rs101").evidence.associations, [])

    def test_genosets_and_panel_items_get_no_statements(self):
        """Only a single-rsID genotype insight can honestly carry one: a genoset is a
        combination of variants, and the panel's grade is curated (research §3 shows most
        panel traits have no replicated GWAS pair at all)."""
        gs = [("gs1", "EFO_1", "a trait", 2, 9.0, "1E-9")]
        with use(self.world("e", gwas=[_T2D, *gs])):
            good = run(discover(lens="good_news", min_evidence="D", limit=25))
            fun = run(discover(lens="fun", min_evidence="D", limit=25))
        self.assertEqual(self.insight(good, "gs1").evidence.associations, [])
        for i in fun.insights:
            self.assertEqual(i.evidence.associations, [], i.id)

    def test_a_merged_rsid_is_found_through_the_alias_table(self):
        """10,694 catalog rows report an rsID dbSNP has merged (research §2); without the
        alias the person's variant would look unreplicated."""
        with use(self.world("f", gwas=[("rsNEW", "EFO_1", "a trait", 3, 9.0, "1E-9")],
                            gwas_kwargs={"aliases": [("rs101", "rsNEW")]})):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual([a.trait for a in self.insight(out, "rs101").evidence
                          .associations], ["a trait"])

    def test_a_direct_hit_wins_over_an_alias(self):
        with use(self.world("g", gwas=[_T2D, ("rsOTHER", "EFO_9", "wrong", 9, 50.0, "1E-50")],
                            gwas_kwargs={"aliases": [("rs101", "rsOTHER")]})):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual([a.trait for a in self.insight(out, "rs101").evidence
                          .associations], ["type 2 diabetes mellitus"])

    def test_an_absent_mirror_degrades_with_a_note_naming_the_real_path(self):
        """D30: the note names the path that was actually looked at. It used to say
        `data/gwas.db` whatever $GWAS_DB pointed at, which sends the reader to a file the
        server never consulted."""
        paths = self.world("h")
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
            note = discovery._gwas_absent_note()
        self.assertIsInstance(out, DiscoverOut)
        self.assertIn(note, out.notes)
        self.assertIn(paths["gwas"], note)
        self.assertNotIn(os.path.join("data", "gwas.db"), note)

    def test_an_unreadable_mirror_degrades_with_the_exception_class(self):
        paths = self.world("i")
        with open(paths["gwas"], "w", encoding="utf-8") as fh:
            fh.write("this is not a database")
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut)
        self.assertTrue(any(n.startswith("GWAS Catalog mirror unreadable (")
                            for n in out.notes), out.notes)

    def test_a_mirror_without_the_release_key_is_unreadable_not_undated(self):
        """The release date is printed inside every statement's `basis`; a mirror that
        cannot say which release it is must produce no statements at all."""
        paths = self.world("j", gwas=[_T2D], gwas_kwargs={"meta": False})
        with use(paths):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual(self.insight(out, "rs101").evidence.associations, [])
        self.assertIn("GWAS Catalog mirror unreadable (KeyError); SNPedia insights carry "
                      "no GWAS statement", out.notes)

    def test_no_note_when_the_page_has_no_snpedia_genotype(self):
        """The note explains a missing field; a lens that never has that field must not
        print it (spec §1.3)."""
        with use(self.world("k", prs=_PRS_MINI)):
            for lens in ("fun", "polygenic_extremes"):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertNotIn(discovery._gwas_absent_note(), out.notes, lens)

    def test_a_keyword_gwas_trait_makes_a_snpedia_insight_serious(self):
        """D15, and the reason `sensitivity` is documented as mirror-dependent: rs107's
        SNPedia blurb is "no depth info", but the catalog reports it for a carcinoma."""
        with use(self.world("l")):
            without = run(discover(lens="good_news", min_evidence="D", limit=25))
        with use(self.world("m", gwas=[_CARCINOMA])):
            with_mirror = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertEqual(self.insight(without, "rs107").sensitivity, "health")
        self.assertEqual(self.insight(with_mirror, "rs107").sensitivity, "serious")

    def test_lookup_of_an_empty_rsid_set_touches_nothing(self):
        self.assertEqual(discovery._gwas_for_rsids([]), ({}, None))
        self.assertEqual(discovery._gwas_for_rsids([None, ""]), ({}, None))


# ─── 4. pharmacogenomics as a source (spec §5; D14, D17) ─────────────────────
def pdrug(drug, level, phenos=None, scores=None):
    return pgx.PgxDrug(drug=drug, level=level, applies_to_phenotypes=phenos,
                       applies_to_scores=scores)


def pgene(gene, phenotype, drugs=(), *, candidates=None, confidence="high",
          caveats=(), kind="diplotype", fallback=None, ambiguity=None):
    """A `PgxGene` in the shape the real worker emits. `candidates=None` means "one
    candidate phenotype, the reported one"; pass a list for the ambiguous cases."""
    names = [phenotype] if candidates is None else candidates
    cands = [pgx.PgxPhenotypeCandidate(phenotype=p, diplotypes=[], diplotypes_total=0)
             for p in names if p is not None] if (phenotype or candidates) else []
    return pgx.PgxGene(gene=gene, kind=kind, phenotype=phenotype,
                       sites_measured=1, sites_total=1, sites_supplied_reference=0,
                       phenotype_candidates=cands, ambiguity=ambiguity,
                       drugs=list(drugs), confidence=confidence, caveats=list(caveats),
                       fallback=fallback)


def pgx_out(*genes):
    return pgx.PgxOut(genes=list(genes), not_callable=[], bundle=pgx.PgxBundleInfo(),
                      genome=pgx.PgxGenomeInfo(looks_like_wgs=True, coverage_track=False,
                                               reference_assumption="none"))


@contextmanager
def pgx_genes(*genes):
    """Feed `_discover_pgx` a fixed `PgxOut`; the real bundle still supplies the
    normal-phenotype comparator, so the inclusion rules are tested against shipped data."""
    with mock.patch.object(pgx, "_pharmacogenomics", return_value=pgx_out(*genes)):
        yield


class PgxSourceTests(unittest.TestCase):
    """The inclusion matrix of spec §5. Every rule here exists to stop the deck turning a
    normal, ambiguous or unresolvable pharmacogenomic result into an insight that reads
    like an instruction."""

    def one(self, *genes, min_evidence="B"):
        with pgx_genes(*genes):
            return discovery._discover_pgx(min_evidence)

    def only(self, *genes, **kw):
        r = self.one(*genes, **kw)
        self.assertEqual(len(r.insights), 1, [i.id for i in r.insights])
        return r.insights[0]

    def none(self, *genes, **kw):
        self.assertEqual(self.one(*genes, **kw).insights, [])

    # --- rule 1: the phenotype must be determined ---
    def test_a_determined_non_normal_phenotype_with_an_a_pair_is_an_insight(self):
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]))
        self.assertEqual((i.id, i.kind, i.source, i.gene), ("CYP2C19", "pharmacogene",
                                                            "cpic", "CYP2C19"))
        self.assertEqual(i.title, "CYP2C19: Poor Metabolizer")
        self.assertEqual(i.evidence.grade, "A")
        self.assertEqual(i.evidence.basis,
                         "claim-level: CPIC guidance for 1 gene-drug pair(s) (1 at "
                         "level A); grades the guideline, not this genotype call")

    def test_several_candidate_phenotypes_produce_no_insight(self):
        """The pharmacogenomics tool's own conventional call reports one phenotype while
        keeping other candidates. The deck must not flatten that into a bare sentence."""
        self.none(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")],
                        candidates=["Poor Metabolizer", "Intermediate Metabolizer"],
                        ambiguity="two candidates"))

    def test_one_phenotype_from_several_diplotypes_does_produce_an_insight(self):
        """`ambiguity` is NOT the test: it is also set when several diplotypes fit but all
        give the same phenotype, which is determined."""
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")],
                            ambiguity="3 diplotypes fit; they all give Poor Metabolizer"))
        self.assertEqual(i.title, "CYP2C19: Poor Metabolizer")

    def test_a_withheld_phenotype_produces_no_insight(self):
        self.none(pgene("CYP2C19", None, [pdrug("clopidogrel", "A")]))

    def test_the_slco1b1_single_site_fallback_produces_no_insight(self):
        """`fallback` reports a genotype with no CPIC phenotype; D14 forbids an insight
        whose sentence cannot name a phenotype, drugs listed or not."""
        self.none(pgene("SLCO1B1", None, [pdrug("simvastatin", "A")],
                        fallback=pgx.PgxFallback(site="rs4149056", genotype="T/C",
                                                 function_pair="normal / decreased")))

    # --- rule 2: non-normal, not indeterminate, comparator must exist ---
    def test_the_normal_phenotype_produces_no_insight(self):
        for gene, normal in (("CYP2C19", "Normal Metabolizer"),
                             ("SLCO1B1", "Normal Function"),
                             ("DPYD", "Normal Metabolizer"),
                             ("ABCG2", "Normal Function")):
            self.assertEqual(pgx._normal_phenotype(pgx.load_bundle().genes[gene]), normal)
            self.none(pgene(gene, normal, [pdrug("a drug", "A")]))

    def test_indeterminate_produces_no_insight(self):
        """`Indeterminate` is what the bundle says when the function pair has no CPIC
        phenotype; it is not a result to raise with a prescriber."""
        self.none(pgene("CYP2C9", "Indeterminate", [pdrug("warfarin", "A")]))

    def test_vkorc1_and_cyp4f2_never_produce_an_insight(self):
        """D17, with the reason: the shipped bundle gives them no phenotypes at all, so
        the real worker always reports `phenotype=None` for them."""
        b = pgx.load_bundle()
        for gene in ("VKORC1", "CYP4F2"):
            self.assertEqual(b.genes[gene].phenotypes, {})
            self.assertIsNone(pgx._normal_phenotype(b.genes[gene]))
            self.none(pgene(gene, None, [pdrug("warfarin", "A")], kind="single_variant"))

    def test_a_determined_phenotype_with_no_comparator_produces_no_insight(self):
        """"Differs from None" must never turn a result into an insight: without a normal
        phenotype to compare against, the deck cannot tell normal from notable."""
        self.assertIsNone(pgx._normal_phenotype(pgx.load_bundle().genes["VKORC1"]))
        self.none(pgene("VKORC1", "Some Phenotype", [pdrug("warfarin", "A")],
                        kind="single_variant"))

    def test_a_gene_missing_from_the_bundle_is_skipped_without_a_keyerror(self):
        """`load_bundle` moves malformed genes to `bundle.dropped`, and `PgxOut` can carry
        a gene that is not in `bundle.genes`."""
        self.none(pgene("NOT_A_GENE", "Poor Metabolizer", [pdrug("x", "A")]))

    # --- rule 3: a qualifying CPIC pair ---
    def test_only_c_and_d_pairs_produce_no_insight(self):
        self.none(pgene("CYP2C19", "Poor Metabolizer",
                        [pdrug("x", "C"), pdrug("y", "C/D"), pdrug("z", "D"),
                         pdrug("w", "B/C")]))

    def test_a_pair_whose_phenotype_list_excludes_this_phenotype_does_not_qualify(self):
        self.none(pgene("CYP2C19", "Poor Metabolizer",
                        [pdrug("clopidogrel", "A", phenos=["Intermediate Metabolizer"])]))
        i = self.only(pgene("CYP2C19", "Poor Metabolizer",
                            [pdrug("clopidogrel", "A", phenos=["Poor Metabolizer"]),
                             pdrug("other", "A", phenos=["Ultrarapid Metabolizer"])]))
        self.assertIn("clopidogrel", i.why)
        self.assertNotIn("other", i.why)

    def test_applies_to_scores_is_ignored(self):
        """DPYD is scored on activity, so `_assign_drugs` fills `applies_to_scores`
        instead. Treating that like a phenotype list would silently drop every DPYD pair."""
        i = self.only(pgene("DPYD", "Intermediate Metabolizer",
                            [pdrug("fluorouracil", "A", scores=["1.0"])]))
        self.assertIn("fluorouracil", i.why)

    def test_abcg2_single_variant_gene_can_produce_an_insight(self):
        i = self.only(pgene("ABCG2", "Decreased Function", [pdrug("rosuvastatin", "A")],
                            kind="single_variant"))
        self.assertEqual(i.title, "ABCG2: Decreased Function")

    # --- grade, ranking, filtering ---
    def test_level_a_gives_grade_a_and_a_slash_b_or_b_give_grade_b(self):
        for level, grade in (("A", "A"), ("A/B", "B"), ("B", "B")):
            i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("d", level)]))
            self.assertEqual((i.evidence.grade, f"at {level} for d" in i.why),
                             (grade, True), level)

    def test_the_best_level_wins_and_the_pair_count_is_the_qualifying_one(self):
        i = self.only(pgene("CYP2C19", "Poor Metabolizer",
                            [pdrug("b1", "B"), pdrug("a1", "A"), pdrug("c1", "C")]))
        self.assertEqual(i.evidence.grade, "A")
        self.assertIn("CPIC guidance for 2 gene-drug pair(s) (1 at level A, 1 at "
                      "level B)", i.evidence.basis)

    def test_the_drug_list_is_alphabetical_and_capped_at_five(self):
        drugs = [pdrug(n, "A") for n in ("g", "f", "e", "d", "c", "b", "a")]
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", drugs))
        self.assertTrue(i.why.endswith("at A for a, b, c, d, e and 2 more"))

    def test_ranking_is_grade_then_gene_and_min_evidence_withholds(self):
        genes = [pgene("TPMT", "Poor Metabolizer", [pdrug("x", "B")]),
                 pgene("NUDT15", "Poor Metabolizer", [pdrug("x", "A")]),
                 pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")])]
        r = self.one(*genes, min_evidence="D")
        self.assertEqual([i.id for i in r.insights], ["CYP2C19", "NUDT15", "TPMT"])
        self.assertEqual((r.total_matches, r.withheld_below_evidence), (3, 0))
        r = self.one(*genes, min_evidence="A")
        self.assertEqual([i.id for i in r.insights], ["CYP2C19", "NUDT15"])
        self.assertEqual((r.total_matches, r.withheld_below_evidence), (2, 1))

    def test_caveats_carry_the_call_confidence_and_the_genes_own_caveats(self):
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")],
                            confidence="moderate", caveats=["a bundle caveat"]))
        self.assertEqual(i.caveats, ["call_confidence:moderate", "a bundle caveat"])

    def test_a_bundle_error_propagates_rather_than_producing_a_partial_insight(self):
        with mock.patch.object(pgx, "_pharmacogenomics",
                               side_effect=pgx.PgxBundleUnavailable("bundle broken")):
            with self.assertRaises(GenoscopeError):
                discovery._discover_pgx("B")

    # --- D14 wording (spec §5 tests (a)-(e)) ---
    @staticmethod
    def _strip(text, *values):
        for v in values:
            text = text.replace(v, "")
        return text

    def test_a_the_template_text_names_no_medicine_change(self):
        for s in (discovery._PGX_TITLE, discovery._PGX_WHY):
            bare = self._strip(s, *discovery._PGX_PLACEHOLDERS)
            self.assertEqual(discovery._PGX_FORBIDDEN_RE.findall(bare), [], s)

    def test_b_a_decreased_function_phenotype_passes_once_its_value_is_removed(self):
        """Phenotype names are DATA: the bundle ships `Decreased Function`. A whole-text
        substring check on `decreas` would fail this insight, so the check removes the
        substituted values first -- and the title still shows the phenotype, so the
        removal hides nothing."""
        i = self.only(pgene("ABCG2", "Decreased Function", [pdrug("rosuvastatin", "A")],
                            kind="single_variant"))
        self.assertIn("Decreased Function", i.title)
        self.assertTrue(discovery._PGX_FORBIDDEN_RE.search(i.title))   # before stripping
        for text in (i.title, i.why):
            bare = self._strip(text, "Decreased Function", "ABCG2", "rosuvastatin", "A")
            self.assertEqual(discovery._PGX_FORBIDDEN_RE.findall(bare), [], text)

    def test_c_negative_control_the_check_can_fail(self):
        bad = discovery._PGX_WHY + " and increase the dose"
        bare = self._strip(bad, *discovery._PGX_PLACEHOLDERS)
        self.assertEqual(discovery._PGX_FORBIDDEN_RE.findall(bare), ["increase", "dose"])

    def test_d_why_says_what_cpic_has_and_refers_nobody_anywhere(self):
        """Why: original-feel O10 (owner). `why` states the fact (the phenotype, and that
        CPIC has prescribing guidance at a level for a drug) and no longer tells the
        person to raise it with a prescriber or pharmacist."""
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]))
        self.assertEqual(i.why, "Poor Metabolizer for CYP2C19; CPIC has prescribing "
                                "guidance at A for clopidogrel")
        for gone in ("prescriber", "pharmacist", "raise it"):
            self.assertNotIn(gone, i.why)

    def test_e_the_caveats_describe_the_call_and_carry_no_disclaimer(self):
        """Why: O10. A caveat is a statement about data quality (how confident the call
        is); "this is not a prescribing instruction" was a disclaimer and is gone."""
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]))
        self.assertTrue(i.caveats[0].startswith("call_confidence:"))
        self.assertFalse([c for c in i.caveats if "prescribing instruction" in c])

    def test_the_fields_a_pharmacogene_insight_leaves_null(self):
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]))
        self.assertEqual((i.call, i.rarity, i.direction, i.magnitude, i.genotype),
                         (None, None, None, None, None))
        self.assertEqual((i.actionability, i.sensitivity),
                         ("prescribing", "health"))
        self.assertEqual(i.next, ['pharmacogenomics(gene="CYP2C19")'])
        self.assertEqual(i.evidence.associations, [])

    def test_an_acmg_gene_makes_a_pharmacogene_insight_serious(self):
        with mock.patch.object(discovery, "_SERIOUS_GENES", frozenset({"CYP2C19"})):
            i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")]))
        self.assertEqual(i.sensitivity, "serious")

    def test_the_next_string_resolves_through_call_tool(self):
        """A drill-down the model cannot call is worse than none."""
        i = self.only(pgene("CYP2C19", "Poor Metabolizer", [pdrug("clopidogrel", "A")]))
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, True)
        with use(build_world(os.path.join(d, "w"))):
            name, res = resolve_next(i.next[0])
        self.assertEqual(name, "pharmacogenomics")
        self.assertIsInstance(res, dict)
        self.assertIn("error" if res.get("error") else "genes", res)


# ─── 5. the `highlights` deck (spec §6; D8, D9, D13) ─────────────────────────
def stub_insight(id_, source="snpedia", *, grade="B", sensitivity="health",
                 actionability="none", kind="genotype"):
    return Insight(id=id_, kind=kind, source=source, title=f"t {id_}", why="w",
                   evidence=Evidence(grade=grade, basis="claim-level: x", pmids=[]),
                   actionability=actionability, sensitivity=sensitivity)


def stub_result(insights, *, total=None, withheld=0, notes=(), shortfall=(),
                unavailable=None, gwas_note=None):
    return discovery._LensResult(list(insights), total if total is not None else
                             len(insights), withheld, list(notes) + list(shortfall),
                             shortfall_notes=list(shortfall), unavailable=unavailable,
                             gwas_note=gwas_note)


@contextmanager
def stub_sources(**by_name):
    """Replace the four source functions with fixed `_LensResult`s, so the deck's own
    interleaving, counting and note rules are tested without any fixture noise."""
    def fake_run(name, min_evidence, pop, has_pf, gate_pop, only_ids):
        r = by_name.get(name)
        if isinstance(r, Exception):
            raise r
        return r if r is not None else stub_result([])
    with mock.patch.object(discovery, "_deck_run", fake_run):
        yield


class DeckShapeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_PRS_FULL)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_default_call_is_the_highlights_lens(self):
        """D13. The default is what an assistant that passes no lens gets, so it is pinned
        against the explicit call rather than just against the string."""
        with use(self.paths):
            default = run(discover())
            explicit = run(discover(lens="highlights", limit=8))
        self.assertEqual(default.lens, "highlights")
        # `more_results` echoes the call it was given, so it is the one field that
        # differs: each names its own next page, at the same offset.
        self.assertIn("Next page: discover(offset=8, continuation=", default.more_results)
        self.assertIn("Next page: discover(limit=8, offset=8, continuation=", explicit.more_results)
        default.more_results = explicit.more_results = None
        self.assertEqual(default.model_dump_json(), explicit.model_dump_json())

    def test_default_limit_is_eight_for_highlights_and_five_elsewhere(self):
        """D8: the deck is a short read, and 8 lets each of the five sources appear."""
        with use(self.paths):
            self.assertEqual(len(run(discover()).insights), 8)
            for lens in ("surprising", "good_news", "actionable", "fun",
                         "polygenic_extremes"):
                out = run(discover(lens=lens, min_evidence="D"))
                self.assertLessEqual(len(out.insights), 5, lens)
                self.assertEqual(len(out.insights), min(5, out.total_matches), lens)

    def test_explicit_limit_is_clamped_to_one_and_twentyfive(self):
        with use(self.paths):
            self.assertEqual(len(run(discover(limit=0)).insights), 1)
            self.assertLessEqual(len(run(discover(limit=99, min_evidence="D")).insights),
                                 25)

    def test_the_two_new_lenses_are_valid_values_and_listed_on_error(self):
        with use(self.paths):
            res = tool_result("discover", {"lens": "nope"})
        self.assertTrue(res["error"])
        for lens in ("highlights", "actionable"):
            self.assertIn(lens, res["message"])

    def test_the_tool_takes_no_include_clinical_parameter(self):
        """D3: there is no parameter that could ever let ClinVar content into the deck,
        so no caller and no future edit can turn one on."""
        schema = {t.name: t for t in run(mcp.list_tools())}["discover"].inputSchema
        self.assertEqual(set(schema["properties"]),
                         {"lens", "min_evidence", "population", "limit", "offset", "continuation"})


class RoundRobinTests(unittest.TestCase):
    """The deck order is a fixed rotation over sources, never a cross-source score: the
    five sources' numbers (rarity, magnitude, percentile, CPIC level) are not comparable,
    so interleaving is the only honest order."""

    def test_one_item_per_source_per_round_in_the_fixed_order(self):
        lists = [[stub_insight(f"f{i}") for i in range(3)],
                 [stub_insight(f"s{i}") for i in range(2)],
                 [stub_insight("p0")]]
        self.assertEqual([i.id for i in discovery_ranking.round_robin(lists)],
                         ["f0", "s0", "p0", "f1", "s1", "f2"])

    def test_a_duplicate_id_costs_the_deck_no_slot(self):
        """The same rsID is often both `surprising` and `good_news`. The second source
        advances WITHIN the round rather than sitting the round out, so the duplicate
        costs the deck no slot: source 2 contributes `c` in round 1, not in round 2."""
        lists = [[stub_insight("a"), stub_insight("b")],
                 [stub_insight("a"), stub_insight("c")]]
        self.assertEqual([i.id for i in discovery_ranking.round_robin(lists)], ["a", "c", "b"])

    def test_the_first_source_to_offer_an_id_keeps_it(self):
        lists = [[stub_insight("x", "fun")], [stub_insight("x", "snpedia")]]
        out = discovery_ranking.round_robin(lists)
        self.assertEqual([(i.id, i.source) for i in out], [("x", "fun")])


class DeckNoteTests(unittest.TestCase):
    """Stubbed sources: every note rule of §6 step 8, in isolation."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_PRS_MINI)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def deck(self, lens="highlights", **kw):
        with use(self.paths):
            out = run(discover(lens=lens, **kw))
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def test_a_sources_own_shortfall_notes_are_dropped_and_replaced(self):
        """A source computes its withheld count against its own 25-item list; repeating
        that inside a deck of 8 would state a number the page does not support."""
        src = stub_result([stub_insight("a")], withheld=4,
                          shortfall=["4 more candidate(s) graded below B were withheld; "
                                     "pass min_evidence='C' to include them",
                                     "no candidates for lens 'surprising'"])
        with stub_sources(surprising=src):
            out = self.deck(min_evidence="B")     # the default is the floor since 2026-12-13
        self.assertNotIn("no candidates for lens 'surprising'", out.notes)
        self.assertEqual([n for n in out.notes if "withheld" in n],
                         ["4 more candidate(s) graded below B were withheld; pass "
                          "min_evidence='C' to include them"])
        self.assertEqual(out.withheld_below_evidence, 4)

    def test_classification_is_structural_not_textual(self):
        """A degrade note is kept even when its wording looks exactly like a shortfall
        note. A substring match on "were withheld" would silently drop it, and that note
        is the only place the person is told a source degraded."""
        looks_like = ("1 score(s) flagged homref_sensitive were withheld; pass "
                      "min_evidence='C' to include them; no candidates for lens 'x'")
        src = stub_result([stub_insight("a")], notes=[looks_like])
        with stub_sources(polygenic_extremes=src):
            out = self.deck()
        self.assertIn(looks_like, out.notes)

    def test_the_deck_withheld_note_wording(self):
        src = stub_result([], withheld=3, shortfall=["ignored"])
        with stub_sources(fun=src):
            self.assertIn("3 more candidate(s) graded below B were withheld; pass "
                          "min_evidence='C' to include them",
                          self.deck(min_evidence="B").notes)

    def test_the_deck_withheld_note_at_the_floor_offers_no_bar_to_pass(self):
        """At 'D' -- the default since 2026-12-13 -- nothing lies below the bar, so no real
        source can report a withheld item (see the real-source test below). Should one ever
        do so, the note gives the count alone: "pass min_evidence='D'" would be advice to
        pass the bar already in force, and a stale next-lower-grade lookup would raise a
        KeyError instead."""
        src = stub_result([], withheld=3, shortfall=["ignored"])
        with stub_sources(fun=src):
            notes = self.deck().notes
        self.assertIn("3 more candidate(s) were withheld", notes)
        self.assertFalse(any("min_evidence=" in n and "withheld" in n for n in notes))

    def test_no_withheld_note_at_grade_d_because_nothing_lies_below_it(self):
        """Run against the REAL sources, not a stub: the claim is that no source can
        report a withheld item at 'D' (grades are A-D and a null grade is never
        filtered), which is why the note's "next lower grade" has no 'D' entry."""
        out = self.deck(min_evidence="D", limit=25)
        self.assertEqual(out.withheld_below_evidence, 0)
        self.assertEqual([n for n in out.notes if "were withheld" in n], [])
        self.assertNotIn("D", discovery._LOWER_GRADE)

    def test_a_raising_source_becomes_one_note_and_the_others_are_still_shown(self):
        with stub_sources(surprising=NotFound("snpedia gone", entity="snpedia"),
                          fun=stub_result([stub_insight("a", "fun")])):
            out = self.deck()
        self.assertEqual([i.id for i in out.insights], ["a"])
        self.assertIn("surprising source unavailable: snpedia gone", out.notes)

    def test_an_unusable_panel_gives_one_note_and_no_empty_deck_note(self):
        """`_discover_fun` reports an unusable panel in `unavailable` rather than raising;
        the deck must treat that the same as a raising source, or a broken panel would
        read as "there is nothing fun about your genome"."""
        for lens in ("highlights", "actionable"):
            with stub_sources(fun=stub_result([], unavailable="panel file is empty")):
                out = self.deck(lens)
            self.assertEqual([n for n in out.notes if "unavailable" in n],
                             ["fun source unavailable: panel file is empty"], lens)
            self.assertFalse([n for n in out.notes if "no candidates" in n], lens)

    def test_the_empty_deck_note_fires_only_when_nothing_at_all_happened(self):
        with stub_sources():
            self.assertIn("no candidates in any highlights source", self.deck().notes)
        # A source that found something below the bar is not an empty deck: it has
        # candidates, so "no candidates in any highlights source" would be false.
        # (A `serious` source used to reach this state too; since the hold-back went it
        # cannot — those items are on the page, so `total_matches` is non-zero.)
        with stub_sources(surprising=stub_result([], withheld=2)):
            out = self.deck()
        self.assertNotIn("no candidates in any highlights source", out.notes)

    def test_an_out_of_range_offset_gives_an_empty_page_and_no_extra_note(self):
        """Paging past the end is not a shortfall: saying "no candidates" there would be
        false, and the person already knows the total."""
        src = stub_result([stub_insight(f"a{i}") for i in range(3)])
        with stub_sources(surprising=src):
            with use(self.paths):
                out = run(discovery.discover(offset=50))
        self.assertEqual((out.insights, out.total_matches), ([], 3))
        self.assertNotIn("no candidates in any highlights source", out.notes)
        self.assertFalse([n for n in out.notes if "withheld" in n])

    def test_the_truncation_note_and_counts_over_the_top_twentyfive(self):
        src = stub_result([stub_insight(f"a{i}") for i in range(25)], total=400)
        with stub_sources(surprising=src):
            out = self.deck(limit=25)
        self.assertEqual(out.total_matches, 25)
        self.assertIn("surprising: more than 25 eligible items; the deck covers the top "
                      "25 of each source", out.notes)

    def test_note_order_follows_step_eight(self):
        """The order is the reading order of the answer: what is missing, then what was
        cut, then how to see more. A reader who takes the notes in order must meet the
        causes before the consequences, so the order is pinned rather than incidental.
        Since D49 removed the `serious` hold-back the deck adds three notes of its
        own, not four, and `sensitivity` no longer changes the list at all -- which is
        why the source below is `serious` and the hold-back note is asserted ABSENT."""
        src = stub_result([stub_insight(f"a{i}", sensitivity="serious")
                           for i in range(26)], total=99, withheld=2,
                          notes=["a degrade note"], gwas_note=discovery._gwas_absent_note())
        with stub_sources(surprising=src,
                          fun=NotFound("panel gone", entity="panel")):
            out = self.deck(limit=25)
        order = ["fun source unavailable: panel gone", "a degrade note",
                 discovery._gwas_absent_note(), discovery._pgx_gap_note()]
        idx = [out.notes.index(n) for n in order]
        self.assertEqual(idx, sorted(idx), out.notes)
        rest = out.notes[idx[-1] + 1:]
        self.assertEqual(len(rest), 2, rest)
        self.assertIn("more than 25 eligible items", rest[0])
        self.assertIn("were withheld", rest[1])
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)

    def test_the_gwas_note_appears_once_though_two_sources_look_it_up(self):
        note = discovery._gwas_absent_note()
        with stub_sources(surprising=stub_result([stub_insight("a")], gwas_note=note),
                          good_news=stub_result([stub_insight("b")], gwas_note=note)):
            out = self.deck()
        self.assertEqual([n for n in out.notes if n == note], [note])

    def test_the_pgx_gap_note_is_always_in_the_two_decks_and_never_elsewhere(self):
        """D17 requires the gap to be named, not a result: so it is unconditional, and it
        must say nothing about the person's own VKORC1 or CYP4F2."""
        for lens in ("highlights", "actionable"):
            with stub_sources(pharmacogenomics=NotFound("bundle gone", entity="pgx")):
                out = self.deck(lens)
            self.assertEqual([n for n in out.notes if n == discovery._pgx_gap_note()],
                             [discovery._pgx_gap_note()], lens)
            with stub_sources(pharmacogenomics=stub_result([])):
                self.assertIn(discovery._pgx_gap_note(), self.deck(lens).notes, lens)
        for lens in ("surprising", "good_news", "risks", "fun", "polygenic_extremes"):
            self.assertNotIn(discovery._pgx_gap_note(), self.deck(lens).notes, lens)
        self.assertNotRegex(discovery._pgx_gap_note(),
                            r"Metabolizer|Function|dose|your|you")


class SeriousItemsAreShownTests(unittest.TestCase):
    """D49 withdrew D9's hold-back. The default deck shows what its sources find,
    so a `serious` item arrives on the page carrying `sensitivity='serious'`, and no
    response anywhere counts, notes or points at a held-back item. `sensitivity` is a
    label for the caller to read, not a filter the server applies."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def deck(self, **sources):
        with stub_sources(**sources), use(self.paths):
            out = run(discover())
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def test_serious_items_are_shown_with_their_sensitivity(self):
        """The withdrawn rule, inverted: these three used to come back as one insight
        and a note counting the other two. All three are now on the page, each labelled,
        and `total_matches` counts all three."""
        out = self.deck(surprising=stub_result(
            [stub_insight("a", sensitivity="serious"),
             stub_insight("b", sensitivity="serious"), stub_insight("c")]))
        self.assertEqual([i.id for i in out.insights], ["a", "b", "c"])
        self.assertEqual([i.sensitivity for i in out.insights],
                         ["serious", "serious", "health"])
        self.assertEqual(out.total_matches, 3)

    def test_no_note_and_no_pointer_mention_a_held_back_item(self):
        """What a response may no longer contain. Asserted on a deck whose EVERY item is
        `serious` across two different sources -- the state that produced the count, the
        note and the `discover(lens='risks')` pointer -- so a reintroduced hold-back
        fails here rather than passing on a fixture that never triggers it."""
        out = self.deck(
            fun=stub_result([stub_insight("t1", "curated_panel", sensitivity="serious")]),
            surprising=stub_result([stub_insight("g1", sensitivity="serious")]))
        self.assertEqual(sorted(i.id for i in out.insights), ["g1", "t1"])
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)
        self.assertFalse([n for n in out.notes if "serious" in n], out.notes)
        self.assertEqual(out.next, [])

    def test_next_is_always_empty_on_the_default_deck(self):
        """`highlights` had exactly one page-level `next` entry and it existed to reach
        the held-back items; with nothing held back the deck offers nothing."""
        for sources in ({"surprising": stub_result([stub_insight("c")])},
                        {"surprising": stub_result(
                            [stub_insight("c", sensitivity="serious")])},
                        {}):
            out = self.deck(**sources)
            self.assertEqual(out.next, [], sources)


_RS671 = ("12", 112241766, "G", "A", "0/1")
_RS671_CARCINOMA = ("rs671", "EFO_0004193", "basal cell carcinoma", 5, 30.0, "1E-30")


@contextmanager
def twin_fixture():
    """Extend the fixture genome and SNPedia with rs671, which the SHIPPED panel also
    covers (`alcohol_flush_aldh2`), so one rsID reaches the deck from two sources."""
    rows = td._GENOME_ROWS + [("rs671", *_RS671[:4], _RS671[4], 40, 99)]
    attrs = td._ATTRS + [("rs671", "G", "A", 2.0, "Good", "a flush variant", "ALDH2")]
    cites = dict(td._CITES, rs671=["999"])
    freq = dict(td._EUR_FREQ, rs671={"A;G": 0.02})
    with mock.patch.object(td, "_GENOME_ROWS", rows), \
            mock.patch.object(td, "_ATTRS", attrs), \
            mock.patch.object(td, "_CITES", cites), \
            mock.patch.object(td, "_EUR_FREQ", freq):
        yield


class TwinIdTests(unittest.TestCase):
    """The same rsID can be a `light` curated trait AND a `serious` SNPedia finding. The
    deck shows it once -- the round-robin takes an id once and `fun` leads the source
    order -- and with the hold-back gone that choice is made by source order alone, not
    by dropping the heavier twin."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, **kw):
        with twin_fixture():
            return build_world(os.path.join(self.tmp, name), **kw)

    def test_the_panel_twin_is_the_one_on_the_page_and_appears_once(self):
        with use(self.world("a", gwas=[_RS671_CARCINOMA])):
            out = run(discover(limit=25))
        twin = [i for i in out.insights if i.id == "rs671"]
        self.assertEqual([(i.source, i.sensitivity) for i in twin],
                         [("curated_panel", "light")])
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)
        self.assertEqual(out.next, [])

    def test_without_the_panel_twin_the_serious_snpedia_item_is_shown(self):
        """The control for the test above, and the proof that the `light` label on the
        page is the twin rule and not a hidden serious item: drop `fun` from the deck
        sources and the SNPedia rs671 insight -- `serious` through its carcinoma GWAS
        trait -- is on the page, labelled, with no note and no pointer. Before D49 this
        returned no rs671 at all and a held-back note."""
        with use(self.world("b", gwas=[_RS671_CARCINOMA])):
            with mock.patch.object(discovery, "_ACTIONABLE_SOURCES", ("pharmacogenomics",)), \
                    mock.patch.object(discovery, "_HIGHLIGHT_SOURCES",
                                      ("surprising", "good_news")):
                out = run(discover(limit=25))
        shown = [i for i in out.insights if i.id == "rs671"]
        self.assertEqual([(i.source, i.sensitivity) for i in shown],
                         [("snpedia", "serious")], [i.id for i in out.insights])
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)
        self.assertEqual(out.next, [])


class DeckPagingTests(unittest.TestCase):
    def test_page_two_equals_items_nine_to_sixteen_of_the_full_list(self):
        """Paging slices the interleaved deck, so the order a caller sees across pages is
        the same order it would see in one long call."""
        src = stub_result([stub_insight(f"a{i}") for i in range(20)])
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        with use(build_world(os.path.join(tmp, "w"))):
            with stub_sources(surprising=src):
                full = run(discover(limit=25))
            with stub_sources(surprising=src):
                page1 = run(discover())
                page2 = run(discover(**next_args(page1)))
        self.assertEqual([i.id for i in page2.insights],
                         [i.id for i in full.insights[8:16]])

    def test_the_prs_source_runs_once_per_call(self):
        """Each source is evaluated once and then sliced; evaluating the PRS source per
        page (or twice per call) would re-score 50 models for nothing."""
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        calls = []
        real = discovery._discover_prs

        def counted(*a, **kw):
            calls.append(a)
            return real(*a, **kw)
        with use(build_world(os.path.join(tmp, "w"), prs=_PRS_FULL)):
            with mock.patch.object(discovery, "_discover_prs", counted):
                run(discover(limit=25))
        self.assertEqual(len(calls), 1, calls)


# ─── 6. the `actionable` lens (spec §7; D16) ─────────────────────────────────
_ADH1B = ("4", 100239319, "T", "C", "0/1")


@contextmanager
def adh1b_fixture():
    """A genome that determines `alcohol_flush_adh1b` (grade B) and nothing else on the
    lifestyle list: `alcohol_flush_aldh2` (grade A) and `lactase_persistence` (grade A)
    have no row and the fixture is not whole-genome, so they stay undetermined."""
    with mock.patch.object(td, "_GENOME_ROWS",
                           td._GENOME_ROWS + [("rs1229984", *_ADH1B[:4], _ADH1B[4],
                                               40, 99)]):
        yield


class ActionableTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, fixture=adh1b_fixture, **kw):
        with fixture():
            return build_world(os.path.join(self.tmp, name), **kw)

    def act(self, paths, **kw):
        with use(paths):
            out = run(discover(lens="actionable", **kw))
        self.assertIsInstance(out, DiscoverOut, out)
        return out

    def test_only_source_backed_actions_reach_the_lens(self):
        out = self.act(self.world("a"), min_evidence="D", limit=25)
        self.assertEqual([(i.id, i.source, i.actionability) for i in out.insights],
                         [("rs1229984", "curated_panel", "lifestyle")])

    def test_the_alcohol_flush_ids_are_lifestyle_through_their_rsid_insights(self):
        """The lifestyle list is keyed by panel id, but the insights are keyed by rsID;
        a mismatch would make the lens silently empty."""
        with twin_fixture(), adh1b_fixture():
            paths = build_world(os.path.join(self.tmp, "b"))
        out = self.act(paths, min_evidence="D", limit=25)
        self.assertEqual({i.id for i in out.insights}, {"rs671", "rs1229984"})
        self.assertEqual({i.actionability for i in out.insights}, {"lifestyle"})

    def test_min_evidence_a_withholds_the_b_grade_item_without_an_empty_note(self):
        """"Nothing qualifies at grade A" and "nothing qualifies at all" are different
        answers; only the first one tells the person to lower the bar."""
        out = self.act(self.world("c"), min_evidence="A")
        self.assertEqual(out.insights, [])
        self.assertEqual(out.withheld_below_evidence, 1)
        self.assertIn("1 more candidate(s) graded below A were withheld; pass "
                      "min_evidence='B' to include them", out.notes)
        self.assertFalse([n for n in out.notes if "no candidates" in n], out.notes)

    def test_with_nothing_at_all_the_no_candidates_note_appears(self):
        out = self.act(build_world(os.path.join(self.tmp, "d")), min_evidence="D")
        self.assertEqual((out.insights, out.withheld_below_evidence), ([], 0))
        self.assertIn("no candidates for lens 'actionable'", out.notes)

    def test_an_out_of_range_offset_emits_neither_note(self):
        with use(self.world("e")):
            out = run(discovery.discover(lens="actionable", min_evidence="D", offset=50))
        self.assertEqual((out.insights, out.total_matches), ([], 1))
        self.assertFalse([n for n in out.notes
                          if "no candidates" in n or "withheld" in n], out.notes)

    def test_counts_are_scoped_to_the_three_lifestyle_entries(self):
        """§7: the panel is cut to the lifestyle ids BEFORE grading, so the other 18
        entries are not counted as withheld for a lens that could never show them. The
        `fun` lens over the same fixture counts them all, which is the contrast."""
        paths = self.world("f")
        act = self.act(paths, min_evidence="A", limit=25)
        with use(paths):
            fun = run(discover(lens="fun", min_evidence="A", limit=25))
        self.assertEqual(act.withheld_below_evidence, 1)
        self.assertGreater(fun.withheld_below_evidence, 1)

    def test_next_is_the_same_fixed_call_even_when_empty(self):
        """D3: `discover` must not ask `clinvar.db` whether that tool would find
        anything, so the offer cannot be conditional on what it holds."""
        for paths, kw in ((self.world("g"), {"min_evidence": "D"}),
                          (build_world(os.path.join(self.tmp, "h")),
                           {"min_evidence": "A"})):
            out = self.act(paths, **kw)
            self.assertEqual(out.next, ["clinical_variants()"])

    def test_the_fixed_next_resolves_through_call_tool(self):
        paths = self.world("i")
        with use(paths):
            out = run(discover(lens="actionable", min_evidence="D"))
            name, res = resolve_next(out.next[0])
        self.assertEqual(name, "clinical_variants")
        self.assertIsInstance(res, dict)
        self.assertTrue(res.get("error"))          # no clinvar.db in this world
        self.assertEqual(res["error_type"], "not_found")

    def test_order_is_clinician_items_then_lifestyle_then_grade(self):
        """A pharmacogene item is the one a person can act on with someone else; the
        lifestyle items keep their panel order below it."""
        paths = self.world("j")
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "B")])):
            out = self.act(paths, min_evidence="D", limit=25)
        self.assertEqual([(i.id, i.actionability, i.evidence.grade)
                          for i in out.insights],
                         [("CYP2C19", "prescribing", "B"),
                          ("rs1229984", "lifestyle", "B")])

    def test_grade_breaks_ties_within_a_band(self):
        paths = self.world("k")
        with pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "B")]),
                       pgene("TPMT", "Poor Metabolizer", [pdrug("y", "A")])):
            out = self.act(paths, min_evidence="D", limit=25)
        self.assertEqual([i.id for i in out.insights][:2], ["TPMT", "CYP2C19"])

    def test_a_serious_item_is_shown_with_its_sensitivity(self):
        """D16: a caller that asks for actionable items by name has asked for exactly
        these. Hiding an item meant for a conversation with a clinician defeats the lens,
        so `sensitivity` is reported instead of used as a filter."""
        paths = self.world("l")
        with mock.patch.object(discovery, "_SERIOUS_GENES", frozenset({"CYP2C19"})), \
                pgx_genes(pgene("CYP2C19", "Poor Metabolizer", [pdrug("x", "A")])):
            out = self.act(paths, min_evidence="D", limit=25)
        self.assertEqual([(i.id, i.sensitivity) for i in out.insights][:1],
                         [("CYP2C19", "serious")])
        self.assertFalse([n for n in out.notes if "held back" in n], out.notes)

    def test_only_the_two_actionability_values_reach_the_lens(self):
        out = self.act(self.world("m"), min_evidence="D", limit=25)
        self.assertTrue(out.insights)
        for i in out.insights:
            self.assertIn(i.actionability, ("prescribing", "lifestyle"), i.id)


class UndeterminedModelTests(unittest.TestCase):
    """An undetermined panel entry has no result to show, but silence would read as "we
    looked and found nothing". The deck reports it through a note whose wording says where
    the list of them lives, instead of the `fun` lens's own wording."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_deck_wording_and_the_fun_lens_wording_differ(self):
        with use(self.paths):
            deck = run(discover(min_evidence="D", limit=25))
            act = run(discover(lens="actionable", min_evidence="D", limit=25))
            fun = run(discover(lens="fun", min_evidence="D", limit=25))
        for out, lens in ((deck, "highlights"), (act, "actionable")):
            self.assertNotIn("lactase_persistence", [i.id for i in out.insights], lens)
            self.assertTrue(any("not determined from this genome and are not shown "
                                "here; discover(lens='fun') lists them (" in n
                                for n in out.notes), (lens, out.notes))
            self.assertFalse(any("listed after every result" in n for n in out.notes),
                             lens)
        self.assertTrue(any("listed after every result" in n for n in fun.notes),
                        fun.notes)


# ─── 7. what the deck must never do ──────────────────────────────────────────
class NoClinvarTests(unittest.TestCase):
    """D3, the strictest rule in the stream: `discover` must never show ClinVar-derived
    content under any lens or parameter. Tested by making the connection itself fail, so
    the test cannot pass just because the fixture world has no clinvar.db."""

    LENSES = ("highlights", "actionable", "surprising", "good_news", "risks", "fun",
              "polygenic_extremes")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_PRS_FULL,
                                gwas=[_T2D])
        # D36: a REAL ClinVar mirror, with a record in it. Without one the file guard
        # below compares against a path that does not exist, so it could never fire and
        # the test would prove nothing. The reviewer's own check was byte-identical output
        # with and without a live catalog, which is the behaviour this pins.
        cls.clinvar = os.path.join(cls.tmp, "clinvar.db")
        c = sqlite3.connect(cls.clinvar)
        c.executescript(
            "CREATE TABLE variants (rsid TEXT, gene_symbol TEXT, clnsig TEXT,"
            " condition TEXT, stars INTEGER);"
            "INSERT INTO variants VALUES ('rs101','BRCA1','Pathogenic',"
            "'Hereditary breast and ovarian cancer',3);")
        c.commit()
        c.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    @contextmanager
    def live_clinvar(self):
        """`use(paths)` sets the five discover sources; CLINVAR_DB is not one of them, so
        it is set here and restored after."""
        prev = os.environ.get("CLINVAR_DB")
        os.environ["CLINVAR_DB"] = self.clinvar
        try:
            yield self.clinvar
        finally:
            if prev is None:
                os.environ.pop("CLINVAR_DB", None)
            else:
                os.environ["CLINVAR_DB"] = prev

    def test_no_lens_opens_the_clinvar_mirror(self):
        real = config.connect_ro
        opened = []

        def guard(which, *a, **kw):
            opened.append(which)
            assert which != "clinvar", "discover opened clinvar.db"
            return real(which, *a, **kw)
        with use(self.paths), mock.patch.object(config, "connect_ro", guard):
            for lens in self.LENSES:
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                self.assertIsInstance(out, DiscoverOut, lens)
        self.assertTrue(opened)
        self.assertNotIn("clinvar", opened)

    def test_no_lens_opens_the_clinvar_FILE_by_any_route(self):
        """D36. Guarding `config.connect_ro("clinvar")` guards one route. A mutation that
        reached the file directly — `sqlite3.connect(config.clinvar_db_path())`, or any
        other path to it — passed the whole suite. D3 is the strictest decision in this
        stream, so its test watches the PATH as well as the helper: `sqlite3.connect` is
        wrapped for the duration and every argument compared against the resolved
        clinvar path. The code does not do this; the point is that it cannot start to."""
        real_connect = sqlite3.connect
        clinvar = os.path.realpath(config.clinvar_db_path())
        touched = []

        def guard(target, *a, **kw):
            touched.append(str(target))
            if os.path.realpath(str(target)) == clinvar:
                raise AssertionError(f"discover opened the ClinVar file: {target}")
            return real_connect(target, *a, **kw)
        with use(self.paths), self.live_clinvar():
            # resolved with CLINVAR_DB set, so it is a file that EXISTS and holds a
            # record: the guard compares against the same file `discover` would resolve.
            clinvar = os.path.realpath(config.clinvar_db_path())
            self.assertTrue(os.path.exists(clinvar))
            with mock.patch.object(sqlite3, "connect", guard):
                for lens in self.LENSES:
                    out = run(discover(lens=lens, min_evidence="D", limit=25))
                    self.assertIsInstance(out, DiscoverOut, lens)
                    for population in (None, "EAS"):
                        for bar in ("A", "D"):
                            self.assertIsInstance(
                                run(discover(lens=lens, min_evidence=bar, limit=25,
                                             population=population)),
                                DiscoverOut, (lens, population, bar))
        self.assertTrue(touched, "the guard must actually see the opens")
        self.assertFalse([t for t in touched
                          if os.path.realpath(t) == clinvar], touched)

    def test_the_file_guard_itself_fires_when_something_does_open_it(self):
        """A guard that cannot fail proves nothing: this is the same guard catching a
        deliberate open of the same file."""
        real_connect = sqlite3.connect
        with use(self.paths), self.live_clinvar() as clinvar:

            def guard(target, *a, **kw):
                if os.path.realpath(str(target)) == os.path.realpath(clinvar):
                    raise AssertionError("opened the ClinVar file")
                return real_connect(target, *a, **kw)
            with mock.patch.object(sqlite3, "connect", guard):
                with self.assertRaises(AssertionError):
                    sqlite3.connect(clinvar)


class MissingGenomeTests(unittest.TestCase):
    """Each source opens the genome itself and swallows the failure, so without an
    up-front check a missing genome would return a cheerful empty deck of source notes
    instead of the error that says what to do."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.paths = dict(build_world(os.path.join(self.tmp, "w")),
                          genome=os.path.join(self.tmp, "gone.db"))

    def test_both_decks_return_the_error_through_call_tool(self):
        for lens in ("highlights", "actionable"):
            with use(self.paths):
                res = tool_result("discover", {"lens": lens})
            self.assertTrue(res.get("error"), (lens, res))
            self.assertEqual(res["error_type"], "not_found", lens)
            self.assertNotIn("insights", res, lens)

    def test_the_tool_is_annotated_so_the_error_survives_the_mcp_edge(self):
        """Without `| ErrorOut` FastMCP rejects the ErrorOut against the return
        annotation and the model sees an opaque ToolError instead of the message."""
        import typing
        self.assertEqual(set(typing.get_type_hints(discover)["return"].__args__),
                         {DiscoverOut, ErrorOut})


class SizeBudgetTests(unittest.TestCase):
    """Every field added to a response has to be paid for out of the response budget.
    The worst case here is a full page of SNPedia insights each carrying three GWAS
    statements with long trait names."""

    def test_a_full_page_with_three_statements_each_fits_the_budget(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        trait = "a" * 120          # EFO labels run long ("chronic obstructive ...")
        pairs = [(r[0], f"EFO_{k}", f"{trait} {k}", 9 - k, 40.0 - k, "1E-40")
                 for r in td._GENOME_ROWS for k in range(4)]
        with use(build_world(os.path.join(tmp, "w"), prs=_PRS_FULL, gwas=pairs)):
            for lens in ("good_news", "surprising", "highlights"):
                out = run(discover(lens=lens, min_evidence="D", limit=25))
                n = len(out.model_dump_json())
                self.assertLessEqual(n, config.max_response_chars(), (lens, n))
                self.assertFalse(out.truncated, (lens, n))
                self.assertTrue(any(len(i.evidence.associations) == 3
                                    for i in out.insights), lens)


class HermeticityTests(unittest.TestCase):
    """This machine holds no catalogs, but a path fallback could silently read the repo's
    own `data/` on a machine that does. Every fixture sets all five variables; this guards
    the one the stream added."""

    def test_the_fixture_gwas_path_is_never_the_repo_data_directory(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        paths = build_world(os.path.join(tmp, "w"), gwas=[_T2D])
        with use(paths):
            resolved = config.gwas_db_path()
        self.assertEqual(resolved, paths["gwas"])
        repo_data = os.path.join(os.path.dirname(os.path.dirname(config.__file__)),
                                 "data")
        self.assertFalse(os.path.abspath(resolved).startswith(repo_data + os.sep))

    def test_the_default_path_is_the_repo_data_file_when_unset(self):
        prev = os.environ.pop("GWAS_DB", None)
        try:
            self.assertTrue(config.gwas_db_path().endswith(os.path.join("data",
                                                                        "gwas.db")))
        finally:
            if prev is not None:
                os.environ["GWAS_DB"] = prev


if __name__ == "__main__":
    unittest.main()
