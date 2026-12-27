"""Discovery lenses, evidence, sensitivity and ranked insights."""

from __future__ import annotations

import asyncio
import logging
import re
import sqlite3
from collections.abc import Collection, Iterable, Mapping, Sequence
from contextlib import closing
from dataclasses import dataclass, field
from decimal import Decimal
from typing import TYPE_CHECKING, Any, Protocol

from . import (ancestry_inference, call_quality, config, coverage, genome_context,
               genotype_calls, retrieval, trait_panel, trait_rules)
from . import discovery_ranking, finding_evidence, findings, score_stability
from . import polygenic_scores as prs_feature
from . import rarity as rarity_text
from .errors import GenoscopeError, NotFound
from .genotypes import replaced_span
from .page_sources import InvalidContinuation, mirror_connection, mirror_worker, ordered_digest
from .schemas import (AncestryOut, BaseRate, CallQuality, DiscoverOut, Evidence,
                      Finding, GwasStatement, Insight, PrsEvidence, PrsOut, PrsValidation, Rarity)
from .sqlite_checks import has_table


if TYPE_CHECKING:
    from . import pgx


type _PopulationContext = tuple[str | None, str | None, list[str], bool, str | None]
type _Frequencies = dict[str, dict[str, float]]
# These dictionaries are shaped by the panel loader's schema validation.
type _PanelEntry = dict[str, Any]
type _FunRank = tuple[bool, bool, bool, int, int]
type _RankedFun = tuple[_FunRank, Insight, str | None]


_log = logging.getLogger("genoscope.tools")


# Deterministic code ranks and words everything; the model only narrates. Every string
# (title, why, basis, notes, caveats, next) is built from the spec templates.
_DISCOVER_RARE_FREQ = 0.05
_DISCOVER_MIN_MAGNITUDE = 1.0
_DISCOVER_LIMIT_MAX = 25
_DISCOVER_LENSES = ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
                    "highlights", "actionable")
_MISSING_POP_FREQ_NOTE = ("population frequency table (pop_freq) is not built; "
                          "genotype rarity is unavailable")
_ARTIFACT_SENTENCE = (" A value beyond every reference individual can also indicate a "
                      "scoring artifact.")

# ── evidence.basis prefixes (claim-evidence spec §3) ─────────────────────────
# The first word of `basis` carries the evidence LEVEL; there is no separate field (D5).
# One fixed prefix per source, and no insight from any lens carries another.
_CLAIM_PREFIX = "claim-level: "     # curated panel, CPIC pharmacogenomics, GWAS statement
_PROXY_PREFIX = "paper-type proxy: "   # SNPedia genotype / genoset (incl. the degraded path)
_SCORE_PREFIX = "score-level: "     # polygenic score (the score's published validation)
_BASIS_PREFIXES = (_CLAIM_PREFIX, _PROXY_PREFIX, _SCORE_PREFIX)

# ── actionability (spec §4.1) ────────────────────────────────────────────────
_ACTIONABILITIES = ("none", "lifestyle", "prescribing")
# Matched on the PANEL ENTRY id (traits_panel.json `id`), not on Insight.id: two of the
# three are single-SNP traits whose insight id is the rsID (rs671, rs1229984). A code-side
# list, because a new JSON key would have to loosen the strict panel key check (D6).
_LIFESTYLE_PANEL_IDS = frozenset({"lactase_persistence", "alcohol_flush_aldh2",
                                  "alcohol_flush_adh1b"})

# ── sensitivity (spec §4.2; D7, D12, D15) ───────────────────────────────────
_SENSITIVITIES = ("light", "health", "serious")
# Sources whose own classification is trusted over the keyword guess, so an item of theirs
# is never made `serious` by a keyword in its title (rule 3). `lineage` is in D7's list;
# no `discover` source emits it yet, so only `_sensitivity` itself can be asked about it.
_LIGHT_SOURCES = frozenset({"curated_panel", "lineage"})
# D12: serious genes = the bundled ACMG SF list + this fixed list (research §7).
_SERIOUS_GENES = frozenset({
    "BRCA1", "BRCA2", "PALB2", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "APC", "MUTYH",
    "TP53", "PTEN", "CDH1", "STK11", "LRRK2", "GBA", "GBA1", "SNCA", "PSEN1", "PSEN2",
    "APP", "MAPT", "GRN", "C9orf72", "HTT", "SOD1", "PRNP", "KCNQ1", "KCNH2", "SCN5A",
    "MYH7", "MYBPC3", "RYR2", "PKP2", "DSP", "TTN", "LMNA", "FBN1"})
_SERIOUS_RSIDS = frozenset({"rs429358"})        # APOE e4 marker
# D21. Matched as SUBSTRINGS, case-insensitively, not whole words: the conditions real
# catalogs name are compounds ("lung adenocarcinoma", "cholangiocarcinoma",
# "glioblastoma", "multiple myeloma", "neuroblastoma", "osteosarcoma", "mesothelioma",
# "malignant neoplasm"), and whole-word matching let every one of them through as `light`.
# A deck built from real polygenic scores labelled two cancers `serious` and the third
# `light`. Substring matching also makes the old plural/possessive suffix machinery
# unnecessary and fixes the documented "cancerous" false negative.
# D22 adds the severe recessive conditions a CARRIER finding names: `CFTR: Cystic fibrosis
# carrier` and `HBB: Sickle cell trait carrier; 1 in 4 children affected if partner is a
# carrier` both read as `light`. Carrier status for a severe condition is reproductive
# information with real consequences and gets the same label as the condition itself.
# (Both decisions were written when `highlights` dropped `serious` items; D49 removed
# that, so what these keywords decide now is the LABEL, nothing else.)
_SERIOUS_KEYWORDS = (
    # cancer, including every compound form measured in the catalogs
    "cancer", "carcinoma", "sarcoma", "tumor", "tumour", "lymphoma", "leukemia",
    "leukaemia", "melanoma", "myeloma", "blastoma", "glioma", "mesotheli",
    "meningioma", "neoplasm", "malignan", "metasta",
    # neurodegeneration and other progressive neurological disease
    "Alzheimer", "dementia", "Parkinson", "Huntington", "amyotrophic",
    "motor neuron disease", "motor neurone disease", "frontotemporal", "prion",
    "Creutzfeldt", "Lewy body", "multiple sclerosis", "muscular dystrophy",
    "spinal muscular atrophy", "ataxia",
    # cardiac and vascular
    "sudden cardiac", "sudden death", "long QT", "Brugada", "cardiomyopathy",
    "arrhythmogenic", "aortic aneurysm", "heart failure", "stroke", "Marfan",
    # psychiatric and other high-stakes outcomes
    "schizophrenia", "bipolar", "suicid", "infertility", "stillbirth",
    "sudden infant death", "lethal", "fatal",
    # D22: severe recessive conditions a carrier finding names
    "cystic fibrosis", "sickle cell", "thalassemia", "thalassaemia", "Tay-Sachs",
    "phenylketonuria", "Canavan", "Niemann-Pick", "Gaucher", "haemophilia",
    "hemophilia", "Duchenne", "fragile X", "Huntington")
# Measured false positives: these contain a keyword but are not a condition. Removed from
# the text BEFORE matching, so "tumour necrosis factor levels" stays `health` while "lung
# adenocarcinoma" becomes `serious`. Each entry is a REGEX, not a literal: the physiological
# `stroke` measures are a family, and enumerating them one at a time is how the list goes
# stale. A missing exception mislabels a real GWAS or SNPedia trait as `serious`, so the
# direction of an error here is a light finding told heavily, not a heavy one told lightly
# (D33). It no longer hides anything: when D33 was written a `serious` label also kept the
# finding out of the default deck, and D49 removed that.
_SERIOUS_EXCEPTIONS = (
    # cytokine level and anti-TNF response traits, not cancer (D21)
    r"anti-tumou?r necrosis factor", r"tumou?r necrosis factor",
    # cardiac output measures, not a cerebrovascular event (D33). "stroke volume" is a
    # real cardiac GWAS trait that was being hidden; the others are its family.
    r"(?:heat|sun) ?stroke", r"stroke (?:volume|index|work|rate|count)",
    # retinal bipolar cells, not bipolar disorder (D33)
    r"bipolar (?:cell|neuron|interneuron)",
    # a toxicology measure, not a personal finding (D33)
    r"lethal dose", r"median lethal",
    # the PRNP protein product as a measured analyte, not prion disease (D33). A PRNP
    # variant is still `serious` through the gene rule, which runs first.
    r"prion protein")
_SERIOUS_RE = re.compile("|".join(re.escape(k) for k in _SERIOUS_KEYWORDS),
                         re.IGNORECASE)
_SERIOUS_EXCEPTION_RE = re.compile("|".join(_SERIOUS_EXCEPTIONS), re.IGNORECASE)
# ALS only as the uppercase word: case-insensitively it collides with ordinary words.
_SERIOUS_ALS_RE = re.compile(r"\bALS\b")


_ACMG_GENES_CACHE: tuple[tuple[str, config.CatalogText], frozenset[str]] | None = None


def _acmg_genes() -> frozenset[str]:
    """The bundled ACMG SF gene symbols (spec §4.2). Unlike `clinical._load_acmg`, which
    degrades to None so `clinical_variants` can still report findings without ACMG status,
    a missing or unparsable list is a loud `GenoscopeError` here: `sensitivity` must never
    quietly decide that an ACMG gene is not serious. Cached by reference contents."""
    global _ACMG_GENES_CACHE
    from . import clinical  # Defer registration until server.py has loaded all adapters.
    path = clinical.ACMG_PATH
    key = (path, config.catalog_text(path))
    cached = _ACMG_GENES_CACHE
    if cached is not None and cached[0] == key:
        return cached[1]
    acmg, problem = clinical._read_acmg(path, key[1])
    if acmg is None:
        raise GenoscopeError(
            f"the ACMG SF gene list at {path} could not be loaded ({problem}), so "
            "`discover` cannot tell which findings are serious",
            suggestion="restore mcp_server/acmg_sf.json")
    genes = frozenset(acmg.genes)
    _ACMG_GENES_CACHE = key, genes
    return genes


def _gene_tokens(gene: str | None) -> list[str]:
    """Gene symbols inside a panel-style gene string: `LCT (MCM6 enhancer)` -> LCT, MCM6,
    enhancer; `HERC2/OCA2` -> HERC2, OCA2. Compared case-sensitively against the sets."""
    return [t for t in re.split(r"[^A-Za-z0-9]+", gene or "") if t]


def _serious_keyword(text: str | None) -> bool:
    """D21: substring match, with the measured false positives struck out of the text
    first. The exception pass runs before the keyword pass, so a string that is ONLY a
    false positive stays `health` while one that also names a real condition does not."""
    if not text:
        return False
    stripped = _SERIOUS_EXCEPTION_RE.sub(" ", text)
    return bool(_SERIOUS_RE.search(stripped) or _SERIOUS_ALS_RE.search(stripped))


def _actionability(source: str, panel_id: str | None = None) -> str:
    """Whether a source this server reads defines something to do (spec §4.1). `panel_id`
    is the traits_panel.json entry id, not `Insight.id`."""
    if source == "cpic":
        return "prescribing"
    if source == "curated_panel" and panel_id in _LIFESTYLE_PANEL_IDS:
        return "lifestyle"
    return "none"


def _sensitivity(
    source: str, title: str | None = None, gene: str | None = None,
    rsid: str | None = None, summary: str | None = None,
    gwas_traits: Iterable[str] = (),
) -> str:
    """How heavy an insight is (spec §4.2). First matching rule wins: (1) an ACMG SF or
    other high-stakes gene token, (2) rs429358, (3) a curated-panel (or lineage) item is
    `light` — its own classification beats the keyword guess, (4) a keyword in the title,
    the SNPedia summary or any ATTACHED GWAS TRAIT (D15), (5) `health`.

    Rule 3 sits between 2 and 4 on purpose: a pigmentation panel trait must not be made
    `serious` by the word "carcinoma", while the same title on a SNPedia insight must be."""
    if set(_gene_tokens(gene)) & (_acmg_genes() | _SERIOUS_GENES):
        return "serious"
    if rsid in _SERIOUS_RSIDS:
        return "serious"
    if source in _LIGHT_SOURCES:
        return "light"
    if any(_serious_keyword(t) for t in (title, summary, *gwas_traits)):
        return "serious"
    return "health"


def _genotype_title(
    gene: str | None, rsid: str, genotype: str | None, summary: str | None,
) -> str:
    head = f"{gene or rsid} {genotype}"
    s = (summary or "").strip()
    return f"{head}: {s}" if s else head


def _genoset_title(summary: str | None, gsid: str) -> str:
    return (summary or "").strip() or gsid


def _prs_title(trait_reported: str | None, trait_efo: str | None, score_id: str) -> str:
    return (trait_reported or "").strip() or (trait_efo or "").strip() or score_id


def _why(
    lens: str, kind: str | None = None, magnitude: float | None = None,
    pop: str | None = None, rarity_phrase: str | None = None,
    percentile: float | None = None, reference_population: str | None = None,
) -> str:
    """The deterministic one-liner for why an item surfaced under `lens`."""
    if lens == "surprising":
        return (f"Rare in {pop} ancestry ({rarity_phrase}); "
                f"SNPedia magnitude {magnitude:g}.")
    if lens in ("good_news", "risks"):
        what = "genotype combination" if kind == "genoset" else "genotype"
        rating = "Good" if lens == "good_news" else "Bad"
        return f"SNPedia rates this {what} {rating} (magnitude {magnitude:g})."
    assert percentile is not None  # The PRS branch is reached only for scored traits.
    p = rarity_text.decimal_value(percentile)
    outside = p <= 0 or p >= 100
    if outside:
        x = "<0.1"
    else:
        x = format(float(Decimal(100) - p if p >= 50 else p), "g")
    side = "top" if p >= 50 else "bottom"
    text = (f"In the {side} {x}% of {reference_population} reference individuals "
            f"for this score (percentile {format(float(p), 'g')}).")
    return text + _ARTIFACT_SENTENCE if outside else text


def _prs_support(evidence: PrsEvidence) -> str:
    """Explain inference and fallback terms in the insight itself."""
    if not (evidence.supplied_reference or evidence.assumed or evidence.imputed
            or evidence.unusable):
        return ""
    return (f". Sites observed {evidence.observed}, reference inferred from supplied "
            f"coverage {evidence.supplied_reference}, assumed reference {evidence.assumed}, "
            f"imputed {evidence.imputed}, unusable {evidence.unusable}")


def _prs_basis(
    coverage: float, caveats: Sequence[str], ancestry_flag: str | None,
    validation: PrsValidation | None = None, population: str | None = None,
) -> str:
    """`validation` (a PrsValidation, present only when the performance file is built)
    replaces the fixed "no validation metric stored" with what was measured; metric values
    never appear here. `population` is the normalised superpopulation (see prs_feature.known_population)."""
    out = f"published PGS Catalog score; coverage {coverage:.2f}; "
    if validation is None:
        out += "no validation metric stored"
    elif validation.evaluations == 0:
        out += "no published evaluation in the PGS Catalog"
    else:
        out += (f"PGS Catalog evaluations: {validation.evaluations} "
                f"({validation.external_evaluations} by another publication) in "
                f"{', '.join(validation.ancestries)}")
    if "not_evaluated_in_population" in caveats and population:
        out += f"; no published evaluation in the person's ancestry ({population})"
    if "low_coverage" in caveats:
        out += "; low coverage (below 0.95)"
    if "unknown_filter" in caveats:
        out += ". Some observed genotypes have no FILTER metadata"
    if "estimated_coverage" in caveats:
        out += "; coverage estimated from VCF depth, missing reference genotypes assumed"
    if ancestry_flag:
        out += ("; reference population mismatch (genome population differs from the "
                "reference panel used)")
    for c in caveats:
        if c not in trait_rules.PRS_KNOWN_CAVEATS:
            out += f"; unrecognised caveat '{c}' (graded D, fail closed)"
    return out


def _ancestry_decisive(anc: AncestryOut) -> bool:
    """True when an inferred superpopulation is sure enough to open an ancestry gate
    (traits-v2 D14). The naive-Bayes posterior is overstated (LD-correlated markers), so
    the gate demands the model's own claimed error to be at most 1%: the top posterior at
    least 0.99 and no more than 0.01 of it on AFR (the population the ABO gate guards)."""
    post = anc.posteriors or {}
    return bool(anc.superpopulation and anc.confidence >= _ANCESTRY_DECISIVE_MIN
                and post.get("AFR", 0.0) <= _ANCESTRY_DECISIVE_MAX_AFR)


def _discover_population(population: str | None, lens: str) -> _PopulationContext:
    """-> (population, source, notes, pop_freq_present, gate_population). Caller value
    wins; else infer the superpopulation; when neither resolves, population is None
    (rarity is never invented). `gate_population` is what an ancestry gate may rely on:
    the caller's value, or the inferred one only when `_ancestry_decisive`, else None.
    Missing snpedia.db / pop_freq degrade, they do not raise."""
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            present = has_table(sn, "pop_freq")
    except NotFound:
        present = False
    except (sqlite3.Error, OSError) as exc:
        raise GenoscopeError("SNPedia catalog is unreadable", entity="snpedia",
                             suggestion="rebuild or restore the SNPedia catalog") from exc
    if population:
        return (population, "caller", ([] if present else [_MISSING_POP_FREQ_NOTE]),
                present, population)
    try:
        anc = ancestry_inference.infer_population()
    except GenoscopeError:
        anc = None
    if anc is not None and anc.superpopulation:
        return (anc.superpopulation, "inferred",
                [f"population inferred as {anc.superpopulation} (confidence "
                 f"{anc.confidence:g}); pass population= to override"], present,
                anc.superpopulation if _ancestry_decisive(anc) else None)
    if lens == "polygenic_extremes":
        note = _FALLBACK_PANEL_NOTE
    elif not present:
        note = _MISSING_POP_FREQ_NOTE
    else:
        note = ("population could not be inferred (too few ancestry-informative "
                "markers); genotype rarity is unavailable")
    return None, None, [note], present, None


# D30: one sentence, used by `polygenic_extremes` and by the decks. `highlights` shows
# polygenic insights too, and when ancestry could not be inferred it was showing
# percentiles against each score's most-populated panel without saying so.
_FALLBACK_PANEL_NOTE = ("population could not be inferred; percentiles and rarity use "
                        "each score's most-populated reference panel")


def _discover_rarity(
    pairs: Sequence[findings.CarriedGenotype], pop: str,
) -> list[tuple[Rarity | None, str | None]]:
    """Per pair (aligned list): (Rarity | None, caveat | None) for the user's plus-strand
    genotype in `pop`, from the SAME genome row that matched (not an rsID lookup).
    No pop_freq rows for the rsid -> (None, None); rows exist but the genotype label has
    freq <= 0 (missing or stored 0.0) -> (None, 'genotype_not_in_population_table')."""
    rsids = sorted({f.id for f, _ in pairs})
    freq: _Frequencies = {}  # rsid -> {genotype label -> freq}
    with closing(config.connect_ro("snpedia")) as sn:
        for i in range(0, len(rsids), 900):
            ch = rsids[i:i + 900]; ph = ",".join("?" * len(ch))
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *ch]):
                freq.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
    out: list[tuple[Rarity | None, str | None]] = []
    for f, row in pairs:
        gmap = freq.get(f.id)
        g = genotype_calls.plus_genotype(row)
        if not gmap or g is None:
            out.append((None, None))
            continue
        af = gmap.get(g, 0.0) or 0.0
        if af <= 0:
            out.append((None, "genotype_not_in_population_table"))
            continue
        out.append((Rarity(population=pop, genotype_freq=af,
                           phrase=rarity_text.rarity_phrase(af, pop)), None))
    return out


def _discover_evidence(
    rsids: Collection[str], genoset_findings: Sequence[Finding],
) -> tuple[dict[str, Evidence], dict[str, Evidence], list[str]]:
    """-> (ev_by_rsid, ev_by_genoset_id, notes). Degrades (grade None, min_evidence not
    applied, a note) when the citation tables or corpus are absent."""
    if not rsids and not genoset_findings:
        return {}, {}, []
    with closing(config.connect_ro("snpedia")) as sn:
        cite_ok = has_table(sn, "snpedia_pages") and has_table(sn, "snpedia_references")
        cited = finding_evidence.findings_pmids(sn, rsids) if (cite_ok and rsids) else {}
    gcited = {}
    if cite_ok and genoset_findings:
        findings.attach_genoset_content(genoset_findings)  # content is discarded, never emitted
        gcited = {f.id: sorted(set(f.pmids or [])) for f in genoset_findings}
    notes = []
    tiers = None
    if cite_ok:
        allp = {p for v in cited.values() for p in v} | {p for v in gcited.values() for p in v}
        tiers = finding_evidence.pubmed_tier_map(allp)
    if not cite_ok:
        basis = ("citation tables unavailable (snpedia_references / snpedia_pages "
                 "not built)")
        notes.append(basis + "; evidence grades are null and min_evidence was not applied")
    elif tiers is None:
        basis = "evidence tiers unavailable (no PubMed corpus)"
        notes.append(basis + "; evidence grades are null and min_evidence was not applied")
    if not cite_ok or tiers is None:
        deg = Evidence(grade=None, basis=basis, pmids=[])
        return ({r: deg for r in rsids},
                {f.id: deg for f in genoset_findings}, notes)
    return ({r: finding_evidence.grade_citations(cited.get(r, []), tiers) for r in rsids},
            {f.id: finding_evidence.grade_citations(gcited.get(f.id, []), tiers) for f in genoset_findings},
            notes)


# ─── GWAS Catalog mirror (claim-evidence spec §1.3, §9) ─────────────────────
_GWAS_MAX_STATEMENTS = 3
def _gwas_absent_note() -> str:
    """D30: names the path actually resolved, not a hand-typed `data/gwas.db`. With
    $GWAS_DB set (tests, local runs) the old text sent the reader to a file that was
    never consulted."""
    return (f"GWAS Catalog mirror not built ({config.gwas_db_path()}); SNPedia insights "
            "carry no GWAS statement")


def _gwas_unreadable_note(cls_name: str) -> str:
    return (f"GWAS Catalog mirror unreadable ({cls_name}); SNPedia insights carry no "
            "GWAS statement")


def _gwas_basis(trait: str, publications: int, best_p: str, release: str) -> str:
    """Spec §2, verbatim. "Distinct publications" is deliberate: counting PMIDs measures
    distinct reports, not independent samples (consortium re-analyses share cohorts)."""
    return (f"{_CLAIM_PREFIX}GWAS Catalog (release {release}) reports this variant "
            f"associated with {trait} at p < 5e-8 in {publications} distinct "
            f"publications (best p {best_p}); this grades that association, not the "
            "SNPedia summary above; the reported allele and direction are not used")


def _gwas_select(gw: sqlite3.Connection, rsids: Sequence[str]) -> dict[str, list[sqlite3.Row]]:
    """Indexed `rsid IN (...)` lookups on gwas_assoc, chunked. -> rsid -> [sqlite3.Row]."""
    out: dict[str, list[sqlite3.Row]] = {}
    for i in range(0, len(rsids), 900):
        ch = rsids[i:i + 900]
        ph = ",".join("?" * len(ch))
        for r in gw.execute("SELECT rsid,efo_id,trait,n_pmids,best_mlog,best_p FROM "
                            f"gwas_assoc WHERE rsid IN ({ph})", ch):
            out.setdefault(r["rsid"], []).append(r)
    return out


def _gwas_for_rsids(rsids: Iterable[str]) -> tuple[dict[str, list[GwasStatement]], str | None]:
    """-> ({rsid -> [GwasStatement]}, note | None) for the replicated associations of
    `rsids`. NEVER raises into `discover`: an absent or broken mirror only costs the
    statements and says so in a note (spec §1.3). A direct rsID hit always wins over an
    alias (the mirror's alias table can carry a merged dbSNP id)."""
    want = sorted({r for r in rsids if r})
    if not want:
        return {}, None
    try:
        with mirror_connection() as gw:
            rel = gw.execute("SELECT value FROM gwas_meta WHERE key='release'").fetchone()
            if rel is None:
                raise KeyError("release")
            release = rel[0]
            rows = _gwas_select(gw, want)
            missing = [r for r in want if r not in rows]
            alias: dict[str, str] = {}
            for i in range(0, len(missing), 900):
                ch = missing[i:i + 900]
                ph = ",".join("?" * len(ch))
                for r in gw.execute("SELECT alias,rsid FROM gwas_rsid_alias WHERE "
                                    f"alias IN ({ph})", ch):
                    alias[r["alias"]] = r["rsid"]
            by_target = _gwas_select(gw, sorted(set(alias.values()))) if alias else {}
    except InvalidContinuation:
        raise
    except NotFound:
        return {}, _gwas_absent_note()
    except Exception as e:                      # noqa: BLE001 — optional, never fatal
        _log.exception("GWAS Catalog mirror unusable at %s", config.gwas_db_path())
        return {}, _gwas_unreadable_note(type(e).__name__)
    for a, target in alias.items():
        if by_target.get(target):
            rows[a] = by_target[target]
    out = {}
    for rsid, rs in rows.items():
        rs.sort(key=lambda r: (-r["n_pmids"], -r["best_mlog"], r["trait"]))
        out[rsid] = [GwasStatement(
            trait=r["trait"], efo_id=r["efo_id"], publications=r["n_pmids"],
            best_p=r["best_p"], grade="B",
            basis=_gwas_basis(r["trait"], r["n_pmids"], r["best_p"], release),
            release=release) for r in rs[:_GWAS_MAX_STATEMENTS]]
    return out, None


def _withheld_note(n: int, min_evidence: str) -> str:
    """D30: the suggested bar is the NEXT LOWER grade, not a hard-coded 'C'. At
    min_evidence='A' the old text told the caller to pass 'C', skipping 'B'; at 'C' it
    suggested 'C', which changes nothing. 'D' admits nothing below it, so no caller ever
    reaches this with 'D' (every grade is A-D and a null grade is never filtered), which
    is why 'D' -- now the default -- has no entry. Should a source report one anyway,
    give the count alone: suggesting the bar already in force would be no advice."""
    if min_evidence == "D":
        return f"{n} more candidates were withheld"
    return (f"{n} more candidates graded below {min_evidence} were withheld; "
            f"pass min_evidence='{_LOWER_GRADE[min_evidence]}' to include them")


def _shortfall(notes: list[str], shortfall: list[str], text: str) -> None:
    """Append a SHORTFALL note (one about this lens's own page: how many were withheld,
    or that it found nothing) to both lists. `highlights` and `actionable` drop exactly
    these, because each is computed against the source's own limit=25 list rather than
    the deck's page, and replace them with their own counts (spec §6 step 8)."""
    notes.append(text)
    shortfall.append(text)


@dataclass
class _LensResult:
    insights: list[Insight]
    total_matches: int
    withheld_below_evidence: int
    notes: list[str]
    # The subset of `notes` appended through `_shortfall`: a lens's own "withheld ...
    # pass min_evidence=" / "no candidates for lens X" / panel-has-no-valid-entries
    # notes. `highlights` and `actionable` DROP these (they are computed against the
    # source's own limit=25 list, not the deck's page) and keep everything else, which is
    # a degradation note. Classification is structural, never a substring match on text.
    shortfall_notes: list[str] = field(default_factory=list)
    # Set by `_discover_fun` when the panel itself is unusable: the deck then reports one
    # "fun source unavailable" note instead of the lens's own wording, and suppresses its
    # empty-deck note (spec §6 step 3).
    unavailable: str | None = None
    # The GWAS mirror note (spec §1.3), kept OUT of `notes` so `highlights` can emit it
    # once even though two of its sources look the mirror up.
    gwas_note: str | None = None
    # D30: the IDS withheld below `min_evidence`, not just how many. `surprising` and
    # `good_news` grade the SAME SNPedia candidates, so summing the per-source counts
    # reported one rsID twice; the deck counts distinct ids instead. `None` means the
    # source reports no ids and the deck must fall back to its count.
    withheld_ids: list[str] | None = None
    # The PRS lens also supplies the comparison against the expected tail count.
    base_rate: BaseRate | None = None
    page_order: bytes = b""
    revision: str | None = None


def _drill_next(
    c: discovery_ranking.GenotypeCandidate, evidence_pmids: list[str], pop: str | None,
) -> list[str]:
    nxt = []
    if c.kind == "genotype":
        arg = f", population={pop!r}" if pop else ""
        nxt.append(f"query_findings(rsid={c.id!r}{arg})")
    if evidence_pmids:
        nxt.append(f"search_literature(pmid={evidence_pmids[0]!r})")
    return nxt


def _cand_insight(
    c: discovery_ranking.GenotypeCandidate, lens: str, pop: str | None,
) -> Insight:
    assert c.evidence is not None  # grading precedes insight construction
    caveats = list(c.caveats)
    if c.clump_size > 1:
        caveats.append(f"correlated_with_{c.clump_size - 1}_other_findings")
    why = _why(lens, kind=c.kind, magnitude=c.magnitude or 0.0, pop=pop,
               rarity_phrase=c.rarity.phrase if c.rarity else None)
    # A fresh Evidence: the degraded path shares ONE object across every rsID, so the
    # prefix and the statements must never be written onto `c.evidence` itself.
    evidence = Evidence(grade=c.evidence.grade,
                        basis=_PROXY_PREFIX + c.evidence.basis,
                        pmids=c.evidence.pmids, associations=c.associations)
    return Insight(
        id=c.id, kind=c.kind, source="snpedia", title=c.title, why=why, gene=c.gene,
        genotype=c.genotype, direction=trait_rules.direction(c.repute), magnitude=c.magnitude,
        rarity=c.rarity, evidence=evidence, call=c.call, caveats=caveats,
        actionability=_actionability("snpedia"),
        sensitivity=_sensitivity("snpedia", title=c.title, gene=c.gene, rsid=c.id,
                                 summary=c.summary,
                                 gwas_traits=[a.trait for a in c.associations]),
        clump_size=c.clump_size, next=_drill_next(c, c.evidence.pmids, pop))


def _discover_genotype_lenses(
    lens: str, min_evidence: str, pop: str | None, has_pf: bool, limit: int, offset: int,
) -> _LensResult:
    repute = {"surprising": None, "good_news": "Good", "risks": "Bad"}[lens]
    pairs, blocks, _ = findings.carried_genotypes(
        None, None, None, _DISCOVER_MIN_MAGNITUDE, None, repute, population=pop)
    genosets = ([] if lens == "surprising" else
                findings.genoset_findings(_DISCOVER_MIN_MAGNITUDE, None, repute, None))
    rar = (_discover_rarity(pairs, pop) if (pop and has_pf and pairs)
           else [(None, None)] * len(pairs))
    cands = []
    for (f, row), (rarity, rcav) in zip(pairs, rar, strict=True):
        if lens == "surprising":
            if rarity is None:
                continue
            freq = rarity.genotype_freq
            assert freq is not None  # The genotype rarity lookup always supplies a frequency.
            if not 0 < freq < _DISCOVER_RARE_FREQ:
                continue
        dp, gq, filt = row["dp"], row["gq"], row["filter"]
        low = call_quality.low_confidence(dp, gq, filt)
        caveats = ([rcav] if rcav else []) + (["low_confidence_call"] if low else [])
        cands.append(discovery_ranking.GenotypeCandidate(
            kind="genotype", id=f.id, title=_genotype_title(f.gene, f.id, f.genotype,
                                                           f.summary),
            evidence=None, magnitude=f.magnitude, repute=f.repute, gene=f.gene,
            genotype=f.genotype, finding=f, rarity=rarity, caveats=caveats,
            summary=f.summary,
            call=CallQuality(dp=dp, gq=gq, filter=filt, low_confidence=low)))
    gs_by_id = {g.id: g for g in genosets}
    for g in genosets:
        cands.append(discovery_ranking.GenotypeCandidate(
            kind="genoset", id=g.id, title=_genoset_title(g.summary, g.id),
            evidence=None, magnitude=g.magnitude, repute=g.repute, summary=g.summary))
    ev_rs, ev_gs, notes = _discover_evidence(
        sorted({c.id for c in cands if c.kind == "genotype"}),
        [gs_by_id[c.id] for c in cands if c.kind == "genoset"])
    kept, withheld_ids = [], []
    for c in cands:
        c.evidence = (ev_rs if c.kind == "genotype" else ev_gs)[c.id]
        grade = c.evidence.grade
        # Missing corpus grades stay eligible when discovery degrades.
        if grade is None or finding_evidence.meets_minimum_grade(grade, min_evidence):
            kept.append(c)
        else:
            withheld_ids.append(c.id)
    withheld = len(withheld_ids)
    warning = findings.assign_clumps([c.finding for c in kept if c.finding is not None],
                                     blocks, pop)
    if warning:
        notes.append(warning)
    ordered = discovery_ranking.rank_genotypes(lens, kept)
    total = len(ordered)
    page = ordered[offset:offset + limit]
    # GWAS statements for the page's SNPedia genotypes (spec §1.3, §9). `highlights`
    # calls this with limit=25/offset=0, so its page IS the top 25 its `sensitivity`
    # filter runs over. The statements are read before the insights are built, because
    # `_sensitivity` looks at the trait text (D15).
    gwas_note = None
    geno_ids = [c.id for c in page if c.kind == "genotype"]
    if geno_ids:
        stmts, gwas_note = _gwas_for_rsids(geno_ids)
        for c in page:
            if c.kind == "genotype":
                c.associations = stmts.get(c.id, [])
    insights = [_cand_insight(c, lens, pop) for c in page]
    shortfall: list[str] = []
    if withheld > 0 and len(insights) < limit:
        _shortfall(notes, shortfall, _withheld_note(withheld, min_evidence))
    if total == 0:
        if not has_pf and lens == "surprising":
            pass                       # the missing-table note already states the cause
        elif lens == "surprising" and not pop:
            pass                       # the no-population note already states the cause
        elif withheld == 0:
            reason = {
                "surprising": "no carried genotype with magnitude >= 1 and a "
                              "population frequency below 5%",
                "good_news": "no carried genotype or genoset rated Good with "
                             "magnitude >= 1",
                "risks": "no carried genotype or genoset rated Bad with magnitude >= 1",
            }[lens]
            _shortfall(notes, shortfall, f"no candidates for lens '{lens}': {reason}")
    return _LensResult(insights, total, withheld, notes, withheld_ids=withheld_ids,
                       shortfall_notes=shortfall, gwas_note=gwas_note,
                       page_order=ordered_digest(finding_evidence.annotation_key(c.finding)
                                                 if c.finding else (c.kind, c.id) for c in ordered))


def _prs_notes(out: PrsOut) -> tuple[list[str], bool]:
    """These exclusions and warnings also survive shortfall filtering in highlights."""
    notes = []
    if out.disputed_traits:
        notes.append(f"{out.disputed_traits} disputed trait(s) have equally competitive scores "
                     "in opposite tails across the supported completions. Inspect both scores "
                     "with polygenic_scores(best_per_trait=False).")
    unsupported = sum("unsupported_rank" in f.caveats for f in out.factors)
    if unsupported:
        notes.append(f"Percentiles withheld for {unsupported} score(s) with insufficient "
                     "support or invalid coverage counts. See polygenic_scores() for "
                     "the evidence and reason for each score.")
    missing = sum("no_reference_distribution" in f.caveats for f in out.factors)
    if missing:
        notes.append(f"Percentiles withheld for {missing} score(s) without a reference panel.")
    # Percentiles withheld because prs.db's distributions predate the current scoring code
    # ([[prs-scoring]] "Version gate"). Those factors drop out of `scored` below, so
    # without this the deck would say "no trait in a tail" — true but read as "nothing
    # stands out", when the truth is that nothing could be measured. A plain note, not a
    # `_shortfall` one, because `highlights` drops shortfall notes and it loses its PRS
    # items to the same cause. (`actionable` has no PRS source, so it loses nothing.)
    outdated = [f for f in out.factors if "reference_distribution_outdated" in f.caveats]
    if outdated:
        notes.append(
            f"{len(outdated)} score(s) have no percentile: prs.db's reference "
            "distributions were built by older scoring code, so percentiles are withheld "
            "rather than served miscalibrated. Raw scores and coverage are unaffected. "
            "Rebuild with build_prs_distributions.py --fill-eaf (see DEPLOY.md, PRS "
            "catalog rollout).")
    if out.ranked_excluded:
        notes.append(prs_feature.exclusion_note(out.ranked_excluded))
    if prs_feature.RANGE_NOTE in out.notes:
        notes.append(prs_feature.RANGE_NOTE)
    homref = [f for f in out.factors if f.selection_excluded_reason == "homref_sensitive"]
    if homref:
        notes.append(f"{len(homref)} score(s) flagged homref_sensitive were excluded "
                     "(an extreme percentile there may be an artifact); all were "
                     "extreme (percentile >= 99 or <= 1), so traits_in_tails is "
                     "slightly biased low relative to expected_in_tails and the "
                     "base-rate comparison is slightly conservative")
    return notes, bool(outdated)


def _discover_prs(
    pop: str | None, min_evidence: str, limit: int, offset: int,
) -> _LensResult:
    """polygenic_extremes (spec §8). A GenoscopeError from `prs_feature.read_scores` (no
    prs.db / not precomputed) propagates: the user asked for this lens, so fail loud."""
    out = prs_feature.read_scores(None, None, None, 0.0, pop, "coverage_desc", 10 ** 9, 0)
    notes, outdated = _prs_notes(out)
    scored = [f for f in out.factors if f.selection_eligible]
    grade = {f.score_id: trait_rules.prs_grade(f) for f in scored}
    traits = trait_rules.collapse_best_per_trait(out.factors, trait_rules.prs_grade)
    tails = [(f, k) for f, k in traits
             if f.percentile is not None and score_stability.rank_class(f.percentile) != "central"]
    n = len(traits)
    tail_percent = score_stability.TAIL_PERCENT
    expected = n * 2 * tail_percent / 100
    base = BaseRate(
        traits_evaluated=n, traits_in_tails=len(tails), expected_in_tails=expected,
        tail_percent=tail_percent,
        statement=(f"{len(tails)} of {n} traits are in the top/bottom "
                   f"{tail_percent:g}% of the reference distribution; about "
                   f"{expected:.1f} would be expected for anyone by chance (more if "
                   "scores are correlated). Being extreme on some traits is normal."))
    eligible = [(f, k) for f, k in tails
                if finding_evidence.meets_minimum_grade(grade[f.score_id], min_evidence)]
    withheld = [(f, k) for f, k in tails
                if not finding_evidence.meets_minimum_grade(grade[f.score_id], min_evidence)]
    eligible.sort(key=lambda fk: discovery_ranking.prs_key(fk[0], grade[fk[0].score_id]))
    total = len(eligible)
    insights = []
    for f, k in eligible[offset:offset + limit]:
        p = f.percentile
        panel = f.reference_population
        assert p is not None and panel is not None and f.coverage is not None
        outside = p <= 0 or p >= 100
        caveats = list(f.caveats)
        if f.ancestry_flag:
            caveats.append("reference_population_mismatch")
        if outside:
            caveats.append("outside_reference_range")
        if k > 0:
            caveats.append(f"n_other_scores_for_this_trait={k}")
        caveats.append("base_rate_applies")
        arg = f", population={pop!r}" if pop else ""
        nxt = [f"polygenic_scores(score_id={f.score_id!r}{arg})"]
        if k > 0:
            trait = (f.trait_reported or "").strip()
            if not trait:
                ids = sorted({t.strip().upper() for t in (f.trait_efo or "").split(",")
                              if t.strip()})
                raw = {t.upper() for t in (f.trait_efo or "").split(",")}
                trait = next((i for i in ids if i in raw), "")
            if trait:
                nxt.append(f"polygenic_scores(trait={trait!r}{arg})")
        insights.append(Insight(
            id=f.score_id, kind="polygenic_score", source="pgs_catalog",
            title=_prs_title(f.trait_reported, f.trait_efo, f.score_id),
            why=_why("polygenic_extremes", percentile=p,
                     reference_population=panel),
            percentile=p, raw_score=f.raw_score,
            rarity=Rarity(population=panel, genotype_freq=None,
                          phrase=rarity_text.prs_rarity_phrase(p, panel)),
            evidence=Evidence(grade=grade[f.score_id],
                              basis=_SCORE_PREFIX + _prs_basis(
                                  f.coverage, f.caveats, f.ancestry_flag,
                                  f.validation, prs_feature.known_population(pop))
                              + _prs_support(f.evidence),
                              pmids=[]),
            actionability=_actionability("pgs_catalog"),
            sensitivity=_sensitivity("pgs_catalog",
                                     title=_prs_title(f.trait_reported, f.trait_efo,
                                                      f.score_id),
                                     summary=f.trait_reported),
            caveats=caveats, next=nxt))
    shortfall: list[str] = []
    if withheld and len(insights) < limit:
        wm = sum(1 for f, _ in withheld if f.ancestry_flag)
        if wm:
            # also a shortfall note (it names its own withheld count and a hardcoded
            # 'C'), so the deck replaces it with its own rather than printing both
            _shortfall(notes, shortfall,
                       f"{wm} of the {len(withheld)} in-tail traits graded below "
                       f"{min_evidence} have a reference population mismatch (the "
                       f"genome's population ({pop}) has no reference panel for those "
                       "scores); pass min_evidence='C' to include them")
        if len(withheld) - wm > 0:
            _shortfall(notes, shortfall,
                       _withheld_note(len(withheld) - wm, min_evidence))
    if total == 0 and not withheld:
        reason = "no trait in a tail"
        if outdated:
            reason = "every score's percentile was withheld (reference distributions outdated)"
        elif not scored:
            reason = "no eligible percentile was available for comparison"
        _shortfall(notes, shortfall, "no candidates for lens 'polygenic_extremes': " + reason)
    for note in (prs_feature.PERF_MISSING_NOTE, prs_feature.PERF_UNREADABLE_NOTE):
        if note in out.notes:   # grading happened without the validation signal
            notes.append(note)
    return _LensResult(insights, total, len(withheld), notes,
                      withheld_ids=[f.score_id for f, _ in withheld],
                      shortfall_notes=shortfall, base_rate=base, revision=out._revision,
                      page_order=ordered_digest(f.score_id for f, _ in eligible))


# ─── pharmacogenomics as a discover source (claim-evidence spec §5; D14, D17) ─
# Not a user-selectable lens: it feeds `highlights` and `actionable`.
#
# D17, the gap this source cannot close: VKORC1 and CYP4F2 have an empty `phenotypes` map
# in `pgx_panel.json`, so `PgxGene.phenotype` is always null for them and rule 1 below
# excludes them. VKORC1/warfarin is CPIC level A, so this is a real omission — but D14
# requires the insight's own sentence to name the phenotype, and inventing a
# genotype-titled sentence for these two would need new medicine wording and a second
# inclusion path. The gap is made visible instead of hidden: the `discover` docstring says
# which pharmacogenes it can speak for, and every response that evaluated this source
# carries `_pgx_gap_note()`, which names no result.
_PGX_LEVEL_RANK = {"A": 0, "A/B": 1, "B": 2}    # the qualifying CPIC levels, best first
_PGX_MAX_DRUGS = 5
_PGX_INDETERMINATE = "Indeterminate"
_PGX_TITLE = "{gene}: {phenotype}"
# Keep the inference qualification visible even in a title-and-why-only client.
# D24: the level is stated PER DRUG. The old template put the best level on every drug in
# the list, so "guidance (level A) for amitriptyline, brivaracetam, citalopram ..." was
# false for each level-B drug in it, and `basis` repeated the same claim.
_PGX_WHY = "{phenotype} for {gene}; CPIC has prescribing guidance at {levels}"
_PGX_BASIS = ("CPIC guidance for {n} gene-drug pair(s) ({counts}); grades the guideline, "
              "not this genotype call")
_PGX_PLACEHOLDERS = ("{gene}", "{phenotype}", "{levels}", "{counts}", "{n}")
# D23(b): said on the insight itself, not only in the response notes.
_PGX_OTHER_GENE_RE = re.compile(r"; see the ([^;]*?) result in this response")
_PGX_ASSUMED_CAVEAT = ("phenotype_from_inference: no direct genotype call supports this "
                       "phenotype. Grade is capped at B and no action is assigned.")
# D14, machine-checkable: none of these stems may occur in the FIXED TEMPLATE TEXT of
# `title` and `why`. Phenotype and drug names are data, not wording (pgx_panel.json has
# `Decreased Function`, `Increased Function`, `Possible Decreased Function`), so the
# substituted values are removed before matching. "About a medicine" is not machine-
# checkable and is not tested; the token list is.
_PGX_FORBIDDEN_RE = re.compile(
    r"\b(?:change|adjust|dos(?:e|age|ing)|switch|avoid|stop|increas|decreas|reduc)\w*",
    re.IGNORECASE)
# D25: the gap note's count is READ FROM THE DATA, never typed. The old sentence said
# "two pharmacogenes ... VKORC1 (warfarin) and CYP4F2", which is a hand-maintained claim
# about a list that changes with the bundle and with `pgx.NOT_CALLABLE`.
_PGX_GAP_FALLBACK = ("some genes with CPIC guidance are not covered by discover; use "
                     "pharmacogenomics(gene=...) for them")


def _pgx_gap_note() -> str:
    """D17/D25. The genes with CPIC guidance that this server does not call at all, by
    count and name, from `pgx.NOT_CALLABLE`. Emitted whenever the pharmacogenomics source
    was evaluated, including when it raised, so the gap is never hidden by a failure —
    which is why it must not depend on that call's result."""
    try:
        from . import pgx  # Defer registration until server.py has loaded all adapters.
        names = sorted(pgx.NOT_CALLABLE)
    except Exception:                   # noqa: BLE001 — a note must never fail a call
        _log.exception("pharmacogenomics not-callable list unavailable")
        return _PGX_GAP_FALLBACK
    if not names:
        return _PGX_GAP_FALLBACK
    return (f"{len(names)} gene(s) with CPIC guidance are not called by this server at "
            f"all ({', '.join(names)}); pharmacogenomics() says why for each")


def _pgx_drug_list(drugs: Sequence[str]) -> str:
    shown = ", ".join(drugs[:_PGX_MAX_DRUGS])
    extra = len(drugs) - _PGX_MAX_DRUGS
    return f"{shown} and {extra} more" if extra > 0 else shown


def _pgx_level_phrase(pairs: Iterable[pgx.PgxDrug]) -> str:
    """D24: the level PER DRUG, never the best level applied to all. "level A for
    amitriptyline, brivaracetam, citalopram ... and 10 more" was false for every level-B
    drug in that list. -> "A for x and y; B for z", capped like the old drug list, with
    the best level first."""
    by_level: dict[str, set[str]] = {}
    for d in pairs:
        by_level.setdefault(d.level, set()).add(d.drug)
    parts = []
    for level in sorted(by_level, key=lambda v: _PGX_LEVEL_RANK[v]):
        parts.append(f"{level} for {_pgx_drug_list(sorted(by_level[level]))}")
    return "; ".join(parts)


def _pgx_level_counts(pairs: Iterable[pgx.PgxDrug]) -> str:
    """D24 for `basis`: the pair count AT EACH LEVEL, best level first."""
    by_level: dict[str, set[str]] = {}
    for d in pairs:
        by_level.setdefault(d.level, set()).add(d.drug)
    return ", ".join(f"{len(by_level[lv])} at level {lv}"
                     for lv in sorted(by_level, key=lambda v: _PGX_LEVEL_RANK[v]))


class _PhenotypeLookup(Protocol):
    def _phenotype_of(
        self, gd: pgx.GeneData, a: str, b: str,
    ) -> tuple[str, str | None, str | None, str | None]: ...


def _pgx_modal_allele_phenotype(
    gd: pgx.GeneData, pgx: _PhenotypeLookup,
) -> tuple[str | None, str | None]:
    """D35. The phenotype of the gene's MODAL ALLELE PAIRED WITH ITSELF, from the bundle's
    own CPIC allele frequencies: the allele that is the most frequent one in the largest
    number of CPIC population groups, homozygous.
    -> (phenotype, None) or (None, why it could not be determined).

    **This is NOT the population-typical phenotype**, and the earlier name and docstring
    claiming it was were wrong (D35). The modal allele's homozygote can be a minority of
    people: UGT1A1 `*1` is 0.361 in Europeans, so `*1/*1` is about 13 percent of them.
    Computing the actual population-typical phenotype would mean summing diplotype
    frequencies under an assumption about Hardy-Weinberg equilibrium and about independence
    between the defining sites, neither of which the bundle states, so it is not attempted.

    What makes the modal homozygote the right comparator here is a fact about THIS BUNDLE,
    not a property of the method: for every shipped gene it is also CPIC's own default
    comparator — the result the guideline treats as standard care. A bundle refresh could
    break that, which is why `ModalAllelePhenotypeTests` pins the answer for all eleven genes
    against the bundle rather than trusting the rule.

    DPYD shows how thin the margin is (D35). The bundle carries `Reference` as a key of
    `gd.freq` with an EMPTY frequency map, so the reference allele gets no votes at all and
    the winner is `c.85T>C (*9A)` (modal in 4 of 6 groups) over `c.1627A>G (*5)` (2). Both
    are normal-function alleles, so `*9A/*9A` yields Normal Metabolizer — the same answer
    as the reference pair — by luck rather than by design. If a bundle refresh gave DPYD
    reference a frequency, or made a reduced-function allele modal, the comparator would
    move and the pinning test would fail, which is the intended behaviour.

    It replaces `pgx._normal_phenotype`, the phenotype of the REFERENCE allele pair, which
    inverts CYP3A5: rs776746 is inverted on GRCh37, so the reference `*1` pair reads Normal
    Metabolizer while `*3` (No function) is the common allele at 0.924 in Europeans. The
    old rule called the ordinary result notable and the notable one ordinary — a genome
    with no call at that site was shown a grade-A "discuss with a clinician" card for
    `*3/*3` (0.857 of Europeans; specs/pharmacogenomics/research.md), while the expresser
    that CPIC's tacrolimus guidance is actually about got nothing.

    A tie between two alleles is NOT resolved: with no single modal allele the deck cannot
    say which result differs from standard care, so no insight is emitted and the gene is
    named in a response note (D23(a), second clause)."""
    votes: dict[str, int] = {}
    for pop in sorted({p for f in gd.freq.values() for p in f}):
        best: str | None = None
        best_f = -1.0
        for allele in gd.alleles:
            f = gd.freq.get(allele, {}).get(pop)
            if f is not None and f > best_f:
                best, best_f = allele, f
        if best is not None:
            votes[best] = votes.get(best, 0) + 1
    if not votes:
        return None, "the bundle carries no allele frequencies for it"
    ranked = sorted(votes.items(), key=lambda kv: (-kv[1], kv[0]))
    if len(ranked) > 1 and ranked[0][1] == ranked[1][1]:
        return None, ("no allele is the most common one in most populations "
                      f"({ranked[0][0]} and {ranked[1][0]} tie)")
    allele = ranked[0][0]
    phenotype = pgx._phenotype_of(gd, allele, allele)[2]
    if not phenotype:
        return None, (f"the bundle gives no phenotype for {allele}/{allele}, its "
                      "modal-allele pair")
    return phenotype, None


def _pgx_insight(g: pgx.PgxGene, bundle: pgx.Bundle, pgx: _PhenotypeLookup) -> Insight | None:
    """One `PgxGene` -> at most one insight (spec §5 inclusion rules), or None."""
    # 1. the phenotype is determined. `g.ambiguity` is NOT tested: it is also set when
    #    several diplotypes fit but all give the same phenotype, which is determined.
    #    Several candidate phenotypes (the conventional call) or a withheld phenotype are
    #    excluded, as is the single-site fallback (phenotype null, drugs listed).
    if not g.phenotype or len(g.phenotype_candidates) > 1:
        return None
    # 2. not indeterminate, and DIFFERENT FROM THE POPULATION-TYPICAL PHENOTYPE (D23(a)).
    #    A gene whose typical phenotype cannot be determined yields NO insight:
    #    "differs from None" must never turn an ordinary result into an insight.
    if g.phenotype == _PGX_INDETERMINATE:
        return None
    gd = bundle.genes.get(g.gene)       # .get: load_bundle moves malformed genes to
    if gd is None:                     # bundle.dropped, and PgxOut can carry genes
        return None                    # that are not in bundle.genes -> no KeyError
    typical, _why = _pgx_modal_allele_phenotype(gd, pgx)
    if typical is None or g.phenotype == typical:
        return None
    # 3. at least one CPIC A, A/B or B pair that applies to this phenotype.
    #    `applies_to_scores` (DPYD's activity-score path) is ignored: once rule 2 holds,
    #    any listed qualifying pair counts.
    pairs = [d for d in g.drugs if d.level in _PGX_LEVEL_RANK
             and (d.applies_to_phenotypes is None
                  or g.phenotype in d.applies_to_phenotypes)]
    if not pairs:
        return None
    best = min((d.level for d in pairs), key=lambda v: _PGX_LEVEL_RANK[v])
    title = _PGX_TITLE.format(gene=g.gene, phenotype=g.phenotype)
    support = g.discovery_support()
    if support is None:
        return None
    inferred = support == "inferred"
    grade = "B" if (inferred or best != "A") else "A"
    confidence = "moderate" if inferred and g.confidence == "high" else g.confidence
    caveats = [f"call_confidence:{confidence}"]
    why = _PGX_WHY.format(phenotype=g.phenotype, gene=g.gene, levels=_pgx_level_phrase(pairs))
    if inferred:
        caveats.append(_PGX_ASSUMED_CAVEAT)
        why = "Phenotype inferred without a direct genotype call. " + why
    if note := g.supplied_note():
        caveats.append(note)
    # D30: `pharmacogenomics()` says "see the ABCG2 result in this response", which is
    # true there and false here — the deck shows at most one pharmacogene per round and
    # may not show that gene at all. Point at the call that does have it.
    caveats += [_PGX_OTHER_GENE_RE.sub(r"; \1 is reported by pharmacogenomics()", c)
                for c in g.caveats if c not in caveats]
    return Insight(
        id=g.gene, kind="pharmacogene", source="cpic", title=title,
        why=why,
        gene=g.gene,
        evidence=Evidence(grade=grade,
                          basis=_CLAIM_PREFIX + _PGX_BASIS.format(
                              counts=_pgx_level_counts(pairs), n=len(pairs)),
                          pmids=[]),
        actionability="none" if inferred else _actionability("cpic"),
        sensitivity=_sensitivity("cpic", title=title, gene=g.gene),
        caveats=caveats, next=[f'pharmacogenomics(gene="{g.gene}")'])


def _discover_pgx(min_evidence: str) -> _LensResult:
    """At most one insight per gene, from ONE `pharmacogenomics()` evaluation (no new
    genome work). A `GenoscopeError` (bundle unavailable, genome error) propagates: the
    deck turns it into one "source unavailable" note, never a partial insight."""
    from . import pgx  # Defer registration until server.py has loaded all adapters.
    out = pgx._pharmacogenomics(None)
    bundle = pgx.load_bundle()
    cands, undetermined, no_comparison = [], [], []
    for g in out.genes:
        insight = _pgx_insight(g, bundle, pgx)
        if insight is not None:
            cands.append(insight)
            continue
        # D25 (Rule 11): a gene that produced no insight must say which of the two
        # reasons it was. "No candidates" on an upload where all eleven genes are
        # undetermined reads as "nothing to discuss", and "could not be determined from
        # this genome" is untrue of VKORC1, whose diplotype WAS called and which simply
        # has no CPIC phenotype to compare.
        if g.confidence == "not_determined":
            undetermined.append(g.gene)
            continue
        gd = bundle.genes.get(g.gene)
        if not g.phenotype or (gd is not None
                               and _pgx_modal_allele_phenotype(gd, pgx)[0] is None):
            no_comparison.append(g.gene)
    notes: list[str] = []
    if undetermined:
        notes.append(
            f"{len(undetermined)} pharmacogene(s) could not be determined from this "
            f"genome and are not shown here ({', '.join(sorted(undetermined))}); "
            "pharmacogenomics() shows which sites were read and which were not")
    if no_comparison:
        notes.append(
            f"{len(no_comparison)} pharmacogene(s) were called but have no "
            "standard-care phenotype in the reference bundle to compare against "
            f"({', '.join(sorted(no_comparison))}), so discover cannot say whether the "
            "result differs from ordinary care; pharmacogenomics(gene=...) reports them")
    kept, below_bar = [], []
    for insight in cands:
        grade = insight.evidence.grade
        assert grade is not None  # CPIC insight construction always assigns a grade.
        if finding_evidence.meets_minimum_grade(grade, min_evidence):
            kept.append(insight)
        else:
            below_bar.append(insight.id)
    kept.sort(key=discovery_ranking.pgx_key)
    # total_matches is the count AFTER the min_evidence filter, as every other source
    # reports it (`total = len(ordered)` / `len(eligible)` / `len(ranked)`).
    return _LensResult(kept, len(kept), len(below_bar), notes,
                       withheld_ids=below_bar)


# ─── fun lens: curated traits panel (fun-traits spec) ────────────────────────
_FUN_UNDETERMINED_ORDER = ("no_call", "unexpected_allele", "ref_mismatch",
                           "conflicting_rows", "no_coverage", "not_wgs",
                           "implausible_reference")
_FUN_CATEGORY_PHRASE = {"taste_food": "taste and food", "senses": "senses",
                        "sleep": "sleep", "sport": "sport", "appearance": "appearance",
                        "metabolism": "metabolism", "immunity": "immunity",
                        "blood_group": "blood group"}
# claim-evidence spec §3: the curated panel's grade is claim-level, so it carries the one
# shared `claim-level: ` prefix. The old wording ("not the paper-type proxy the other
# lenses use") is gone: CPIC and GWAS statements are claim-level too, so `fun` is no
# longer the exception, and the prefix would have said "claim-level" twice.
_FUN_BASIS_PREFIX = _CLAIM_PREFIX
_FUN_MODEL_UNDETERMINED_ORDER = _FUN_UNDETERMINED_ORDER + ("no_indel_evidence",
                                                           "all_sites_assumed")
_ANCESTRY_DECISIVE_MIN = 0.99   # see `_ancestry_decisive`
_ANCESTRY_DECISIVE_MAX_AFR = 0.01
_FUN_MODEL_REASON_TEXT = {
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
# A reference genotype read from a missing row: its caveat and the reason in the note.
_ASSUMED_REFERENCE = {
    "assumed_reference_no_coverage_track": "no coverage track to confirm it",
    "assumed_reference_estimated_coverage": ("only an estimate of the coverage there, made "
                                             "from the read depth of neighbouring calls"),
}


def _assumed_caveat(estimated: bool) -> str:
    return ("assumed_reference_estimated_coverage" if estimated
            else "assumed_reference_no_coverage_track")


@dataclass
class _SiteRes:
    kind: str                     # called | confirmed | assumed | unread | ref_mismatch
    copies: int = 0               # alt copies (0 for confirmed / assumed)
    reason: str | None = None     # unread reason token
    call_row: sqlite3.Row | None = None
    stored_chrom: str | None = None
    estimated: bool = False       # an assumption resting on estimated depth


@dataclass
class _ModelEval:
    outcome_key: str | None = None    # set for a determinate or an indeterminate outcome
    reason: str | None = None         # set for a non-determination
    sites: list[_SiteRes] = field(default_factory=list)         # _SiteRes per model site, in order
    forced_unread: list[str] = field(default_factory=list)  # unread rsids the outcome ignores
    call_rows: list[sqlite3.Row] = field(default_factory=list)
    assumed: list[str] = field(default_factory=list)
    confirmed: list[str] = field(default_factory=list)


def _classify_model_row(row: sqlite3.Row, site: _PanelEntry) -> str:
    """-> 'match' | 'ref_mismatch' | 'unexpected_allele' for a row overlapping `site`
    (spec "Site determination"): only the exact expected REF/ALT is a match."""
    R = (row["ref"] or "").upper()
    A = (row["alt"] or "").upper()
    if "," in A:
        return "unexpected_allele"
    if row["pos"] == site["pos"] and R == site["ref"]:
        return "match" if A == site["alt"] or A in genotype_calls.PLACEHOLDER_ALTS else "unexpected_allele"
    if (row["pos"] == site["pos"] and len(R) == 1 and R in "ACGT"
            and len(site["ref"]) == 1):
        return "ref_mismatch"
    return "unexpected_allele"


def _model_site_rows(gn: sqlite3.Connection, site: _PanelEntry) -> list[sqlite3.Row]:
    """Rows at the site or inside its span, plus calls from upstream that remove its base,
    weakest evidence first."""
    start = site["pos"] - coverage.SPAN_WINDOW
    end = site["pos"] + len(site["ref"]) - 1
    rows = genome_context.site_rows(gn, site["chrom"], start, end)
    return [r for r in rows if r["pos"] >= site["pos"]
            or ((span := replaced_span(r["pos"], r["ref"] or "", r["gt"])) and span[1] >= site["pos"])]


def _determine_model_site(
    gn: sqlite3.Connection, site: _PanelEntry, ctx: genome_context.GenotypeContext,
) -> _SiteRes:
    rows = _model_site_rows(gn, site)
    if not rows:
        g = genome_context.missing_row_geno(gn, site, ctx)
        if g.cls is None:
            return _SiteRes("unread", reason=g.reason)
        return _SiteRes("confirmed" if g.confirmed else "assumed", stored_chrom=g.stored_chrom,
                        estimated=g.estimated)
    kinds = [_classify_model_row(r, site) for r in rows]
    if "ref_mismatch" in kinds:
        return _SiteRes("ref_mismatch", reason="ref_mismatch")
    # A different unused SNP may accompany the observed SNP at this exact
    # position. It cannot supply a model call alone or excuse a spanning row.
    unexpected = [r for r, k in zip(rows, kinds, strict=True) if k == "unexpected_allele"]
    if unexpected and not (len(site["ref"]) == len(site["alt"]) == 1
                           and all(r["pos"] == site["pos"] and r["gt"] in ("0/0", "0|0")
                                   and genome_context.classify_site_row(r, site) == "match"
                                   for r in unexpected)):
        return _SiteRes("unread", reason="unexpected_allele")
    res = genome_context.reduce_matching_rows(rows, site["ref"], site["alt"])
    if isinstance(res, str):
        return _SiteRes("unread", reason=res)
    row, pair = res
    if unexpected and site["alt"] not in pair:
        return _SiteRes("unread", reason="unexpected_allele")
    return _SiteRes("called", copies=pair.count(site["alt"]), call_row=row,
                    stored_chrom=row["chrom"])


def _counter_values(model: _PanelEntry, copies: Mapping[str, int]) -> dict[str, int]:
    """name -> summed allele count; `copies` maps rsid -> alt copies (0..2)."""
    return {c["name"]: sum(copies[t["site"]] if t["allele"] == "alt"
                           else 2 - copies[t["site"]] for t in c["terms"])
            for c in model["counters"]}


def _apply_rule(model: _PanelEntry, counters: Mapping[str, int], pop: str | None) -> str:
    """Counter values -> outcome key (rule, then the ancestry gate for lookup rows)."""
    rule = model["rule"]
    if rule["type"] == "lookup":
        key = [counters[n] for n in rule["counters"]]
        row = next((r for r in rule["rows"] if r["when"] == key), None)
        if row is None:
            return rule["default"]
        return row.get("outcome_if_ancestry", {}).get(pop or "unknown", row["outcome"])
    v = counters[rule["counter"]]
    if rule["type"] == "thresholds":
        return [b for b in rule["bands"] if b["min"] <= v][-1]["outcome"]
    return rule["present"] if v >= 1 else rule["absent"]


def _resolve_unread(
    model: _PanelEntry, copies: Mapping[str, int], unread: Sequence[str], pop: str | None,
) -> str | None:
    """Outcome key if every 0/1/2 completion of the unread sites gives the same one."""
    combos: list[tuple[int, ...]] = [()]
    for _ in unread:
        combos = [c + (v,) for c in combos for v in range(3)]
    outs = {_apply_rule(model, _counter_values(model, {**copies, **dict(zip(unread, c, strict=True))}),
                        pop) for c in combos}
    return next(iter(outs)) if len(outs) == 1 else None


def _determine_model(
    gn: sqlite3.Connection, model: _PanelEntry,
    ctx: genome_context.GenotypeContext, pop: str | None,
) -> _ModelEval:
    """`pop` is the gate population (see `_discover_population`), not the display one."""
    sites = model["sites"]
    if any(len(s["ref"]) > 1 or len(s["alt"]) > 1 for s in sites):       # 1: indel evidence
        if not (ctx.looks_wgs(gn) and ctx.indel_evidence(gn)):
            return _ModelEval(reason="no_indel_evidence")
    res = [_determine_model_site(gn, s, ctx) for s in sites]             # 2: sites
    ev = _ModelEval(sites=res)
    resolved = list(zip(sites, res, strict=True))
    bad = next((s for s, r in resolved if r.kind == "ref_mismatch"), None)
    if bad is not None:                                                  # 3: hard stop
        if model["id"] not in genome_context.REF_MISMATCH_LOGGED:
            genome_context.REF_MISMATCH_LOGGED.add(model["id"])
            trait_panel.panel_log.error("panel model %s: genome REF disagrees with panel ref %s at "
                             "%s:%s; model not determined", model["id"], bad["ref"],
                             bad["chrom"], bad["pos"])
        ev.reason = "ref_mismatch"
        return ev
    ev.assumed = [s["rsid"] for s, r in resolved if r.kind == "assumed"]
    ev.confirmed = [s["rsid"] for s, r in resolved if r.kind == "confirmed"]
    ev.call_rows = [r.call_row for r in res if r.call_row is not None]
    if (any(p["type"] == "not_all_assumed" for p in model.get("pre_checks", []))
            and ev.assumed and not ev.call_rows and not ev.confirmed):   # 4: pre-check
        ev.reason = "all_sites_assumed"
        return ev
    copies = {s["rsid"]: r.copies for s, r in resolved if r.kind != "unread"}
    unread = [s["rsid"] for s, r in resolved if r.kind == "unread"]
    key = _resolve_unread(model, copies, unread, pop)                    # 5: monotone rule
    if key is None:
        reasons = {r.reason for r in res if r.kind == "unread"}
        ev.reason = next((t for t in _FUN_UNDETERMINED_ORDER if t in reasons), "no_call")
        return ev
    ev.outcome_key, ev.forced_unread = key, unread
    return ev


def _fun_pop_freq(pop: str | None, rsids: Sequence[str]) -> _Frequencies:
    """rsid -> {genotype label -> freq} in `pop`; {} without a population or table."""
    if not pop:
        return {}
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            if not has_table(sn, "pop_freq"):
                return {}
            ph = ",".join("?" * len(rsids))
            out: _Frequencies = {}
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *rsids]):
                out.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
            return out
    except NotFound:
        return {}


def _fun_corpus(pmids: Collection[str]) -> tuple[set[str], set[str], bool]:
    """-> (in_corpus set, retracted set, available). Plain `articles` lookup by pmid."""
    try:
        with retrieval.pubmed() as pm:
            ph = ",".join("?" * len(pmids))
            rows = pm.execute(f"SELECT pmid,retracted FROM articles WHERE pmid IN ({ph})",
                              sorted(pmids)).fetchall()
    except NotFound:
        return set(), set(), False
    found = {str(r["pmid"]) for r in rows}
    return found, {str(r["pmid"]) for r in rows if r["retracted"]}, True


def _curated_pmids(
    cited: list[str], retracted: Collection[str], caveats: list[str],
) -> list[str]:
    kept = [p for p in cited if p not in retracted]
    if len(kept) < len(cited):
        caveats.append("curated_citation_retracted")
    return kept


def _model_insight(
    model: _PanelEntry, ev: _ModelEval, pop: str | None,
    in_corpus: Collection[str], retracted: Collection[str],
) -> _RankedFun:
    """-> (sort key, Insight, assumption caveat) for one evaluated model (spec "Insight fields")."""
    evid = model["evidence"]
    outcome = model["outcomes"][ev.outcome_key] if ev.outcome_key is not None else None
    det = outcome is not None
    indeterminate = bool(outcome and outcome.get("indeterminate"))
    caveats = list(model["caveats"])
    call, outside, assumed = None, False, None
    if det:
        cqs = []
        for r in ev.call_rows:
            dp, gq = r["dp"], r["gq"]
            cqs.append(CallQuality(dp=dp, gq=gq, filter=r["filter"],
                                   low_confidence=call_quality.low_confidence(dp, gq, r["filter"])))
        if cqs:     # weakest: a low-confidence row first, then the lowest gq (no gq = weakest)
            call = min(cqs, key=lambda c: (not c.low_confidence,
                                           -1 if c.gq is None else c.gq))
            if call.low_confidence:
                caveats.append("low_confidence_call")
        if ev.assumed:
            assumed = _assumed_caveat(any(r.estimated for r in ev.sites))
            caveats.append(assumed)
            caveats.append("assumed_reference_sites: " + ", ".join(ev.assumed))
        if ev.confirmed:
            caveats.append("confirmed_reference_by_coverage")
        if ev.forced_unread:
            caveats.append("unread_sites_do_not_change_outcome: "
                           + ", ".join(ev.forced_unread))
        unknown_anc = pop is None
        outside = unknown_anc or pop not in model["populations"]
        if outside:
            caveats.append("ancestry_unknown" if unknown_anc
                           else "outside_established_ancestry")
    pmids = _curated_pmids(evid["pmids"], retracted, caveats)
    nxt = []
    if outcome is not None:
        sentence = outcome["sentence"]
        called = [(s, r) for s, r in zip(model["sites"], ev.sites, strict=True) if r.kind == "called"]
        nxt = [f"query_variant(chrom={r.stored_chrom!r}, pos={s['pos']})"
               for s, r in called[:3]]
        lit = next((p for p in pmids if p in in_corpus), None)
        if lit:
            nxt.append(f"search_literature(pmid={lit!r})")
        if indeterminate:
            caveats.append("indeterminate_result")
    else:
        assert ev.reason is not None  # An unresolved model always records the reason.
        sentence = f"Not determined: {_FUN_MODEL_REASON_TEXT[ev.reason]}."
        caveats.append(f"not_determined_{ev.reason}")
    low = bool(call and call.low_confidence)
    ins = Insight(
        id=model["id"], kind="trait", source="curated_panel",
        title=f"{model['title']}: " + (outcome["label"] if outcome is not None else "not determined"),
        why=(f"A curated {_FUN_CATEGORY_PHRASE[model['category']]} prediction from "
             f"{len(model['sites'])} DNA sites that you can check against your own "
             f"experience (curated evidence grade {evid['grade']})."),
        gene=model.get("gene"), genotype=None, rarity=None,
        evidence=Evidence(grade=evid["grade"], basis=_FUN_BASIS_PREFIX + evid["basis"],
                          pmids=pmids),
        actionability=_actionability("curated_panel", model["id"]),
        sensitivity=_sensitivity("curated_panel", title=model["title"],
                                 gene=model.get("gene"), rsid=model["id"]),
        call=call, caveats=caveats, clump_size=1, next=nxt,
        outcome=sentence,
        self_check=model["self_check"] if det and not indeterminate else None,
        category=model["category"])
    key = discovery_ranking.fun_key(not det or indeterminate, low, outside,
                                    evid["grade"], model["file_index"])
    return key, ins, assumed


def _is_undetermined(ins: Insight) -> bool:
    """A panel insight the genome could not resolve, by its structured caveat token (not
    by note text). `highlights` and `actionable` leave these out (spec §4.1)."""
    return any(c.startswith("not_determined_") for c in ins.caveats)


@dataclass
class _PanelSelection:
    traits: list[_PanelEntry] = field(default_factory=list)
    models: list[_PanelEntry] = field(default_factory=list)
    withheld_ids: list[str] = field(default_factory=list)


def _select_panel(
    panel: trait_panel.Panel, minimum: str, only_ids: Collection[str] | None,
) -> _PanelSelection:
    """Apply lens scope before the grade floor. Keep the loader's unique ID order."""
    selected = _PanelSelection()
    for entries, kept in ((panel.traits, selected.traits), (panel.models, selected.models)):
        for entry in entries:
            if only_ids is not None and entry["id"] not in only_ids:
                continue
            if finding_evidence.meets_minimum_grade(entry["evidence"]["grade"], minimum):
                kept.append(entry)
            else:
                selected.withheld_ids.append(entry["id"])
    return selected


@dataclass
class _PanelResults:
    frequencies: _Frequencies
    traits: list[tuple[_PanelEntry, genome_context.Genotype]] = field(default_factory=list)
    models: list[tuple[_PanelEntry, _ModelEval]] = field(default_factory=list)
    undetermined: dict[str | None, int] = field(default_factory=dict)


def _evaluate_panel(
    selection: _PanelSelection, pop: str | None, gate_pop: str | None,
) -> _PanelResults:
    """Read genotypes once. Only multi-site models retain undetermined results."""
    sites = ([t["snp"] for t in selection.traits]
             + [s for m in selection.models for s in m["sites"]])
    if not sites:
        return _PanelResults({})
    freqs = _fun_pop_freq(pop, [s["rsid"] for s in sites])
    ctx = genome_context.GenotypeContext()
    for sn in sites:
        if len(sn["ref"]) > 1 or len(sn["alt"]) > 1:    # no single-base label for an indel
            continue
        f = freqs.get(sn["rsid"], {}).get(f"{sn['ref']};{sn['ref']}")
        if f is not None:
            ctx.ref_freq[sn["rsid"]] = f
    results = _PanelResults(freqs)
    with closing(config.connect_ro("genome")) as gn:
        for t in selection.traits:
            g = genome_context.determine_genotype(gn, t, ctx)
            if g.cls is None:
                results.undetermined[g.reason] = results.undetermined.get(g.reason, 0) + 1
            else:
                results.traits.append((t, g))
        results.models = [(m, _determine_model(gn, m, ctx, gate_pop)) for m in selection.models]
    return results


def _undetermined_notes(
    results: _PanelResults, pop: str | None, held_back_wording: bool,
) -> list[str]:
    notes = []
    undetermined = results.undetermined
    model_und: dict[str | None, int] = {}
    for _, e in results.models:
        if e.outcome_key is None:
            model_und[e.reason] = model_und.get(e.reason, 0) + 1
    n_und = sum(undetermined.values())
    if n_und:
        parts = ", ".join(f"{r}: {undetermined[r]}" for r in _FUN_UNDETERMINED_ORDER
                          if undetermined.get(r))
        notes.append(f"{n_und} panel trait(s) could not be determined from this genome "
                     "(no-call, conflicting calls, an unexpected allele, a reference base "
                     "that disagrees with the panel, or no coverage at the site) and are "
                     f"not shown ({parts})")
    if undetermined.get("not_wgs"):
        notes.append(f"{undetermined['not_wgs']} trait(s) were not determined because this "
                     "upload does not look like a whole genome, so a missing variant row "
                     "cannot be read as reference")
    if undetermined.get("implausible_reference"):
        notes.append(f"{undetermined['implausible_reference']} trait(s) were not "
                     "determined because the genome has no variant row at the site but "
                     f"the reference genotype is rare in {pop} ancestry, so a missed call "
                     "is more likely than a true reference genotype")
    if model_und:
        parts = ", ".join(f"{r}: {model_und[r]}" for r in _FUN_MODEL_UNDETERMINED_ORDER
                          if model_und.get(r))
        n_mu = sum(model_und.values())
        notes.append(
            f"{n_mu} model(s) were not determined from this genome and are not shown "
            f"here; discover(lens='fun') lists them ({parts})" if held_back_wording else
            f"{n_mu} model(s) were not determined from this genome and are listed after "
            f"every result with a determinate outcome ({parts})")
    return notes


def _trait_insight(
    t: _PanelEntry, g: genome_context.Genotype, pop: str | None, freqs: _Frequencies,
    in_corpus: Collection[str], retracted: Collection[str],
) -> _RankedFun:
    """Render a resolved single-site trait in the same ranking as model insights."""
    snp, ev = t["snp"], t["evidence"]
    out = t["outcomes"][g.cls]
    caveats = list(t["caveats"])
    call = None
    if g.call_row is not None:
        r = g.call_row
        dp, gq = r["dp"], r["gq"]
        call = CallQuality(dp=dp, gq=gq, filter=r["filter"],
                           low_confidence=call_quality.low_confidence(dp, gq, r["filter"]))
        if call.low_confidence:
            caveats.append("low_confidence_call")
    assumed = _assumed_caveat(g.estimated) if g.assumed else None
    if assumed:
        caveats.append(assumed)
    elif g.confirmed:
        caveats.append("confirmed_reference_by_coverage")
    unknown_anc = pop is None
    outside = unknown_anc or pop not in t["populations"]
    if outside:
        caveats.append("ancestry_unknown" if unknown_anc
                       else "outside_established_ancestry")
    rarity = None
    gmap = freqs.get(snp["rsid"])
    if gmap:
        assert pop is not None and g.genotype is not None
        label = g.genotype.strip("()")
        af = gmap.get(label, 0.0) or 0.0
        if af <= 0:
            caveats.append("genotype_not_in_population_table")
        else:
            rarity = Rarity(population=pop, genotype_freq=af,
                            phrase=rarity_text.rarity_phrase(af, pop))
    pmids = _curated_pmids(ev["pmids"], retracted, caveats)
    nxt = []
    if g.stored_chrom is not None:
        nxt.append(f"query_variant(chrom={g.stored_chrom!r}, pos={snp['pos']})")
    lit = next((p for p in pmids if p in in_corpus), None)
    if lit:
        nxt.append(f"search_literature(pmid={lit!r})")
    ins = Insight(
        id=snp["rsid"], kind="trait", source="curated_panel",
        title=f"{t['title']}: {out['label']}",
        why=(f"A well-replicated {_FUN_CATEGORY_PHRASE[t['category']]} trait you can "
             "check against your own experience (curated evidence grade "
             f"{ev['grade']})."),
        gene=t.get("gene"), genotype=g.genotype, rarity=rarity,
        evidence=Evidence(grade=ev["grade"], basis=_FUN_BASIS_PREFIX + ev["basis"],
                          pmids=pmids),
        actionability=_actionability("curated_panel", t["id"]),
        sensitivity=_sensitivity("curated_panel", title=t["title"],
                                 gene=t.get("gene"), rsid=snp["rsid"]),
        call=call, caveats=caveats, clump_size=1, next=nxt,
        outcome=out["sentence"], self_check=t["self_check"], category=t["category"])
    key = discovery_ranking.fun_key(False, bool(call and call.low_confidence),
                                    outside, ev["grade"], t["file_index"])
    return key, ins, assumed


def _discover_fun(
    pop: str | None, gate_pop: str | None, min_evidence: str, limit: int, offset: int,
    only_ids: Collection[str] | None = None, held_back_wording: bool = False,
) -> _LensResult:
    """`only_ids` restricts the panel to those entry ids BEFORE grading and genotype
    determination, so `actionable`'s counts and undetermined notes are scoped to the
    entries that lens can ever show (spec §7). `held_back_wording` swaps the
    model-undetermined note for the one the decks need, where those insights are not
    shown at all (spec §4.1)."""
    panel = trait_panel.load_panel()
    if panel.fatal:
        return _LensResult([], 0, 0, [f"fun panel unavailable: {panel.fatal}; the other "
                                      "lenses are unaffected"], unavailable=panel.fatal)
    notes = []
    if panel.skipped:
        notes.append(f"{len(panel.skipped)} panel entries were skipped as malformed ("
                     + ", ".join(f"{i}: {r}" for i, r in panel.skipped)
                     + "); the rest are shown")
    selection = _select_panel(panel, min_evidence, only_ids)
    withheld = len(selection.withheld_ids)
    results = _evaluate_panel(selection, pop, gate_pop)
    notes.extend(_undetermined_notes(results, pop, held_back_wording))

    all_pmids = ({p for t, _ in results.traits for p in t["evidence"]["pmids"]}
                 | {p for m, _ in results.models for p in m["evidence"]["pmids"]})
    in_corpus, retracted, _avail = (_fun_corpus(all_pmids) if all_pmids
                                    else (set(), set(), False))
    ranked = [_trait_insight(t, g, pop, results.frequencies, in_corpus, retracted)
              for t, g in results.traits]
    ranked.extend(_model_insight(m, e, pop, in_corpus, retracted) for m, e in results.models)
    ranked.sort(key=lambda x: x[0])
    total = len(ranked)
    insights = [i for _, i, _ in ranked[offset:offset + limit]]
    for caveat, why in _ASSUMED_REFERENCE.items():
        n_assumed = sum(1 for _, _, assumed in ranked if assumed == caveat)
        if n_assumed:
            notes.append(f"{n_assumed} result(s) assume a homozygous-reference genotype "
                         f"because the genome has no variant at the site and {why} "
                         f"(caveat {caveat})")
    shortfall: list[str] = []
    if withheld and len(insights) < limit:
        _shortfall(notes, shortfall,
                   f"{withheld} more candidates graded below {min_evidence} were "
                   "withheld; pass min_evidence='B' to include them")
    if total == 0 and not results.undetermined and not withheld:
        _shortfall(notes, shortfall,
                   "no candidates for lens 'fun': the panel has no valid entries")
    return _LensResult(insights, total, withheld, notes, shortfall_notes=shortfall,
                       withheld_ids=selection.withheld_ids,
                       page_order=ordered_digest((i.kind, i.id) for _, i, _ in ranked))


# ─── lens 'highlights' (the default) and lens 'actionable' (spec §6, §7) ─────
_HIGHLIGHT_SOURCES = ("fun", "surprising", "pharmacogenomics", "good_news",
                      "polygenic_extremes")        # D9: the fixed deck order
_ACTIONABLE_SOURCES = ("pharmacogenomics", "fun")
_DECK_SOURCE_LIMIT = 25     # each source is cut here BEFORE the deck is built (§6 step 2)
_HIGHLIGHTS_LIMIT = 8       # D8; every other lens keeps 5
_LENS_LIMIT = 5
_LOWER_GRADE = {"A": "B", "B": "C", "C": "D"}
_CLINICAL_NEXT = "clinical_variants()"


@dataclass
class _DeckResult:
    """What `highlights`/`actionable` hand back: they resolve the population themselves
    (once, before the sources run), so they return it with the rest."""
    insights: list[Insight]
    total_matches: int
    withheld_below_evidence: int
    notes: list[str]
    next: list[str]
    population: str | None
    population_source: str | None
    base_rate: BaseRate | None = None
    page_order: bytes = b""
    revision: str | None = None


def _deck_withheld(results: Mapping[str, _LensResult]) -> int:
    """D30. DISTINCT ids withheld below the bar across the deck's sources. `surprising`
    and `good_news` grade the same SNPedia candidate set, so the plain sum reported the
    same rsID twice and the deck said more was held back than existed. A source that
    reports no ids (none do today, but the field is optional) still contributes its
    count."""
    ids: set[str] = set()
    extra = 0
    for r in results.values():
        if r.withheld_ids is None:
            extra += r.withheld_below_evidence
        else:
            ids |= set(r.withheld_ids)
    return len(ids) + extra


def _deck_withheld_note(w: int, min_evidence: str) -> str:
    """At 'D' the count stands alone -- see `_withheld_note`."""
    if min_evidence == "D":
        return f"{w} more candidate(s) were withheld"
    return (f"{w} more candidate(s) graded below {min_evidence} were withheld; pass "
            f"min_evidence='{_LOWER_GRADE[min_evidence]}' to include them")


def _deck_prelude(population: str | None) -> _PopulationContext:
    """Spec §6 step 0 and the ACMG load. Both must fail the WHOLE call: each source opens
    the genome itself and `_discover_population` swallows genome errors, so without the
    up-front check a missing genome would return five "source unavailable" notes and an
    empty, non-error deck; and `_sensitivity` is called inside every source, so a broken
    acmg_sf.json would do the same. -> what `_discover_population` returns."""
    with closing(config.connect_ro("genome")):
        pass
    _acmg_genes()
    return _discover_population(population, "surprising")


def _deck_run(
    name: str, min_evidence: str, pop: str | None, has_pf: bool,
    gate_pop: str | None, only_ids: Collection[str] | None,
) -> _LensResult:
    if name == "fun":
        return _discover_fun(pop, gate_pop, min_evidence,
                             10 ** 9 if only_ids else _DECK_SOURCE_LIMIT, 0,
                             only_ids=only_ids, held_back_wording=True)
    if name == "pharmacogenomics":
        return _discover_pgx(min_evidence)
    if name == "polygenic_extremes":
        return _discover_prs(pop, min_evidence, _DECK_SOURCE_LIMIT, 0)
    return _discover_genotype_lenses(name, min_evidence, pop, has_pf,
                                     _DECK_SOURCE_LIMIT, 0)


def _deck_sources(
    names: Iterable[str], min_evidence: str, pop: str | None, has_pf: bool,
    gate_pop: str | None, only_ids: Collection[str] | None = None,
) -> tuple[dict[str, _LensResult], list[tuple[str, str]]]:
    """Run each source in the fixed order. -> (results by name, [(name, message)]).
    A `GenoscopeError` — or the fun panel's own unusable result, which does not raise —
    makes that source unavailable and the deck carries on (spec §6 step 3). Undetermined
    panel insights are dropped here: they are reported through the degrade note instead
    (spec §4.1)."""
    results, unavailable = {}, []
    for name in names:
        try:
            r = _deck_run(name, min_evidence, pop, has_pf, gate_pop, only_ids)
        except GenoscopeError as e:
            unavailable.append((name, e.message))
            continue
        except Exception as e:          # noqa: BLE001 — D27
            # A zero-byte or corrupt prs.db raises sqlite3.DatabaseError, not
            # GenoscopeError, and the default call turned that into an opaque ToolError
            # with no message the model could act on. The GWAS and pharmacogenomics
            # readers already degrade here; every source now does.
            _log.exception("discover source %s failed", name)
            unavailable.append((name, f"unreadable ({type(e).__name__})"))
            continue
        if r.unavailable is not None:
            unavailable.append(("fun", r.unavailable))
            continue
        r.insights = [i for i in r.insights if not _is_undetermined(i)]
        results[name] = r
    return results, unavailable


def _deck_notes(
    names: Iterable[str], results: Mapping[str, _LensResult],
    unavailable: Iterable[tuple[str, str]],
) -> list[str]:
    """The shared head of both decks' note list: one note per unavailable source, then
    the KEPT degrade notes. A source's own shortfall notes are dropped — each is computed
    against that source's 25-item list, not the deck's page, so the deck replaces them
    with its own counts. The split is structural (`shortfall_notes`), never a substring
    match on note text."""
    notes = [f"{name} source unavailable: {msg}" for name, msg in unavailable]
    for name in names:
        r = results.get(name)
        if r is None:
            continue
        # D30: de-duplicated. `surprising` and `good_news` read the same tables, so a
        # degrade note such as "citation tables unavailable" arrived twice in one
        # response, reading as two separate problems.
        notes += [n for n in r.notes
                  if n not in r.shortfall_notes and n not in notes]
    return notes


def _discover_highlights(
    min_evidence: str, population: str | None, limit: int, offset: int,
) -> _DeckResult:
    """The default lens (D13): a short, varied deck, round-robin over the five sources.

    D49 (owner) REMOVES the `serious` hold-back that D9 added.
    The deck shows what its sources find, whatever each item's `sensitivity`; nothing is
    dropped for being heavy, so there is no held-back count, no note about one and no
    `next` pointing at where to see them.
    `sensitivity` is still computed and reported on every insight (it is a label a caller
    can sort or filter on, and it tells an assistant how to introduce an item), and the
    `min_evidence` grade floor is unchanged."""
    pop, src, pop_notes, has_pf, gate_pop = _deck_prelude(population)
    results, unavailable = _deck_sources(_HIGHLIGHT_SOURCES, min_evidence, pop, has_pf,
                                         gate_pop)
    interleaved = discovery_ranking.round_robin(
        [results[n].insights for n in _HIGHLIGHT_SOURCES if n in results])
    total = len(interleaved)
    page = interleaved[offset:offset + limit]
    w = _deck_withheld(results)
    notes = list(pop_notes) + _deck_notes(_HIGHLIGHT_SOURCES, results, unavailable)
    # D30: the deck shows polygenic insights too, so when ancestry could not be inferred
    # it must say which reference panel the percentiles are against; only
    # `polygenic_extremes` said so before.
    if pop is None and any(i.kind == "polygenic_score" for i in page):
        notes.append(_FALLBACK_PANEL_NOTE)
    gwas = next((results[n].gwas_note for n in _HIGHLIGHT_SOURCES
                 if n in results and results[n].gwas_note), None)
    if gwas:                      # once, though two sources look the mirror up
        notes.append(gwas)
    notes.append(_pgx_gap_note())  # D17, always: the gap is named, never a result
    truncated = [n for n in _HIGHLIGHT_SOURCES
                 if n in results and results[n].total_matches > _DECK_SOURCE_LIMIT]
    if truncated:
        notes.append(f"{', '.join(truncated)}: more than {_DECK_SOURCE_LIMIT} eligible "
                     f"items; the deck covers the top {_DECK_SOURCE_LIMIT} of each source")
    if w:
        notes.append(_deck_withheld_note(w, min_evidence))
    if total == 0 and w == 0 and not unavailable:
        notes.append("no candidates in any highlights source")
    prs = results.get("polygenic_extremes")
    base = (prs.base_rate if prs is not None
            and any(i.kind == "polygenic_score" for i in page) else None)
    return _DeckResult(page, total, w, notes, [], pop, src, base_rate=base,
                       revision=prs.revision if prs else None,
                       page_order=ordered_digest((i.kind, i.id) for i in interleaved))


def _discover_actionable(
    min_evidence: str, population: str | None, limit: int, offset: int,
) -> _DeckResult:
    """Only insights a source this server reads defines an action for. `serious` items are
    NOT held back (D16): a caller that asks for actionable items by name has asked for
    exactly these, and hiding an item meant for a conversation with a clinician defeats
    the lens. Each one carries its own `sensitivity`."""
    pop, src, pop_notes, has_pf, gate_pop = _deck_prelude(population)
    # The panel is cut to the lifestyle ids BEFORE grading and genotype determination, so
    # the other 18 entries are neither counted below min_evidence nor reported as
    # undetermined for a lens that could never show them (spec §7).
    results, unavailable = _deck_sources(_ACTIONABLE_SOURCES, min_evidence, pop, has_pf,
                                         gate_pop, only_ids=_LIFESTYLE_PANEL_IDS)
    insights = discovery_ranking.rank_actionable(
        [results[n].insights for n in _ACTIONABLE_SOURCES if n in results])
    total = len(insights)
    page = insights[offset:offset + limit]
    w = _deck_withheld(results)
    notes = list(pop_notes) + _deck_notes(_ACTIONABLE_SOURCES, results, unavailable)
    notes.append(_pgx_gap_note())
    if w and len(page) < limit:
        notes.append(_deck_withheld_note(w, min_evidence))
    if total == 0 and w == 0 and not unavailable:
        notes.append("no candidates for lens 'actionable'")
    # D3: one fixed entry, unconditional. `discover` never asks clinvar.db whether that
    # tool would find anything.
    return _DeckResult(page, total, w, notes, [_CLINICAL_NEXT], pop, src,
                       page_order=ordered_digest((i.kind, i.id) for i in insights))


@mirror_worker()
def _discover(
    lens: str, min_evidence: str, population: str | None, limit: int, offset: int,
) -> DiscoverOut:
    """Blocking worker for `discover`; arguments are already validated/normalised."""
    if lens in ("highlights", "actionable"):
        try:
            d = (_discover_highlights if lens == "highlights"
                 else _discover_actionable)(min_evidence, population, limit, offset)
        except GenoscopeError:
            raise                    # already structured (no genome, for instance)
        except Exception as e:       # noqa: BLE001 — D27: never an opaque ToolError
            # The per-source catch in `_deck_sources` handles a source that cannot be
            # read; this catches the deck's own prelude, which reads snpedia.db for
            # population inference and so has no source to be degraded away.
            _log.exception("discover deck %s failed", lens)
            raise GenoscopeError(
                f"a data file this deck reads is unreadable ({type(e).__name__}); "
                f"lens {lens!r} cannot be built from it",
                suggestion="rebuild or restore the catalog, or try "
                           "discover(lens='fun')") from e
        notes = list(d.notes)
        insights = d.insights
        base = d.base_rate if any(i.kind == "polygenic_score" for i in insights) else None
        out = DiscoverOut(
            total_matches=d.total_matches, lens=lens, population=d.population,
            population_source=d.population_source, min_evidence=min_evidence,
            withheld_below_evidence=d.withheld_below_evidence, insights=insights,
            base_rate=base, notes=notes, next=d.next)
        out._page_order = d.page_order
        out._revision = d.revision
        return out
    pop, src, notes, has_pf, gate_pop = _discover_population(population, lens)
    base = None
    try:
        if lens == "polygenic_extremes":
            r = _discover_prs(pop, min_evidence, limit, offset)
            base = r.base_rate
        elif lens == "fun":
            r = _discover_fun(pop, gate_pop, min_evidence, limit, offset)
        else:
            r = _discover_genotype_lenses(lens, min_evidence, pop, has_pf, limit, offset)
    except GenoscopeError:
        raise               # already structured: the lens has nothing else to show
    except Exception as e:  # noqa: BLE001 — D27: never an opaque ToolError
        _log.exception("discover lens %s failed", lens)
        raise GenoscopeError(
            f"a data file this lens reads is unreadable ({type(e).__name__}); "
            f"lens {lens!r} cannot be built from it",
            suggestion="rebuild or restore the catalog, or try another lens") from e
    lens_notes = list(r.notes)
    if r.gwas_note:                     # single lenses: after the lens's own notes
        lens_notes.append(r.gwas_note)
    all_notes = notes + lens_notes
    out = DiscoverOut(
        total_matches=r.total_matches, lens=lens, population=pop, population_source=src,
        min_evidence=min_evidence, withheld_below_evidence=r.withheld_below_evidence,
        insights=r.insights, base_rate=base, notes=all_notes, next=[])
    out._page_order = r.page_order
    out._revision = r.revision
    return out


async def discover(lens: str = "highlights", min_evidence: str = "D",
                   population: str | None = None, limit: int | None = None,
                   offset: int = 0) -> DiscoverOut:
    lens_n = (lens or "").strip().lower()
    if lens_n not in _DISCOVER_LENSES:
        raise GenoscopeError(f"invalid lens {lens!r}; choose one of "
                             f"{list(_DISCOVER_LENSES)}")
    ev = (min_evidence or "").strip().upper()
    if ev not in trait_rules.GRADE_ORDER:
        raise GenoscopeError(f"invalid min_evidence {min_evidence!r}; choose one of "
                             f"{list(trait_rules.GRADE_ORDER)}")
    pop = None
    if population:
        pop = str(population).strip().upper()
        if pop not in ancestry_inference.SUPERPOPS:
            raise GenoscopeError(f"invalid population {population!r}; choose one of "
                                 f"{list(ancestry_inference.SUPERPOPS)}")
    if limit is None:
        limit = _HIGHLIGHTS_LIMIT if lens_n == "highlights" else _LENS_LIMIT
    limit = max(1, min(int(limit), _DISCOVER_LIMIT_MAX))
    offset = max(0, int(offset))
    return await asyncio.to_thread(_discover, lens_n, ev, pop, limit, offset)
