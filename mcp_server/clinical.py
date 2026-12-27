"""`clinical_variants`: the ClinVar pathogenic / likely pathogenic variants found in the
genome (specs/clinical-variants/spec.md; decisions D1-D17 are binding).

The genome is joined to `data/clinvar.db` (built by build_clinvar.py) exactly on
(chrom, pos, ref, alt), never by rsID. Every word the tool says is a fixed template in
this module: the interpretation vocabulary, caveats, ACMG rule notes and the fixed
statement / cannot-see texts. Nothing is model-generated.

Honesty rules enforced here: 0-star records are never reported or counted (D1, D15);
"carrier" is said only under interpretation row 8 (D5); findings in SENSITIVE_GENES are
returned by an ordinary call (D29 withdrew the second gate: include_sensitive defaults to
True) and are hidden only when the caller passes include_sensitive=False, and then nothing
derived from a hidden finding (ids, partners, counts other than held_back.sensitive_genes
on the unfiltered query, notes) is emitted (D7, D18, D19); a filtered query with the gate
closed carries one fixed sentence and no count (D14, D18). The withheld condition name of
D26 has its own opt-in, show_withheld_condition_names=True, which unredacts that name on
findings the tool already shows and changes nothing else: the gate still keys on the
record's own genes (D28), and is reached only by a caller who closed it.
"""

from __future__ import annotations

import asyncio
import json
import logging
import re
import sqlite3
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from contextlib import closing
from dataclasses import dataclass, field
from itertools import groupby
from typing import ClassVar, Literal, NamedTuple, NotRequired, TypeGuard, TypedDict, TypeVar

from pydantic import BaseModel

from . import config
from .app import mcp
from .call_quality import clear_winner, independent_references, low_confidence
from .errors import GenoscopeError, NotFound
from .genome_context import looks_like_wgs
from .genotype_calls import PLACEHOLDER_ALTS
from .page_sources import ordered_digest
from .schemas import CallQuality, Capped, ErrorOut
from .sqlite_checks import has_columns
from .summary_checks import LIVE_NOTE, NO_RSID_NOTE, sex_check
from .tool_guard import tool_guard
from .variant_stats import PAR_GRCH37, fold_stats, meta_values, stored_stats, variant_stats

_log = logging.getLogger("genoscope.acmg")

ACMG_PATH = config.ACMG_PATH

# ─── fixed texts ─────────────────────────────────────────────────────────────
STATEMENT = (
    "ClinVar release {date}. Whole-genome sequencing calls matched by position and "
    "alleles to ClinVar's pathogenic and likely pathogenic variants.")

CANNOT_SEE = (
    "Copy-number and structural variants (deletions or duplications of whole exons or "
    "genes).",
    "Repeat expansions (for example Huntington's disease).",
    "Sites where the reference genome itself carries the variant: not assessed in this "
    "version (factor V Leiden is the best-known example).",
    "Regions that short reads call poorly (for example the CFTR poly-T region, the "
    "homopolymer and pseudogene regions).",
    "Variants ClinVar has not classified, classified as uncertain or conflicting, or "
    "that are not yet known are not shown.",
)

SOURCE_NOTE = (
    "Source: ClinVar (Landrum et al., Nucleic Acids Res 2025;53:D1313-D1321), release "
    "{date}. Inheritance: GenCC (CC0), run {gencc}. ACMG SF v3.3 (Lee et al., Genet Med "
    "2025;27:101454).")

INTERPRETATION_TEXT = {
    "risk_allele_low_penetrance": (
        "ClinVar records this variant as pathogenic with low penetrance: many people who "
        "have it never develop the condition. The number of copies and the modes of "
        "inheritance are listed beside it."),
    "mitochondrial_variant": (
        "This is a variant in mitochondrial DNA, which is inherited from the mother. How "
        "many of the mitochondrial copies carry it (heteroplasmy) was not measured."),
    "x_linked_hemizygous": (
        "Only one X chromosome copy is present at this position. For a variant linked to "
        "an X-linked condition, one copy is usually enough for the condition to show."),
    "x_linked_heterozygous": (
        "A single copy of a variant on the X chromosome, linked to an X-linked condition. "
        "In a person with two X chromosomes, expression varies and can be absent or mild; "
        "a single copy in a person with one X chromosome is unexpected and the call should "
        "be rechecked."),
    "two_variants_phase_unknown": (
        "Two different pathogenic or likely pathogenic variants were found in this gene. "
        "They could be on the same copy of the gene or on different copies, and short-read "
        "data cannot tell which. Only if they are on different copies is the person likely "
        "to be affected by a recessive condition."),
    "consistent_with_affected": (
        "Two copies (or the only X copy) of a variant ClinVar links to a recessive or "
        "X-linked condition. This is consistent with the condition being present."),
    "dominant_variant_present": (
        "One copy is enough to be associated with the condition. Whether, when and how "
        "severely it shows (penetrance) varies from person to person."),
    "carrier": (
        "A carrier finding: one copy of a variant linked to a recessive condition, in a "
        "gene with no dominant condition recorded. A single copy usually causes no "
        "condition. It matters for family planning."),
    "single_variant_recessive_or_dominant_unclear": (
        "This gene is linked to both recessive and dominant conditions, so a single copy "
        "may have no effect or may be relevant to health; these data cannot tell which. "
        "The modes of inheritance are listed beside the finding."),
    "inheritance_not_determined": (
        "The modes of inheritance found for this gene (listed beside the finding, if any) "
        "do not allow a reading of this call: none are recorded, or they are ones this "
        "tool does not interpret, or they do not say which one applies to this variant, or "
        "the call is uncertain. No claim is made about whether one copy matters."),
}

# Fixed order (spec "Caveats"); one sentence each. None may contain the word "carrier".
CAVEAT_TEXT = {
    "low_confidence_call": (
        "The call has weak support (low read depth, low genotype quality or a failed "
        "filter)."),
    "low_penetrance": (
        "ClinVar marks this variant as low penetrance: many people who have it never "
        "develop the condition."),
    "common_variant": (
        "ClinVar's population data put this variant at 1% or more: it is either a known "
        "low-penetrance allele or a doubtful classification."),
    "heteroplasmy": (
        "Mitochondrial variants can be present in only some copies; a diploid-style "
        "genotype may understate or overstate the true level."),
    "x_het_in_male": (
        "Two different alleles were called on the X chromosome in a genome inferred male; "
        "outside the pseudoautosomal regions that is implausible, so the call should be "
        "rechecked."),
    "half_call": (
        "One copy of the variant was seen and the other allele was not called, so the "
        "number of copies is uncertain."),
    "multi_allelic_gt": (
        "The genotype at this site also carries another alternative allele; one copy of "
        "this variant is reported."),
    "partner_below_min_stars": (
        "Another variant in this gene has fewer stars than min_stars, so it is not shown "
        "as a finding; it still counts for the two-variant reading and its ClinVar id is "
        "listed."),
    "partner_call_low_confidence": (
        "The other variant in this gene has a low-confidence call, so the two-variant "
        "reading is uncertain."),
    "single_submitter": (
        "A single submitter classified this variant using published criteria (1 star); "
        "one claim is weaker evidence than several labs agreeing."),
    "condition_not_specified": (
        "No submitter named a specific condition for this classification."),
    "acmg_rule_note": None,   # the text is the gene's ACMG rule note (RULE_NOTES)
}
CAVEAT_ORDER = tuple(CAVEAT_TEXT)

RULE_NOTES = {
    "any_plp": ("For this gene ACMG SF reports any pathogenic or likely pathogenic "
                "variant."),
    "any_plp_missense_needs_evidence": (
        "For this gene ACMG SF reports a missense-only variant only with supporting "
        "evidence of heart disease, which these data cannot show."),
    "truncating_only": (
        "For this gene ACMG SF reports only truncating variants (frameshift, nonsense or "
        "canonical splice site); this variant is not one."),
    "two_plp_variants": (
        "For this recessive gene ACMG SF reports only two pathogenic or likely pathogenic "
        "variants, or two copies of one; a single copy is not reportable."),
    "xl_any_plp": ("For this X-linked gene ACMG SF reports hemizygous, homozygous and "
                   "heterozygous variants."),
    "xl_not_single_het": ("For this X-linked gene ACMG SF does not report a single "
                          "heterozygous variant."),
    "specific_variant_homozygous": (
        "For this gene ACMG SF reports only two copies of one specific variant "
        "(p.C282Y, NM_000410.3:c.845G>A); other variants and a single copy are not "
        "reportable."),
}
ACMG_RULES = frozenset(RULE_NOTES)
# D22: truncating_only when ClinVar records no consequence (rule result null).
NO_CONSEQUENCE_NOTE = (
    "Molecular consequence not recorded in ClinVar: whether this variant is truncating "
    "(the only kind ACMG SF reports for this gene) cannot be told.")
# D21: the variant's own ClinVar conditions are recessive-only in GenCC, while the ACMG
# entry for the gene is for a dominant condition (rule result null).
RECESSIVE_CONDITION_NOTE = (
    "The ClinVar condition for this variant is recessive, while the ACMG entry for this "
    "gene is for a dominant condition, so ACMG reportability is not determined here.")
ACMG_INHERITANCE = frozenset({"AD", "AR", "XL", "SD"})
_TRUNCATING = frozenset({"frameshift_variant", "nonsense", "stop_gained",
                         "splice_donor_variant", "splice_acceptor_variant"})

REVIEW_STATUS_PLAIN = {
    1: "a single submitter, using published criteria",
    2: "several labs agree, using published criteria",
    3: "reviewed by an expert panel",
    4: "a practice guideline",
}
SIGNIFICANCE = {"P": "Pathogenic", "LP": "Likely pathogenic",
                "P/LP": "Pathogenic/Likely pathogenic"}

# The gated set (D7, kept by D29 as a caller's choice rather than a default). BRCA1/BRCA2
# follow the FDA-authorised consumer BRCA report (research §7). The others are adult-onset
# neurodegeneration genes with no effective prevention, where a person may reasonably
# prefer not to know -- which is why `include_sensitive=False` still withholds this exact
# set for a conversation that asks for that. `GBA` is the legacy symbol of GBA1 (an alias,
# so a catalog built from an older symbol set still hides it), not an addition to the list.
SENSITIVE_GENES = frozenset({
    "BRCA1", "BRCA2",
    "LRRK2", "GBA1", "GBA", "PRNP", "APP", "PSEN1", "PSEN2", "MAPT", "GRN", "SNCA",
    "SOD1", "TARDBP", "FUS",
})
SENSITIVE_NOTE = (
    "{n} finding(s) in genes that carry a second opt-in were not shown.")
# D14: the one response to gene=<sensitive symbol> with the gate closed. Identical
# whether or not a finding exists; carries no count.
SENSITIVE_GENE_QUERY_NOTE = (
    "Findings in this gene are shown only with include_sensitive=True.")
# D18: any other filtered query (gene= or acmg_only=True) with the gate closed. Depends
# only on the caller's arguments, never on whether a hidden finding exists.
FILTERED_SENSITIVE_NOTE = (
    "Findings in genes that carry a second opt-in are neither shown nor counted in a "
    "filtered query; {call} shows them.")
ACMG_DEGRADED_NOTE = "the ACMG list could not be loaded; ACMG status is not shown"
NO_GENCC_NOTE = "no GenCC inheritance data in this catalog"
NON_WGS_NOTE = ("this genome does not look like whole-genome sequencing (array or "
                "exome-like): a site with no row cannot be read as 'not carried'")
_BUILD_HINT = ("build it with `python build_clinvar.py --download --download-gencc`, or "
               "set $CLINVAR_DB")
_UNSPECIFIED = frozenset({"not_provided", "not_specified", "not provided",
                          "not specified"})
_CONDITION_NOT_SPECIFIED = "condition not specified"
# D26. ClinVar condition names sometimes name a gene other than the record's own, so a
# gate-closed response printed `BRCA2` (on LINC00373, NALF1, TMEM132E) and `APP` (on a
# legitimate 2-star SPG11 record) unasked. The gate keys on the record's genes, so the
# finding is kept and only the name that names the gene is withheld, with its condition
# ids: `MedGen:CN377758` resolves straight back to "BRCA2-related cancer predisposition".
_SENSITIVE_WORD_RE = re.compile(
    r"\b(" + "|".join(sorted(SENSITIVE_GENES, key=len, reverse=True)) + r")\b",
    re.IGNORECASE)
# D28: the phrase names the NARROW opt-in. Pointing a reader at include_sensitive=True to
# satisfy a curiosity about one name would open the whole gate -- a far bigger step than
# the one asked for, and the one thing the gate exists to make deliberate.
_CONDITION_WITHHELD = ("condition name withheld: it names a gene that carries a second "
                       "opt-in; show_withheld_condition_names=True shows the name")


def names_sensitive_gene(text: str | None) -> bool:
    """True when `text` names a sensitive gene as a whole word (D26). Case-insensitive,
    but never inside a longer symbol: "NOTBRCA2X" is not a match, "BRCA2-related" is."""
    return text is not None and _SENSITIVE_WORD_RE.search(text) is not None


def withheld(name: str | None, redact: bool) -> str | None:
    """A ClinVar condition name as it may be shown (D26). Used at every point where a
    condition name reaches the output: the conditions list and the inheritance list.
    `redact` is the D26 decision, not the gate: it is false once either opt-in is given
    (D28), and it only ever applies to a finding the sensitive gate already let through."""
    return _CONDITION_WITHHELD if redact and names_sensitive_gene(name) else name



_REQUIRED_COLUMNS = {
    "meta": ("key", "value"),
    "variants": ("id", "chrom", "pos", "ref", "alt", "variation_id", "allele_id", "rsid",
                 "sig_class", "low_penetrance", "other_terms", "review_status", "stars",
                 "consequence", "af_exac", "af_tgp", "af_esp"),
    "variant_genes": ("variant_id", "ord", "symbol", "gene_id"),
    "variant_conditions": ("variant_id", "ord", "name", "mondo", "medgen"),
    "gencc": ("gene", "mondo", "moi"),
}
_CHROM_ORDER = {f"chr{i}": i for i in range(1, 23)} | {"chrX": 23, "chrY": 24, "chrM": 25}
# Display order only. A single ALT index never establishes two autosomal copies.
_SORT_FIRST = frozenset({"homozygous", "hemizygous", "haploid"})
_S_CLASS = frozenset({"heterozygous", "half_call"})
_LIMIT_MAX = 25

# The order is the order a call string writes them; the D28 opt-in goes last so the order
# the spec works through (gene, acmg_only, min_stars, include_sensitive) is unchanged.
# D29 flipped `include_sensitive` to True, which inverts which value a call string shows:
# every string here is built from the caller's NON-default arguments, so the value now
# worth echoing is `include_sensitive=False` (the caller closing the gate), and the call
# that opens it again is the default call with that argument dropped.
_DEFAULTS = {"gene": None, "acmg_only": False, "min_stars": 1, "include_sensitive": True,
             "show_withheld_condition_names": False}


# ─── ACMG list ───────────────────────────────────────────────────────────────
class _SpecificVariant(TypedDict):
    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    hgvs: str


class _AcmgGene(TypedDict):
    gene: str
    phenotype: str
    added: str
    rule: str
    inheritance: str
    variant: NotRequired[_SpecificVariant]


class _RuleContext(TypedDict):
    consequence: set[str]
    zygosity: str
    has_partner: bool
    chrom: str
    pos: int
    ref: str
    alt: str


@dataclass(frozen=True)
class Acmg:
    version: str
    citation: dict[str, object]
    genes: dict[str, _AcmgGene]


_AcmgKey = tuple[str, config.CatalogText]
_ACMG_CACHE: tuple[_AcmgKey, Acmg | None] | None = None


def _load_acmg() -> Acmg | None:
    """The bundled ACMG SF list, validated; None (degraded) when missing or invalid, with
    an error logged. Cached by reference contents; never raises, never runs at import."""
    global _ACMG_CACHE
    path = ACMG_PATH
    key = (path, config.catalog_text(path))
    cached = _ACMG_CACHE
    if cached is not None and cached[0] == key:
        return cached[1]
    acmg, problem = _read_acmg(path, key[1])
    if problem:
        _log.error("ACMG list not loaded (%s): %s", path, problem)
    _ACMG_CACHE = (key, acmg)
    return acmg


def _complete_variant(v: object) -> TypeGuard[_SpecificVariant]:
    return (isinstance(v, dict)
            and all(isinstance(v.get(k), str) and v.get(k)
                    for k in ("rsid", "chrom", "ref", "alt", "hgvs"))
            and type(v.get("pos")) is int)


def _read_acmg(path: str, source: config.CatalogText | None = None) -> tuple[Acmg | None, str | None]:
    source = source or config.catalog_text(path)
    if source.error == "FileNotFoundError":
        return None, "file not found"
    if source.error:
        return None, f"unreadable or invalid JSON ({source.error})"
    try:
        data: object = json.loads(source.text)
    except (OSError, UnicodeDecodeError, ValueError, RecursionError) as e:
        return None, f"unreadable or invalid JSON ({type(e).__name__})"
    if not isinstance(data, dict):
        return None, "top level is not an object"
    version, citation, genes = data.get("version"), data.get("citation"), data.get("genes")
    if not isinstance(version, str) or not version.strip():
        return None, "missing version"
    if not isinstance(citation, dict) or not isinstance(citation.get("text"), str):
        return None, "missing citation"
    if not isinstance(genes, list) or not genes:
        return None, "missing genes list"
    out: dict[str, _AcmgGene] = {}
    for i, g in enumerate(genes):
        if not isinstance(g, dict):
            return None, f"gene #{i} is not an object"
        sym = g.get("gene")
        if not isinstance(sym, str) or not sym.strip():
            return None, f"gene #{i} has no symbol"
        if sym in out:
            return None, f"duplicate gene {sym}"
        phenotype, added = g.get("phenotype"), g.get("added")
        if not isinstance(phenotype, str) or not isinstance(added, str):
            return None, f"{sym}: phenotype/added missing"
        inheritance, rule = g.get("inheritance"), g.get("rule")
        if not isinstance(inheritance, str) or inheritance not in ACMG_INHERITANCE:
            return None, f"{sym}: inheritance {inheritance!r} not in closed set"
        if not isinstance(rule, str) or rule not in ACMG_RULES:
            return None, f"{sym}: rule {rule!r} not in closed set"
        entry = _AcmgGene(gene=sym, phenotype=phenotype, added=added,
                          inheritance=inheritance, rule=rule)
        if rule == "specific_variant_homozygous":
            v = g.get("variant")
            if not _complete_variant(v):
                return None, f"{sym}: specific_variant_homozygous needs a complete variant"
            entry["variant"] = v
        out[sym] = entry
    return Acmg(version, citation, out), None


def acmg_rule_met(rule: str, entry: _AcmgGene, ctx: _RuleContext) -> bool | None:
    """One ACMG gene's reporting rule for one finding. `ctx`: consequence (set of SO
    names), zygosity, chrom, pos, ref, alt, has_partner (a same-gene partner exists)."""
    zyg = ctx["zygosity"]
    cons = ctx["consequence"]
    if rule == "any_plp":
        return True
    if rule == "any_plp_missense_needs_evidence":
        return None if ("missense_variant" in cons and not cons & _TRUNCATING) else True
    if rule == "truncating_only":
        if not cons:
            return None          # D22: no consequence recorded, cannot be told
        return bool(cons & _TRUNCATING)
    if rule == "two_plp_variants":
        return zyg == "homozygous" or (zyg in _S_CLASS and ctx["has_partner"])
    if rule == "xl_any_plp":
        return True     # hemizygous, homozygous and heterozygous are all reportable
    if rule == "xl_not_single_het":
        return zyg in ("hemizygous", "homozygous") or ctx["has_partner"]
    if rule == "specific_variant_homozygous":
        v = entry["variant"]
        same = (ctx["chrom"], ctx["pos"], ctx["ref"], ctx["alt"]) == (
            v["chrom"], v["pos"], v["ref"].upper(), v["alt"].upper())
        return same and zyg == "homozygous"
    raise ValueError(f"unknown ACMG rule {rule!r}")


# ─── genotype, chromosome class, sex ─────────────────────────────────────────
def parse_gt(gt: str | None) -> tuple[str | None, list[str], bool]:
    """-> (zygosity | None, caveats, nocall). The matched catalog ALT is index 1 of the
    (split) genome row. None when index 1 is absent; `nocall` marks a `.` in such a gt."""
    s = (gt or "").strip()
    parts = s.replace("|", "/").split("/") if s else []
    if not parts or "1" not in parts:
        return None, [], "." in parts or not parts
    if len(parts) == 1:
        return "haploid", [], False
    if len(parts) != 2:
        return "heterozygous", ["multi_allelic_gt"], False
    a, b = parts
    if a == b == "1":
        return "homozygous", [], False
    other = b if a == "1" else a
    if other == "0":
        return "heterozygous", [], False
    if other == ".":
        return "half_call", ["half_call"], False
    return "heterozygous", ["multi_allelic_gt"], False


def chrom_class(chrom: str, pos: int) -> str:
    """`X` = non-PAR chrX; `Mt` = chrM; `A` = everything else (autosomes, PAR, chrY)."""
    if chrom == "chrM":
        return "Mt"
    if chrom == "chrX":
        if any(lo <= pos <= hi for lo, hi in PAR_GRCH37["X"]):
            return "A"
        return "X"
    return "A"


def apply_sex(zygosity: str, cclass: str, male: bool) -> tuple[str, list[str]]:
    """-> (zygosity, caveats). On non-PAR X: a haploid call is always hemizygous; a
    male's `1/1` is hemizygous; a male's heterozygous call gets `x_het_in_male`."""
    if cclass != "X":
        return zygosity, []
    if zygosity == "haploid" or (male and zygosity == "homozygous"):
        return "hemizygous", []
    if male and zygosity == "heterozygous":
        return zygosity, ["x_het_in_male"]
    return zygosity, []


# ─── inheritance and interpretation ──────────────────────────────────────────
_Gencc = dict[str, list[tuple[str | None, str]]]


class _Modes(NamedTuple):
    matched: set[str]
    all_modes: set[str]
    inheritance: list[InheritanceEntry]
    conflicts: set[str]


def compute_modes(genes: Iterable[str], conditions: list[tuple[str, str | None]],
                  gencc_by_gene: _Gencc, acmg: Acmg | None) -> _Modes:
    """Step 8. `genes`: symbols; `conditions`: [(name, mondo)]; `gencc_by_gene`: symbol ->
    [(mondo, moi)]. -> (M, G, inheritance list, D21 conflict symbols). ACMG genes
    contribute only their bundled inheritance to M, except under D21; their
    disease-level GenCC modes are listed and stay in G. The gene-level fallback applies
    only when all GenCC modes agree. Every mode in G is listed (D23)."""
    M: set[str] = set()
    G: set[str] = set()
    inh: list[InheritanceEntry] = []
    conflicts: set[str] = set()
    conds: Iterable[tuple[str | None, str | None]] = conditions or [(None, None)]
    dom = {"AD", "SD"}

    def add(entry: InheritanceEntry) -> None:
        if entry not in inh:
            inh.append(entry)
    for sym in genes:
        rows = gencc_by_gene.get(sym, [])
        gene_modes = {moi for _, moi in rows}
        entry = acmg.genes.get(sym) if acmg else None
        G |= gene_modes
        if entry:
            G.add(entry["inheritance"])
        disease_modes = set()
        for name, mondo in conds:
            cmodes = sorted({moi for m, moi in rows if mondo and m == mondo})
            if cmodes:
                add(InheritanceEntry(condition=name, gene=sym, modes=cmodes,
                                     source="gencc_condition"))
                disease_modes |= set(cmodes)
                if not entry:
                    M |= set(cmodes)
            elif not entry and len(gene_modes) == 1:
                M |= gene_modes
                add(InheritanceEntry(condition=name, gene=sym, modes=sorted(gene_modes),
                                     source="gencc_gene"))
        if entry:
            M.add(entry["inheritance"])
            add(InheritanceEntry(condition=entry["phenotype"], gene=sym,
                                 modes=[entry["inheritance"]], source="acmg"))
            # D21: the variant's own conditions are recessive-only in a dominant ACMG
            # gene -> their modes join M (never "one copy is enough"), rule is null.
            if entry["inheritance"] in dom and disease_modes and not disease_modes & dom:
                M |= disease_modes
                conflicts.add(sym)
        # D23: every GenCC mode that can shape the wording (it is in G) is listed.
        listed = {m for e in inh if e.gene == sym for m in e.modes}
        if gene_modes - listed:
            add(InheritanceEntry(gene=sym, modes=sorted(gene_modes),
                                 source="gencc_gene_all_modes"))
    return _Modes(M, G, inh, conflicts)


def interpret(cclass: str, zygosity: str, M: Iterable[str], G: Iterable[str],
              has_partner: bool, low_penetrance: bool) -> str:
    """The closed interpretation table (spec): rows 1-10, first match wins; total."""
    M, G = set(M), set(G)
    dom = {"AD", "SD"}
    m_dom = bool((M and M <= dom) or (not M and G and G <= dom))
    mixed = "AR" in G and bool(G & dom)
    S = zygosity in _S_CLASS
    if low_penetrance:
        return "risk_allele_low_penetrance"
    if cclass == "Mt":
        return "mitochondrial_variant"
    if cclass == "X" and zygosity in ("hemizygous", "haploid"):
        return "x_linked_hemizygous"
    if cclass == "X" and S and "XL" in M:
        return "x_linked_heterozygous"
    if S and has_partner and not m_dom:
        return "two_variants_phase_unknown"
    if zygosity in ("homozygous", "hemizygous") and (
            "AR" in M or (cclass == "X" and "XL" in M)):
        return "consistent_with_affected"
    if m_dom:
        return "dominant_variant_present"
    if zygosity == "heterozygous" and cclass != "X" and M and G <= {"AR"}:
        return "carrier"
    if S and mixed:
        return "single_variant_recessive_or_dominant_unclear"
    return "inheritance_not_determined"


def caveats_for(tokens: Iterable[str]) -> list[str]:
    """The given caveat tokens in the fixed order, each once."""
    have = set(tokens)
    unknown = have - set(CAVEAT_ORDER)
    if unknown:
        raise ValueError(f"unknown caveat token(s) {sorted(unknown)}")
    return [t for t in CAVEAT_ORDER if t in have]


def is_common(afs: Iterable[float | None]) -> bool:
    vals = [a for a in afs if a is not None]
    return bool(vals) and max(vals) >= 0.01


# ─── call strings ────────────────────────────────────────────────────────────
def _call_args(args: Mapping[str, object]) -> list[str]:
    out = []
    for k in _DEFAULTS:
        v = args.get(k)
        if v == _DEFAULTS[k] or (k == "gene" and not v):
            continue
        out.append(f"{k}={v!r}")
    return out


def held_back_call(args: Mapping[str, object], change: Mapping[str, object]) -> str:
    """The caller's non-default arguments, in `_DEFAULTS` order, with exactly one gate
    changed; limit and offset never included. `args` must carry every `_DEFAULTS` key."""
    a = dict(args)
    a.update(change)
    return f"clinical_variants({', '.join(_call_args(a))})"


# ─── models ──────────────────────────────────────────────────────────────────
class ClinicalGene(BaseModel):
    symbol: str
    gene_id: int | None = None
    on_acmg_list: bool | None = None
    acmg_inheritance: str | None = None
    acmg_rule: str | None = None
    acmg_rule_met: bool | None = None
    acmg_rule_note: str | None = None


class ClinicalCondition(BaseModel):
    name: str
    mondo: str | None = None
    medgen: str | None = None


class ClinVarRef(BaseModel):
    variation_id: int
    allele_id: int | None = None
    url: str
    also_variation_ids: list[int] = []


class InheritanceEntry(BaseModel):
    condition: str | None = None
    gene: str
    modes: list[str]
    source: str     # gencc_condition | gencc_gene | gencc_gene_all_modes | acmg


class ClinicalFinding(BaseModel):
    # No by_id_hint on purpose (spec): the oversize path falls back to the generic text.
    id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    rsid: str | None = None
    genes: list[ClinicalGene]
    conditions: list[ClinicalCondition]
    significance: str
    low_penetrance: bool
    other_terms: list[str] = []
    stars: int
    review_status: str
    review_status_plain: str
    molecular_consequence: list[str] = []
    zygosity: str
    gt: str | None = None
    call: CallQuality
    clinvar: ClinVarRef
    inheritance: list[InheritanceEntry] = []
    interpretation: str
    interpretation_text: str
    # Claim-level evidence grade (claim-evidence spec §10, D4): what ClinVar's own
    # reviewers said about THIS variant's classification, not a paper-type proxy.
    # A for 3-4 stars, B for 2, C for 1; capped at B when `low_penetrance` is set,
    # because a low-penetrance record is a weaker claim about the carrier whatever the
    # review status. Independent of `discover`'s grades.
    grade: str
    basis: str
    acmg_reportable: bool
    same_gene_partners: list[int] = []
    caveats: list[str] = []
    caveat_text: list[str] = []
    next: list[str] = []


class HeldBack(BaseModel):
    below_min_stars: int = 0
    sensitive_genes: int = 0
    below_min_stars_call: str | None = None
    sensitive_genes_call: str | None = None


class AcmgSummary(BaseModel):
    version: str
    genes_on_list: int
    reportable_findings: int


class Filters(BaseModel):
    min_stars: int
    gene: str | None = None
    acmg_only: bool
    include_sensitive: bool
    show_withheld_condition_names: bool = False

    @property
    def gene_key(self) -> str | None:
        return self.gene.upper() if self.gene else None

    @property
    def narrowed(self) -> bool:
        return bool(self.gene) or self.acmg_only

    @property
    def sensitive_query(self) -> bool:
        return not self.include_sensitive and self.gene_key in SENSITIVE_GENES

    def accepts(self, symbols: set[str], acmg: Acmg | None) -> bool:
        """Apply the same gene and ACMG narrowing to findings and conflict notes."""
        if self.gene_key and self.gene_key not in {s.upper() for s in symbols}:
            return False
        return not self.acmg_only or (acmg is not None and not symbols.isdisjoint(acmg.genes))


class SexCheckOut(BaseModel):
    inferred: str | None = None


class ClinicalVariantsOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "findings"
    COUNT_FIELD: ClassVar[str | None] = "returned"
    clinvar_release: str
    catalog_built_at: str | None = None
    gencc_run_date: str | None = None
    total_matches: int
    returned: int
    offset: int
    filters: Filters
    held_back: HeldBack
    acmg: AcmgSummary | None = None
    sex_check: SexCheckOut | None = None
    statement: str
    cannot_see: list[str]
    findings: list[ClinicalFinding]
    notes: list[str] = []
    next: list[str] = []

    def page_hook(self, call: str) -> None:
        self.next = [*self.next, call]


# ─── pipeline ────────────────────────────────────────────────────────────────
_JOIN_SQL = (
    # Seek the next distinct contig in the genome's (chrom, pos) index. Normalize
    # only these labels so both sides of the subsequent join can use their indexes.
    "WITH RECURSIVE names(stored) AS ("
    "SELECT min(chrom) FROM main.variants UNION ALL "
    "SELECT (SELECT min(chrom) FROM main.variants WHERE chrom > names.stored) "
    "FROM names WHERE stored IS NOT NULL) "
    "SELECT gv.rowid AS g_rowid, cv.chrom AS chrom, gv.pos AS pos, gv.rsid AS g_rsid, "
    "gv.gt AS gt, gv.dp, gv.gq, gv.filter, upper(gv.alt) <> cv.alt AS placeholder, "
    "cv.id AS cid, cv.variation_id AS variation_id, cv.allele_id AS allele_id, "
    "cv.rsid AS c_rsid, cv.ref AS ref, cv.alt AS alt, cv.sig_class AS sig_class, "
    "cv.low_penetrance AS low_penetrance, cv.other_terms AS other_terms, "
    "cv.review_status AS review_status, cv.stars AS stars, "
    "cv.consequence AS consequence, cv.af_exac AS af_exac, cv.af_tgp AS af_tgp, "
    "cv.af_esp AS af_esp "
    # Use ClinVar's canonical label for chromosome class, grouping and ACMG rules.
    "FROM names CROSS JOIN c.variants cv ON cv.chrom = CASE "
    "WHEN upper(names.stored) IN ('M','MT','CHRM','CHRMT') THEN 'chrM' "
    "WHEN upper(substr(names.stored,1,3)) = 'CHR' THEN 'chr' || upper(substr(names.stored,4)) "
    "ELSE 'chr' || upper(names.stored) END "
    "CROSS JOIN main.variants gv ON gv.chrom = names.stored AND gv.pos = cv.pos "
    "AND upper(gv.ref) = cv.ref AND (upper(gv.alt) = cv.alt OR "
    f"(gv.gt IN ('0/0','0|0') AND upper(gv.alt) IN {tuple(sorted(PLACEHOLDER_ALTS))})) "
    "WHERE cv.stars >= 1 "          # 0-star records are never read (D1, D15)
    "ORDER BY cv.chrom, cv.pos, cv.ref, cv.alt")


_T = TypeVar("_T")


def _chunks(seq: list[_T], n: int = 500) -> Iterator[list[_T]]:
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


class _Observation(TypedDict):
    gt: str | None
    dp: int | None
    gq: int | None
    filter: str | bytes | None  # decode only for a visible call (D27)
    placeholder: bool
    g_rsid: str | None


class _Location(NamedTuple):
    chrom: str
    pos: int
    ref: str
    alt: str


@dataclass(frozen=True)
class _Record:
    cid: int
    variation_id: int
    allele_id: int | None
    rsid: str | None
    sig_class: str
    low_penetrance: bool
    other_terms: list[str]
    review_status: str
    stars: int
    consequence: list[str]
    frequencies: tuple[float | None, ...]


@dataclass
class _Match:
    """One allele with its selected observation and merged catalog annotations."""
    loc: _Location
    observation: _Observation
    zygosity: str
    gt_caveats: list[str]
    primary: _Record
    cids: list[int]
    also_ids: list[int]
    genes: list[tuple[str, int | None]] = field(default_factory=list)
    conditions: list[tuple[str, str | None, str | None]] = field(default_factory=list)

    @property
    def genome_rsid(self) -> str | None:
        rsid = self.observation["g_rsid"]
        return rsid if rsid and rsid.lower().startswith("rs") else None

    @property
    def rsid(self) -> str | None:
        return self.primary.rsid or self.genome_rsid


_EventKind = Literal["no_call", "conflicting", "resolved"]


@dataclass
class _Event:
    kind: _EventKind
    stars: int
    cids: list[int]
    symbols: set[str] = field(default_factory=set)


@dataclass
class _Visible:
    """Only matches past the sensitive gate acquire quality and partners (D19, D27)."""
    match: _Match
    cclass: str
    zygosity: str
    caveats: list[str]
    call: CallQuality
    partners: dict[str, list[_Visible]] = field(default_factory=dict)


@dataclass(frozen=True)
class _Catalog:
    path: str
    release: str
    built_at: str | None
    gencc_run_date: str | None
    gencc_empty: bool


def _unknown_build() -> GenoscopeError:
    return GenoscopeError("the ClinVar catalog is unreadable or from an unknown build",
                          entity="clinvar", suggestion=_BUILD_HINT)


def _required(value: object, kind: type[_T]) -> _T:
    """Check SQLite storage types at the boundary, before interpreting a record."""
    if not isinstance(value, kind):
        raise _unknown_build()
    return value


def _optional(value: object, kind: type[_T]) -> _T | None:
    return None if value is None else _required(value, kind)


def _open_catalog() -> _Catalog:
    """Validate the catalog. NotFound when missing; base
    GenoscopeError when unreadable or of an unknown build (tables, columns,
    schema_version, release). Never an empty answer."""
    try:
        cv = config.connect_ro("clinvar")
    except NotFound:
        raise NotFound("the ClinVar catalog is not available on this server",
                       entity="clinvar", suggestion=_BUILD_HINT) from None
    try:
        with closing(cv):
            tables = {_required(r[0], str) for r in cv.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            if not set(_REQUIRED_COLUMNS) <= tables:
                raise _unknown_build()
            for table, cols in _REQUIRED_COLUMNS.items():
                if not has_columns(cv, table, *cols):
                    raise _unknown_build()
            meta = {_required(r[0], str): _optional(r[1], str)
                    for r in cv.execute("SELECT key, value FROM meta")}
            release = meta.get("clinvar_release")
            if not release or meta.get("schema_version") != "1":
                raise _unknown_build()
            gencc_empty = cv.execute("SELECT 1 FROM gencc LIMIT 1").fetchone() is None
    except sqlite3.DatabaseError:
        raise _unknown_build() from None
    return _Catalog(config.clinvar_db_path(), release, meta.get("built_at"),
                    meta.get("gencc_run_date"), gencc_empty)


def _sex_inferred(gn: sqlite3.Connection, notes: list[str]) -> str | None:
    """`sex_check(...).inferred` from stored stats, else the live scan (noted)."""
    meta = meta_values(gn)
    stats = stored_stats(gn, meta.get("genome_summary_stats"))
    if stats is None:
        stats = variant_stats(gn)
        notes.append(LIVE_NOTE)
    _, sx, _ = fold_stats(stats, no_rsid_note=NO_RSID_NOTE)
    return sex_check(sx, meta.get("subject_sex")).inferred


def _concordant_key(
    row: _Observation,
) -> tuple[bool, bool, int | None, bool, int | None, str, str | None, str]:
    """Keep the weakest support for equivalent genotypes, regardless of row order."""
    dp, gq = row["dp"], row["gq"]
    return (not low_confidence(dp, gq, row["filter"]), gq is not None, gq,
            dp is not None, dp, str(row["filter"]), row["gt"], str(row["g_rsid"]))


def _resolve_genotype(rows: Iterable[_Observation]) -> tuple[_Observation | None, _EventKind | None]:
    """Return one genome row and an optional reason to include in the notes."""
    calls, placeholders, genotypes, nocall = [], [], set(), False
    for row in rows:
        if row["placeholder"]:
            placeholders.append(row)
            continue
        zyg, _, missing = parse_gt(row["gt"])
        nocall |= missing
        gt = (row["gt"] or "").strip().replace("|", "/")
        if zyg is not None or gt in ("0", "0/0"):
            calls.append(row)
            genotypes.add(tuple(sorted(gt.split("/"))))
    if not calls:
        return None, "no_call" if nocall else None
    if placeholders and any("1" in gt for gt in genotypes):
        refs = independent_references(placeholders, calls)
        if refs:
            calls.extend(refs)
            genotypes.add(("0", "0"))
    if len(genotypes) == 1:
        return (min(calls, key=_concordant_key) if len(calls) > 1 else calls[0]), None
    winner = clear_winner(calls)
    if winner is None:
        return None, "conflicting"
    return calls[winner], "resolved"


def _location(row: sqlite3.Row) -> _Location:
    return _Location(_required(row["chrom"], str), _required(row["pos"], int),
                     _required(row["ref"], str), _required(row["alt"], str))


def _record(row: sqlite3.Row) -> _Record:
    consequence = _optional(row["consequence"], str) or ""
    terms = _optional(row["other_terms"], str) or ""
    return _Record(
        cid=_required(row["cid"], int), variation_id=_required(row["variation_id"], int),
        allele_id=_optional(row["allele_id"], int), rsid=_optional(row["c_rsid"], str),
        sig_class=_required(row["sig_class"], str),
        low_penetrance=bool(_required(row["low_penetrance"], int)),
        other_terms=[t for t in terms.split("|") if t],
        review_status=_required(row["review_status"], str), stars=_required(row["stars"], int),
        consequence=[c for c in consequence.split(",") if c],
        frequencies=tuple(_optional(row[k], float) for k in ("af_exac", "af_tgp", "af_esp")))


def _observation(row: sqlite3.Row) -> _Observation:
    filt: object = row["filter"]
    if filt is not None and not isinstance(filt, (str, bytes)):
        raise _unknown_build()
    return _Observation(gt=_optional(row["gt"], str), dp=_as_count(row["dp"]),
                        gq=_as_count(row["gq"]), filter=filt,
                        placeholder=bool(_required(row["placeholder"], int)),
                        g_rsid=_optional(row["g_rsid"], str))


def _matches(gn: sqlite3.Connection) -> tuple[list[_Match], list[_Event]]:
    """Stream one allele at a time. Every genome row at this allele joins to
    the same ClinVar IDs, which cannot create extra votes or quality notes."""
    found: list[_Match] = []
    events: list[_Event] = []
    for loc, rows in groupby(gn.execute(_JOIN_SQL), key=_location):
        observations: dict[int, _Observation] = {}
        records: dict[int, sqlite3.Row] = {}
        for r in rows:
            rowid = _required(r["g_rowid"], int)
            if rowid not in observations:
                observations[rowid] = _observation(r)
            records[_required(r["cid"], int)] = r
        selected, kind = _resolve_genotype(observations.values())
        if kind:
            stars = max(_required(r["stars"], int) for r in records.values())
            events.append(_Event(kind, stars, list(records)))
        if selected is None:
            continue
        zyg, gcav, _ = parse_gt(selected["gt"])
        if zyg is None:  # reference call
            continue
        # A gVCF may have many reference placeholders. Decode full annotations
        # only for an allele with a selected ALT observation.
        ordered = sorted(map(_record, records.values()), key=lambda r: (-r.stars, r.variation_id))
        found.append(_Match(loc, selected, zyg, gcav, ordered[0], [r.cid for r in ordered],
                            sorted(r.variation_id for r in ordered[1:])))
    return found, events


def _as_count(v: object) -> int | None:
    """A dp/gq value from the genome row, or None when it is not a count (D27). A
    malformed value must not raise where a well-formed row answers."""
    return v if type(v) is int else None


_GeneRows = dict[int, list[tuple[int, str, int | None]]]
_ConditionRows = dict[int, list[tuple[int, str, str | None, str | None]]]


def _gene_rows(gn: sqlite3.Connection, cids: list[int]) -> tuple[_GeneRows, _ConditionRows]:
    genes: _GeneRows = {}
    conds: _ConditionRows = {}
    for chunk in _chunks(cids):
        ph = ",".join("?" * len(chunk))
        for r in gn.execute(f"SELECT variant_id, ord, symbol, gene_id FROM "
                            f"c.variant_genes WHERE variant_id IN ({ph})", chunk):
            genes.setdefault(_required(r[0], int), []).append(
                (_required(r[1], int), _required(r[2], str), _optional(r[3], int)))
        for r in gn.execute(f"SELECT variant_id, ord, name, mondo, medgen FROM "
                            f"c.variant_conditions WHERE variant_id IN ({ph})", chunk):
            conds.setdefault(_required(r[0], int), []).append(
                (_required(r[1], int), _required(r[2], str),
                 _optional(r[3], str), _optional(r[4], str)))
    return genes, conds


def _enrich(gn: sqlite3.Connection, found: list[_Match], events: list[_Event]) -> _Gencc:
    """Batch annotations, including symbols needed to filter quality events."""
    cids = {cid for f in found for cid in f.cids}
    cids.update(cid for event in events for cid in event.cids)
    genes, conds = _gene_rows(gn, sorted(cids))
    for f in found:
        for cid in f.cids:  # already in primary-first order from _matches
            for _, sym, gid in sorted(genes.get(cid, [])):
                if sym not in [s for s, _ in f.genes]:
                    f.genes.append((sym, gid))
            for _, name, mondo, medgen in sorted(conds.get(cid, [])):
                if (name, mondo, medgen) not in f.conditions:
                    f.conditions.append((name, mondo, medgen))
    symbols = sorted({s for f in found for s, _ in f.genes})
    gencc: _Gencc = {}
    for chunk in _chunks(symbols):
        ph = ",".join("?" * len(chunk))
        for r in gn.execute(f"SELECT gene, mondo, moi FROM c.gencc WHERE gene IN ({ph})",
                            chunk):
            gencc.setdefault(_required(r[0], str), []).append(
                (_optional(r[1], str), _required(r[2], str)))
    for event in events:
        event.symbols = {sym for cid in event.cids for _, sym, _ in genes.get(cid, [])}
    return gencc


def _is_sensitive(symbols: Iterable[str]) -> bool:
    return any(s.upper() in SENSITIVE_GENES for s in symbols)


def _partners(found: list[_Visible], pairable: set[str]) -> None:
    """Same-gene partners: another finding sharing a symbol in `pairable` (a GenCC row or
    an ACMG entry, D20) with a different (chrom, pos, ref, alt). `found` must already
    exclude hidden sensitive findings (D19). min_stars and call quality play no part."""
    by_gene: dict[str, list[_Visible]] = {}
    for f in found:
        f.partners = {}
        # A haploid autosomal record cannot support a two-copy reading for
        # either finding. X and mitochondrial calls have their own rules.
        if f.cclass == "A" and f.zygosity == "haploid":
            continue
        for sym, _ in f.match.genes:
            if sym in pairable:
                by_gene.setdefault(sym, []).append(f)
    for sym, group in by_gene.items():
        for f in group:
            ps = [g for g in group if g.match.loc != f.match.loc]
            if ps:
                f.partners[sym] = ps


def _condition(name: str, mondo: str | None, medgen: str | None, redact: bool) -> ClinicalCondition:
    """D24 placeholder naming, then D26 withholding. A withheld name drops its condition
    ids with it: MONDO:0700269 / MedGen:CN377758 name the gene the gate hides."""
    if redact and names_sensitive_gene(name):
        return ClinicalCondition(name=_CONDITION_WITHHELD, mondo=None, medgen=None)
    return ClinicalCondition(
        name=_CONDITION_NOT_SPECIFIED if name in _UNSPECIFIED else name,
        mondo=mondo, medgen=medgen)


def _inheritance(inh: list[InheritanceEntry], redact: bool) -> list[InheritanceEntry]:
    """The inheritance list with condition names withheld (D26); withholding can make two
    entries equal, so they are deduplicated again, in order."""
    out: list[InheritanceEntry] = []
    for e in inh:
        shown = e.model_copy(update={"condition": withheld(e.condition, redact)})
        if shown not in out:
            out.append(shown)
    return out


def _sort_key(f: ClinicalFinding) -> tuple[bool, int, int, int, str, int, int, int]:
    return (not f.acmg_reportable, -f.stars,
            0 if f.zygosity in _SORT_FIRST else 1,
            1 if "low_confidence_call" in f.caveats else 0,
            f.genes[0].symbol if f.genes else "",
            _CHROM_ORDER.get(f.chrom, 99), f.pos, f.clinvar.variation_id)


def _finding_next(f: _Match) -> list[str]:
    """query_variant looks up the genome's own rsid column, so the rsID form is used only
    when the genome row carries that rsID; otherwise the position form."""
    if f.genome_rsid and f.genome_rsid == f.rsid:
        return [f"query_variant(rsid='{f.rsid}')"]
    return [f"query_variant(chrom='{f.loc.chrom}', pos={f.loc.pos})"]


_STAR_GRADE = {4: "A", 3: "A", 2: "B", 1: "C"}


def _claim_grade(stars: int, review_status: str, low_penetrance: bool) -> tuple[str, str]:
    """-> (grade, basis) for one finding (claim-evidence spec §10). `significance` can
    only be Pathogenic / Likely pathogenic / Pathogenic-Likely pathogenic here
    (build_clinvar.py `_KEEP_TERMS` drops risk-allele classifications), so the cap can
    only ever fire on `low_penetrance`. A 0-star row would raise, loudly: the tool never
    reports one."""
    grade = _STAR_GRADE[stars]
    basis = (f"claim-level: ClinVar review status '{review_status}' "
             f"({stars} star(s))")
    if low_penetrance:
        # D30: the clause is appended only when the cap ACTUALLY fired. A 2-star
        # low-penetrance record reads "capped at B" while nothing was capped, which
        # invites the reader to think the claim was stronger than it is.
        if grade == "A":
            grade = "B"
            basis += "; capped at B: low penetrance"
        else:
            basis += "; low penetrance"
    return grade, basis


@dataclass(frozen=True)
class _Interpretation:
    finding: _Visible
    modes: _Modes
    token: str
    genes: list[ClinicalGene]
    rule_notes: list[str]


def _interpret_finding(f: _Visible, gencc: _Gencc, acmg: Acmg | None) -> _Interpretation:
    """Resolve inheritance, partner and ACMG rules using the original condition IDs."""
    modes = compute_modes([s for s, _ in f.match.genes],
                          [(n, m) for n, m, _ in f.match.conditions], gencc, acmg)
    loc = f.match.loc
    cons = set(f.match.primary.consequence)
    genes: list[ClinicalGene] = []
    notes: list[str] = []
    for sym, gid in f.match.genes:
        if acmg is None:
            genes.append(ClinicalGene(symbol=sym, gene_id=gid))
            continue
        e = acmg.genes.get(sym)
        if e is None:
            genes.append(ClinicalGene(symbol=sym, gene_id=gid, on_acmg_list=False))
            continue
        note: str | None
        if sym in modes.conflicts:                                          # D21
            met, note = None, RECESSIVE_CONDITION_NOTE
        else:
            met = acmg_rule_met(e["rule"], e, {
                "consequence": cons, "zygosity": f.zygosity, "chrom": loc.chrom,
                "pos": loc.pos, "ref": loc.ref, "alt": loc.alt, "has_partner": sym in f.partners})
            note = None
            if met is not True:
                note = (NO_CONSEQUENCE_NOTE if e["rule"] == "truncating_only" and not cons
                        else RULE_NOTES[e["rule"]])                   # D22
        if note and note not in notes:
            notes.append(note)
        genes.append(ClinicalGene(symbol=sym, gene_id=gid, on_acmg_list=True,
                                  acmg_inheritance=e["inheritance"], acmg_rule=e["rule"],
                                  acmg_rule_met=met, acmg_rule_note=note))
    token = interpret(f.cclass, f.zygosity, modes.matched, modes.all_modes,
                      bool(f.partners), f.match.primary.low_penetrance)
    return _Interpretation(f, modes, token, genes, notes)


def _finding_caveats(result: _Interpretation, partners: list[_Visible],
                     min_stars: int) -> list[str]:
    f = result.finding
    p = f.match.primary
    tokens = list(f.caveats)
    if f.call.low_confidence:
        tokens.append("low_confidence_call")
    if p.low_penetrance:
        tokens.append("low_penetrance")
    if is_common(p.frequencies):
        tokens.append("common_variant")
    if f.cclass == "Mt":
        tokens.append("heteroplasmy")
    if any(g.match.primary.stars < min_stars for g in partners):
        tokens.append("partner_below_min_stars")
    if any(g.call.low_confidence for g in partners):
        tokens.append("partner_call_low_confidence")
    if p.stars == 1:
        tokens.append("single_submitter")
    if all(name in _UNSPECIFIED for name, _, _ in f.match.conditions):     # D24
        tokens.append("condition_not_specified")
    if result.rule_notes:
        tokens.append("acmg_rule_note")
    return caveats_for(tokens)


def _render(result: _Interpretation, min_stars: int, redact: bool) -> ClinicalFinding:
    """Redact condition names only after all interpretation decisions (D26, D28)."""
    f = result.finding
    match = f.match
    p = match.primary
    loc = match.loc
    partners = list({g.match.loc: g for ps in f.partners.values() for g in ps}.values())
    caveats = _finding_caveats(result, partners, min_stars)
    texts = [CAVEAT_TEXT[t] or " ".join(result.rule_notes) for t in caveats]
    grade, grade_basis = _claim_grade(p.stars, p.review_status, p.low_penetrance)
    vid = p.variation_id
    return ClinicalFinding(
        id=f"clinvar:{vid}", chrom=loc.chrom, pos=loc.pos, ref=loc.ref, alt=loc.alt,
        rsid=match.rsid, genes=result.genes,
        conditions=[_condition(name, mondo, medgen, redact)
                    for name, mondo, medgen in match.conditions],
        significance=SIGNIFICANCE[p.sig_class], low_penetrance=p.low_penetrance,
        other_terms=p.other_terms, stars=p.stars, review_status=p.review_status,
        review_status_plain=REVIEW_STATUS_PLAIN[p.stars],
        molecular_consequence=p.consequence,
        zygosity=f.zygosity, gt=match.observation["gt"], call=f.call,
        clinvar=ClinVarRef(variation_id=vid, allele_id=p.allele_id,
                           url=f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/",
                           also_variation_ids=match.also_ids),
        inheritance=_inheritance(result.modes.inheritance, redact),
        interpretation=result.token, interpretation_text=INTERPRETATION_TEXT[result.token],
        grade=grade, basis=grade_basis,
        acmg_reportable=any(g.acmg_rule_met is True for g in result.genes),
        same_gene_partners=sorted({g.match.primary.variation_id for g in partners}),
        caveats=caveats, caveat_text=texts, next=_finding_next(match))


def _validate(min_stars: int, gene: str | None, acmg_only: bool, include_sensitive: bool,
              show_withheld_condition_names: bool, limit: int, offset: int) -> Filters:
    if type(min_stars) is not int or not 1 <= min_stars <= 4:
        raise GenoscopeError(f"invalid min_stars {min_stars!r}; choose an integer 1-4 "
                             "(0-star records are never reported)")
    if type(limit) is not int or not 1 <= limit <= _LIMIT_MAX:
        raise GenoscopeError(f"invalid limit {limit!r}; choose 1-{_LIMIT_MAX}")
    if type(offset) is not int or offset < 0:
        raise GenoscopeError(f"invalid offset {offset!r}; choose 0 or more")
    gene_raw = gene.strip() if isinstance(gene, str) else None
    return Filters(min_stars=min_stars, gene=gene_raw or None, acmg_only=bool(acmg_only),
                   include_sensitive=bool(include_sensitive),
                   show_withheld_condition_names=bool(show_withheld_condition_names))


@dataclass(frozen=True)
class _Evidence:
    catalog: _Catalog
    visible: list[_Match]
    sensitive_count: int
    events: list[_Event]
    gencc: _Gencc
    gene_in_catalog: bool
    sex: SexCheckOut | None
    sex_notes: list[str]
    wgs: bool


def _load_evidence(filters: Filters) -> _Evidence:
    """Finish the indexed join and batched reads before interpreting findings."""
    gene_key = filters.gene_key
    notes: list[str] = []
    with closing(config.connect_ro("genome")) as gn:     # NotFound -> standard error
        catalog = _open_catalog()
        try:
            gn.execute("ATTACH DATABASE ? AS c", (f"file:{catalog.path}?mode=ro",))
            try:
                found, events = _matches(gn)
                gencc = _enrich(gn, found, events)
                gene_in_catalog = True
                if gene_key and not filters.sensitive_query:
                    gene_in_catalog = gn.execute(
                        "SELECT 1 FROM c.variant_genes WHERE upper(symbol) = ? LIMIT 1",
                        (gene_key,)).fetchone() is not None
            finally:
                gn.execute("DETACH DATABASE c")
        except sqlite3.DatabaseError:
            raise _unknown_build() from None
        # D19: only visible findings may prompt a sex check or acquire call quality.
        visible = [f for f in found if filters.include_sensitive or
                   not _is_sensitive(s for s, _ in f.genes)]
        sensitive_count = 0 if filters.narrowed else len(found) - len(visible)
        sex = None
        if any(chrom_class(f.loc.chrom, f.loc.pos) == "X" for f in visible):
            try:
                inferred = _sex_inferred(gn, notes)
            except (sqlite3.Error, KeyError, TypeError, ValueError):
                inferred = None
                notes.append("the sex check could not be computed; chrX calls are "
                             "reported as called")
            sex = SexCheckOut(inferred=inferred)
        wgs = looks_like_wgs(gn)
    return _Evidence(catalog, visible, sensitive_count, events, gencc, gene_in_catalog,
                     sex, notes, wgs)


def _visible_call(match: _Match, male: bool) -> _Visible:
    row = match.observation
    dp, gq, filt = row["dp"], row["gq"], row["filter"]
    call = CallQuality(dp=dp, gq=gq, filter=filt.decode() if isinstance(filt, bytes) else filt,
                       low_confidence=low_confidence(dp, gq, filt))
    cclass = chrom_class(match.loc.chrom, match.loc.pos)
    zygosity, extra = apply_sex(match.zygosity, cclass, male)
    return _Visible(match, cclass, zygosity, match.gt_caveats + extra, call)


def _select(evidence: _Evidence, filters: Filters,
            acmg: Acmg | None) -> tuple[list[_Interpretation], HeldBack]:
    """Pair across all visible calls before narrowing by gene and stars (D19–20)."""
    male = evidence.sex is not None and evidence.sex.inferred == "male"
    visible = [_visible_call(match, male) for match in evidence.visible]
    _partners(visible, set(evidence.gencc) | (set(acmg.genes) if acmg else set()))
    held = HeldBack(sensitive_genes=evidence.sensitive_count)
    shown = []
    for f in visible:
        if not filters.accepts({s for s, _ in f.match.genes}, acmg):
            continue
        if f.match.primary.stars < filters.min_stars:
            held.below_min_stars += 1
        else:
            shown.append(_interpret_finding(f, evidence.gencc, acmg))
    return shown, held


def _event_counts(events: list[_Event], filters: Filters,
                  acmg: Acmg | None) -> Counter[_EventKind]:
    """All quality notes respect the sensitive gate. No-calls remain genome-wide."""
    counts: Counter[_EventKind] = Counter()
    for event in events:
        if not filters.include_sensitive and _is_sensitive(event.symbols):
            continue
        if event.kind != "no_call" and (event.stars < filters.min_stars
                                        or not filters.accepts(event.symbols, acmg)):
            continue
        counts[event.kind] += 1
    return counts


def _selection_notes(evidence: _Evidence, filters: Filters, held: HeldBack,
                     total: int, counts: Counter[_EventKind]) -> list[str]:
    """A filtered sensitive query and an unresolved site must not imply a negative."""
    notes: list[str] = []
    min_stars = filters.min_stars
    if filters.sensitive_query:
        notes.append(SENSITIVE_GENE_QUERY_NOTE)
    elif not filters.include_sensitive and filters.narrowed:
        notes.append(FILTERED_SENSITIVE_NOTE.format(
            call=held_back_call(filters.model_dump(), {"include_sensitive": True})))
    if total == 0 and not filters.sensitive_query and not counts["conflicting"]:
        if held.below_min_stars or held.sensitive_genes:
            notes.append(f"all {held.below_min_stars + held.sensitive_genes} matching "
                         "finding(s) are held back by the current settings (see "
                         "held_back); this is not a negative result")
        elif not evidence.gene_in_catalog:
            notes.append(f"no ClinVar P/LP records for gene {filters.gene} in this catalog")
        else:
            notes.append(f"no matching P/LP ClinVar variants at >= {min_stars} stars" +
                         (" outside the genes that carry a second opt-in"
                          if not filters.include_sensitive and filters.narrowed else ""))
    if held.below_min_stars:
        notes.append(f"{held.below_min_stars} finding(s) with fewer than {min_stars} "
                     "stars were not shown; see held_back.below_min_stars_call")
    if held.sensitive_genes:
        notes.append(SENSITIVE_NOTE.format(n=held.sensitive_genes))
    return notes


def _response_notes(evidence: _Evidence, filters: Filters, held: HeldBack,
                    total: int, acmg: Acmg | None) -> list[str]:
    counts = _event_counts(evidence.events, filters, acmg)
    notes = [SOURCE_NOTE.format(date=evidence.catalog.release,
                                gencc=evidence.catalog.gencc_run_date or "unknown"),
             *evidence.sex_notes]
    notes.extend(_selection_notes(evidence, filters, held, total, counts))
    if n_nocall := counts["no_call"]:
        notes.append(f"{n_nocall} catalog sites had a no-call genotype and were not "
                     "assessed")
    if unresolved := counts["conflicting"]:
        notes.append(f"Conflicting calls at {unresolved} catalog site(s) had no clear "
                     "quality winner. Their genotypes are undetermined. These sites were "
                     "excluded from findings and cannot be treated as negative results.")
    if resolved := counts["resolved"]:
        notes.append(f"Conflicting calls at {resolved} catalog site(s) were resolved using "
                     "the one call that passed filters and had the best support from genotype "
                     "quality and read depth. A reference genotype produces no finding.")
    if not evidence.wgs:
        notes.append(NON_WGS_NOTE)
    if evidence.catalog.gencc_empty:
        notes.append(NO_GENCC_NOTE)
    if acmg is None:
        notes.append(ACMG_DEGRADED_NOTE)

    return notes


def _response(evidence: _Evidence, filters: Filters, held: HeldBack,
              shown: list[_Interpretation], acmg: Acmg | None,
              limit: int, offset: int) -> ClinicalVariantsOut:
    # D28: the narrow opt-in affects only condition names on already visible findings.
    redact = not filters.include_sensitive and not filters.show_withheld_condition_names
    findings = [_render(result, filters.min_stars, redact) for result in shown]
    findings.sort(key=_sort_key)
    total = len(findings)
    page = findings[offset:offset + limit]
    args = filters.model_dump()
    nxt = []
    if held.below_min_stars:
        held.below_min_stars_call = held_back_call(args, {"min_stars": 1})
        nxt.append(held.below_min_stars_call)
    if held.sensitive_genes:
        held.sensitive_genes_call = held_back_call(args, {"include_sensitive": True})
        nxt.append(held.sensitive_genes_call)

    catalog = evidence.catalog
    notes = _response_notes(evidence, filters, held, total, acmg)
    out = ClinicalVariantsOut(
        clinvar_release=catalog.release, catalog_built_at=catalog.built_at,
        gencc_run_date=catalog.gencc_run_date, total_matches=total,
        returned=len(page), offset=offset,
        filters=filters,
        held_back=held,
        acmg=(AcmgSummary(version=acmg.version, genes_on_list=len(acmg.genes),
                          reportable_findings=sum(f.acmg_reportable for f in findings))
              if acmg is not None else None),
        sex_check=evidence.sex,
        statement=STATEMENT.format(date=catalog.release),
        cannot_see=list(CANNOT_SEE), findings=page, notes=notes, next=nxt)
    out._page_order = ordered_digest((item.id, item.clinvar.variation_id) for item in findings)
    return out


def _clinical_variants(min_stars: int = 1, gene: str | None = None,
                       acmg_only: bool = False, include_sensitive: bool = True,
                       show_withheld_condition_names: bool = False,
                       limit: int = 10, offset: int = 0) -> ClinicalVariantsOut:
    filters = _validate(min_stars, gene, acmg_only, include_sensitive,
                        show_withheld_condition_names, limit, offset)
    acmg = _load_acmg()
    if acmg_only and acmg is None:
        raise GenoscopeError("the ACMG list could not be loaded, so acmg_only cannot be "
                             "applied", entity="acmg",
                             suggestion="call clinical_variants() without acmg_only")
    evidence = _load_evidence(filters)
    shown, held = _select(evidence, filters, acmg)
    return _response(evidence, filters, held, shown, acmg, limit, offset)


@mcp.tool()
@tool_guard
async def clinical_variants(min_stars: int = 1, gene: str | None = None,
                            acmg_only: bool = False, include_sensitive: bool = True,
                            show_withheld_condition_names: bool = False,
                            limit: int = 10,
                            offset: int = 0, *,
                            continuation: str | None = None) -> ClinicalVariantsOut | ErrorOut:
    """Use when a question bears on disease-causing or clinically classified variants,
    cancer or other disease risk, carrier status or ACMG findings. Returns the ClinVar
    pathogenic / likely pathogenic variants found (matched by position and alleles, so
    some have no rsID), each with gene, condition, stars, `review_status_plain`,
    zygosity, call quality, inheritance, `interpretation` with `interpretation_text`,
    ACMG SF status, caveats and `next`.
    Each finding's `grade`/`basis` rest on ClinVar's review status, not on discover's
    grades. Every response has the ClinVar release, a `statement`,
    `cannot_see` and `held_back` counts with the call that shows each.
    Parameters: `min_stars` 1 (integer 1-4; raise to hide single-submitter), `gene`
    (none; one gene), `acmg_only` false (true keeps ACMG-list genes),
    `include_sensitive` true (false hides BRCA1/2 and neurodegeneration genes, counted
    only if unfiltered), `show_withheld_condition_names` false (true unredacts a
    withheld condition name, nothing else), `limit` 10 (1-25) with `offset` 0;
    copy `continuation` from `more_results`.
    Failures: `min_stars`, `limit` and `offset` are validated, never clamped: out of
    range is an error. A missing catalog is a not_found error with the build command.
    A missing finding was not detected by this method: `cannot_see` lists what it
    misses. Distinguish the observed call from ClinVar's classification and explain
    quality limits. Recommend confirming health decisions with a qualified clinician
    and appropriate testing."""
    return await asyncio.to_thread(_clinical_variants, min_stars, gene, acmg_only,
                                   include_sensitive, show_withheld_condition_names,
                                   limit, offset)
