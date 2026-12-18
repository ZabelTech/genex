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
import os
import re
import sqlite3
from collections import Counter
from contextlib import closing
from dataclasses import dataclass, field
from itertools import groupby
from operator import itemgetter
from typing import ClassVar

from pydantic import BaseModel, PrivateAttr

from . import config
from .app import mcp
from .call_quality import clear_winner, independent_references, low_confidence
from .errors import GenoscopeError, NotFound
from .genome_context import looks_like_wgs
from .genotype_calls import PLACEHOLDER_ALTS
from .schemas import CallQuality, Capped, ErrorOut
from .sqlite_checks import has_columns
from .summary_checks import LIVE_NOTE, NO_RSID_NOTE, sex_check
from .tool_guard import tool_guard
from .variant_stats import PAR_GRCH37, fold_stats, meta_values, stored_stats, variant_stats

_log = logging.getLogger("genoscope.acmg")

ACMG_PATH = os.path.join(os.path.dirname(__file__), "acmg_sf.json")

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
    return bool(text) and _SENSITIVE_WORD_RE.search(text) is not None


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
_PAGE_RE = re.compile(r"offset=\d+\)$")
# The order is the order a call string writes them; the D28 opt-in goes last so the order
# the spec works through (gene, acmg_only, min_stars, include_sensitive) is unchanged.
# D29 flipped `include_sensitive` to True, which inverts which value a call string shows:
# every string here is built from the caller's NON-default arguments, so the value now
# worth echoing is `include_sensitive=False` (the caller closing the gate), and the call
# that opens it again is the default call with that argument dropped.
_DEFAULTS = {"gene": None, "acmg_only": False, "min_stars": 1, "include_sensitive": True,
             "show_withheld_condition_names": False}


# ─── ACMG list ───────────────────────────────────────────────────────────────
@dataclass(frozen=True)
class Acmg:
    version: str
    citation: dict
    genes: dict          # symbol -> entry dict


_ACMG_CACHE: tuple | None = None   # ((path, mtime), Acmg | None)


def _load_acmg() -> Acmg | None:
    """The bundled ACMG SF list, validated; None (degraded) when missing or invalid, with
    an error logged. Cached by (path, mtime); never raises, never runs at import."""
    global _ACMG_CACHE
    path = ACMG_PATH
    try:
        key = (path, os.path.getmtime(path))
    except OSError:
        key = (path, None)
    if _ACMG_CACHE is not None and _ACMG_CACHE[0] == key:
        return _ACMG_CACHE[1]
    acmg, problem = _read_acmg(path)
    if problem:
        _log.error("ACMG list not loaded (%s): %s", path, problem)
    _ACMG_CACHE = (key, acmg)
    return acmg


def _read_acmg(path):
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except FileNotFoundError:
        return None, "file not found"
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
    out = {}
    for i, g in enumerate(genes):
        if not isinstance(g, dict):
            return None, f"gene #{i} is not an object"
        sym = g.get("gene")
        if not isinstance(sym, str) or not sym.strip():
            return None, f"gene #{i} has no symbol"
        if sym in out:
            return None, f"duplicate gene {sym}"
        if not isinstance(g.get("phenotype"), str) or not isinstance(g.get("added"), str):
            return None, f"{sym}: phenotype/added missing"
        if g.get("inheritance") not in ACMG_INHERITANCE:
            return None, f"{sym}: inheritance {g.get('inheritance')!r} not in closed set"
        if g.get("rule") not in ACMG_RULES:
            return None, f"{sym}: rule {g.get('rule')!r} not in closed set"
        if g["rule"] == "specific_variant_homozygous":
            v = g.get("variant")
            if not (isinstance(v, dict)
                    and all(isinstance(v.get(k), str) and v.get(k)
                            for k in ("rsid", "chrom", "ref", "alt", "hgvs"))
                    and type(v.get("pos")) is int):
                return None, f"{sym}: specific_variant_homozygous needs a complete variant"
        out[sym] = g
    return Acmg(version, citation, out), None


def acmg_rule_met(rule, entry, ctx) -> bool | None:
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
def parse_gt(gt):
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


def chrom_class(chrom, pos) -> str:
    """`X` = non-PAR chrX; `Mt` = chrM; `A` = everything else (autosomes, PAR, chrY)."""
    if chrom == "chrM":
        return "Mt"
    if chrom == "chrX":
        if any(lo <= pos <= hi for lo, hi in PAR_GRCH37["X"]):
            return "A"
        return "X"
    return "A"


def apply_sex(zygosity, cclass, male):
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
def compute_modes(genes, conditions, gencc_by_gene, acmg):
    """Step 8. `genes`: symbols; `conditions`: [(name, mondo)]; `gencc_by_gene`: symbol ->
    [(mondo, moi)]. -> (M, G, inheritance list, D21 conflict symbols). ACMG genes
    contribute only their bundled inheritance to M, except under D21; their
    disease-level GenCC modes are listed and stay in G. The gene-level fallback applies
    only when all GenCC modes agree. Every mode in G is listed (D23)."""
    M, G, inh, conflicts = set(), set(), [], set()
    conds = conditions or [(None, None)]
    dom = {"AD", "SD"}

    def add(entry):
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
                add({"condition": name, "gene": sym, "modes": cmodes,
                     "source": "gencc_condition"})
                disease_modes |= set(cmodes)
                if not entry:
                    M |= set(cmodes)
            elif not entry and len(gene_modes) == 1:
                M |= gene_modes
                add({"condition": name, "gene": sym, "modes": sorted(gene_modes),
                     "source": "gencc_gene"})
        if entry:
            M.add(entry["inheritance"])
            add({"condition": entry["phenotype"], "gene": sym,
                 "modes": [entry["inheritance"]], "source": "acmg"})
            # D21: the variant's own conditions are recessive-only in a dominant ACMG
            # gene -> their modes join M (never "one copy is enough"), rule is null.
            if entry["inheritance"] in dom and disease_modes and not disease_modes & dom:
                M |= disease_modes
                conflicts.add(sym)
        # D23: every GenCC mode that can shape the wording (it is in G) is listed.
        listed = {m for e in inh if e["gene"] == sym for m in e["modes"]}
        if gene_modes - listed:
            add({"condition": None, "gene": sym, "modes": sorted(gene_modes),
                 "source": "gencc_gene_all_modes"})
    return M, G, inh, conflicts


def interpret(cclass, zygosity, M, G, has_partner, low_penetrance) -> str:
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


def caveats_for(tokens) -> list[str]:
    """The given caveat tokens in the fixed order, each once."""
    have = set(tokens)
    unknown = have - set(CAVEAT_ORDER)
    if unknown:
        raise ValueError(f"unknown caveat token(s) {sorted(unknown)}")
    return [t for t in CAVEAT_ORDER if t in have]


def is_common(afs) -> bool:
    vals = [a for a in afs if a is not None]
    return bool(vals) and max(vals) >= 0.01


# ─── call strings ────────────────────────────────────────────────────────────
def _call_args(args: dict) -> list[str]:
    out = []
    for k in _DEFAULTS:
        v = args.get(k)
        if v == _DEFAULTS[k] or (k == "gene" and not v):
            continue
        out.append(f"{k}='{v}'" if isinstance(v, str) else f"{k}={v}")
    return out


def held_back_call(args: dict, change: dict) -> str:
    """The caller's non-default arguments, in `_DEFAULTS` order, with exactly one gate
    changed; limit and offset never included. `args` must carry every `_DEFAULTS` key."""
    a = dict(args)
    a.update(change)
    return f"clinical_variants({', '.join(_call_args(a))})"


def page_call(args: dict, limit: int, next_offset: int) -> str:
    parts = _call_args(args)
    if limit != 10:
        parts.append(f"limit={limit}")
    parts.append(f"offset={next_offset}")
    return f"clinical_variants({', '.join(parts)})"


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

    _page_args: dict | None = PrivateAttr(None)
    _limit: int = PrivateAttr(10)

    def cap(self, budget: int, offset: int = 0):
        """Capped.cap with an honest paging hook and truncation text.

        Before measuring, a paging call is put into `next` when the page has none (a
        shed last page still needs one), so its size is part of the measurement. After
        shedding, the paging call is pointed at the first shed finding; its offset only
        ever decreases, so the string never grows. The truncation text is rewritten to
        name the returned range at any offset; a small slack, reserved before measuring,
        covers its length difference. If nothing was shed the added call is dropped."""
        offset = self.offset      # the page this response is for
        added = None
        if self._page_args is not None and not any(_PAGE_RE.search(n) for n in self.next):
            added = page_call(self._page_args, self._limit, self.offset + self.returned)
            self.next = self.next + [added]
        n = len(self.findings)
        slack = 8 + 2 * len(str(offset + n + 1))
        first = super().cap(budget - slack, offset)
        if first is not None:
            return first
        if self.truncated:
            k = self.returned
            self.next = [_PAGE_RE.sub(f"offset={offset + k})", x) for x in self.next]
            self.truncation = (
                f"response capped at {budget} chars: returned matches {offset + 1}-"
                f"{offset + k} of {self.total_matches}; continue from offset={offset + k}")
        elif added is not None:
            self.next = [x for x in self.next if x != added]
        return None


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


def _chunks(seq, n=500):
    seq = list(seq)
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


@dataclass
class _F:
    """One finding before gates (internal)."""
    loc: tuple
    chrom: str
    pos: int
    ref: str
    alt: str
    rsid: str | None          # catalog rsID, else the genome row's
    g_rsid: str | None        # the genome row's own rsID (what query_variant looks up)
    gt: str | None
    zygosity: str
    gt_caveats: list
    dp: int | None            # raw genome columns; CallQuality is built after the gate
    gq: int | None
    filter: str | None
    primary: dict
    cids: list
    also_ids: list
    stars: int
    genes: list = field(default_factory=list)        # [(symbol, gene_id)]
    conditions: list = field(default_factory=list)   # [(name, mondo, medgen)]
    cclass: str = "A"
    call: CallQuality | None = None   # D27: only for findings that survive the gate
    sensitive: bool = False
    partners: dict = field(default_factory=dict)     # symbol -> [partner _F]


def _unknown_build() -> GenoscopeError:
    return GenoscopeError("the ClinVar catalog is unreadable or from an unknown build",
                          entity="clinvar", suggestion=_BUILD_HINT)


def _open_catalog():
    """Validate the catalog -> (path, meta, gencc_empty). NotFound when missing; base
    GenoscopeError when unreadable or of an unknown build (tables, columns,
    schema_version, release). Never an empty answer."""
    try:
        cv = config.connect_ro("clinvar")
    except NotFound:
        raise NotFound("the ClinVar catalog is not available on this server",
                       entity="clinvar", suggestion=_BUILD_HINT) from None
    try:
        with closing(cv):
            tables = {r[0] for r in cv.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            if not set(_REQUIRED_COLUMNS) <= tables:
                raise _unknown_build()
            for table, cols in _REQUIRED_COLUMNS.items():
                if not has_columns(cv, table, *cols):
                    raise _unknown_build()
            meta = {r[0]: r[1] for r in cv.execute("SELECT key, value FROM meta")}
            if not meta.get("clinvar_release") or meta.get("schema_version") != "1":
                raise _unknown_build()
            gencc_empty = cv.execute("SELECT 1 FROM gencc LIMIT 1").fetchone() is None
    except sqlite3.DatabaseError:
        raise _unknown_build() from None
    return config.clinvar_db_path(), meta, gencc_empty


def _sex_inferred(gn, notes):
    """`sex_check(...).inferred` from stored stats, else the live scan (noted)."""
    meta = meta_values(gn)
    stats = stored_stats(gn, meta.get("genome_summary_stats"))
    if stats is None:
        stats = variant_stats(gn)
        notes.append(LIVE_NOTE)
    _, sx, _ = fold_stats(stats, no_rsid_note=NO_RSID_NOTE)
    return sex_check(sx, meta.get("subject_sex")).inferred


def _concordant_key(row):
    """Keep the weakest support for equivalent genotypes, regardless of row order."""
    dp, gq = _as_count(row["dp"]), _as_count(row["gq"])
    return (not low_confidence(dp, gq, row["filter"]), gq is not None, gq,
            dp is not None, dp, str(row["filter"]), row["gt"], str(row["g_rsid"]))


def _resolve_genotype(rows):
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


def _matches(gn):
    """Resolve each allele once, then merge its ClinVar records. Keep catalog
    IDs for quality notes even when the allele produces no finding."""
    out, events = [], {}
    # Stream one allele at a time. Reference placeholders can accompany many
    # catalog sites in a gVCF even though they never produce a finding alone.
    location = itemgetter("chrom", "pos", "ref", "alt")
    for loc, rows in groupby(gn.execute(_JOIN_SQL), key=location):
        by_row = {}
        for r in rows:
            by_row.setdefault(r["g_rowid"], []).append(r)
        # A join to several ClinVar IDs is still only one genome observation.
        selected, kind = _resolve_genotype(recs[0] for recs in by_row.values())
        if kind:
            records = next(iter(by_row.values()))  # every row matches the same ClinVar IDs
            events[loc] = (kind, max(r["stars"] for r in records), [r["cid"] for r in records])
        if selected is None:
            continue
        zyg, gcav, _ = parse_gt(selected["gt"])
        if zyg is None:  # reference call
            continue
        recs = by_row[selected["g_rowid"]]
        recs.sort(key=lambda r: (-r["stars"], r["variation_id"]))
        row = dict(recs[0])
        g_rsid = row["g_rsid"] if (row["g_rsid"] or "").lower().startswith("rs") else None
        out.append(_F(
            loc=loc, chrom=row["chrom"], pos=row["pos"], ref=row["ref"], alt=row["alt"],
            rsid=row["c_rsid"] or g_rsid, g_rsid=g_rsid, gt=row["gt"], zygosity=zyg,
            gt_caveats=gcav,
            dp=_as_count(row["dp"]), gq=_as_count(row["gq"]), filter=row["filter"],
            primary=row, cids=[r["cid"] for r in recs],
            also_ids=sorted(r["variation_id"] for r in recs[1:]),
            stars=row["stars"]))
    return out, events


def _as_count(v):
    """A dp/gq value from the genome row, or None when it is not a count (D27). A
    malformed value must not raise where a well-formed row answers."""
    return v if type(v) is int else None


def _fill_call(f: _F) -> None:
    """D27: CallQuality is built only for findings that survive the sensitive gate, so no
    row behind the gate can decide whether the tool answers or errors."""
    f.call = CallQuality(dp=f.dp, gq=f.gq, filter=f.filter,
                         low_confidence=low_confidence(f.dp, f.gq, f.filter))


def _gene_rows(gn, cids):
    genes, conds = {}, {}
    for chunk in _chunks(cids):
        ph = ",".join("?" * len(chunk))
        for r in gn.execute(f"SELECT variant_id, ord, symbol, gene_id FROM "
                            f"c.variant_genes WHERE variant_id IN ({ph})", chunk):
            genes.setdefault(r[0], []).append((r[1], r[2], r[3]))
        for r in gn.execute(f"SELECT variant_id, ord, name, mondo, medgen FROM "
                            f"c.variant_conditions WHERE variant_id IN ({ph})", chunk):
            conds.setdefault(r[0], []).append((r[1], r[2], r[3], r[4]))
    return genes, conds


def _enrich(gn, found, events):
    """Batched genes / conditions / GenCC rows (never one query per finding). -> (GenCC
    rows by symbol, {event loc: set of symbols})."""
    order = {cid: i for f in found for i, cid in enumerate(f.cids)}
    event_cids = {c for _, _, cids in events.values() for c in cids}
    genes, conds = _gene_rows(gn, list(order) + sorted(event_cids.difference(order)))
    for f in found:
        for cid in sorted(f.cids, key=order.get):      # primary first, then the others
            for _, sym, gid in sorted(genes.get(cid, [])):
                if sym not in [s for s, _ in f.genes]:
                    f.genes.append((sym, gid))
            for _, name, mondo, medgen in sorted(conds.get(cid, [])):
                if (name, mondo, medgen) not in f.conditions:
                    f.conditions.append((name, mondo, medgen))
    symbols = sorted({s for f in found for s, _ in f.genes})
    gencc: dict = {}
    for chunk in _chunks(symbols):
        ph = ",".join("?" * len(chunk))
        for r in gn.execute(f"SELECT gene, mondo, moi FROM c.gencc WHERE gene IN ({ph})",
                            chunk):
            gencc.setdefault(r[0], []).append((r[1], r[2]))
    event_syms = {loc: {sym for c in cids for _, sym, _ in genes.get(c, [])}
                  for loc, (_, _, cids) in events.items()}
    return gencc, event_syms


def _is_sensitive(symbols) -> bool:
    return any(s.upper() in SENSITIVE_GENES for s in symbols)


def _partners(found, pairable):
    """Same-gene partners: another finding sharing a symbol in `pairable` (a GenCC row or
    an ACMG entry, D20) with a different (chrom, pos, ref, alt). `found` must already
    exclude hidden sensitive findings (D19). min_stars and call quality play no part."""
    by_gene: dict = {}
    for f in found:
        f.partners = {}
        # A haploid autosomal record cannot support a two-copy reading for
        # either finding. X and mitochondrial calls have their own rules.
        if f.cclass == "A" and f.zygosity == "haploid":
            continue
        for sym, _ in f.genes:
            if sym in pairable:
                by_gene.setdefault(sym, []).append(f)
    for sym, group in by_gene.items():
        for f in group:
            ps = [g for g in group if g.loc != f.loc]
            if ps:
                f.partners[sym] = ps


def _condition(name, mondo, medgen, redact) -> ClinicalCondition:
    """D24 placeholder naming, then D26 withholding. A withheld name drops its condition
    ids with it: MONDO:0700269 / MedGen:CN377758 name the gene the gate hides."""
    if redact and names_sensitive_gene(name):
        return ClinicalCondition(name=_CONDITION_WITHHELD, mondo=None, medgen=None)
    return ClinicalCondition(
        name=_CONDITION_NOT_SPECIFIED if name in _UNSPECIFIED else name,
        mondo=mondo, medgen=medgen)


def _inheritance(inh, redact) -> list:
    """The inheritance list with condition names withheld (D26); withholding can make two
    entries equal, so they are deduplicated again, in order."""
    out = []
    for e in inh:
        e = {**e, "condition": withheld(e["condition"], redact)}
        if e not in out:
            out.append(e)
    return [InheritanceEntry(**e) for e in out]


def _sort_key(f: ClinicalFinding):
    return (not f.acmg_reportable, -f.stars,
            0 if f.zygosity in _SORT_FIRST else 1,
            1 if "low_confidence_call" in f.caveats else 0,
            f.genes[0].symbol if f.genes else "",
            _CHROM_ORDER.get(f.chrom, 99), f.pos, f.clinvar.variation_id)


def _finding_next(f: _F) -> list[str]:
    """query_variant looks up the genome's own rsid column, so the rsID form is used only
    when the genome row carries that rsID; otherwise the position form."""
    if f.g_rsid and f.g_rsid == f.rsid:
        return [f"query_variant(rsid='{f.rsid}')"]
    return [f"query_variant(chrom='{f.chrom}', pos={f.pos})"]


_STAR_GRADE = {4: "A", 3: "A", 2: "B", 1: "C"}


def _claim_grade(stars, review_status, low_penetrance) -> tuple:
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


def _render(f: _F, M, G, inh, conflicts, acmg, min_stars, redact) -> ClinicalFinding:
    """One shown finding. `redact` is the D26 condition-name decision only (D28); the
    sensitive gate has already removed every finding it hides before this runs."""
    p = f.primary
    cons = set((p["consequence"] or "").split(",")) - {""}
    partners = list({id(g): g for ps in f.partners.values() for g in ps}.values())
    tokens = list(f.gt_caveats)
    if f.call.low_confidence:
        tokens.append("low_confidence_call")
    if p["low_penetrance"]:
        tokens.append("low_penetrance")
    if is_common((p["af_exac"], p["af_tgp"], p["af_esp"])):
        tokens.append("common_variant")
    if f.cclass == "Mt":
        tokens.append("heteroplasmy")
    if any(g.stars < min_stars for g in partners):
        tokens.append("partner_below_min_stars")
    if any(g.call.low_confidence for g in partners):
        tokens.append("partner_call_low_confidence")
    if f.stars == 1:
        tokens.append("single_submitter")
    if all(name in _UNSPECIFIED for name, _, _ in f.conditions):     # D24
        tokens.append("condition_not_specified")
    genes, notes = [], []
    for sym, gid in f.genes:
        if acmg is None:
            genes.append(ClinicalGene(symbol=sym, gene_id=gid))
            continue
        e = acmg.genes.get(sym)
        if e is None:
            genes.append(ClinicalGene(symbol=sym, gene_id=gid, on_acmg_list=False))
            continue
        if sym in conflicts:                                          # D21
            met, note = None, RECESSIVE_CONDITION_NOTE
        else:
            met = acmg_rule_met(e["rule"], e, {
                "consequence": cons, "zygosity": f.zygosity, "chrom": f.chrom,
                "pos": f.pos, "ref": f.ref, "alt": f.alt, "has_partner": sym in f.partners})
            note = None
            if met is not True:
                note = (NO_CONSEQUENCE_NOTE if e["rule"] == "truncating_only" and not cons
                        else RULE_NOTES[e["rule"]])                   # D22
        if note and note not in notes:
            notes.append(note)
        genes.append(ClinicalGene(symbol=sym, gene_id=gid, on_acmg_list=True,
                                  acmg_inheritance=e["inheritance"], acmg_rule=e["rule"],
                                  acmg_rule_met=met, acmg_rule_note=note))
    if notes:
        tokens.append("acmg_rule_note")
    caveats = caveats_for(tokens)
    texts = [" ".join(notes) if t == "acmg_rule_note" else CAVEAT_TEXT[t] for t in caveats]
    token = interpret(f.cclass, f.zygosity, M, G, bool(f.partners), p["low_penetrance"])
    grade, grade_basis = _claim_grade(f.stars, p["review_status"], p["low_penetrance"])
    vid = p["variation_id"]
    return ClinicalFinding(
        id=f"clinvar:{vid}", chrom=f.chrom, pos=f.pos, ref=f.ref, alt=f.alt, rsid=f.rsid,
        genes=genes,
        conditions=[_condition(name, mondo, medgen, redact)
                    for name, mondo, medgen in f.conditions],
        significance=SIGNIFICANCE[p["sig_class"]], low_penetrance=bool(p["low_penetrance"]),
        other_terms=[t for t in (p["other_terms"] or "").split("|") if t],
        stars=f.stars, review_status=p["review_status"],
        review_status_plain=REVIEW_STATUS_PLAIN[f.stars],
        molecular_consequence=[c for c in (p["consequence"] or "").split(",") if c],
        zygosity=f.zygosity, gt=f.gt, call=f.call,
        clinvar=ClinVarRef(variation_id=vid, allele_id=p["allele_id"],
                           url=f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/",
                           also_variation_ids=f.also_ids),
        inheritance=_inheritance(inh, redact),
        interpretation=token, interpretation_text=INTERPRETATION_TEXT[token],
        grade=grade, basis=grade_basis,
        acmg_reportable=any(g.acmg_rule_met is True for g in genes),
        same_gene_partners=sorted({g.primary["variation_id"] for g in partners}),
        caveats=caveats, caveat_text=texts, next=_finding_next(f))


def _validate(min_stars, gene, acmg_only, include_sensitive,
              show_withheld_condition_names, limit, offset):
    if type(min_stars) is not int or not 1 <= min_stars <= 4:
        raise GenoscopeError(f"invalid min_stars {min_stars!r}; choose an integer 1-4 "
                             "(0-star records are never reported)")
    if type(limit) is not int or not 1 <= limit <= _LIMIT_MAX:
        raise GenoscopeError(f"invalid limit {limit!r}; choose 1-{_LIMIT_MAX}")
    if type(offset) is not int or offset < 0:
        raise GenoscopeError(f"invalid offset {offset!r}; choose 0 or more")
    gene_raw = gene.strip() if isinstance(gene, str) else None
    return gene_raw or None


def _clinical_variants(min_stars=1, gene=None, acmg_only=False, include_sensitive=True,
                       show_withheld_condition_names=False,
                       limit=10, offset=0) -> ClinicalVariantsOut:
    gene_raw = _validate(min_stars, gene, acmg_only, include_sensitive,
                         show_withheld_condition_names, limit, offset)
    gene_key = gene_raw.upper() if gene_raw else None
    acmg_only, include_sensitive = bool(acmg_only), bool(include_sensitive)
    show_names = bool(show_withheld_condition_names)
    acmg = _load_acmg()
    if acmg_only and acmg is None:
        raise GenoscopeError("the ACMG list could not be loaded, so acmg_only cannot be "
                             "applied", entity="acmg",
                             suggestion="call clinical_variants() without acmg_only")
    gate_closed = not include_sensitive
    # D28: the narrow opt-in switches off the D26 condition-name redaction and nothing
    # else. `gate_closed` keeps deciding which findings exist at all, so a finding whose
    # own gene is sensitive is still removed, uncounted on a filtered query, and never
    # rendered -- `redact` is read only for findings that survived the gate.
    redact = gate_closed and not show_names
    filtered = bool(gene_key) or acmg_only
    # D18: hidden sensitive findings are counted only on the unfiltered query. D14: a
    # direct query for a sensitive gene gets one fixed note and nothing that depends on
    # that gene's content.
    count_sensitive = gate_closed and not filtered
    sensitive_gene_query = gate_closed and gene_key in SENSITIVE_GENES
    args = {"gene": gene_raw, "acmg_only": acmg_only, "min_stars": min_stars,
            "include_sensitive": include_sensitive,
            "show_withheld_condition_names": show_names}
    notes: list[str] = []
    with closing(config.connect_ro("genome")) as gn:     # NotFound -> standard error
        cat_path, meta, gencc_empty = _open_catalog()
        try:
            gn.execute("ATTACH DATABASE ? AS c", (f"file:{cat_path}?mode=ro",))
            try:
                found, events = _matches(gn)
                gencc, event_syms = _enrich(gn, found, events)
                gene_in_catalog = True
                if gene_key and not sensitive_gene_query:
                    gene_in_catalog = gn.execute(
                        "SELECT 1 FROM c.variant_genes WHERE upper(symbol) = ? LIMIT 1",
                        (gene_key,)).fetchone() is not None
            finally:
                gn.execute("DETACH DATABASE c")
        except sqlite3.DatabaseError:
            raise _unknown_build() from None
        for f in found:
            f.sensitive = _is_sensitive(s for s, _ in f.genes)
            f.cclass = chrom_class(f.chrom, f.pos)
        # D19: with the gate closed, hidden sensitive findings take no further part.
        visible = [f for f in found if not (gate_closed and f.sensitive)]
        for f in visible:
            _fill_call(f)           # D27: never for a finding behind the gate
        sex = None
        if any(f.cclass == "X" for f in visible):
            try:
                inferred = _sex_inferred(gn, notes)
            except (sqlite3.Error, KeyError, TypeError, ValueError):
                inferred = None
                notes.append("the sex check could not be computed; chrX calls are "
                             "reported as called")
            sex = SexCheckOut(inferred=inferred)
        wgs = looks_like_wgs(gn)
    male = sex is not None and sex.inferred == "male"
    for f in visible:
        f.zygosity, extra = apply_sex(f.zygosity, f.cclass, male)
        f.gt_caveats = f.gt_caveats + extra
    pairable = set(gencc) | (set(acmg.genes) if acmg else set())
    _partners(visible, pairable)

    # Gates: caller narrowing (uncounted), then the sensitive gate, then stars.
    cands = found
    if gene_key:
        cands = [f for f in cands if gene_key in {s.upper() for s, _ in f.genes}]
    if acmg_only:
        cands = [f for f in cands if any(s in acmg.genes for s, _ in f.genes)]
    held = HeldBack()
    shown: list[_F] = []
    for f in cands:
        if gate_closed and f.sensitive:
            if count_sensitive:
                held.sensitive_genes += 1
        elif f.stars < min_stars:
            held.below_min_stars += 1
        else:
            shown.append(f)
    findings = []
    for f in shown:
        M, G, inh, conflicts = compute_modes(
            [s for s, _ in f.genes], [(n, m) for n, m, _ in f.conditions], gencc, acmg)
        findings.append(_render(f, M, G, inh, conflicts, acmg, min_stars, redact))
    findings.sort(key=_sort_key)
    total = len(findings)
    page = findings[offset:offset + limit]

    nxt = []
    if held.below_min_stars:
        held.below_min_stars_call = held_back_call(args, {"min_stars": 1})
        nxt.append(held.below_min_stars_call)
    if held.sensitive_genes:
        held.sensitive_genes_call = held_back_call(args, {"include_sensitive": True})
        nxt.append(held.sensitive_genes_call)
    if offset + len(page) < total:
        nxt.append(page_call(args, limit, offset + len(page)))

    notes.insert(0, SOURCE_NOTE.format(date=meta["clinvar_release"],
                                       gencc=meta.get("gencc_run_date") or "unknown"))
    if sensitive_gene_query:
        notes.append(SENSITIVE_GENE_QUERY_NOTE)
    elif gate_closed and filtered:
        notes.append(FILTERED_SENSITIVE_NOTE.format(
            call=held_back_call(args, {"include_sensitive": True})))
    # Even a quality note or an empty result must respect the sensitive gate.
    # The existing no-call count covers the whole genome before query filters.
    counts = Counter()
    for loc, (kind, stars, _) in events.items():
        syms = event_syms[loc]
        if gate_closed and _is_sensitive(syms):
            continue
        if kind != "no_call":
            if stars < min_stars or (gene_key and gene_key not in {s.upper() for s in syms}):
                continue
            if acmg_only and not syms.intersection(acmg.genes):
                continue
        counts[kind] += 1
    if total == 0 and not sensitive_gene_query and not counts["conflicting"]:
        if held.below_min_stars or held.sensitive_genes:
            notes.append(f"all {held.below_min_stars + held.sensitive_genes} matching "
                         "finding(s) are held back by the current settings (see "
                         "held_back); this is not a negative result")
        elif not gene_in_catalog:
            notes.append(f"no ClinVar P/LP records for gene {gene_raw} in this catalog")
        else:
            notes.append(f"no matching P/LP ClinVar variants at >= {min_stars} stars" +
                         (" outside the genes that carry a second opt-in"
                          if gate_closed and filtered else ""))
    if held.below_min_stars:
        notes.append(f"{held.below_min_stars} finding(s) with fewer than {min_stars} "
                     "stars were not shown; see held_back.below_min_stars_call")
    if held.sensitive_genes:
        notes.append(SENSITIVE_NOTE.format(n=held.sensitive_genes))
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
    if not wgs:
        notes.append(NON_WGS_NOTE)
    if gencc_empty:
        notes.append(NO_GENCC_NOTE)
    if acmg is None:
        notes.append(ACMG_DEGRADED_NOTE)

    out = ClinicalVariantsOut(
        clinvar_release=meta["clinvar_release"], catalog_built_at=meta.get("built_at"),
        gencc_run_date=meta.get("gencc_run_date"), total_matches=total,
        returned=len(page), offset=offset,
        filters=Filters(min_stars=min_stars, gene=gene_raw, acmg_only=acmg_only,
                        include_sensitive=include_sensitive,
                        show_withheld_condition_names=show_names),
        held_back=held,
        acmg=(AcmgSummary(version=acmg.version, genes_on_list=len(acmg.genes),
                          reportable_findings=sum(f.acmg_reportable for f in findings))
              if acmg is not None else None),
        sex_check=sex,
        statement=STATEMENT.format(date=meta["clinvar_release"]),
        cannot_see=list(CANNOT_SEE), findings=page, notes=notes, next=nxt[:3])
    out._page_args, out._limit = args, limit
    return out


@mcp.tool()
@tool_guard
async def clinical_variants(min_stars: int = 1, gene: str | None = None,
                            acmg_only: bool = False, include_sensitive: bool = True,
                            show_withheld_condition_names: bool = False,
                            limit: int = 10,
                            offset: int = 0) -> ClinicalVariantsOut | ErrorOut:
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
    `more_results` gives the next call.
    Failures: `min_stars`, `limit` and `offset` are validated, never clamped: out of
    range is an error. A missing catalog is a not_found error with the build command.
    A missing finding was not detected by this method: `cannot_see` lists what it
    misses."""
    return await asyncio.to_thread(_clinical_variants, min_stars, gene, acmg_only,
                                   include_sensitive, show_withheld_condition_names,
                                   limit, offset)
