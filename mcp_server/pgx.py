"""`pharmacogenomics(gene=None)`: CPIC star-allele calling from a variants-only genome
(specs/pharmacogenomics/spec.md). Reads the checked-in bundle `pgx_panel.json` (built by
build_pgx_data.py from CPIC + PharmCAT positions, lifted to GRCh37) and the genome; it
never calls an outside service.

Honesty rules this module enforces: every consistent diplotype is returned and a
phenotype is set only when they all agree; a site with no row is reference only on a
WGS-like genome (labelled and counted) or where the coverage track says so; inverted
sites need no special case because the bundle stores the GRCh37 reference base; CYP2D6
and the other copy-number / HLA genes are refused, never approximated."""

from __future__ import annotations

import asyncio
import json
import logging
import os
import re
from collections import Counter
from contextlib import closing
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from typing import Any, ClassVar

from pydantic import BaseModel

from . import config
from .app import mcp
from .call_quality import clear_winner, independent_references, low_confidence
from .coverage import callable_status
from .errors import GenoscopeError, NotFound
from .genome_context import looks_like_wgs
from .genotype_calls import PLACEHOLDER_ALTS as _PLACEHOLDER_ALTS
from .genotypes import gt_alleles
from .schemas import Capped, ErrorOut
from .sqlite_checks import has_table
from .tool_guard import tool_guard

_log = logging.getLogger("genoscope.pgx")

PANEL_PATH = os.path.join(os.path.dirname(__file__), "pgx_panel.json")
SCHEMA_VERSION = 1
MAX_DIPLOTYPES = 20
MAX_DEFINES = 8
MAX_NAMED_SITES = 10
MAX_SITE_NEXT = 3
MAX_FREQ_NOTES = 8

SUPPORTED_DIPLOTYPE_GENES = ("CYP2C19", "CYP2C9", "TPMT", "NUDT15", "SLCO1B1", "DPYD",
                             "CYP3A5", "UGT1A1")
SINGLE_VARIANT_GENES = ("VKORC1", "ABCG2", "CYP4F2")
SUPPORTED_GENES = SUPPORTED_DIPLOTYPE_GENES + SINGLE_VARIANT_GENES
SLCO1B1_FALLBACK_RSID = "rs4149056"

NOT_CALLABLE = {
    "CYP2D6": ("needs copy-number and structural-variant calling (deletions, duplications, "
               "hybrid genes) that SNV calls cannot see; an SNV-only diplotype could hide an "
               "ultrarapid or absent allele, so none is given"),
    "G6PD": ("not supported yet: many CPIC alleles have no rsID, and G6PD is X-linked, so "
             "calling it needs hemizygous/heterozygous logic this tool does not have"),
    "HLA-A": "needs HLA typing; CPIC gives no sequence definition",
    "HLA-B": "needs HLA typing; CPIC gives no sequence definition",
    "MT-RNR1": ("mitochondrial gene where heteroplasmy matters; not supported from these "
                "calls"),
    "CFTR": ("CPIC's CFTR guidance is about ivacaftor response, not a metabolizer "
             "phenotype; not supported yet"),
    "RYR1": ("malignant hyperthermia susceptibility variants (hundreds, many of uncertain "
             "function) need clinical confirmation; not supported"),
    "CACNA1S": ("malignant hyperthermia susceptibility variants need clinical "
                "confirmation; not supported"),
    "NAT2": ("unphased NAT2 calls need frequency-based tie-breaking rules; not supported "
             "yet"),
    "CYP2B6": ("includes CYP2B6-CYP2B7 hybrid alleles that SNV calls cannot see; not "
               "supported yet"),
    "IFNL3": "CPIC has retired its IFNL3 drug pairs",
}

# Least to most reduced function; two series never mixed within one gene (spec
# "Phenotype range"). `Indeterminate` is deliberately absent.
PHENOTYPE_ORDER = (
    "Ultrarapid Metabolizer", "Rapid Metabolizer", "Normal Metabolizer",
    "Possible Intermediate Metabolizer", "Likely Intermediate Metabolizer",
    "Intermediate Metabolizer", "Likely Poor Metabolizer", "Poor Metabolizer",
    "Increased Function", "Normal Function", "Possible Decreased Function",
    "Decreased Function", "Poor Function",
)

UNDETERMINED = ("not_covered", "no_call", "conflicting", "unexpected_allele", "ref_mismatch")
_NO_RECOMMENDATION = "No Recommendation"

# The response carries no disclaimer (owner decision, specs/original-feel O10,
# 2026-12-14, withdrawing D23). What stays is the one sentence that describes the data:
# what a normal result does and does not cover. It goes out in `notes`.
PANEL_SCOPE_NOTE = ("A normal result covers the alleles this panel defines; it does not "
                    "rule out variants the panel does not cover.")
# D22: `classification` grades the recommendation; it does not say what the
# recommendation is.
CLASSIFICATION_NOTE = ("`recommendation` is CPIC's own text for that phenotype and may be "
                       "the standard dose; `classification` is the strength of that "
                       "recommendation (for example Strong or Moderate). The full guideline "
                       "is at the guideline link.")
# D18: the fixed wording for the diplotype a standard pharmacogenomic tool reports.
CONVENTIONAL_WORDING = (
    "{name} is the diplotype a standard pharmacogenomic tool reports from unphased data like "
    "these (it explains the most defining positions), and it is what a clinical laboratory "
    "working from these genotypes would report, so {phenotype} is given as the phenotype. The "
    "unphased calls also fit {alts}, which cannot be ruled out without phased or clinical "
    "testing.")
_REF_MISMATCH_LOGGED: set = set()   # site ids already logged (per process)
_BUNDLE_CACHE = None                # (path, mtime_ns, Bundle | PgxBundleUnavailable)

_ACGT = re.compile(r"[ACGT]+")


class PgxBundleUnavailable(GenoscopeError):
    error_type = "not_available"


def _unavailable(reason: str) -> PgxBundleUnavailable:
    return PgxBundleUnavailable(
        f"the pharmacogenomics reference bundle is unavailable ({reason}); rebuild with "
        "build_pgx_data.py or restore mcp_server/pgx_panel.json", entity="pgx_panel")


# ─── shared pure helpers (also imported by build_pgx_data.py) ────────────────
def canonical_score(value) -> str:
    """One string per activity score: plain decimal with `.0` when integral ("2.0",
    "1.5", "0.0"). Non-numeric values ("n/a") pass through verbatim."""
    if isinstance(value, Decimal):
        d = value
    else:
        s = str(value).strip()
        try:
            d = Decimal(s)
        except InvalidOperation:
            return s
    if not d.is_finite():
        return str(value).strip()
    s = format(d.normalize(), "f")
    return s if "." in s else s + ".0"


def is_numeric(value) -> bool:
    if value is None:
        return False
    try:
        return Decimal(str(value).strip()).is_finite()
    except InvalidOperation:
        return False


def trim_min(ref: str, alt: str) -> tuple[str, str]:
    """Strip the shared suffix while both strings keep at least one base; the leading
    anchor at POS is never trimmed, so POS never moves (spec "Minimal forms")."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return ref, alt


def expand_wildcard(value: str) -> frozenset:
    """A definition string `A|G` (an IUPAC wildcard, already expanded by the build) to the
    set of allowed site alleles; a plain allele to a one-element set."""
    return frozenset(value.split("|"))


def function_key(f1: str, f2: str) -> str:
    """Order-normalised function-pair key of the bundle's `phenotypes` lookup."""
    return " / ".join(sorted((f1, f2)))


def _natural_key(s: str):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


# ─── bundle loading and validation ───────────────────────────────────────────
@dataclass
class GeneData:
    name: str
    raw: dict
    kind: str
    lookup: str
    sites: list            # bundle site dicts, bundle order
    ref_allele: str
    alleles: list          # allele names, natural order
    dense: dict            # name -> [frozenset per site]
    own: dict              # name -> [bool per site] (def stored on the allele itself)
    function: dict         # name -> str | None
    activity: dict         # name -> str | None (activity_score genes)
    defines: list          # per site: non-reference alleles defined there
    score: dict            # name -> [set | None per site] (cells PharmCAT would score)
    freq: dict             # name -> {population group: fraction} (CPIC, display only)
    ref38: list            # per site: the GRCh38 REF base (PharmCAT's wobble baseline)
    phenotypes: dict
    gaps: dict
    drugs: list
    skipped: list


@dataclass
class Bundle:
    header: dict
    genes: dict            # name -> GeneData
    dropped: dict          # name -> reason
    pos_index: dict        # (chrom, pos37) -> [site dict]


def _valid_site(s) -> str | None:
    if not isinstance(s, dict):
        return "site is not an object"
    for k in ("id", "chrom", "pos37", "ref37", "alts37", "min", "type", "grch38"):
        if k not in s:
            return f"site missing {k}"
    g38 = s["grch38"]
    if not (isinstance(g38, dict) and isinstance(g38.get("ref"), str)
            and _ACGT.fullmatch(g38["ref"])):
        return f"site {s.get('id')} has no GRCh38 reference base"
    if not (isinstance(s["chrom"], str) and s["chrom"]
            and type(s["pos37"]) is int and s["pos37"] > 0
            and isinstance(s["ref37"], str) and _ACGT.fullmatch(s["ref37"])):
        return f"site {s.get('id')} has bad chrom/pos37/ref37"
    alts = s["alts37"]
    if not (isinstance(alts, list) and alts
            and all(isinstance(a, str) and _ACGT.fullmatch(a) and a != s["ref37"]
                    for a in alts) and len(set(alts)) == len(alts)):
        return f"site {s['id']} has bad alts37"
    if s["id"] != f"{s['chrom']}:{s['pos37']}:{s['ref37']}":
        return f"site {s['id']} id does not match chrom:pos37:ref37"
    mn = s["min"]
    if not (isinstance(mn, dict) and set(mn) == set(alts)
            and all(isinstance(v, list) and len(v) == 2 and all(isinstance(x, str) for x in v)
                    for v in mn.values())):
        return f"site {s['id']} has bad min forms"
    return None


def _validate_gene(name: str, g) -> tuple[GeneData | None, str | None]:
    if not isinstance(g, dict):
        return None, "gene entry is not an object"
    kind, lookup = g.get("kind"), g.get("lookup")
    if kind not in ("diplotype", "single_variant"):
        return None, "bad kind"
    if lookup not in ("function_pair", "activity_score"):
        return None, "bad lookup"
    sites = g.get("sites")
    if not isinstance(sites, list) or not sites:
        return None, "no sites"
    for s in sites:
        r = _valid_site(s)
        if r:
            return None, r
    ids = [s["id"] for s in sites]
    if len(set(ids)) != len(ids):
        return None, "duplicate site id"
    alleles = g.get("alleles")
    if not isinstance(alleles, dict) or not alleles:
        return None, "no alleles"
    ref = g.get("reference_allele")
    if ref not in alleles:
        return None, "reference allele missing"
    idx = {sid: i for i, sid in enumerate(ids)}
    dense, own, func, act, freq = {}, {}, {}, {}, {}
    ref_defs = alleles[ref].get("defs") if isinstance(alleles[ref], dict) else None
    if not isinstance(ref_defs, dict) or set(ref_defs) != set(ids):
        return None, "reference allele lacks a def at every site"
    for an, a in alleles.items():
        if not isinstance(a, dict) or not isinstance(a.get("defs"), dict):
            return None, f"allele {an} has no defs"
        if "function" not in a or not (a["function"] is None or isinstance(a["function"], str)):
            return None, f"allele {an} has no function"
        if lookup == "activity_score" and "activity" not in a:
            return None, f"allele {an} has no activity key"
        if not (a.get("activity") is None or isinstance(a.get("activity"), str)):
            return None, f"allele {an} has a non-string activity"
        if not isinstance(a.get("score_dense", False), bool):
            return None, f"allele {an} has a non-boolean score_dense"
        fr = a.get("frequency")
        if fr is not None and not (isinstance(fr, dict) and all(
                isinstance(k, str) and isinstance(v, (int, float)) and not isinstance(v, bool)
                for k, v in fr.items())):
            return None, f"allele {an} has a bad frequency map"
        if not (a.get("label") is None or isinstance(a["label"], str)):
            return None, f"allele {an} has a non-string label"
        row, mine = [None] * len(sites), [False] * len(sites)
        for sid, val in a["defs"].items():
            if sid not in idx:
                return None, f"allele {an} names unknown site {sid}"
            s = sites[idx[sid]]
            allowed = {s["ref37"], *s["alts37"]}
            if not isinstance(val, str) or not val or not set(val.split("|")) <= allowed:
                return None, f"allele {an} has an invalid allele string at {sid}"
            row[idx[sid]], mine[idx[sid]] = expand_wildcard(val), True
        dense[an], own[an] = row, mine
        func[an] = a["function"]
        act[an] = a.get("activity")
        freq[an] = dict(a.get("frequency") or {})
    # PharmCAT scores the non-blank cells of the definition row; `score_dense` marks a row
    # its DataManager fills in from the reference row (CYP2C19 *1), which then scores at
    # every position. The mask is taken before blanks are filled, the values after.
    counted = {an: [bool(alleles[an].get("score_dense")) or own[an][i] or an == ref
                    for i in range(len(sites))] for an in dense}
    for an in dense:                       # blanks default to the reference allele's def
        dense[an] = [v if v is not None else dense[ref][i] for i, v in enumerate(dense[an])]
    score = {an: [dense[an][i] if c else None for i, c in enumerate(cells)]
             for an, cells in counted.items()}
    notes = g.get("display_notes") or []
    if not (isinstance(notes, list) and all(isinstance(n, str) for n in notes)):
        return None, "display_notes is not a list of strings"
    for k in ("diplotype_note", "phase_note", "site_rsid"):
        if k in g and not (g[k] is None or isinstance(g[k], str)):
            return None, f"{k} is not a string"
    phen = g.get("phenotypes")
    if not isinstance(phen, dict):
        return None, "no phenotypes lookup"
    gaps = g.get("phenotype_gaps") or {}
    if not isinstance(gaps, dict):
        return None, "bad phenotype_gaps"
    if lookup == "function_pair":
        funcs = sorted({f for f in func.values() if f is not None})
        need = {function_key(a, b) for i, a in enumerate(funcs) for b in funcs[i:]}
    else:
        nums = sorted({canonical_score(v) for v in act.values() if is_numeric(v)})
        need = {canonical_score(Decimal(a) + Decimal(b))
                for i, a in enumerate(nums) for b in nums[i:]}
        need |= {"n/a"} if any(not is_numeric(v) and func[n] is not None
                              for n, v in act.items()) else set()
    if kind == "diplotype":
        missing = sorted(k for k in need if k not in phen)
        if missing:
            return None, f"phenotypes lookup lacks {missing[0]}"
    drugs = g.get("drugs")
    if not isinstance(drugs, list) or not all(
            isinstance(d, dict) and isinstance(d.get("drug"), str)
            and d.get("level") in ("A", "A/B", "B") for d in drugs):
        return None, "bad drugs list"
    for d in drugs:
        if not (d.get("guideline_url") is None or isinstance(d["guideline_url"], str)):
            return None, f"drug {d['drug']} has a non-string guideline_url"
        if not isinstance(d.get("other_genes") or [], list) or not all(
                isinstance(x, str) for x in (d.get("other_genes") or [])):
            return None, f"drug {d['drug']} has a bad other_genes list"
        for field in ("classification", "recommendation", "implication"):
            cl = d.get(field)
            if cl is None:
                continue
            if not isinstance(cl, dict) or not all(
                    isinstance(k, str) and (isinstance(v, str) or (
                        isinstance(v, dict) and all(isinstance(x, str) and isinstance(y, str)
                                                    for x, y in v.items())))
                    for k, v in cl.items()):
                return None, f"drug {d['drug']} has a bad {field}"
    if kind == "single_variant" and (len(sites) != 1 or len(alleles) != 2
                                     or not isinstance(g.get("site_rsid"), str)):
        return None, "single-variant gene must have one site and two alleles"
    names = sorted(alleles, key=_natural_key)
    defines = [[n for n in names if n != ref and own[n][i]] for i in range(len(sites))]
    skipped = g.get("skipped_alleles") or []
    if not isinstance(skipped, list) or not all(
            isinstance(x, dict) and isinstance(x.get("allele"), str)
            and isinstance(x.get("reason"), str) for x in skipped):
        return None, "skipped_alleles is not a list of {allele, reason} objects"
    return GeneData(name=name, raw=g, kind=kind, lookup=lookup, sites=sites, ref_allele=ref,
                    alleles=names, dense=dense, own=own, function=func, activity=act,
                    defines=defines, score=score, freq=freq,
                    ref38=[s["grch38"]["ref"] for s in sites],
                    phenotypes=phen, gaps=gaps, drugs=drugs, skipped=skipped), None


def _read_bundle(path: str) -> Bundle:
    if not os.path.exists(path):
        raise _unavailable("pgx_panel.json not found")
    try:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError):
        raise _unavailable("pgx_panel.json could not be read")
    try:
        data = json.loads(text)
    except (ValueError, RecursionError):
        raise _unavailable("pgx_panel.json is not valid JSON")
    if not isinstance(data, dict) or not isinstance(data.get("genes"), dict) \
            or not isinstance(data.get("provenance"), dict):
        raise _unavailable("pgx_panel.json has the wrong shape (expected an object with "
                           "provenance and genes)")
    sv = data.get("schema_version")
    if type(sv) is not int:
        raise _unavailable("pgx_panel.json has no integer schema_version")
    if sv > SCHEMA_VERSION:
        raise _unavailable(f"schema_version {sv} is newer than this server understands "
                           f"({SCHEMA_VERSION})")
    if not data["genes"]:
        raise _unavailable("pgx_panel.json has no genes")
    genes, dropped, pos_index = {}, {}, {}
    for name, g in data["genes"].items():
        gd, reason = _validate_gene(name, g)
        if gd is None:
            dropped[name] = reason
            _log.error("pgx bundle: gene %s dropped: %s", name, reason)
            continue
        genes[name] = gd
        for s in gd.sites:
            pos_index.setdefault((s["chrom"], s["pos37"]), []).append(s)
    if not genes:
        raise _unavailable("no gene in pgx_panel.json passed validation")
    return Bundle(header=data, genes=genes, dropped=dropped, pos_index=pos_index)


def load_bundle(path: str | None = None) -> Bundle:
    """The validated bundle, cached by (path, mtime). Raises PgxBundleUnavailable on a
    fatal problem; never called at import."""
    global _BUNDLE_CACHE
    path = path or PANEL_PATH
    try:
        mtime = os.stat(path).st_mtime_ns
    except OSError:
        mtime = None
    if _BUNDLE_CACHE and _BUNDLE_CACHE[0] == path and _BUNDLE_CACHE[1] == mtime:
        hit = _BUNDLE_CACHE[2]
        if isinstance(hit, PgxBundleUnavailable):
            raise hit
        return hit
    try:
        b = _read_bundle(path)
    except PgxBundleUnavailable as e:
        _BUNDLE_CACHE = (path, mtime, e)
        raise
    _BUNDLE_CACHE = (path, mtime, b)
    return b


# ─── site resolution ─────────────────────────────────────────────────────────
@dataclass
class SiteCall:
    site: dict
    genotype: tuple | None = None     # two site alleles, ref37 first
    call: str = "not_covered"
    quality: str | None = None
    has_row: bool = False
    quality_selected: bool = False

    @property
    def undetermined(self) -> bool:
        return self.call in UNDETERMINED

    @property
    def contributing(self) -> bool:
        return (self.call == "measured" and self.has_row and self.genotype is not None
                and any(x != self.site["ref37"] for x in self.genotype))


@dataclass
class _Ctx:
    conn: Any
    bundle: Bundle
    _wgs: bool | None = None
    _track: bool | None = None

    @property
    def wgs(self) -> bool:
        if self._wgs is None:
            self._wgs = looks_like_wgs(self.conn)
        return self._wgs

    @property
    def track(self) -> bool:
        if self._track is None:
            self._track = has_table(self.conn, "callable_regions")
        return self._track


def _match_alt(R: str, A: str, site: dict) -> str | None:
    """The site allele a row's ALT denotes under normalisation (rule a), else None."""
    tr = trim_min(R, A)
    for alt in site["alts37"]:
        mn = tuple(site["min"][alt])
        if (R, A) == (site["ref37"], alt) or (R, A) == mn or tr == mn:
            return alt
    return None


def classify_row(R: str, A: str, site: dict, others, paired_refs=()) -> tuple[str, str | None]:
    """-> (kind, alt) with kind 'match' | 'ignore' | 'ref_mismatch' | 'unexpected_allele';
    `alt` is the site allele a matching row's ALT stands for. A placeholder lets
    a reference row match here, but resolve_site rejects a selected placeholder.
    First applicable rule wins (spec "Site resolution", rules a-f)."""
    ref37 = site["ref37"]
    alt = _match_alt(R, A, site)
    if alt is not None:
        return "match", alt
    if A in _PLACEHOLDER_ALTS and (R == ref37 or R in paired_refs):
        return "match", ref37
    if any(_match_alt(R, A, o) is not None for o in others):
        return "ignore", None
    if not R or R[0] != ref37[0]:
        return "ref_mismatch", None
    if A == "*" or "," in A:
        return "unexpected_allele", None
    if site["type"] == "snv":
        if (len(R) > 1 or len(A) > 1) and A[:1] == R[0] == ref37:
            return "ignore", None
    elif len(R) == 1 and len(A) == 1 and R == ref37[0]:
        return "ignore", None
    return "unexpected_allele", None


def _site_rows(ctx: _Ctx, site: dict):
    c = site["chrom"]
    return ctx.conn.execute(
        "SELECT ref, alt, gt, filter, dp, gq FROM variants "
        "WHERE chrom IN (?, ?) AND pos = ? ORDER BY rowid",
        (c, f"chr{c}", site["pos37"])).fetchall()


def resolve_site(ctx: _Ctx, site: dict) -> SiteCall:
    others = [o for o in ctx.bundle.pos_index.get((site["chrom"], site["pos37"]), [])
              if o["id"] != site["id"]]
    rows = [(r, (r["ref"] or "").upper(), (r["alt"] or "").upper())
            for r in _site_rows(ctx, site)]
    # Splitting and trimming an insertion may shorten its REF to an anchor.
    # Accept that spelling only beside a recognized observation of this allele.
    paired_refs = set()
    if (len(rows) > 1 and site["type"] == "indel"
            and any(A in _PLACEHOLDER_ALTS for _, _, A in rows)):
        for _, R, A in rows:
            alt = _match_alt(R, A, site)
            if alt is not None:
                paired_refs.update((R, site["min"][alt][0]))
    kinds = [(r, R, A) + classify_row(R, A, site, others, paired_refs) for r, R, A in rows]
    if any(k[3] == "ref_mismatch" for k in kinds):
        if site["id"] not in _REF_MISMATCH_LOGGED:
            _REF_MISMATCH_LOGGED.add(site["id"])
            _log.error("pgx site %s: genome REF disagrees with the bundle's GRCh37 base %s; "
                       "site not determined", site["id"], site["ref37"])
        return SiteCall(site, call="ref_mismatch", has_row=True)
    if any(k[3] == "unexpected_allele" for k in kinds):
        return SiteCall(site, call="unexpected_allele", has_row=True)
    matching = [k for k in kinds if k[3] == "match"]
    ref37 = site["ref37"]
    if matching:
        # Compare dosage only within the same normalized ALT. A 0/0 row
        # for another split ALT says nothing about this allele's dosage.
        by_alt, missing = {}, False
        for r, R, A, _kind, alt in matching:
            got = gt_alleles(r["gt"], R, A)
            if got is None or len(got) != 2:
                # Diagnose a selected unknown allele before reporting missing calls,
                # independent of the order in which the VCF records were loaded.
                missing = True
                continue
            dosage = 0
            for x in got:
                x = x.upper()
                if x in _PLACEHOLDER_ALTS:
                    return SiteCall(site, call="unexpected_allele", has_row=True)
                mapped = ref37 if x == R else (alt if x == A else None)
                if mapped is None:
                    return SiteCall(site, call="unexpected_allele", has_row=True)
                if mapped != ref37:
                    dosage += 1
            by_alt.setdefault(alt, []).append((r, dosage))
        if missing:
            return SiteCall(site, call="no_call", has_row=True)
        # A placeholder with a selected ALT was rejected above. The remaining
        # placeholders are reference calls that may compete with a real ALT.
        placeholders = [r for r, _ in by_alt.pop(ref37, ())]
        copies, selected = Counter(), False
        for alt, observations in by_alt.items():
            if not any(n for _, n in observations):
                continue
            # Duplicated copies of the same ALT call remain a conflict (D21).
            # A placeholder cannot turn that duplicate into a resolvable call.
            if len(observations) > 1 and len({n for _, n in observations}) == 1:
                return SiteCall(site, call="conflicting", has_row=True)
            if placeholders:
                refs = independent_references(placeholders, (r for r, _ in observations))
                observations.extend((r, 0) for r in refs)
            if len(observations) > 1:
                winner = clear_winner([r for r, _ in observations])
                if winner is None:
                    return SiteCall(site, call="conflicting", has_row=True)
                copies[alt] = observations[winner][1]
                selected = True
            else:
                copies[alt] = observations[0][1]
        n = sum(copies.values())
        if n > 2:
            return SiteCall(site, call="conflicting", has_row=True)
        alts = [a for a in site["alts37"] for _ in range(copies[a])]
        gt = tuple([ref37] * (2 - n) + alts)
        # A weak observation still limits confidence, even if it lost on quality.
        low = any(low_confidence(r["dp"], r["gq"], r["filter"]) for r, *_ in matching)
        q = "low_confidence" if (low or site.get("repeat")) else "ok"
        return SiteCall(site, genotype=gt, call="measured", quality=q, has_row=True,
                        quality_selected=selected)
    c, p = site["chrom"], site["pos37"]
    if ctx.track:                                     # the coverage track decides
        st = callable_status(ctx.conn, [(c, p), (f"chr{c}", p)])
        if st and st[0] == "filtered":
            return SiteCall(site, call="no_call")
        if st and st[0] == "homozygous_reference":
            q = "low_confidence" if site.get("repeat") else "ok"
            return SiteCall(site, genotype=(ref37, ref37), call="measured", quality=q)
        # Interpolated depth can support the WGS assumption below, never a measurement.
        if not st or st[0] != "estimated_coverage":
            return SiteCall(site, call="not_covered")
    if not ctx.wgs:
        return SiteCall(site, call="not_covered")
    return SiteCall(site, genotype=(ref37, ref37), call="assumed_reference")


# ─── output models ───────────────────────────────────────────────────────────
class PgxSite(BaseModel):
    rsid: str | None = None
    chrom: str
    pos37: int
    ref37: str
    alts37: list[str]
    genotype: str | None = None
    call: str
    quality: str | None = None
    inverted: bool = False
    defines: list[str] = []
    defines_more: int = 0


class PgxDiplotype(BaseModel):
    diplotype: str
    function_pair: str | None = None
    activity_score: str | None = None
    phenotype: str | None = None
    score: int
    conventional_call: bool = False
    frequency_note: str | None = None


class PgxPhenotypeCandidate(BaseModel):
    phenotype: str | None = None
    diplotypes: list[str]
    diplotypes_total: int


class PgxDrug(BaseModel):
    drug: str
    level: str
    guideline_url: str | None = None
    classification: str | dict[str, Any] | None = None
    # CPIC's own text for the phenotype: what to do (dosing included) and what the
    # phenotype means for the drug. Shaped like `classification`: one value for one
    # phenotype, a per-phenotype map when several are possible, a per-population map
    # inside either when CPIC words adults and children differently.
    recommendation: str | dict[str, Any] | None = None
    implication: str | dict[str, Any] | None = None
    applies_to_phenotypes: list[str] | None = None
    applies_to_scores: list[str] | None = None
    other_genes: list[str] = []


class PgxVariant(BaseModel):
    allele: str
    site: str
    genotype: str
    zygosity: str
    activity: str | None = None
    note: str | None = None


class PgxFallback(BaseModel):
    site: str
    genotype: str
    function_pair: str
    interpretation: str | None = None


class PgxGene(BaseModel):
    gene: str
    kind: str
    reference_allele: str | None = None
    sites: list[PgxSite] = []
    sites_total: int = 0
    sites_measured: int = 0
    sites_assumed: int = 0
    sites_undetermined: int = 0
    sites_not_covered: int = 0
    diplotypes: list[PgxDiplotype] = []
    diplotypes_total: int = 0
    phenotype: str | None = None
    phenotype_candidates: list[PgxPhenotypeCandidate] = []
    phenotype_range: str | None = None
    ambiguity: str | None = None
    drugs: list[PgxDrug] = []
    drugs_note: str | None = None
    confidence: str = "not_determined"
    caveats: list[str] = []
    next: list[str] = []
    # single-variant genes
    site: PgxSite | None = None
    allele_labels: list[str] | None = None
    cpic_wording: str | None = None
    phenotype_note: str | None = None
    # DPYD
    variants_found: list[PgxVariant] | None = None
    normal_variants_observed: list[PgxVariant] | None = None
    activity_score: str | None = None
    activity_label: str | None = None
    phase_note: str | None = None
    # SLCO1B1
    fallback: PgxFallback | None = None
    rs4149056_genotype: str | None = None

    def by_id_hint(self) -> str:
        return f'pharmacogenomics(gene="{self.gene}")'


class PgxNotCallable(BaseModel):
    gene: str
    reason: str


class PgxBundleInfo(BaseModel):
    panel_version: str | None = None
    cpic_version: str | None = None
    date_accessed: str | None = None
    pharmcat_version: str | None = None


class PgxGenomeInfo(BaseModel):
    looks_like_wgs: bool
    coverage_track: bool
    reference_assumption: str


class PgxOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "genes"
    genes: list[PgxGene]
    not_callable: list[PgxNotCallable]
    bundle: PgxBundleInfo
    genome: PgxGenomeInfo
    notes: list[str] = []
    next: list[str] = []

    def cap(self, budget: int, offset: int = 0):
        """Shed trailing genes like the base class, but name the omitted genes and the
        calls that fetch them (this tool has no offset). The replacement note can be
        longer than the base note, so re-measure and shed more while over budget."""
        full = list(self.genes)
        res = super().cap(budget, offset)
        if res is not None or len(self.genes) == len(full):
            return res
        kept = len(self.genes)
        while True:
            self.genes = full[:kept]
            omitted = [g.gene for g in full[kept:]]
            calls = " and ".join(f'pharmacogenomics(gene="{g}")' for g in omitted)
            self.truncated = True
            self.truncation = (f"response capped at {budget} chars: omitted "
                               f"{', '.join(omitted)}: call {calls}")
            if len(self.model_dump_json()) <= budget:
                return None
            if kept <= 1:
                self.genes = full
                self.truncated, self.truncation = False, None
                return full[0]
            kept -= 1


# ─── wording helpers ─────────────────────────────────────────────────────────
def _site_label(site: dict) -> str:
    return site.get("rsid") or f"{site['chrom']}:{site['pos37']}"


def _gt_str(gt) -> str | None:
    return "/".join(gt) if gt else None


def _undetermined_phrase(calls) -> str | None:
    """One naming rule for caveats, DPYD labels, drugs_note and next: identifiers for
    undetermined sites other than plain not_covered (at most 10, then "and N more"),
    plain not_covered sites only as a count."""
    named = [c for c in calls if c.undetermined and c.call != "not_covered"]
    nc = sum(1 for c in calls if c.call == "not_covered")
    parts = []
    if named:
        ids = [f"{_site_label(c.site)} ({c.call})" for c in named[:MAX_NAMED_SITES]]
        s = ("site " if len(named) == 1 else "sites ") + ", ".join(ids)
        if len(named) > MAX_NAMED_SITES:
            s += f" and {len(named) - MAX_NAMED_SITES} more"
        parts.append(s)
    if nc:
        parts.append(f"{nc} defining site{'s' if nc != 1 else ''} not covered by this "
                     "genome")
    return " and ".join(parts) if parts else None


def _pct(v: float) -> str:
    pct = v * 100
    return f"{pct:.1f}" if pct >= 0.1 else f"{pct:.2g}"


def _group_names(names, limit=3) -> str:
    """"A, B and C samples", naming at most `limit` of CPIC's population groups."""
    names = list(names)
    shown = names[:limit]
    rest = len(names) - len(shown)
    text = shown[0] if len(shown) == 1 else ", ".join(shown[:-1]) + " and " + shown[-1]
    text += " samples"
    if rest:
        text += f" and {rest} other population group" + ("s" if rest > 1 else "")
    return text


def _rarest_allele(gd: GeneData, a: str, b: str) -> str:
    """The pair's limiting allele: one CPIC publishes no frequency for (the note then says
    so), else the one with the lowest maximum frequency across population groups."""
    opts = [((1, max(f.values())) if (f := gd.freq.get(n) or {}) else (0, 0), _natural_key(n), n)
            for n in sorted({a, b}, key=_natural_key)]
    return min(opts)[2]


def frequency_note(gd: GeneData, a: str, b: str) -> str:
    """One templated sentence on how common a candidate's rarest allele is (D19: CPIC's
    numbers, for display only; they never change a call, a score or an order)."""
    n = _rarest_allele(gd, a, b)
    f = gd.freq.get(n) or {}
    if not f:
        return f"{n}: CPIC publishes no allele frequency for it"
    parts = []
    zero = sorted(p for p, v in f.items() if v == 0)
    pos = {p: v for p, v in f.items() if v > 0}
    if zero:
        parts.append("not observed in " + _group_names(zero))
    if pos:
        lo, hi = min(pos.values()), max(pos.values())
        rng = _pct(lo) if lo == hi else f"{_pct(lo)}-{_pct(hi)}"
        parts.append(f"{rng}% in " + _group_names(sorted(pos)))
    return f"{n}: " + ", ".join(parts) + " (CPIC)"


def _join_or(items) -> str:
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " or " + items[-1]


def phenotype_range(phenotypes) -> str | None:
    ph = sorted({p for p in phenotypes if p and p != "Indeterminate"},
                key=lambda p: ((0, PHENOTYPE_ORDER.index(p), "") if p in PHENOTYPE_ORDER
                               else (1, 0, p)))
    if len(ph) < 2:
        return None
    last = {p.rsplit(" ", 1)[-1] for p in ph}
    if (len(last) == 1 and all(p in PHENOTYPE_ORDER for p in ph)):
        word = last.pop()
        return _join_or([p.rsplit(" ", 1)[0] for p in ph]) + " " + word
    return _join_or(ph)


def _collapse(per_pop):
    """Classification for one key: one string when every population agrees, else the
    per-population map."""
    if isinstance(per_pop, dict):
        vals = set(per_pop.values())
        return vals.pop() if len(vals) == 1 else dict(per_pop)
    return per_pop


def relevant(pair: dict, key: str | None):
    """Drug relevance predicate (spec): -> (relevant, classification for key or None)."""
    cl = pair.get("classification")
    if not cl:
        return True, None
    if key is None or key not in cl:
        return False, None
    v = cl[key]
    vals = list(v.values()) if isinstance(v, dict) else [v]
    if vals and all(x == _NO_RECOMMENDATION for x in vals):
        return False, None
    return True, _collapse(v)


def _text_for(pair: dict, field: str, key: str):
    """CPIC's `recommendation` or `implication` text for one phenotype key, or None."""
    v = (pair.get(field) or {}).get(key)
    return _collapse(v) if v else None


def _drug_entry(pair: dict, classification=None, **extra) -> PgxDrug:
    return PgxDrug(drug=pair["drug"], level=pair["level"],
                   guideline_url=pair.get("guideline_url"), classification=classification,
                   other_genes=list(pair.get("other_genes") or []), **extra)


def drugs_for_keys(gd: GeneData, keys: list[str], by: str):
    """Pairs relevant to at least one key. One key: classification for it. Several:
    `applies_to_<by>` and classification per key. -> list[PgxDrug]."""
    out = []
    for pair in gd.drugs:
        hits = [(k, c) for k in keys for ok, c in [relevant(pair, k)] if ok]
        if not hits:
            continue
        if len(keys) == 1:
            out.append(_drug_entry(pair, hits[0][1],
                                   recommendation=_text_for(pair, "recommendation", keys[0]),
                                   implication=_text_for(pair, "implication", keys[0])))
            continue
        cls = {k: c for k, c in hits if c is not None} or None
        extra = {f"applies_to_{by}": [k for k, _ in hits]} if pair.get("classification") \
            else {}
        for field in ("recommendation", "implication"):
            texts = {k: t for k, _ in hits for t in [_text_for(pair, field, k)] if t}
            if texts:
                extra[field] = texts
        out.append(_drug_entry(pair, cls, **extra))
    return out


def _other_gene_caveats(drugs) -> list[str]:
    out = []
    for genes in sorted({tuple(d.other_genes) for d in drugs if d.other_genes}):
        called = [g for g in genes if g in SUPPORTED_GENES]
        uncalled = [g for g in genes if g not in SUPPORTED_GENES]
        names = ", ".join(d.drug for d in drugs if tuple(d.other_genes) == genes)
        s = f"the guideline for {names} also depends on {', '.join(genes)}"
        if uncalled:
            s += f"; {', '.join(uncalled)} is not called by this tool"
        if called:
            s += f"; see the {', '.join(called)} result in this response"
        out.append(s + ", so no per-phenotype classification is given")
    return out


# ─── gene-level assembly ─────────────────────────────────────────────────────
def _site_out(gd: GeneData, i: int, c: SiteCall) -> PgxSite:
    s = c.site
    d = gd.defines[i]
    return PgxSite(rsid=s.get("rsid"), chrom=s["chrom"], pos37=s["pos37"], ref37=s["ref37"],
                   alts37=list(s["alts37"]), genotype=_gt_str(c.genotype), call=c.call,
                   quality=c.quality, inverted=bool(s.get("inverted")),
                   defines=d[:MAX_DEFINES], defines_more=max(0, len(d) - MAX_DEFINES))


def _listed(c: SiteCall, full: bool) -> bool:
    if full:
        return True
    return c.has_row or (c.undetermined and c.call != "not_covered") \
        or bool(c.site.get("inverted"))


def _common(gd: GeneData, calls, full: bool) -> PgxGene:
    out = PgxGene(gene=gd.name, kind=gd.kind, reference_allele=gd.ref_allele)
    out.sites = [_site_out(gd, i, c) for i, c in enumerate(calls) if _listed(c, full)]
    out.sites_total = len(calls)
    out.sites_measured = sum(1 for c in calls if c.call == "measured")
    out.sites_assumed = sum(1 for c in calls if c.call == "assumed_reference")
    out.sites_undetermined = sum(1 for c in calls if c.undetermined)
    out.sites_not_covered = sum(1 for c in calls if c.call == "not_covered")
    return out


def _standard_caveats(gd: GeneData, calls, bundle: Bundle) -> list[str]:
    cav = []
    n_ass = sum(1 for c in calls if c.call == "assumed_reference")
    if n_ass:
        cav.append(f"{n_ass} of {len(calls)} defining sites have no variant call and are "
                   "assumed to match the GRCh37 reference because this genome looks like a "
                   "whole genome. The raw calls do not confirm this assumption.")
    for i, c in enumerate(calls):
        s = c.site
        if s.get("inverted") and c.genotype and s["ref37"] in c.genotype:
            uses = [n for n in gd.alleles if s["ref37"] in gd.dense[n][i]
                    and gd.own[n][i] and n != gd.ref_allele]
            sole = [n for n in uses if sum(gd.own[n]) == 1]
            head = (f"at {_site_label(s)} the GRCh37 reference base {s['ref37']} is itself a "
                    "star-allele base: ")
            rest = len(uses) - len(sole)
            if sole:
                body = (f"it is the only defining variant of {', '.join(sole[:4])}, so a "
                        f"genome with no call there carries {_join_or(sole[:4])} rather than "
                        f"CPIC's reference allele {gd.ref_allele}")
            else:
                body = (f"it is part of the definition of {uses[0]} and {rest - 1} other "
                        "alleles, so a genome with no call there does not match CPIC's "
                        f"reference allele {gd.ref_allele}")
            if sole and rest:
                body += (f"; the same base is part of the definition of {rest} other allele"
                         f"{'s' if rest != 1 else ''}, which need their own defining "
                         "variants as well")
            cav.append(head + body)
    for c in calls:
        if c.call == "measured" and c.quality == "low_confidence":
            if c.site.get("repeat"):
                cav.append(f"{_site_label(c.site)} is a short tandem repeat; short-read "
                           "genotypes there are unreliable, so it is treated as low "
                           "confidence")
            else:
                cav.append(f"{_site_label(c.site)} has a low-confidence call (low depth, low "
                           "genotype quality or a failed filter)")
    ph = _undetermined_phrase(calls)
    if ph:
        cav.append(f"could not be read: {ph}; alleles defined there were not tested")
    for note in gd.raw.get("display_notes") or []:
        cav.append(note)
    skipped = gd.skipped
    struct = [s for s in skipped if s.get("reason") in ("structural", "no defining variants")]
    if struct:
        cav.append(f"alleles CPIC defines but this panel skips: {len(struct)} (structural or "
                   "without defining variants: "
                   + ", ".join(s.get("allele", "?") for s in struct) + ")")
    skew = [s for s in skipped if str(s.get("reason", "")).startswith("defining site absent")]
    if skew:
        cav.append(f"newer alleles are not covered: {len(skew)} CPIC allele"
                   f"{'s' if len(skew) != 1 else ''} ("
                   + ", ".join(s.get("allele", "?") for s in skew)
                   + ") have defining sites missing from the pinned PharmCAT positions file, "
                   "so a carrier of one of them may be reported as a different allele")
    if gd.raw.get("diplotype_note"):
        cav.append(f"CPIC note: {gd.raw['diplotype_note']}")
    return cav


def _site_next(calls) -> list[str]:
    out = []
    for c in calls:
        if len(out) >= MAX_SITE_NEXT:
            break
        if (c.undetermined and c.call != "not_covered") or c.quality == "low_confidence":
            s = c.site
            out.append(f'query_variant(rsid="{s["rsid"]}")' if s.get("rsid")
                       else f'query_variant(chrom="{s["chrom"]}", pos={s["pos37"]})')
    return out


def _normal_phenotype(gd: GeneData):
    ref = gd.ref_allele
    if gd.lookup == "activity_score":
        a = gd.activity.get(ref)
        if not is_numeric(a):
            return None
        return gd.phenotypes.get(canonical_score(Decimal(str(a)) * 2))
    f = gd.function.get(ref)
    return gd.phenotypes.get(function_key(f, f)) if f else None


def _phenotype_of(gd: GeneData, a: str, b: str):
    """-> (function_pair display, score key, phenotype, gap reason)."""
    fa, fb = gd.function[a], gd.function[b]
    fp = f"{fa or 'no CPIC function'} / {fb or 'no CPIC function'}"
    nofunc = [n for n in (a, b) if gd.function[n] is None]
    if nofunc:
        return fp, None, None, (f"CPIC has not assigned a function to {' or '.join(sorted(set(nofunc), key=_natural_key))}")
    if gd.lookup == "activity_score":
        va, vb = gd.activity[a], gd.activity[b]
        key = (canonical_score(Decimal(str(va)) + Decimal(str(vb)))
               if is_numeric(va) and is_numeric(vb) else "n/a")
    else:
        key = function_key(fa, fb)
    if key not in gd.phenotypes:
        return fp, key, None, f"no CPIC phenotype is published for {key}"
    p = gd.phenotypes[key]
    if p is None:
        return fp, key, None, (f"no CPIC phenotype is published for {key}"
                               + (f" ({gd.gaps[key]})" if gd.gaps.get(key) else ""))
    return fp, key, p, None


@dataclass
class _Cand:
    name: str
    a: str
    b: str
    score: int
    function_pair: str
    key: str | None
    phenotype: str | None
    gap: str | None
    conventional: bool = False


def _cell_score(gd: GeneData, i: int, name: str, base: str) -> int:
    """PharmCAT's per-position match score for one allele copy (`NamedAllele.initialize`
    plus `scoreForSample`): a defined cell scores 1, except that a wobble (IUPAC) cell
    scores 0 when the base assigned to this copy is the GRCh38 reference base."""
    cell = gd.score[name][i]
    if cell is None:
        return 0
    return 0 if (len(cell) > 1 and base == gd.ref38[i]) else 1


def diplotype_score(gd: GeneData, a: str, b: str, det) -> int:
    """PharmCAT's diplotype score: the two alleles' scores over the determined positions,
    maximised over the arrangements of each site's two bases across the gene copies
    (`DiplotypeMatcher` keeps the best-scoring sequence pair). Missing positions are
    dropped from the count, as PharmCAT drops them."""
    total = 0
    da, db = gd.dense[a], gd.dense[b]
    for i, g in det:
        best = 0
        for x, y in ((g[0], g[1]), (g[1], g[0])):
            if x in da[i] and y in db[i]:
                best = max(best, _cell_score(gd, i, a, x) + _cell_score(gd, i, b, y))
        total += best
    return total


def enumerate_diplotypes(gd: GeneData, calls) -> list[_Cand] | None:
    """Every unordered allele pair consistent with the determined sites (D7), ordered by
    PharmCAT's match score (D17); None when no site is determined (spec step 2a)."""
    det = [(i, c.genotype) for i, c in enumerate(calls) if not c.undetermined]
    if not det:
        return None
    viable = [n for n in gd.alleles
              if all(gd.dense[n][i] & set(g) for i, g in det)]
    out = []
    for x, a in enumerate(viable):
        da = gd.dense[a]
        for b in viable[x:]:
            db = gd.dense[b]
            if all((g[0] in da[i] and g[1] in db[i]) or (g[1] in da[i] and g[0] in db[i])
                   for i, g in det):
                a1, b1 = sorted((a, b), key=_natural_key)
                fp, key, ph, gap = _phenotype_of(gd, a1, b1)
                out.append(_Cand(f"{a1}/{b1}", a1, b1,
                                 diplotype_score(gd, a1, b1, det), fp, key, ph, gap))
    out.sort(key=lambda c: (-c.score, _natural_key(c.name)))
    if out and len([c for c in out if c.score == out[0].score]) == 1:
        out[0].conventional = True          # D18: unique top score
    return out


def _candidates_by_phenotype(cands) -> list[PgxPhenotypeCandidate]:
    groups: dict = {}
    for c in cands:
        groups.setdefault(c.phenotype, []).append(c.name)
    order = sorted(groups, key=lambda p: (p is None, (PHENOTYPE_ORDER.index(p)
                                                     if p in PHENOTYPE_ORDER else 99), p or ""))
    return [PgxPhenotypeCandidate(phenotype=p, diplotypes=groups[p][:MAX_DIPLOTYPES],
                                  diplotypes_total=len(groups[p])) for p in order]


def _list_phenotypes(cands) -> str:
    names = sorted({c.phenotype or "no CPIC phenotype" for c in cands},
                   key=lambda p: (PHENOTYPE_ORDER.index(p) if p in PHENOTYPE_ORDER else 99, p))
    return _join_or(names)


def _list_names(cands, limit=4) -> str:
    shown = [f"{c.name} ({c.phenotype or 'no CPIC phenotype'})" for c in cands[:limit]]
    more = len(cands) - limit
    if more > 0:
        return ", ".join(shown) + f" and {more} more"
    return shown[0] if len(shown) == 1 else ", ".join(shown[:-1]) + " and " + shown[-1]


_WHY_UNPHASED = ("The variants may sit on the same copy of the gene or on different copies, "
                 "and unphased short-read data cannot tell which.")
_WHY_CLOSE = ("A clinical pharmacogenomic test can resolve this. The candidates are ordered by "
              "how many defining positions each explains, the same match score a standard "
              "pharmacogenomic tool uses to pick the one it reports.")
_WHY_TIED = ("A clinical pharmacogenomic test can resolve this. The candidates explain the same "
             "number of defining positions, so the match score does not choose between them.")


def _why(calls, tied: bool = False) -> str:
    """Why several diplotypes remain: unphased heterozygous sites and/or unread sites."""
    parts = []
    if sum(1 for c in calls if c.contributing and len(set(c.genotype)) == 2) >= 2:
        parts.append(_WHY_UNPHASED)
    ph = _undetermined_phrase(calls)
    if ph:
        parts.append(f"{ph[0].upper()}{ph[1:]} could not be read, so alleles defined there "
                     "cannot be ruled out.")
    if not parts:
        parts.append("These calls do not distinguish them.")
    return " ".join(parts + [_WHY_TIED if tied else _WHY_CLOSE])


def call_diplotype_gene(gd: GeneData, calls, bundle: Bundle, full: bool) -> PgxGene:
    out = _common(gd, calls, full)
    cav = _standard_caveats(gd, calls, bundle)
    cands = enumerate_diplotypes(gd, calls)
    out.next = _site_next(calls)
    if gd.name == "SLCO1B1":
        site_c = next((c for c in calls if c.site.get("rsid") == SLCO1B1_FALLBACK_RSID), None)
        if site_c is not None and not site_c.undetermined:
            out.rs4149056_genotype = _gt_str(site_c.genotype)
    if cands is None:                                   # step 2a
        out.drugs_note = "phenotype unresolved: no defining site could be read"
        out.confidence = "not_determined"
        out.caveats = cav
        return out
    out.diplotypes_total = len(cands)
    shown = cands[:MAX_DIPLOTYPES]
    alts = [c for c in shown if not c.conventional][:MAX_FREQ_NOTES] if len(cands) > 1 else []
    out.diplotypes = [PgxDiplotype(diplotype=c.name, function_pair=c.function_pair,
                                   activity_score=(c.key if gd.lookup == "activity_score"
                                                   else None),
                                   phenotype=c.phenotype, score=c.score,
                                   conventional_call=c.conventional,
                                   frequency_note=(frequency_note(gd, c.a, c.b)
                                                   if c in alts else None))
                      for c in shown]
    if len(cands) > MAX_DIPLOTYPES:
        cav.append(f"{len(cands)} diplotypes fit these calls; only the first "
                   f"{MAX_DIPLOTYPES} are listed (unread or unphased sites leave many "
                   "combinations open)")
    gaps = sorted({c.gap for c in cands if c.gap})
    for g in gaps[:5]:
        cav.append(f"phenotype unresolved for some candidates: {g}")
    if gd.lookup == "activity_score":
        na = sorted({n for c in cands for n in (c.a, c.b)
                     if gd.function[n] is not None and not is_numeric(gd.activity[n])},
                    key=_natural_key)
        if na:
            cav.append("no numeric CPIC activity value for " + ", ".join(na[:8])
                       + ("" if len(na) <= 8 else f" and {len(na) - 8} more")
                       + "; diplotypes with them use CPIC's n/a key")
    phens = {c.phenotype for c in cands}
    if not cands:                                       # step 7
        cav.append("no known allele pair fits the calls; this can mean a rare allele the "
                   "panel does not define or a calling error")
        out.phenotype_candidates = []
        fb = _slco1b1_fallback(gd, calls) if gd.name == "SLCO1B1" else None
        if fb:
            return _apply_fallback(out, gd, fb, cav)
        out.drugs_note = "phenotype unresolved: no known allele pair fits the calls"
        out.confidence = "not_determined"
        out.caveats = cav
        return out
    out.phenotype_candidates = _candidates_by_phenotype(cands)
    any_undet = any(c.undetermined for c in calls)
    agreed = phens.pop() if len(phens) == 1 else None
    # D18: when exactly one candidate has the top match score, its phenotype is reported -
    # the call a standard pharmacogenomic tool makes from unphased data - while every other
    # candidate stays in the output. A tied top score still reports no phenotype (D12).
    conv = next((c for c in cands if c.conventional), None)
    reported = agreed if agreed is not None else (conv.phenotype if conv else None)
    normal = _normal_phenotype(gd)
    withheld = reported is not None and any_undet and reported == normal
    if reported is not None and not withheld:
        out.phenotype = reported
    if out.phenotype is None and gd.name == "SLCO1B1" and all(c.phenotype is None
                                                               for c in cands):
        fb = _slco1b1_fallback(gd, calls)
        if fb:
            if len(cands) > 1:
                out.ambiguity = (f"{len(cands)} diplotypes fit these calls: "
                                 f"{_list_names(cands)}; none has a CPIC phenotype. "
                                 + _why(calls))
            return _apply_fallback(out, gd, fb, cav, no_call=False)
    nonnull = [c for c in cands if c.phenotype is not None]
    distinct = {c.phenotype for c in nonnull}
    if agreed is None:
        out.phenotype_range = phenotype_range(distinct)
    if withheld:
        ph = _undetermined_phrase(calls)
        out.drugs_note = (f"phenotype withheld: {ph} could not be read, so a normal result "
                          "cannot be concluded; drug guidance is not listed")
        if agreed is not None:
            out.ambiguity = (f"The calls that could be read fit {_list_names(cands)}, all "
                             f"{agreed}, but {ph} could not be read and could carry a "
                             "variant, so a normal result cannot be concluded.")
        else:
            out.ambiguity = (f"The calls that could be read fit {_list_names(cands)}; "
                             f"{conv.name} is the diplotype a standard pharmacogenomic tool "
                             f"would report ({reported}), but {ph} could not be read and "
                             "could carry a variant, so a normal result cannot be concluded.")
    elif out.phenotype is not None and agreed is not None:
        if len(cands) > 1:
            out.ambiguity = (f"{len(cands)} diplotypes fit these calls: "
                             f"{_list_names(cands)}. They all give {agreed}, so the "
                             "phenotype is reported, but the diplotype itself is not "
                             "resolved. " + _why(calls))
        _assign_drugs(out, gd, cands)
    elif out.phenotype is not None:                      # D18 conventional call
        others = [c for c in cands if c is not conv]
        out.ambiguity = (CONVENTIONAL_WORDING.format(name=conv.name, phenotype=reported,
                                                     alts=_list_names(others))
                         + " " + _why(calls))
        _assign_drugs(out, gd, [conv])
        out.drugs_note = (f"drugs are listed for {reported}, the phenotype of {conv.name}; the "
                          f"alternative candidates would give {_list_phenotypes(others)}"
                          + (f"; {out.drugs_note}" if out.drugs_note else ""))
    else:
        if not nonnull:
            gap = gaps[0] if gaps else "no CPIC phenotype"
            out.drugs_note = f"phenotype unresolved: {gap}"
            out.ambiguity = (f"The calls fit {_list_names(cands)}, but {gap}, so no "
                             "phenotype is given.")
        else:
            out.ambiguity = (f"{len(cands)} diplotypes fit these calls: "
                             f"{_list_names(cands)}, so no single phenotype is given. "
                             + _why(calls, tied=conv is None))
            _assign_drugs(out, gd, cands)
            note = "phenotype unresolved: candidate diplotypes disagree"
            out.drugs_note = (note + "; the list spans several possible phenotypes"
                              + (f"; {out.drugs_note}" if out.drugs_note else ""))
    out.caveats = cav + _other_gene_caveats(out.drugs)
    out.confidence = _diplotype_confidence(calls, cands, out.phenotype)
    return out


def _assign_drugs(out: PgxGene, gd: GeneData, cands) -> None:
    nonnull = [c for c in cands if c.phenotype is not None]
    if gd.lookup == "activity_score":
        keys = sorted({c.key for c in nonnull if c.key}, key=_score_sort)
        out.drugs = drugs_for_keys(gd, keys, "scores")
        if len(keys) > 1:
            out.drugs_note = "the list spans several activity scores; see applies_to_scores"
    else:
        keys = [p for p in sorted({c.phenotype for c in nonnull},
                                  key=lambda p: (PHENOTYPE_ORDER.index(p)
                                                 if p in PHENOTYPE_ORDER else 99, p))]
        out.drugs = drugs_for_keys(gd, keys, "phenotypes")


def _score_sort(k: str):
    return (0, Decimal(k)) if is_numeric(k) else (1, Decimal(0))


def _supports_high_confidence(calls) -> bool:
    """Require direct evidence (D20). A reference row also needs adequate quality:
    it can rule out alleles or even define one at an inverted site."""
    measured = [c for c in calls if c.has_row and c.call == "measured"]
    return (bool(measured) and all(c.quality == "ok" and not c.quality_selected for c in measured)
            and not any(c.call == "conflicting" for c in calls))


def _diplotype_confidence(calls, cands, phenotype) -> str:
    if not any(not c.undetermined for c in calls) or not cands:
        return "not_determined"
    if any(c.undetermined for c in calls) or phenotype is None:
        return "low"
    if len(cands) > 1 or not _supports_high_confidence(calls):
        return "moderate"
    return "high"


# ─── SLCO1B1 fallback ────────────────────────────────────────────────────────
def _slco1b1_fallback(gd: GeneData, calls):
    idx = next((i for i, c in enumerate(calls)
                if c.site.get("rsid") == SLCO1B1_FALLBACK_RSID), None)
    if idx is None or calls[idx].undetermined:
        return None
    ref = gd.ref_allele
    ref_base = gd.dense[ref][idx]
    if len(ref_base) != 1:
        return None
    t = next(iter(ref_base))
    var = [n for n in gd.alleles if n != ref and sum(gd.own[n]) == 1 and gd.own[n][idx]]
    if len(var) != 1 or len(gd.dense[var[0]][idx]) != 1:
        return None
    c_base = next(iter(gd.dense[var[0]][idx]))
    fmap = {t: gd.function[ref], c_base: gd.function[var[0]]}
    gt = calls[idx].genotype
    if any(x not in fmap or fmap[x] is None for x in gt):
        return None
    f1, f2 = fmap[gt[0]], fmap[gt[1]]
    key = function_key(f1, f2)
    return PgxFallback(site=SLCO1B1_FALLBACK_RSID, genotype=_gt_str(gt),
                       function_pair=f"{f1} / {f2}",
                       interpretation=gd.phenotypes.get(key))


def _apply_fallback(out: PgxGene, gd: GeneData, fb: PgxFallback, cav,
                    no_call: bool = True) -> PgxGene:
    out.fallback = fb
    why = ("no allele pair fits these calls, so (as PharmCAT does when no call can be "
           "determined) the" if no_call else
           "a star-allele pair fits these calls but CPIC gives it no phenotype, so this tool "
           "falls back further than PharmCAT would and interprets the")
    cav.append(f"{why} {fb.site} genotype alone: {fb.genotype} gives "
               f"{fb.interpretation or 'no CPIC phenotype'}")
    if fb.interpretation:
        out.drugs = drugs_for_keys(gd, [fb.interpretation], "phenotypes")
        out.drugs_note = "drugs come from the single-site rs4149056 fallback"
    else:
        out.drugs_note = "phenotype unresolved; the single-site fallback has no CPIC phenotype"
    out.caveats = cav + _other_gene_caveats(out.drugs)
    out.confidence = "low"
    return out


# ─── DPYD path ───────────────────────────────────────────────────────────────
def call_dpyd(gd: GeneData, calls, bundle: Bundle, full: bool) -> PgxGene:
    out = _common(gd, calls, full)
    out.phase_note = gd.raw.get("phase_note")
    cav = _standard_caveats(gd, calls, bundle)
    out.next = _site_next(calls)
    out.variants_found, out.normal_variants_observed = [], []
    ref = gd.ref_allele
    ref_act = gd.activity.get(ref)
    ref_val = Decimal(str(ref_act)) if is_numeric(ref_act) else Decimal("1.0")

    def nonnormal(name):
        a = gd.activity.get(name)
        return not is_numeric(a) or Decimal(str(a)) < ref_val

    if all(c.undetermined for c in calls):
        out.drugs_note = "phenotype unresolved: no defining site could be read"
        out.confidence = "not_determined"
        out.caveats = cav
        return out
    # shared site (used by several non-reference alleles) and the multi-site allele
    multi = [n for n in gd.alleles if n != ref and sum(gd.own[n]) > 1]
    hap = multi[0] if len(multi) == 1 else None
    s1 = s2 = None
    if hap:
        hap_sites = [i for i, o in enumerate(gd.own[hap]) if o]
        shared = [i for i in hap_sites if len(gd.defines[i]) > 1]
        if len(shared) == 1 and len(hap_sites) == 2:
            s1 = shared[0]
            s2 = next(i for i in hap_sites if i != s1)

    def var_copies(i):
        c = calls[i]
        if c.undetermined:
            return None
        rd = gd.dense[ref][i]
        return [x for x in c.genotype if x not in rd]

    entries = []          # (allele, site index, copies)
    for i, c in enumerate(calls):
        if i in (s1, s2):
            continue
        vc = var_copies(i)
        if not vc:
            continue
        by_allele = Counter()
        for x in vc:
            owners = [n for n in gd.defines[i] if x in gd.dense[n][i]]
            if len(owners) == 1:
                by_allele[owners[0]] += 1
            else:
                cav.append(f"{_site_label(c.site)}: observed {x} matches no single CPIC DPYD "
                           "allele; not scored")
        for n, k in by_allele.items():
            entries.append((n, i, k))
    if s1 is not None:
        single = next((n for n in gd.defines[s1] if n != hap), None)
        v1, v2 = var_copies(s1), var_copies(s2)
        if v1 is not None:
            n1 = len(v1)
            n2 = len(v2) if v2 is not None else None
            if n1:
                name = hap if (n2 is not None and n2 >= n1) else single
                entries.append((name, s1, n1))
                if n2 is not None and n2 > n1:
                    cav.append(f"{_site_label(calls[s2].site)} carries more variant copies "
                               f"than {_site_label(calls[s1].site)}; the extra copy matches no "
                               "CPIC DPYD allele and is not scored")
            elif n2:
                cav.append(f"{_site_label(calls[s2].site)} carries a variant but "
                           f"{_site_label(calls[s1].site)} is reference, which matches no "
                           "CPIC DPYD allele; it is not scored")
        elif v2:
            entries.append((hap, s2, len(v2)))
            cav.append(f"{_site_label(calls[s1].site)} could not be read, so {hap} is "
                       f"inferred from {_site_label(calls[s2].site)} alone (as PharmCAT does)")
    acts = []
    for name, i, k in entries:
        c = calls[i]
        v = PgxVariant(allele=name, site=_site_label(c.site), genotype=_gt_str(c.genotype),
                       zygosity="homozygous" if k == 2 else "heterozygous",
                       activity=gd.activity.get(name))
        if nonnormal(name):
            out.variants_found.append(v)
            acts += [gd.activity.get(name)] * k
        else:
            v.note = "normal activity, no effect on the score"
            out.normal_variants_observed.append(v)
    nonnum = [n for n, i, k in entries if nonnormal(n) and not is_numeric(gd.activity.get(n))]
    if nonnum:
        key = "n/a"
        cav.append("no numeric CPIC activity value for " + ", ".join(sorted(set(nonnum)))
                   + "; no activity score is summed")
    else:
        vals = sorted(Decimal(str(a)) for a in acts)[:2]
        vals += [ref_val] * (2 - len(vals))
        key = canonical_score(sum(vals))
    phenotype = gd.phenotypes.get(key)
    het_nonnormal = sum(1 for v in out.variants_found if v.zygosity == "heterozygous")
    if out.variants_found:
        if het_nonnormal >= 2:
            cav.append("unphased data: two or more decreased/no-function variants are "
                       "heterozygous; following CPIC they are taken to be on different "
                       "copies of the gene, which is an assumption")
        else:
            cav.append("unphased data, but the score does not depend on phase here (at most "
                       "one decreased/no-function variant is heterozygous)")
    crit = [c for i, c in enumerate(calls)
            if c.undetermined and any(nonnormal(n) for n in gd.defines[i])]
    normal = _normal_phenotype(gd)
    out.activity_score, out.phenotype = key, phenotype
    if crit:
        ph = _undetermined_phrase(crit)
        if phenotype is not None and phenotype == normal:
            out.phenotype, out.activity_score = None, None
            out.activity_label = f"not determined: {ph} could not be read"
            out.phenotype_candidates = []
            out.drugs_note = (f"phenotype withheld: {ph} could not be read, so a normal "
                              "result cannot be concluded; drug guidance is not listed")
        else:
            out.activity_label = f"at least as low as {key}"
    if out.phenotype is not None:
        out.phenotype_candidates = [PgxPhenotypeCandidate(phenotype=out.phenotype,
                                                          diplotypes=[], diplotypes_total=0)]
        out.drugs = drugs_for_keys(gd, [key], "scores")
    elif out.drugs_note is None:
        out.drugs_note = (f"phenotype unresolved: no CPIC phenotype is published for {key}"
                          + (f" ({gd.gaps[key]})" if gd.gaps.get(key) else ""))
    out.caveats = cav + _other_gene_caveats(out.drugs)
    if crit or out.phenotype is None:
        out.confidence = "low"
    elif het_nonnormal >= 2 or not _supports_high_confidence(calls):
        out.confidence = "moderate"
    else:
        out.confidence = "high"
    return out


# ─── single-variant genes ────────────────────────────────────────────────────
def call_single_variant(gd: GeneData, calls, bundle: Bundle, full: bool) -> PgxGene:
    out = _common(gd, calls, True)
    c = calls[0]
    out.site = _site_out(gd, 0, c)
    out.sites = []
    out.next = _site_next(calls)
    cav = []
    lab = {n: (gd.raw["alleles"][n].get("label") or n) for n in gd.alleles}
    rsid = gd.raw.get("site_rsid")
    cav.append(f"only {rsid} is read; the gene's star alleles are not called, and CPIC "
               "alleles defined by other sites are not assessed")
    if c.undetermined:
        ph = _undetermined_phrase(calls)
        cav.append(f"could not be read: {ph}")
        out.confidence = "not_determined"
        out.drugs_note = "phenotype unresolved: the site could not be read"
        out.caveats = cav
        return out
    labels = []
    by_base = {}
    for n in gd.alleles:
        for x in gd.dense[n][0]:
            by_base.setdefault(x, n)
    for x in c.genotype:
        n = by_base.get(x)
        labels.append(lab.get(n) or (f"{n}" if n else f"{x} (no CPIC allele)"))
    out.allele_labels = labels
    names = [by_base.get(x) for x in c.genotype]
    if c.call == "assumed_reference":
        cav.append(f"this result rests on the absence of a variant call at {rsid}, read as "
                   "reference because the genome looks like a whole genome; it is not "
                   "confirmed, and no population-frequency check is applied")
    if all(n is not None and gd.function.get(n) for n in names):
        key = function_key(gd.function[names[0]], gd.function[names[1]])
        out.phenotype = gd.phenotypes.get(key)
        out.cpic_wording = (f"{gd.function[names[0]]} / {gd.function[names[1]]}"
                            + (f": {out.phenotype}" if out.phenotype else ""))
    if out.phenotype is None:
        note = gd.raw.get("diplotype_note")
        out.phenotype_note = ((f"CPIC: {note} " if note else "")
                              + "No phenotype is given; the genotype is reported and the "
                              "guideline is linked.")
    else:
        out.phenotype_candidates = [PgxPhenotypeCandidate(phenotype=out.phenotype,
                                                          diplotypes=[], diplotypes_total=0)]
    out.drugs = drugs_for_keys(gd, [out.phenotype], "phenotypes")
    if not out.drugs:
        out.drugs_note = "no CPIC level A or B drug pair applies to this result"
    out.caveats = cav + _other_gene_caveats(out.drugs)
    out.confidence = "high" if _supports_high_confidence(calls) else "moderate"
    return out


# ─── the tool ────────────────────────────────────────────────────────────────
def call_gene(ctx: _Ctx, gd: GeneData, full: bool) -> PgxGene:
    calls = [resolve_site(ctx, s) for s in gd.sites]
    if gd.kind == "single_variant":
        out = call_single_variant(gd, calls, ctx.bundle, full)
    elif gd.name == "DPYD":
        out = call_dpyd(gd, calls, ctx.bundle, full)
    else:
        out = call_diplotype_gene(gd, calls, ctx.bundle, full)
    if any(c.call == "conflicting" for c in calls):
        out.caveats.append("Overlapping calls could not be combined reliably. The genotype "
                           "at each conflicting site is undetermined.")
    if any(c.quality_selected for c in calls):
        out.caveats.append("For repeated calls of the same allele, one call passed the "
                           "filters and had the best support from genotype quality and "
                           "read depth. Only that call was used. Confidence is at most moderate.")
    if ctx.track and out.sites_assumed:
        out.caveats.append("The assumed sites have estimated coverage from nearby depths. "
                           "That estimate cannot confirm their genotypes.")
    return out


def _not_callable(names=None) -> list[PgxNotCallable]:
    return [PgxNotCallable(gene=g, reason=r) for g, r in NOT_CALLABLE.items()
            if names is None or g in names]


def _pharmacogenomics(gene) -> PgxOut:
    """The tool's blocking worker. A bundle that passes validation but is still unusable
    (a field of the wrong type deeper in, say) must degrade to the structured
    `not_available` error, never a bare ToolError; the cause is logged in full."""
    try:
        return _build_response(gene)
    except GenoscopeError:
        raise
    except Exception as e:
        _log.exception("pharmacogenomics failed on the bundle at %s", PANEL_PATH)
        raise _unavailable(f"the bundle could not be used ({type(e).__name__})") from e


def _build_response(gene) -> PgxOut:
    want = None
    if gene is not None and str(gene).strip():
        want = str(gene).strip().upper()
        if want not in SUPPORTED_GENES and want not in NOT_CALLABLE:
            raise NotFound(
                f"unknown gene {gene!r}; supported: {', '.join(SUPPORTED_GENES)}; "
                f"listed as not callable: {', '.join(NOT_CALLABLE)}", entity="gene",
                suggestion="call pharmacogenomics() for every supported gene")
    bundle = load_bundle()
    if want in SUPPORTED_GENES and want not in bundle.genes:
        raise _unavailable(f"gene {want} failed validation: "
                           f"{bundle.dropped.get(want, 'not in the bundle')}")
    prov = bundle.header.get("provenance") or {}
    info = PgxBundleInfo(panel_version=bundle.header.get("panel_version"),
                         cpic_version=prov.get("cpic_version"),
                         date_accessed=prov.get("date_accessed"),
                         pharmcat_version=prov.get("pharmcat_version"))
    with closing(config.connect_ro("genome")) as conn:
        ctx = _Ctx(conn, bundle)
        wgs, track = ctx.wgs, ctx.track
        genome = PgxGenomeInfo(
            looks_like_wgs=wgs, coverage_track=track,
            reference_assumption=("coverage_track" if track else
                                  "assumed_on_wgs_like_genome" if wgs else "none"))
        notes, nxt = [PANEL_SCOPE_NOTE], []
        if want in NOT_CALLABLE:
            return PgxOut(genes=[], not_callable=_not_callable({want}), bundle=info,
                          genome=genome, notes=notes)
        names = [want] if want else [g for g in SUPPORTED_GENES if g in bundle.genes]
        genes = [call_gene(ctx, bundle.genes[g], full=want is not None) for g in names]
    if want is None:
        for g, reason in bundle.dropped.items():
            notes.append(f"gene {g} was dropped from the bundle as malformed ({reason}); "
                         "the other genes are shown")
        for g in genes:
            unresolved = g.kind == "diplotype" and g.phenotype is None
            if (unresolved or g.confidence in ("low", "not_determined")) and len(nxt) < 5:
                nxt.append(f'pharmacogenomics(gene="{g.gene}")')
    if any(d.classification for g in genes for d in g.drugs):
        notes.append(CLASSIFICATION_NOTE)         # D22
    if not wgs and not track:
        notes.append("this genome does not look like a whole genome and has no coverage "
                     "track. Defining sites without a variant row remain undetermined.")
    return PgxOut(genes=genes, not_callable=_not_callable() if want is None else [],
                  bundle=info, genome=genome, notes=notes, next=nxt)


@mcp.tool()
@tool_guard
async def pharmacogenomics(gene: str | None = None) -> PgxOut | ErrorOut:
    """Use when the user asks how their genes may affect their response to medicines
    (clopidogrel, statins, warfarin, thiopurines). Milliseconds.
    Covers CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5, UGT1A1, plus
    single-site VKORC1, ABCG2 and CYP4F2. Per gene: the defining-site calls with
    `sites_assumed`/`sites_undetermined`/`sites_not_covered` counts, every CPIC
    diplotype the unphased calls allow, and a `phenotype`: the one all candidates share,
    else the top-scoring candidate's (`conventional_call`), with `phenotype_candidates`
    and an `ambiguity` note. A tie across phenotypes leaves the result unresolved.
    Unread defining sites can withhold a normal result. Drug pairs carry CPIC
    level, the guideline link, `recommendation`
    (CPIC's text for that phenotype, dosing included), `implication` and
    `classification`, the strength of that recommendation. DPYD gives an activity score, not a diplotype. CYP2D6 (copy number and hybrid
    alleles are invisible in SNV calls), G6PD (no rsIDs, X-linked logic), HLA-A, HLA-B
    and others sit under `not_callable` with the reason.
    `gene` (default none) limits the answer to one gene, every site listed, e.g.
    pharmacogenomics(gene="CYP2C19").
    Failures: an unknown gene symbol is a not_found error listing the supported and
    not-callable genes. A supported gene without readable sites has confidence
    `not_determined`. A gene outside the panel can be listed under `not_callable`.
    Report what was assumed and what is ambiguous, and give CPIC's `recommendation`
    for the phenotype as returned. Cite the guideline link and keep alternatives
    conditional. Separate published guidance from personal instructions. Never tell
    someone to start, stop or change medication. Recommend confirming medication
    decisions with a qualified clinician and appropriate testing."""
    return await asyncio.to_thread(_pharmacogenomics, gene)
