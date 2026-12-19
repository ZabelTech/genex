"""PGx panel format, validation and shared offline build helpers."""

from __future__ import annotations

import json
import logging
import os
import re
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation

from .errors import GenoscopeError

_log = logging.getLogger("genoscope.pgx")
SCHEMA_VERSION = 1

SUPPORTED_DIPLOTYPE_GENES = ("CYP2C19", "CYP2C9", "TPMT", "NUDT15", "SLCO1B1", "DPYD",
                             "CYP3A5", "UGT1A1")
SINGLE_VARIANT_GENES = ("VKORC1", "ABCG2", "CYP4F2")
SUPPORTED_GENES = SUPPORTED_DIPLOTYPE_GENES + SINGLE_VARIANT_GENES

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
