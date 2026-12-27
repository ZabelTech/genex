"""PGx panel format, validation and shared offline build helpers."""

from __future__ import annotations

import json
import logging
import re
from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from typing import NotRequired, TypedDict, cast

from . import config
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
def canonical_score(value: object) -> str:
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


def is_numeric(value: object) -> bool:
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


def expand_wildcard(value: str) -> frozenset[str]:
    """A definition string `A|G` (an IUPAC wildcard, already expanded by the build) to the
    set of allowed site alleles; a plain allele to a one-element set."""
    return frozenset(value.split("|"))


def function_key(f1: str, f2: str) -> str:
    """Order-normalised function-pair key of the bundle's `phenotypes` lookup."""
    return " / ".join(sorted((f1, f2)))


def _natural_key(s: str) -> list[int | str]:
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


# ─── bundle loading and validation ───────────────────────────────────────────
class _Reference(TypedDict):
    ref: str
    chrom: NotRequired[object]
    pos: NotRequired[object]
    alt: NotRequired[object]


class Site(TypedDict):
    id: str
    chrom: str
    pos37: int
    ref37: str
    alts37: list[str]
    min: dict[str, list[str]]
    grch38: _Reference
    type: object
    rsid: NotRequired[object]
    repeat: NotRequired[object]
    inverted: NotRequired[object]
    verified: NotRequired[object]


PopulationText = str | dict[str, str]
DrugText = dict[str, PopulationText]


class Drug(TypedDict):
    drug: str
    level: str
    guideline_url: NotRequired[str | None]
    other_genes: NotRequired[list[str] | None]
    classification: NotRequired[DrugText | None]
    recommendation: NotRequired[DrugText | None]
    implication: NotRequired[DrugText | None]


class SkippedAllele(TypedDict):
    allele: str
    reason: str


@dataclass
class _Allele:
    bases: dict[str, frozenset[str]]  # explicit cells only, before filling from reference
    function: str | None
    activity: str | None
    score_dense: bool
    frequency: dict[str, float]
    label: str | None


@dataclass
class GeneData:
    name: str
    raw: dict[str, object]
    kind: str
    lookup: str
    sites: list[Site]                 # bundle order
    ref_allele: str
    alleles: list[str]                # natural order
    dense: dict[str, list[frozenset[str]]]
    own: dict[str, list[bool]]        # def stored on the allele itself
    function: dict[str, str | None]
    activity: dict[str, str | None]
    defines: list[list[str]]          # per site: non-reference alleles defined there
    score: dict[str, list[frozenset[str] | None]]  # cells PharmCAT would score
    freq: dict[str, dict[str, float]]  # CPIC population fractions for display
    ref38: list[str]                  # PharmCAT's wobble baseline
    phenotypes: dict[str, object]
    gaps: dict[str, object]
    drugs: list[Drug]
    skipped: list[SkippedAllele]
    labels: dict[str, str]
    display_notes: list[str]
    phase_note: str | None


@dataclass
class Bundle:
    header: dict[str, object]
    genes: dict[str, GeneData]
    dropped: dict[str, str]
    pos_index: dict[tuple[str, int], list[Site]]


class _InvalidGene(ValueError):
    """The first malformed field, reported for this gene only."""


def _parse_site(s: object) -> Site:
    if not isinstance(s, dict):
        raise _InvalidGene("site is not an object")
    for k in ("id", "chrom", "pos37", "ref37", "alts37", "min", "type", "grch38"):
        if k not in s:
            raise _InvalidGene(f"site missing {k}")
    g38 = s["grch38"]
    if not (isinstance(g38, dict) and isinstance(g38.get("ref"), str)
            and _ACGT.fullmatch(g38["ref"])):
        raise _InvalidGene(f"site {s.get('id')} has no GRCh38 reference base")
    if not (isinstance(s["chrom"], str) and s["chrom"]
            and type(s["pos37"]) is int and s["pos37"] > 0
            and isinstance(s["ref37"], str) and _ACGT.fullmatch(s["ref37"])):
        raise _InvalidGene(f"site {s.get('id')} has bad chrom/pos37/ref37")
    alts = s["alts37"]
    if not (isinstance(alts, list) and alts
            and all(isinstance(a, str) and _ACGT.fullmatch(a) and a != s["ref37"]
                    for a in alts) and len(set(alts)) == len(alts)):
        raise _InvalidGene(f"site {s['id']} has bad alts37")
    if s["id"] != f"{s['chrom']}:{s['pos37']}:{s['ref37']}":
        raise _InvalidGene(f"site {s['id']} id does not match chrom:pos37:ref37")
    mn = s["min"]
    if not (isinstance(mn, dict) and set(mn) == set(alts)
            and all(isinstance(v, list) and len(v) == 2 and all(isinstance(x, str) for x in v)
                    for v in mn.values())):
        raise _InvalidGene(f"site {s['id']} has bad min forms")
    # All fields consumed as typed values above have been checked. Preserve
    # the complete bundle record, including fields only rendered by the caller.
    return cast(Site, s)


def _parse_sites(raw: object) -> list[Site]:
    if not isinstance(raw, list) or not raw:
        raise _InvalidGene("no sites")
    sites = [_parse_site(s) for s in raw]
    if len({s["id"] for s in sites}) != len(sites):
        raise _InvalidGene("duplicate site id")
    return sites


def _parse_allele(an: str, a: object, lookup: str, sites: dict[str, Site]) -> _Allele:
    if not isinstance(a, dict) or not isinstance(a.get("defs"), dict):
        raise _InvalidGene(f"allele {an} has no defs")
    if "function" not in a or not (a["function"] is None or isinstance(a["function"], str)):
        raise _InvalidGene(f"allele {an} has no function")
    if lookup == "activity_score" and "activity" not in a:
        raise _InvalidGene(f"allele {an} has no activity key")
    if not (a.get("activity") is None or isinstance(a["activity"], str)):
        raise _InvalidGene(f"allele {an} has a non-string activity")
    if not isinstance(a.get("score_dense", False), bool):
        raise _InvalidGene(f"allele {an} has a non-boolean score_dense")
    fr = a.get("frequency")
    if fr is not None and not (isinstance(fr, dict) and all(
            isinstance(k, str) and isinstance(v, (int, float)) and not isinstance(v, bool)
            for k, v in fr.items())):
        raise _InvalidGene(f"allele {an} has a bad frequency map")
    if not (a.get("label") is None or isinstance(a["label"], str)):
        raise _InvalidGene(f"allele {an} has a non-string label")
    bases = {}
    for sid, val in a["defs"].items():
        if sid not in sites:
            raise _InvalidGene(f"allele {an} names unknown site {sid}")
        s = sites[sid]
        if not isinstance(val, str) or not val or not set(val.split("|")) <= {s["ref37"], *s["alts37"]}:
            raise _InvalidGene(f"allele {an} has an invalid allele string at {sid}")
        bases[sid] = expand_wildcard(val)
    return _Allele(bases, a["function"], a.get("activity"), a.get("score_dense", False),
                   dict(fr or {}), a.get("label"))


def _parse_alleles(g: dict[str, object], sites: list[Site],
                   lookup: str) -> tuple[str, dict[str, _Allele]]:
    raw = g.get("alleles")
    if not isinstance(raw, dict) or not raw:
        raise _InvalidGene("no alleles")
    ref = g.get("reference_allele")
    if not isinstance(ref, str) or ref not in raw:
        raise _InvalidGene("reference allele missing")
    by_id = {s["id"]: s for s in sites}
    ref_defs = raw[ref].get("defs") if isinstance(raw[ref], dict) else None
    if not isinstance(ref_defs, dict) or set(ref_defs) != set(by_id):
        raise _InvalidGene("reference allele lacks a def at every site")
    return ref, {n: _parse_allele(n, a, lookup, by_id) for n, a in raw.items()}


def phenotype_keys(lookup: str, values: Sequence[tuple[str | None, str | None]]) -> set[str]:
    """Every lookup a pair of (function, activity) values can produce."""
    if lookup != "activity_score":
        funcs = sorted({f for f, _ in values if f is not None})
        return {function_key(a, b) for i, a in enumerate(funcs) for b in funcs[i:]}
    nums = sorted({canonical_score(v) for _, v in values if is_numeric(v)})
    need = {canonical_score(Decimal(a) + Decimal(b))
            for i, a in enumerate(nums) for b in nums[i:]}
    if any(f is not None and not is_numeric(v) for f, v in values):
        need.add("n/a")
    return need


def _parse_drugs(drugs: object) -> list[Drug]:
    if not isinstance(drugs, list) or not all(
            isinstance(d, dict) and isinstance(d.get("drug"), str)
            and d.get("level") in ("A", "A/B", "B") for d in drugs):
        raise _InvalidGene("bad drugs list")
    for d in drugs:
        if not (d.get("guideline_url") is None or isinstance(d["guideline_url"], str)):
            raise _InvalidGene(f"drug {d['drug']} has a non-string guideline_url")
        if not isinstance(d.get("other_genes") or [], list) or not all(
                isinstance(x, str) for x in (d.get("other_genes") or [])):
            raise _InvalidGene(f"drug {d['drug']} has a bad other_genes list")
        for field in ("classification", "recommendation", "implication"):
            cl = d.get(field)
            if cl is None:
                continue
            if not isinstance(cl, dict) or not all(
                    isinstance(k, str) and (isinstance(v, str) or (
                        isinstance(v, dict) and all(isinstance(x, str) and isinstance(y, str)
                                                    for x, y in v.items())))
                    for k, v in cl.items()):
                raise _InvalidGene(f"drug {d['drug']} has a bad {field}")
    return drugs


def _parse_gene(name: str, g: object) -> GeneData:
    if not isinstance(g, dict):
        raise _InvalidGene("gene entry is not an object")
    kind, lookup = g.get("kind"), g.get("lookup")
    if not isinstance(kind, str) or kind not in ("diplotype", "single_variant"):
        raise _InvalidGene("bad kind")
    if not isinstance(lookup, str) or lookup not in ("function_pair", "activity_score"):
        raise _InvalidGene("bad lookup")
    sites = _parse_sites(g.get("sites"))
    ref, alleles = _parse_alleles(g, sites, lookup)
    notes = g.get("display_notes") or []
    if not (isinstance(notes, list) and all(isinstance(n, str) for n in notes)):
        raise _InvalidGene("display_notes is not a list of strings")
    for k in ("diplotype_note", "phase_note", "site_rsid"):
        if k in g and not (g[k] is None or isinstance(g[k], str)):
            raise _InvalidGene(f"{k} is not a string")
    phen = g.get("phenotypes")
    if not isinstance(phen, dict):
        raise _InvalidGene("no phenotypes lookup")
    gaps = g.get("phenotype_gaps") or {}
    if not isinstance(gaps, dict):
        raise _InvalidGene("bad phenotype_gaps")
    need = phenotype_keys(lookup, [(a.function, a.activity) for a in alleles.values()])
    if kind == "diplotype":
        missing = sorted(k for k in need if k not in phen)
        if missing:
            raise _InvalidGene(f"phenotypes lookup lacks {missing[0]}")
    drugs = _parse_drugs(g.get("drugs"))
    if kind == "single_variant" and (len(sites) != 1 or len(alleles) != 2
                                     or not isinstance(g.get("site_rsid"), str)):
        raise _InvalidGene("single-variant gene must have one site and two alleles")
    skipped = g.get("skipped_alleles") or []
    if not isinstance(skipped, list) or not all(
            isinstance(x, dict) and isinstance(x.get("allele"), str)
            and isinstance(x.get("reason"), str) for x in skipped):
        raise _InvalidGene("skipped_alleles is not a list of {allele, reason} objects")

    # A blank is filled from the reference, which is complete by construction.
    # Only explicit cells score, except on a PharmCAT dense row (CYP2C19 *1).
    ids = [s["id"] for s in sites]
    reference = alleles[ref].bases
    dense = {n: [a.bases.get(sid, reference[sid]) for sid in ids] for n, a in alleles.items()}
    own = {n: [sid in a.bases for sid in ids] for n, a in alleles.items()}
    score = {n: [dense[n][i] if explicit or a.score_dense else None
                 for i, explicit in enumerate(own[n])] for n, a in alleles.items()}
    names = sorted(alleles, key=_natural_key)
    defines = [[n for n in names if n != ref and own[n][i]] for i in range(len(sites))]
    return GeneData(name=name, raw=g, kind=kind, lookup=lookup, sites=sites, ref_allele=ref,
                    alleles=names, dense=dense, own=own, defines=defines, score=score,
                    function={n: a.function for n, a in alleles.items()},
                    activity={n: a.activity for n, a in alleles.items()},
                    freq={n: a.frequency for n, a in alleles.items()},
                    ref38=[s["grch38"]["ref"] for s in sites],
                    phenotypes=phen, gaps=gaps, drugs=drugs, skipped=skipped,
                    labels={n: a.label or n for n, a in alleles.items()},
                    display_notes=notes, phase_note=g.get("phase_note"))


def _read_bundle(path: str, source: config.CatalogText | None = None) -> Bundle:
    source = source or config.catalog_text(path)
    if source.error == "FileNotFoundError":
        raise _unavailable("pgx_panel.json not found")
    if source.error:
        raise _unavailable("pgx_panel.json could not be read") from None
    try:
        data: object = json.loads(source.text)
    except (ValueError, RecursionError):
        raise _unavailable("pgx_panel.json is not valid JSON") from None

    return validate_bundle(data)


def validate_bundle(data: object) -> Bundle:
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
    genes, dropped = {}, {}
    pos_index: dict[tuple[str, int], list[Site]] = {}
    for name, g in data["genes"].items():
        try:
            gd = _parse_gene(name, g)
        except _InvalidGene as reason:
            dropped[name] = str(reason)
            _log.error("pgx bundle: gene %s dropped: %s", name, reason)
            continue
        genes[name] = gd
        for s in gd.sites:
            pos_index.setdefault((s["chrom"], s["pos37"]), []).append(s)
    if not genes:
        raise _unavailable("no gene in pgx_panel.json passed validation")
    return Bundle(header=data, genes=genes, dropped=dropped, pos_index=pos_index)
