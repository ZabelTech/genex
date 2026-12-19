"""`lineage()` tool (specs/lineage/spec.md): maternal line (mtDNA haplogroup), paternal line
(Y haplogroup), archaic-human alleles, and the finer-ancestry placement among merged
1000 Genomes reference groups (specs/finer-ancestry/spec.md; the rule and the wording are
in finer_ancestry.py).

Everything is computed locally from bundled data (`lineage_mt.json`, `lineage_y.json`,
`archaic_panel.json`); nothing is downloaded at run time. Each section either has a result
or says `available: false` with a plain reason, and one failing section never fails the
tool. Bundles are loaded lazily, validated, cached (failures cached as a reason string) and
never at import time. Pure functions (`score_profile`, `place_y`, token conversion) take
plain data so they test without a genome; `build_lineage_data.py` imports `place_y` so the
build-time reference check and the run-time walk cannot drift.
"""

from __future__ import annotations

import asyncio
import json
import logging
import os
import re
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from contextlib import closing
from dataclasses import dataclass, field
from sqlite3 import Connection, Row
from typing import Literal, NamedTuple, NotRequired, TypedDict, TypeGuard, TypeVar, cast

from pydantic import BaseModel, Field

from . import config
from . import finer_ancestry
from .ancestry_inference import infer_population
from .app import mcp
from .availability import has_pop_freq, hint
from .call_quality import low_confidence
from .coverage import coverage_source, variant_chrom_aliases
from .errors import GenoscopeError
from .finer_ancestry import FinerAccuracy, FinerProvenance
from .genome_context import Genotype, GenotypeContext, determine_genotype
from .genotype_calls import PLACEHOLDER_ALTS
from .genotypes import gt_alleles, resolved_pair
from .lineage_placement import (
    MarkerState, Mask, YNode, YWalk,
    Y_ANCESTRAL_DENOM, Y_MAX_ANCESTRAL as Y_MAX_ANCESTRAL, Y_MIN_DERIVED,
    in_mask as _in_mask, max_emitted_steps as _max_emitted_steps, place_y, y_allowed_ancestral,
)
from .schemas import Capped, ErrorOut
from .sqlite_checks import has_table
from .summary_checks import NO_RSID_NOTE, Y_CALLS_MALE_MIN, sex_check
from .tool_guard import tool_guard
from .trait_panel import load_panel
from .variant_stats import HAP, HET, PAR_GRCH37, fold_stats, meta_values, stored_stats

_log = logging.getLogger("genoscope.lineage")

_DIR = os.path.dirname(os.path.abspath(__file__))
_MT_PATH = os.path.join(_DIR, "lineage_mt.json")
_Y_PATH = os.path.join(_DIR, "lineage_y.json")
_ARCHAIC_PATH = os.path.join(_DIR, "archaic_panel.json")
_MT_CACHE: _MtTree | str | None = None
_Y_CACHE: _YTree | str | None = None
_ARCHAIC_CACHE: _ArchaicPanel | None = None

# ── named constants (unvalidated heuristics where marked) ──────────────────────────────
MT_LIST_MAX = 50
Y_LIST_MAX = 50
MT_REF_MISMATCH_MAX = 2
MT_REF_MISMATCH_FRACTION = 0.10
MT_RCRS_LEN = 16569
MT_RCRS_N_POS = 3107
MT_MAX_PATH = 80
# Confidence bands: unvalidated heuristics derived from HaploGrep's quality bands.
MT_SCORE_LOW = 0.80
MT_SCORE_HIGH = 0.90
MT_GAP_MIN = 0.02
Y_INMASK_CALLS_MIN = 20            # unvalidated heuristic
Y_CONF_HIGH_ANCESTRAL_DENOM = 50   # `high` needs at most 1 in 50 on the path
Y_CONF_LOW_ANCESTRAL_DENOM = 10    # over 1 in 10 on the path is `low`
Y_CONF_HIGH_DERIVED = 3            # unvalidated heuristics
Y_CONF_HIGH_TOTAL_DERIVED = 10
Y_CONF_LOW_TOTAL_DERIVED = 4
Y_MIN_PATH_CALLED = 1              # D18: at least one observed derived call on the path
Y_STEP_MAX_CHARS = 212          # D12: the longest real step in the shipped bundle
Y_PATH_MAX_CHARS = 10_600         # 50 steps x 212 (D12)
Y_STEP_NAMES_MAX = 5
Y_MARKER_NAME_MAX = 30
NOTES_MAX_LINES = 10
NOTE_MAX_CHARS = 200
NEXT_MAX = 3

_SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
_MT_CHROMS = ("chrM", "M", "MT", "chrMT")
_Y_CHROMS = ("chrY", "Y")
_X_CHROMS = ("chrX", "X")
SEX_SAMPLE_ROWS = 5_000    # D28: rows read per contig for the sex check's genotype shares
_FORM_TOKEN = re.compile(r"^(\d+)(?:([ACGT])|(d)|\.(\d+)([ACGT])|\.(X)([ACGT]))(!{0,2})$")
_PROFILE_TOKEN = re.compile(r"^(\d+)(?:[ACGT]|d|\.\d+[ACGT]+|\.X[ACGT])$")

# ── result models ─────────────────────────────────────────────────────────────────────
class _Section(BaseModel):
    available: bool = False
    reason: str | None = None
    caveats: list[str] = Field(default_factory=list)


class ProfileStats(BaseModel):
    rows_read: int = 0
    failed_filter: int = 0
    used: int = 0
    heterozygous_excluded: int = 0
    ignored_positions: int = 0
    unconvertible: int = 0
    skipped_unparseable: int = 0
    low_confidence_rows_used: int = 0


class RunnerUp(BaseModel):
    haplogroup: str
    score: float


class UncertainCall(BaseModel):
    position: int
    ref: str
    alt: str
    gt: str | None = None


class MaternalSection(_Section):
    haplogroup: str | None = None
    score: float | None = None
    confidence: Literal["high", "moderate", "low"] | None = None
    path: list[str] = Field(default_factory=list)
    runner_up: RunnerUp | None = None
    supporting: list[str] = Field(default_factory=list)
    supporting_total: int | None = None
    missing_expected: list[str] = Field(default_factory=list)
    missing_expected_total: int | None = None
    private_mutations: list[str] = Field(default_factory=list)
    private_mutations_total: int | None = None
    profile: ProfileStats | None = None
    uncertain_heterozygous: list[UncertainCall] = Field(default_factory=list)
    tree: str | None = None


class YStep(BaseModel):
    haplogroup: str
    derived_markers: list[str] = Field(default_factory=list)
    derived_count: int = 0
    derived_called: int = 0
    derived_assumed: int = 0
    ancestral_count: int = 0
    no_call_count: int = 0


class ConflictingMarker(BaseModel):
    marker: str
    haplogroup: str
    position: int


class YCheck(BaseModel):
    y_detected: bool
    y_calls: int
    y_calls_min: int
    x_het_ratio: float | None = None
    x_het_ratio_basis: str | None = Field(
        None, description="how x_het_ratio was obtained: 'exact' (every row counted, from "
                          "precomputed statistics or a genome small enough to read whole) "
                          "or 'sampled' (bounded rows per contig). y_calls is exact either "
                          "way, and it alone is the gate.")


class YStats(BaseModel):
    markers_in_bundle: int = 0
    derived: int = 0
    ancestral: int = 0
    no_call: int = 0
    assumed_reference: int = 0
    heterozygous_sites_ignored: int = 0
    no_call_rows: int = Field(default=0, description="sites (positions), not rows, counted once each")
    low_confidence_rows: int = 0
    nonhet_calls_in_mask: int = 0


class YSupport(BaseModel):
    result_called: int = 0
    result_assumed: int = 0
    path_called: int = 0
    path_assumed: int = 0


class PaternalSection(_Section):
    haplogroup: str | None = None
    label: str | None = None
    path: list[YStep] = Field(default_factory=list)
    conflicting_markers: list[ConflictingMarker] = Field(default_factory=list)
    conflicting_markers_total: int | None = None
    confidence: Literal["high", "moderate", "low"] | None = None
    y_check: YCheck | None = None
    stats: YStats | None = None
    support: YSupport | None = None
    tree: str | None = None


class TagSnp(BaseModel):
    rsid: str
    copies: int | None = None
    determined: bool = False


class ArchaicEvidence(BaseModel):
    archaic_origin: str
    phenotype: str
    pmids: list[str]


class ArchaicItem(BaseModel):
    id: str
    title: str
    source: Literal["neanderthal", "denisovan", "archaic_unspecified"]
    copies: int | None = None
    determined: bool = False
    basis: Literal["called", "assumed_reference", "coverage_confirmed"] | None = None
    reason: str | None = None
    sentence: str
    status: str
    allele_frequency: float | None = None
    frequency_population: str | None = None
    informative_in_population: bool | None = None
    evidence: ArchaicEvidence
    caveats: list[str] = Field(default_factory=list)
    tag_snps: list[TagSnp] = Field(default_factory=list)
    tags_disagree: bool = False


class ArchaicSection(_Section):
    items: list[ArchaicItem] = Field(default_factory=list)
    population_used: str | None = None
    panel_version: str | None = None


class NearestPopulation(BaseModel):
    population: str
    label: str
    score: float


class FinerAncestrySection(_Section):
    method: str | None = None
    resolution: str | None = None
    nearest_populations: list[NearestPopulation] = Field(default_factory=list)
    accuracy_note: str | None = None
    # Added by the finer-ancestry stream (specs/finer-ancestry/spec.md section 3); all
    # additive, so the field names and meanings above are unchanged.
    status: Literal["placed", "between_or_outside_reference", "not_placed"] | None = None
    status_reason: str | None = None
    group: str | None = None
    group_label: str | None = None
    confidence: float | None = None
    between_or_outside_reference_groups: bool | None = Field(
        default=None,
        description="false means the between/outside rule did not fire; it does not mean "
                    "the genome is unadmixed, and the rule misses some recent admixture")
    closest_mixture: list[str] | None = None
    markers_in_panel: int | None = None
    markers_used: int | None = None
    markers_missed: int | None = None
    accuracy: FinerAccuracy | None = None
    statements: list[str] = Field(default_factory=list)
    provenance: FinerProvenance | None = None


class LineageOut(Capped):
    """Four independent sections; each is available or says why not. The module bounds
    every list itself (LIST_FIELD None: `cap()` is a no-op)."""
    maternal: MaternalSection
    paternal: PaternalSection
    archaic: ArchaicSection
    finer_ancestry: FinerAncestrySection
    population: str | None = None
    population_source: Literal["caller", "inferred"] | None = None
    notes: list[str] = Field(default_factory=list)
    next: list[str] = Field(default_factory=list)


def _reset_caches() -> None:
    global _MT_CACHE, _Y_CACHE, _ARCHAIC_CACHE
    _MT_CACHE = _Y_CACHE = _ARCHAIC_CACHE = None


def _row_passes_filter(filt: object) -> bool:
    """The one row predicate of the tool: FILTER NULL, empty, '.' or PASS (any case)."""
    if filt is None:
        return True
    s = str(filt).strip()
    return s in ("", ".") or s.upper() == "PASS"


def _read_json(path: str, label: str) -> tuple[object, str | None]:
    """-> (object, None) or (None, failure reason). Never raises."""
    if not os.path.exists(path):
        return None, f"{label} is not available on this server"
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh), None
    except (OSError, UnicodeDecodeError, ValueError, RecursionError):
        return None, f"{label} on this server could not be read"


# ── maternal line: bundle ─────────────────────────────────────────────────────────────
_Rule = tuple[tuple[str, ...], tuple[str, ...]]
_Confidence = Literal["high", "moderate", "low"]


@dataclass
class _MtTree:
    names: list[str]
    parents: list[int]
    depth: list[int]
    expected: list[frozenset[str]]
    wsum: list[float]        # sum of weights of each expected set
    weights: dict[str, float]
    rules: list[_Rule]       # sorted for application
    ignored: frozenset[str]
    ignored_positions: frozenset[int]
    rcrs: str
    tree_name: str


def _parse_form(tok: object) -> re.Match[str] | None:
    m = _FORM_TOKEN.match(tok) if isinstance(tok, str) else None
    return m


def _token_pos(tok: str) -> int | None:
    m = re.match(r"^(\d+)", tok)
    return int(m.group(1)) if m else None


def _load_mt() -> _MtTree | str:
    global _MT_CACHE
    if _MT_CACHE is None:
        try:
            _MT_CACHE = _read_mt()
        except Exception as e:   # noqa: BLE001 - a bad bundle is a reason, never a crash
            _MT_CACHE = f"the mitochondrial tree bundle is invalid ({type(e).__name__})"
        if isinstance(_MT_CACHE, str):
            _log.error("lineage_mt.json: %s", _MT_CACHE)
    return _MT_CACHE


def _read_mt() -> _MtTree | str:
    data, err = _read_json(_MT_PATH, "the mitochondrial tree bundle (lineage_mt.json)")
    return err or _parse_mt(data)


def _parse_mt(data: object) -> _MtTree | str:
    bad = "the mitochondrial tree bundle (lineage_mt.json) is invalid: "
    if not isinstance(data, dict) or data.get("schema_version") != 1 or data.get("kind") != "mtdna":
        return bad + "wrong schema"
    if data.get("insertion_form") != "per_base":
        return bad + "insertion_form is not per_base"
    rcrs = data.get("rcrs")
    if not (isinstance(rcrs, str) and len(rcrs) == MT_RCRS_LEN and not set(rcrs) - set("ACGTN")):
        return bad + "rcrs is not the 16,569-bp rCRS"
    nodes = data.get("nodes")
    if not isinstance(nodes, list) or not nodes:
        return bad + "no nodes"
    ignored = data.get("ignored")
    ig_pos = data.get("ignored_positions")
    if not (isinstance(ignored, list) and isinstance(ig_pos, list)
            and all(isinstance(p, int) for p in ig_pos)):
        return bad + "ignored lists malformed"
    for t in ignored:
        m = _parse_form(t)
        if not m or m.group(8):
            return bad + f"ignored token {t!r}"
    ignored, ig_pos = frozenset(ignored), frozenset(ig_pos)
    weights = data.get("weights")
    if not isinstance(weights, dict):
        return bad + "weights malformed"
    for k, v in weights.items():
        m = _parse_form(k)
        if not m or m.group(8) or isinstance(v, bool) or not isinstance(v, (int, float)) \
                or not 1.0 <= v <= 10.0:
            return bad + f"weight {k!r}"
    rules = _mt_rules(data.get("rules") or [])
    if isinstance(rules, str):
        return bad + rules
    tree = _MtTree([], [], [], [], [], weights, rules, ignored, ig_pos, rcrs,
                   str(data.get("tree_name") or "PhyloTree Build 17.3"))
    error = _index_mt(tree, nodes)
    return bad + error if error else tree


def _mt_rules(raw: Iterable[object]) -> list[_Rule] | str:
    rules: list[_Rule] = []
    for i, r in enumerate(raw):
        if not (isinstance(r, list) and len(r) == 2 and all(isinstance(x, list) and x for x in r)):
            return f"rule {i}"
        for t in r[0] + r[1]:
            m = _parse_form(t)
            if not m or m.group(8):
                return f"rule token {t!r}"
        rules.append((tuple(r[0]), tuple(r[1])))
    # Stable sort preserves file order for equally long source lists.
    rules.sort(key=lambda pair: -len(pair[0]))
    return rules


def _index_mt(tree: _MtTree, nodes: Sequence[object]) -> str | None:
    """Validate preorder and build each expected set from its parent's mutations."""
    root_has_polys = False
    for i, nd in enumerate(nodes):
        if not (isinstance(nd, list) and len(nd) == 3 and isinstance(nd[0], str) and nd[0]
                and isinstance(nd[1], int) and isinstance(nd[2], list)):
            return f"node {i}"
        name, parent, polys = nd
        if i == 0:
            root_has_polys = bool(polys)
        if (i == 0) != (parent == -1) or parent >= i:
            return f"node {name!r} parent index"
        cur = set(tree.expected[parent]) if parent >= 0 else set()
        for t in polys:
            m = _parse_form(t)
            if not m:
                return f"poly {t!r} on {name}"
            base, suffix = t.rstrip("!"), m.group(8)
            if base in tree.ignored or int(m.group(1)) in tree.ignored_positions:
                return f"ignored poly {t!r} on {name}"
            if suffix == "!":
                if base not in cur:
                    return f"unmatched back-mutation {t!r} on {name}"
                cur.discard(base)
            else:
                cur.add(base)
        tree.names.append(name)
        tree.parents.append(parent)
        tree.depth.append(tree.depth[parent] + 1 if parent >= 0 else 1)
        tree.expected.append(frozenset(cur))
    if root_has_polys or tree.names[0] != "H2a2a1":
        return "the root must be H2a2a1 without polys"
    if max(tree.depth) > MT_MAX_PATH:
        return f"a path has {max(tree.depth)} names (> {MT_MAX_PATH})"
    tree.wsum = [sum(tree.weights.get(t, 0.0) for t in e) for e in tree.expected]
    return None


# ── maternal line: profile and scoring (pure) ─────────────────────────────────────────
def expand_insertion_tokens(tokens: Iterable[str]) -> list[str]:
    """Per-base form: `p.nXY..` -> `p.nX`, `p.(n+1)Y`, ... (other tokens unchanged)."""
    out: list[str] = []
    for t in tokens:
        m = re.match(r"^(\d+)\.(\d+)([ACGT]+)$", t)
        if m and len(m.group(3)) > 1:
            p, n = m.group(1), int(m.group(2))
            out.extend(f"{p}.{n + i}{b}" for i, b in enumerate(m.group(3)))
        else:
            out.append(t)
    return out


def apply_rules(tokens: Iterable[str], tree: _MtTree) -> set[str]:
    """Each rule (sorted by source size, then file order) fires at most once when all its
    source tokens are present: sources removed, targets added."""
    s = set(tokens)
    for src, dst in tree.rules:
        if all(t in s for t in src):
            s.difference_update(src)
            s.update(dst)
    return s


def drop_ignored(tokens: Iterable[str], tree: _MtTree) -> tuple[set[str], int]:
    """-> (kept set, number dropped as unreliable hotspots / ignored positions)."""
    kept = {t for t in tokens if t not in tree.ignored and _token_pos(t) not in tree.ignored_positions}
    return kept, len(set(tokens)) - len(kept)


def normalise_profile(tokens: Iterable[str], tree: _MtTree) -> tuple[set[str], int]:
    """Steps 5-7 of the spec on raw tokens: per-base expansion, rules, drop ignored."""
    return drop_ignored(apply_rules(expand_insertion_tokens(tokens), tree), tree)


def row_tokens(pos: int, ref: str, allele: str) -> list[str] | None:
    """Step 4: one hom-alt row -> mutation tokens, or None when not convertible."""
    R, A = (ref or "").upper(), (allele or "").upper()
    if not R or not A or set(R) - set("ACGTN") or set(A) - set("ACGT"):
        return None
    if len(R) == len(A) == 1:
        return [f"{pos}{A}"] if A != R else None
    if len(R) == len(A):
        toks = [f"{pos + i}{A[i]}" for i in range(len(R)) if R[i] != A[i]]
        return toks or None
    if len(R) == 1 and len(A) > 1 and A[0] == R:
        return [f"{pos}.1{A[1:]}"]
    if len(A) == 1 and len(R) > 1 and A == R[0]:
        return [f"{p}d" for p in range(pos + 1, pos + len(R))]
    return None


def score_profile(profile_set: Iterable[str], tree: _MtTree) -> list[tuple[int, float]]:
    """HaploGrep's weighted Kulczynski over every node. -> ranked [(node index, score)]:
    score descending, then depth descending (deeper wins ties), then name ascending."""
    S = frozenset(profile_set)
    w = tree.weights
    wS = sum(w.get(t, 0.0) for t in S)
    scored = []
    for i, E in enumerate(tree.expected):
        wF = sum(w.get(t, 0.0) for t in (E & S)) if S else 0.0
        wE = tree.wsum[i]
        hw = wF / wE if wE else 1.0
        sw = wF / wS if wS else 0.0
        scored.append((i, 0.5 * hw + 0.5 * sw))
    scored.sort(key=lambda x: (-round(x[1], 12), -tree.depth[x[0]], tree.names[x[0]]))
    return scored


def _ancestors(tree: _MtTree, i: int) -> set[int]:
    out = set()
    while i >= 0:
        out.add(i)
        i = tree.parents[i]
    return out


def _runner_up(ranked: list[tuple[int, float]], tree: _MtTree) -> tuple[int, float] | None:
    top = ranked[0][0]
    anc = _ancestors(tree, top)
    for i, s in ranked[1:]:
        if i in anc or top in _ancestors(tree, i):
            continue
        return i, s
    return None


def mt_confidence(score: float, gap: float) -> _Confidence:
    if score < MT_SCORE_LOW:
        return "low"
    if score >= MT_SCORE_HIGH and gap >= MT_GAP_MIN:
        return "high"
    return "moderate"


def _token_sort_key(tree: _MtTree) -> Callable[[str], tuple[float, int, str]]:
    return lambda t: (-tree.weights.get(t, 0.0), _token_pos(t) or 0, t)


_T = TypeVar("_T")


def _cap(items: list[_T], n: int, label: str, caveats: list[str]) -> list[_T]:
    if len(items) > n:
        caveats.append(f"The {label} list is truncated: showing {n} of {len(items)}.")
    return items[:n]


class _Call(TypedDict):
    pos: int
    ref: str
    alt: str | None
    gt: str | None
    filter: object
    dp: object
    gq: object


def _call(row: Row) -> _Call:
    """Shared projection of the two variants queries. Leave GT and quality nullable."""
    return {"pos": row["pos"], "ref": row["ref"], "alt": row["alt"], "gt": row["gt"],
            "filter": row["filter"], "dp": row["dp"], "gq": row["gq"]}


def _mt_rows(gn: Connection) -> list[_Call]:
    names = variant_chrom_aliases("MT")
    marks = ",".join("?" * len(names))
    rows = gn.execute("SELECT chrom, pos, ref, alt, gt, filter, dp, gq FROM variants "
                      f"WHERE chrom IN ({marks}) ORDER BY pos, ref, alt, gt, chrom", names)
    return [_call(r) for r in rows]


def _mt_reference_covered(gn: Connection, tree: _MtTree, looks_wgs: bool) -> bool:
    """Whole-genome data supports a reference assumption only in the absence
    of contrary evidence. A sparse sample needs measured coverage.

    Check all branches, since an absent mutation also counts against a competing
    branch. The mitochondrial chromosome is small enough for a single bulk read.
    """
    if not looks_wgs and coverage_source(gn) == "estimated":
        return False
    rows = gn.execute(
        "SELECT start,end,status FROM callable_regions WHERE chrom IN (?,?,?,?)", _MT_CHROMS)
    covered: list[tuple[int, int]] = []
    unreliable: list[tuple[int, int]] = []
    for start, end, status in rows:
        target = covered if status == "callable" else unreliable
        target.append((int(start), int(end)))
    if looks_wgs and not unreliable:
        return True
    expected = frozenset[str]().union(*tree.expected)
    positions = {pos for t in expected if t in tree.weights and (pos := _token_pos(t)) is not None}
    excluded = _merge_intervals(unreliable)
    if any(_in_mask(pos, excluded) for pos in positions):
        return False
    if looks_wgs:
        return True
    intervals = _merge_intervals(covered)
    return bool(positions) and all(_in_mask(pos, intervals) for pos in positions)


def _section_maternal(gn: Connection, ctx: _Ctx) -> MaternalSection:
    tree = _load_mt()
    if isinstance(tree, str):
        return MaternalSection(reason=tree)
    rows = _mt_rows(gn)
    wgs = ctx.looks_wgs(gn)
    verified = _mt_reference_covered(gn, tree, wgs) if ctx.has_track else wgs
    return maternal_from_rows(rows, tree, unverified_reference=not verified)


def maternal_from_rows(
    rows: Sequence[_Call], tree: _MtTree, unverified_reference: bool = False,
) -> MaternalSection:
    """Steps 1-8 of the spec, then scoring. Rows are mappings with chrom, pos, ref, alt, gt,
    filter, dp, gq. `unverified_reference` caps confidence at `low` (D20)."""
    sec, profile, st, uncertain, caveats = _mt_profile(rows, tree)
    if sec is not None:
        return sec
    assert profile is not None
    return _score_section(profile, st, uncertain, caveats, tree, unverified_reference)


def _lineage_alleles(row: _Call) -> list[str] | None:
    """chrM and chrY callers emit haploid or diploid GTs. An index selecting
    a missing allele or a spanning deletion cannot support a lineage marker."""
    al = gt_alleles(row["gt"], row["ref"], row["alt"])
    if not al or len(al) > 2:
        return None
    al = [(a or "").upper() for a in al]
    if any(not a or a == "*" or a in PLACEHOLDER_ALTS for a in al):
        return None
    return al


def _lineage_pair(rows: Sequence[_Call]) -> tuple[str, str] | None:
    """Compare haploid 1 with diploid 1/1 as the same lineage observation."""
    records = []
    for r in rows:
        called = _lineage_alleles(r)
        if not called:
            return None
        records.append((r["ref"], r["alt"], (called[0], called[-1])))
    return resolved_pair(records)


def _match_reference(
    kept: list[_Call], tree: _MtTree,
) -> tuple[list[_Call], int, bool]:
    mism, beyond, good = 0, False, []
    for r in kept:
        try:
            pos = int(r["pos"])
        except (TypeError, ValueError):
            mism += 1
            continue
        ref = (r["ref"] or "").upper()
        if not 1 <= pos <= MT_RCRS_LEN:
            mism += 1
            beyond = beyond or pos > MT_RCRS_LEN
        elif pos != MT_RCRS_N_POS and (not ref or ref[0] != tree.rcrs[pos - 1]):
            mism += 1
        else:
            good.append(r)
    return good, mism, beyond


def _mt_observations(
    good: list[_Call], st: ProfileStats,
) -> tuple[list[str], list[str], list[UncertainCall]]:
    # step 3: genotype class. Reconcile calls before emitting mutation tokens.
    by_pos: dict[int, list[_Call]] = {}
    for r in good:
        by_pos.setdefault(int(r["pos"]), []).append(r)
    conflicts = {p for p, rows_at_p in by_pos.items()
                 if len(rows_at_p) > 1 and _lineage_pair(rows_at_p) is None}
    tokens: list[str] = []
    disputed: list[str] = []
    uncertain: list[UncertainCall] = []
    for r in good:
        ref = (r["ref"] or "").upper()
        al = _lineage_alleles(r)
        if al is None:
            st.skipped_unparseable += 1
            continue
        if all(a == ref for a in al):
            continue                                    # 0/0: reference, not a call
        if len(set(al)) == 1:
            toks = row_tokens(int(r["pos"]), ref, al[0])
            if toks is None:
                st.unconvertible += 1
                continue
            if int(r["pos"]) in conflicts:
                disputed.extend(toks)
                continue
            if low_confidence(r["dp"], r["gq"], None):  # FILTER already judged above
                st.low_confidence_rows_used += 1
            tokens.extend(toks)
        else:
            st.heterozygous_excluded += 1
            if int(r["pos"]) in conflicts:
                # The disputed ALT must not become an implicit reference
                # just because heterozygous chrM calls cannot add support.
                for allele in set(al) - {ref}:
                    disputed.extend(row_tokens(int(r["pos"]), ref, allele) or [])
            if len(uncertain) < MT_LIST_MAX:
                uncertain.append(UncertainCall(position=int(r["pos"]), ref=(r["ref"] or "")[:10],
                                               alt=(r["alt"] or "")[:10],
                                               gt=(str(r["gt"])[:7] if r["gt"] is not None else None)))
    return tokens, disputed, uncertain


class _MtProfile(NamedTuple):
    unavailable: MaternalSection | None
    profile: set[str] | None
    stats: ProfileStats
    uncertain: list[UncertainCall]
    caveats: list[str]


def _mt_profile(rows: Sequence[_Call], tree: _MtTree) -> _MtProfile:
    """Steps 1-8. -> (unavailable section or None, profile set, stats, uncertain, caveats)."""
    st = ProfileStats(rows_read=len(rows))
    sec = MaternalSection(tree=tree.tree_name)
    if not rows:
        return _MtProfile(MaternalSection(reason="no mitochondrial (chrM) calls in this genome"),
                          None, st, [], [])
    kept = [r for r in rows if _row_passes_filter(r["filter"])]
    st.failed_filter = len(rows) - len(kept)
    if not kept:
        sec.profile = st
        sec.reason = (f"all {len(rows)} chrM calls in this genome failed the quality filter "
                      "(FILTER is not PASS), so no haplogroup can be scored")
        return _MtProfile(sec, None, st, [], [])
    # step 2: reference check over the filter-kept rows
    good, mism, beyond = _match_reference(kept, tree)
    if mism > MT_REF_MISMATCH_MAX or mism > MT_REF_MISMATCH_FRACTION * len(kept):
        sec.profile = ProfileStats(rows_read=len(rows), failed_filter=st.failed_filter,
                                   unconvertible=mism)
        sec.reason = ("the genome's chrM does not match the rCRS reference (16,569 bp) that "
                      "the haplogroup tree uses; a haplogroup from it would be wrong"
                      + (" (positions beyond 16,569 were present)" if beyond else ""))
        return _MtProfile(sec, None, st, [], [])
    st.unconvertible = mism
    caveats = []
    if mism:
        caveats.append(f"{mism} chrM {'calls' if mism > 1 else 'call'} did not match the rCRS "
                       "reference base and were left out.")
    tokens, disputed, uncertain = _mt_observations(good, st)
    # steps 5-7
    profile, dropped = normalise_profile(tokens, tree)
    st.ignored_positions = dropped
    st.used = len(profile)
    if disputed:
        # Dropping a scored mutation would favor branches carrying the reference.
        # Compare after the same token rules and hotspot exclusions as scoring.
        alternative, _ = normalise_profile(tokens + disputed, tree)
        if any(t in tree.weights for t in alternative ^ profile):
            sec.reason = ("Conflicting chrM calls affect the scored mutations. "
                          "The maternal haplogroup cannot be determined.")
        else:
            caveats.append("Conflicting chrM calls outside the scored mutations were omitted.")
    if not profile or sec.reason:
        sec.profile = st
        sec.uncertain_heterozygous = uncertain
        sec.caveats = caveats
        sec.reason = sec.reason or (
            "the chrM calls in this genome were all heterozygous, in unreliable "
            "positions or could not be expressed as mutations, so no haplogroup "
            "can be scored")
        return _MtProfile(sec, None, st, uncertain, caveats)
    return _MtProfile(None, profile, st, uncertain, caveats)


MT_UNVERIFIED_REFERENCE_CAVEAT = (
    "The coverage evidence does not support reliable calls across all scored chrM markers. "
    "Missing calls were treated as matching the rCRS reference, so confidence is capped at low.")


def _score_section(
    profile: set[str], st: ProfileStats, uncertain: list[UncertainCall], caveats: list[str],
    tree: _MtTree, unverified_reference: bool = False,
) -> MaternalSection:
    sec = MaternalSection(tree=tree.tree_name)
    ranked = score_profile(profile, tree)
    top, score = ranked[0]
    E = tree.expected[top]
    if not any(tree.weights.get(t, 0) > 0 for t in E & profile):
        # A nonempty but unweighted profile can tie the reference root.
        sec.profile = st
        sec.uncertain_heterozygous = uncertain
        sec.caveats = caveats
        sec.reason = ("No positively weighted mutation supports the highest-scoring "
                      "branch, so no maternal haplogroup can be named.")
        return sec
    ru = _runner_up(ranked, tree)
    gap = score - ru[1] if ru else score
    key = _token_sort_key(tree)
    supporting = sorted(E & profile, key=key)
    missing = sorted(E - profile, key=key)
    private = sorted(profile - E, key=key)
    path, i = [], top
    while i >= 0:
        path.append(tree.names[i])
        i = tree.parents[i]
    if st.heterozygous_excluded:
        caveats.append(f"{st.heterozygous_excluded} heterozygous chrM calls (heteroplasmy, "
                       "nuclear look-alike reads or noise; the data cannot tell which) were "
                       "left out of the score and are listed as uncertain.")
    if st.skipped_unparseable:
        caveats.append(f"{st.skipped_unparseable} chrM rows had a genotype that could not be "
                       "read and were not scored.")
    if st.low_confidence_rows_used:
        caveats.append(f"{st.low_confidence_rows_used} of the scored chrM calls have low read "
                       "depth or genotype quality.")
    if len(missing) > 2:
        caveats.append(f"{len(missing)} mutations expected for this haplogroup were not found "
                       "(HaploGrep warns above two); the placement may be less certain.")
    if len(private) > 2:
        caveats.append(f"{len(private)} mutations are not explained by this haplogroup "
                       "(HaploGrep warns above two); they may be private mutations, "
                       "calling errors or a sign of a different branch.")
    caveats.append("This haplogroup describes the maternal line only (mother's mother's "
                   "line), one line of descent among many, not the person's ancestry as a "
                   "whole; a profile of this size cannot separate sibling sub-branches beyond "
                   "what the listed mutations support. Confidence bands are unvalidated "
                   "heuristics derived from HaploGrep's quality bands.")
    if unverified_reference:                      # D20: the same honesty rule as the Y section
        caveats.append(MT_UNVERIFIED_REFERENCE_CAVEAT)
    sec.available = True
    sec.haplogroup = tree.names[top]
    sec.score = round(score, 3)
    sec.confidence = "low" if unverified_reference else mt_confidence(score, gap)
    sec.path = list(reversed(path))
    sec.runner_up = RunnerUp(haplogroup=tree.names[ru[0]], score=round(ru[1], 3)) if ru else None
    sec.supporting = _cap(supporting, MT_LIST_MAX, "supporting mutations", caveats)
    sec.supporting_total = len(supporting)
    sec.missing_expected = _cap(missing, MT_LIST_MAX, "missing expected mutations", caveats)
    sec.missing_expected_total = len(missing)
    sec.private_mutations = _cap(private, MT_LIST_MAX, "private mutations", caveats)
    sec.private_mutations_total = len(private)
    sec.profile = st
    sec.uncertain_heterozygous = uncertain
    if st.heterozygous_excluded > len(uncertain):
        caveats.append(f"The uncertain heterozygous list is truncated: showing {len(uncertain)} "
                       f"of {st.heterozygous_excluded}.")
    sec.caveats = caveats
    return sec


# ── paternal line: bundle ─────────────────────────────────────────────────────────────
class _Marker(TypedDict):
    name: str
    pos: int
    ref: str
    anc: str
    der: str
    node: int


@dataclass
class _YTree:
    names: list[str]
    parents: list[int]
    reportable: list[bool]
    node_markers: list[list[int]]
    markers: list[_Marker]
    mask: list[list[int]]
    tree_name: str
    skipped: dict[str, int] = field(default_factory=dict)


def _load_y() -> _YTree | str:
    global _Y_CACHE
    if _Y_CACHE is None:
        try:
            _Y_CACHE = _read_y()
        except Exception as e:   # noqa: BLE001
            _Y_CACHE = f"the paternal-line marker bundle is invalid ({type(e).__name__})"
        if isinstance(_Y_CACHE, str):
            _log.error("lineage_y.json: %s", _Y_CACHE)
    return _Y_CACHE


_Y_LABEL = "the paternal-line marker bundle (lineage_y.json)"


def _read_y() -> _YTree | str:
    data, err = _read_json(_Y_PATH, _Y_LABEL)
    return err or _parse_y(data)


def _parse_y(data: object) -> _YTree | str:
    bad = _Y_LABEL + " is invalid: "
    if not isinstance(data, dict) or data.get("schema_version") != 1 or data.get("kind") != "ydna" \
            or data.get("build") != "GRCh37":
        return bad + "wrong schema"
    mask = data.get("callable_mask")
    if not (isinstance(mask, list) and mask and all(
            isinstance(iv, list) and len(iv) == 2 and all(type(x) is int for x in iv)
            and iv[0] <= iv[1] for iv in mask)):
        return bad + "callable_mask malformed"
    mask = sorted(mask)
    nodes = data.get("nodes")
    if not isinstance(nodes, list) or not nodes:
        return bad + "no nodes"
    names, parents, reportable = [], [], []
    for i, nd in enumerate(nodes):
        if not (isinstance(nd, dict) and isinstance(nd.get("name"), str) and nd["name"]
                and len(nd["name"]) <= Y_MARKER_NAME_MAX
                and type(nd.get("parent")) is int and isinstance(nd.get("reportable"), bool)):
            return bad + f"node {i}"
        if (i == 0) != (nd["parent"] == -1) or nd["parent"] >= i:
            return bad + f"node {nd['name']!r} parent index"
        names.append(nd["name"])
        parents.append(nd["parent"])
        reportable.append(nd["reportable"])
    markers, skipped = _y_markers(data.get("markers") or [], mask, len(nodes))
    node_markers: list[list[int]] = [[] for _ in nodes]
    for i, marker in enumerate(markers):
        node_markers[marker["node"]].append(i)
    steps = _max_emitted_steps(parents, [len(x) for x in node_markers], reportable)
    if steps * Y_STEP_MAX_CHARS > Y_PATH_MAX_CHARS:
        return bad + f"a reportable path has {steps} marker steps (over the size bound)"
    if skipped:
        _log.warning("lineage_y.json markers skipped at load: %s", skipped)
    return _YTree(names, parents, reportable, node_markers, markers, mask,
                  str(data.get("tree_name") or "YFull YTree"), skipped)


def _y_markers(
    raw: Iterable[object], mask: Mask, node_count: int,
) -> tuple[list[_Marker], dict[str, int]]:
    """Only valid candidates compete for a position. Drop every tied marker."""
    skipped: dict[str, int] = {}
    cand: list[_Marker] = []

    def skip(reason: str) -> None:
        skipped[reason] = skipped.get(reason, 0) + 1

    for m in raw:
        if not isinstance(m, dict) or not isinstance(m.get("name"), str) or not m["name"] \
                or len(m["name"]) > Y_MARKER_NAME_MAX:
            skip("bad_name")
            continue
        anc, der, ref = m.get("anc"), m.get("der"), m.get("ref")
        if not (anc in ("A", "C", "G", "T") and der in ("A", "C", "G", "T") and anc != der):
            skip("bad_alleles")
        elif ref is None or ref not in (anc, der):
            skip("ref_not_an_allele")
        elif type(m.get("pos")) is not int or not _in_mask(m["pos"], mask):
            skip("outside_mask")
        elif type(m.get("node")) is not int or not 0 <= m["node"] < node_count:
            skip("bad_node")
        else:
            cand.append({"name": m["name"], "pos": m["pos"], "ref": ref, "anc": anc,
                         "der": der, "node": m["node"]})
    count = Counter(marker["pos"] for marker in cand)
    markers = []
    for marker in cand:
        if count[marker["pos"]] > 1:
            skip("duplicate_position")
        else:
            markers.append(marker)
    return markers, skipped


# ── paternal line: section ────────────────────────────────────────────────────────────
_FORBIDDEN_SAFE_NOT_WGS = ("This does not look like whole-genome data, so a missing Y signal "
                           "may reflect what was tested.")


def _nonpar_sql(key: str) -> str:
    """SQL excluding the GRCh37 pseudo-autosomal blocks of chrX or chrY, as `variant_stats`
    excludes them by subtracting its own PAR counts."""
    return "".join(f" AND NOT (pos BETWEEN {lo} AND {hi})" for lo, hi in PAR_GRCH37[key])


def _contig_rows(gn: Connection, chroms: tuple[str, str], key: str | None = None) -> int:
    """Rows on one contig (both spellings), exact, answered from the (chrom, pos) index."""
    return gn.execute("SELECT count(*) FROM variants WHERE chrom IN (?,?)"
                      + (_nonpar_sql(key) if key else ""), chroms).fetchone()[0]


def _gt_counts(
    gn: Connection, chroms: tuple[str, str], key: str | None = None, limit: int = SEX_SAMPLE_ROWS,
) -> tuple[int, int, int, int]:
    """(rows read, het, hom-alt, haploid) over at most `limit` rows of one contig. Exact
    whenever the contig holds no more than `limit` rows, which covers every genotyping array
    and every test fixture; above that it is a sample, which is all the sex check needs
    because it uses these counts as a *share* (D28). `rows read == limit` is how the caller
    knows the cap was reached, and so whether to call the result sampled (D29)."""
    r = gn.execute(f"SELECT count(*), SUM(gt IN {HET}), SUM(gt IN ('1/1','1|1')), "
                   f"SUM({HAP}) FROM "
                   "(SELECT gt FROM variants WHERE chrom IN (?,?)"
                   + (_nonpar_sql(key) if key else "") + " LIMIT ?)",
                   (*chroms, limit)).fetchone()
    return int(r[0]), int(r[1] or 0), int(r[2] or 0), int(r[3] or 0)


def _sex_inputs_bounded(gn: Connection) -> tuple[dict[str, int], bool]:
    """D28: the sex check's inputs without `variant_stats`, whose one grouped scan over
    every row cost 14.6 s of a 17.4 s `lineage()` call on a real 85-million-row genome -
    to decide whether a genome has a Y and how heterozygous its X is. Both chrY and chrX
    row counts are exact (an indexed count on two contigs); the genotype shares come from
    a bounded sample per contig. The autosomal share is the denominator of a ratio whose
    decision thresholds are 0.4 and 0.7, so it does not need 82 million rows to be read.
    Returns the inputs and whether any contig reached the cap, so the ratio built from them
    can say which it is (D29)."""
    n, x_het, x_homalt, x_hap = _gt_counts(gn, _X_CHROMS, "X")
    capped = n >= SEX_SAMPLE_ROWS
    a_het = a_homalt = 0
    for c in range(1, 23):
        n, het, homalt, _ = _gt_counts(gn, (str(c), f"chr{c}"))
        capped = capped or n >= SEX_SAMPLE_ROWS
        a_het += het
        a_homalt += homalt
    return {"x_rows": _contig_rows(gn, _X_CHROMS), "x_n": _contig_rows(gn, _X_CHROMS, "X"),
            "x_het": x_het, "x_homalt": x_homalt, "x_hap": x_hap,
            "y_calls": _contig_rows(gn, _Y_CHROMS, "Y"), "a_het": a_het,
            "a_homalt": a_homalt}, capped


def _y_check(gn: Connection) -> YCheck:
    meta = meta_values(gn)
    stats = stored_stats(gn, meta.get("genome_summary_stats"))
    if stats is not None:                      # precomputed: exact, and already paid for
        _, sx, _ = fold_stats(stats, no_rsid_note=NO_RSID_NOTE)
        sampled = False
    else:                                      # D28: never the full-table aggregate
        sx, sampled = _sex_inputs_bounded(gn)
    chk = sex_check(sx, None)
    return YCheck(y_detected=chk.y_calls >= Y_CALLS_MALE_MIN, y_calls=chk.y_calls,
                  y_calls_min=Y_CALLS_MALE_MIN, x_het_ratio=chk.x_het_ratio,
                  x_het_ratio_basis=None if chk.x_het_ratio is None       # D29
                  else ("sampled" if sampled else "exact"))


_CallsBySite = dict[int, list[_Call]]
_Track = dict[str, dict[str, list[list[int]]]]


def _y_rows_by_pos(gn: Connection, mask: Mask) -> _CallsBySite:
    by_pos: _CallsBySite = {}
    names = variant_chrom_aliases("Y")
    marks = ",".join("?" * len(names))
    for s, e in mask:
        for r in gn.execute("SELECT pos, ref, alt, gt, filter, dp, gq FROM variants "
                            f"WHERE chrom IN ({marks}) AND pos BETWEEN ? AND ?",
                            (*names, s, e)):
            by_pos.setdefault(int(r["pos"]), []).append(_call(r))
    return by_pos


def _merge_intervals(ivs: Iterable[tuple[int, int]]) -> list[list[int]]:
    """Sorted, disjoint union of 1-based inclusive intervals, for `_in_mask` lookups."""
    out: list[list[int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def _y_track(gn: Connection, mask: Mask) -> _Track:
    """D17: read the chrY coverage-track intervals overlapping the callable mask **once**,
    instead of one indexed probe per marker (23 s per call with a 20,000-interval track).
    -> {contig spelling: {"callable": merged, "any": merged}} in the spelling order
    `coverage.callable_status` tries, so `_y_track_status` answers exactly what it would."""
    lo, hi = mask[0][0], max(e for _, e in mask)
    track = {}
    for ch in _Y_CHROMS[::-1]:                     # ("Y", "chrY"), as callable_status asks
        rows = gn.execute("SELECT start, end, status FROM callable_regions WHERE chrom=? "
                          "AND end >= ? AND start <= ?", (ch, lo, hi)).fetchall()
        if rows:
            ivs = [(int(r["start"]), int(r["end"]), r["status"] == "callable") for r in rows]
            track[ch] = {"callable": _merge_intervals([(s, e) for s, e, c in ivs if c]),
                         "any": _merge_intervals([(s, e) for s, e, _ in ivs])}
    return track


def _y_track_status(track: _Track, pos: int) -> str | None:
    """'homozygous_reference' | 'no_coverage' | None for one chrY site, from `_y_track`."""
    for ch in _Y_CHROMS[::-1]:
        t = track.get(ch)
        if not t:
            continue
        if _in_mask(pos, t["callable"]):
            return "homozygous_reference"
        if _in_mask(pos, t["any"]):
            return "no_coverage"
    return None


def _y_deleted_spans(by_pos: _CallsBySite) -> list[list[int]]:
    """D24: the base positions covered by a called deletion in the batch-read rows. A base
    the caller reports as deleted is not an assumed reference: the marker is a no-call."""
    spans = []
    for pos, rows in by_pos.items():
        for r in rows:
            R, A = (r["ref"] or "").upper(), (r["alt"] or "").upper()
            if len(R) > 1 and len(A) < len(R) and _row_passes_filter(r["filter"]) \
                    and _y_row_kind(r) in ("homalt", "het"):
                spans.append((pos + 1, pos + len(R) - 1))
    return _merge_intervals(spans)


def _y_row_kind(r: _Call) -> Literal["nocall", "het", "homref", "homalt"]:
    """-> 'het' | 'nocall' | 'homref' | 'homalt' for one usable chrY row."""
    al = _lineage_alleles(r)
    if al is None:
        return "nocall"
    if len(set(al)) > 1:
        return "het"
    return "homref" if al[0] == (r["ref"] or "").upper() else "homalt"


def _y_observations(rows: list[_Call]) -> tuple[bool, list[_Call]]:
    """Return whether the site is heterozygous and its usable hom-alt rows.

    Apply the same conflict check to individual markers and the evidence floor.
    Even a stored reference by itself remains a no-call under the chrY policy.
    """
    usable = [r for r in rows if _row_passes_filter(r["filter"])]
    kinds = [_y_row_kind(r) for r in usable]
    if "het" in kinds:
        return True, []
    if "homalt" not in kinds or (len(usable) > 1 and _lineage_pair(usable) is None):
        return False, []
    # Each filter-passing row produced exactly one classification above.
    return False, [r for r, k in zip(usable, kinds, strict=True) if k == "homalt"]


_Assumption = Literal["track", "wgs"]


def _marker_state(
    m: _Marker, rows: list[_Call], st: YStats, track: _Track | None, deleted: Mask, wgs: bool,
) -> tuple[MarkerState, _Assumption | None]:
    """Spec precedence 0-6 for one marker. -> (state, rule) with state in
    derived | ancestral | no_call; rule names the assumed-reference rule used."""
    if not rows:                                            # 1: assumed-reference rule
        if deleted and _in_mask(m["pos"], deleted):         # 0 (D24): the base was deleted
            st.no_call_rows += 1
            return "no_call", None
        rule: _Assumption
        if track is not None:
            if _y_track_status(track, m["pos"]) != "homozygous_reference":
                return "no_call", None
            rule = "track"
        elif wgs:
            rule = "wgs"
        else:
            return "no_call", None
        obs = m["ref"]
        return ("derived" if obs == m["der"] else "ancestral"), rule
    heterozygous, usable = _y_observations(rows)
    if heterozygous:                                        # 3 (site counted elsewhere)
        return "no_call", None
    if not usable:                                          # 2, 4
        st.no_call_rows += 1
        return "no_call", None
    for r in usable:                                        # 5
        R, A = (r["ref"] or "").upper(), (r["alt"] or "").upper()
        if len(R) != 1 or len(A) != 1 or "*" in A or R != m["ref"] or A not in (m["anc"], m["der"]):
            st.no_call_rows += 1
            return "no_call", None
    alts = {(r["alt"] or "").upper() for r in usable}       # 6
    if len(alts) != 1:
        return "no_call", None
    st.low_confidence_rows += sum(1 for r in usable if low_confidence(r["dp"], r["gq"], None))
    a = alts.pop()
    return ("derived" if a == m["der"] else "ancestral"), None


def _paternal_reason_no_y(chk: YCheck, wgs: bool) -> str:
    if chk.y_calls == 0:
        text = ("No Y chromosome was detected in this data (0 non-PAR chrY calls). This "
                "describes the data, not the person, so no paternal haplogroup is reported.")
    else:
        text = (f"Too few chrY calls ({chk.y_calls} non-PAR chrY calls; at least "
                f"{Y_CALLS_MALE_MIN:,} are used here as the sign that this data contains a Y "
                "chromosome) to establish that this data covers a Y, so no paternal haplogroup "
                "is reported. This describes the data, not the person.")
    return text if wgs else text + " " + _FORBIDDEN_SAFE_NOT_WGS


def _markers_below(ytree: _YTree, node: int) -> int:
    """D26: the number of bundled markers strictly below `node`. When it is zero the answer
    could not have been narrower, whatever the genome showed, and the caveat says so."""
    below = [0] * len(ytree.names)
    for i in range(len(ytree.names) - 1, 0, -1):             # preorder: parents precede
        below[ytree.parents[i]] += below[i] + len(ytree.node_markers[i])
    return below[node]


def _paternal_reason_unsupported(st: YStats, walk: YWalk) -> str:
    """D15: the "nothing was supported" reason states the rule that was not met and the
    counts behind it, so it can never claim an absence the counts contradict (the old text
    said no marker was supported while the walked path held 160 derived markers)."""
    pd = pa = 0
    for i in walk["walked_path"]:
        pd += walk["counts"][i][0]
        pa += walk["counts"][i][1]
    return (f"no node in the bundled Y tree met the rule for naming a haplogroup (at least "
            f"{Y_MIN_DERIVED} derived markers, ancestral markers at most 1 in "
            f"{Y_ANCESTRAL_DENOM} of the node's own markers, and at least "
            f"{Y_MIN_PATH_CALLED} observed derived call on the path): {st.derived} derived "
            f"and {st.ancestral} ancestral markers were read in this genome, {pd} derived "
            f"and {pa} ancestral of them on the branches the walk followed")


def _paternal_reason_no_observed_call(st: YStats, path_assumed: int) -> str:
    """D18: a placement whose every supporting marker was assumed from the reference genome
    is the reference's own lineage read back, not a haplogroup."""
    return (f"no Y marker on the branch this genome places on was observed in a stored call "
            f"(all {path_assumed} supporting markers were assumed to match the reference "
            f"genome, {st.no_call} of {st.markers_in_bundle} bundled markers had no usable "
            "call), so no haplogroup is named from this data. Without an observed call the "
            "result would reflect only the reference genome, which is itself on one Y "
            "lineage.")


@dataclass
class _YEvidence:
    stats: YStats
    states: dict[int, MarkerState]
    assumed: set[int]
    rules: set[_Assumption]


def _y_evidence(
    ytree: _YTree, by_pos: _CallsBySite, track: _Track | None, deleted: Mask, wgs: bool,
) -> _YEvidence:
    st = YStats(markers_in_bundle=len(ytree.markers))
    het_sites = nonhet = 0
    for rows in by_pos.values():
        heterozygous, usable = _y_observations(rows)
        het_sites += heterozygous
        nonhet += bool(usable)
    st.heterozygous_sites_ignored, st.nonhet_calls_in_mask = het_sites, nonhet
    states: dict[int, MarkerState] = {}
    assumed: set[int] = set()
    rules_used: set[_Assumption] = set()
    for m in ytree.markers:
        s, rule = _marker_state(m, by_pos.get(m["pos"], []), st, track, deleted, wgs)
        states[m["pos"]] = s
        if s == "derived":
            st.derived += 1
        elif s == "ancestral":
            st.ancestral += 1
        else:
            st.no_call += 1
        if rule is not None:
            assumed.add(m["pos"])
            rules_used.add(rule)
    st.assumed_reference = len(assumed)
    return _YEvidence(st, states, assumed, rules_used)


def _y_path(
    ytree: _YTree, evidence: _YEvidence, walk: YWalk, res: int,
) -> tuple[list[YStep], list[ConflictingMarker], YSupport]:
    """Collect support only through the reported node, observed markers first."""
    states, assumed = evidence.states, evidence.assumed
    rpath = walk["walked_path"][:walk["walked_path"].index(res) + 1]
    counts = walk["counts"]
    steps, conflicts = [], []
    path_called = path_assumed = 0
    by_node_pos = {i: [ytree.markers[k] for k in ytree.node_markers[i]] for i in rpath}
    for i in rpath:
        ms = by_node_pos[i]
        if not ms:
            continue
        der = [m for m in ms if states[m["pos"]] == "derived"]
        called = [m for m in der if m["pos"] not in assumed]
        n_asm = len(der) - len(called)
        path_called += len(called)
        path_assumed += n_asm
        for m in ms:
            if states[m["pos"]] == "ancestral":
                conflicts.append(ConflictingMarker(marker=m["name"], haplogroup=ytree.names[i],
                                                   position=m["pos"]))
        show = (called + [m for m in der if m["pos"] in assumed])[:Y_STEP_NAMES_MAX]
        step = YStep(haplogroup=ytree.names[i], derived_markers=[m["name"] for m in show],
                     derived_count=counts[i][0], derived_called=len(called),
                     derived_assumed=n_asm, ancestral_count=counts[i][1],
                     no_call_count=counts[i][2])
        while step.derived_markers and len(step.model_dump_json()) > Y_STEP_MAX_CHARS:
            step.derived_markers.pop()      # long names: fewer of them, step stays within Y_STEP_MAX_CHARS
        steps.append(step)
    rder = [m for m in by_node_pos[res] if states[m["pos"]] == "derived"]
    r_called = sum(1 for m in rder if m["pos"] not in assumed)
    support = YSupport(result_called=r_called, result_assumed=len(rder) - r_called,
                       path_called=path_called, path_assumed=path_assumed)
    return steps, conflicts, support


def _section_paternal(gn: Connection, ctx: _Ctx) -> PaternalSection:
    chk = _y_check(gn)                                       # (1) raises -> generic reason
    sec = PaternalSection(y_check=chk)
    ytree = _load_y()
    if isinstance(ytree, str):                               # (2) bundle reason first
        sec.reason = ytree
        return sec
    sec.tree = ytree.tree_name
    if not chk.y_detected:                                   # (3)
        sec.reason = _paternal_reason_no_y(chk, ctx.looks_wgs(gn))
        return sec
    by_pos = _y_rows_by_pos(gn, ytree.mask)
    track = _y_track(gn, ytree.mask) if ctx.has_track else None   # D17: one bulk read
    deleted = _y_deleted_spans(by_pos)                            # D24
    # A missing row can require the genome-wide fallback only in the absence of a track.
    needs_wgs = track is None and any(
        m["pos"] not in by_pos and not _in_mask(m["pos"], deleted) for m in ytree.markers)
    evidence = _y_evidence(ytree, by_pos, track, deleted, needs_wgs and ctx.looks_wgs(gn))
    st = evidence.stats
    nonhet = st.nonhet_calls_in_mask
    if nonhet < Y_INMASK_CALLS_MIN:                          # (4) in-mask floor
        sec.stats = st
        sec.reason = (f"Too few usable Y calls inside the well-covered Y regions ({nonhet}; at "
                      f"least {Y_INMASK_CALLS_MIN} are needed) to name a haplogroup from this "
                      "data. Without them the result would reflect only the reference genome, "
                      "which is itself on one Y lineage.")
        return sec
    nodes: list[YNode[int]] = [
        {"name": name, "parent": ytree.parents[i], "reportable": ytree.reportable[i],
         "markers": [ytree.markers[k]["pos"] for k in ytree.node_markers[i]]}
        for i, name in enumerate(ytree.names)]
    walk = place_y(nodes, evidence.states)
    estimated = "track" in evidence.rules and coverage_source(gn) == "estimated"
    return _render_paternal(sec, ytree, evidence, walk, estimated)


def _render_paternal(
    sec: PaternalSection, ytree: _YTree, evidence: _YEvidence, walk: YWalk, estimated: bool,
) -> PaternalSection:
    st = evidence.stats
    caveats = []
    if evidence.rules:
        if "track" in evidence.rules:
            how = ("the estimated coverage track suggests these sites were read"
                   if estimated
                   else "the genome's coverage track marks these sites as callable")
        else:
            how = ("this looks like whole-genome data, where a site with no stored row is "
                   "usually the reference")
        caveats.append(f"{st.assumed_reference} Y markers with no stored row were assumed to match the "
                       f"reference genome because {how}. This is an assumption, not an "
                       "observed call; the reference Y carries derived alleles along its own "
                       "lineage, so a missing row can mean derived.")
    if walk["result"] is None:                               # (5)
        sec.stats = st
        sec.caveats = caveats
        sec.reason = _paternal_reason_unsupported(st, walk)
        return sec
    res = walk["result"]
    steps, conflicts, support = _y_path(ytree, evidence, walk, res)
    path_called, path_assumed = support.path_called, support.path_assumed
    if path_called < Y_MIN_PATH_CALLED:                      # (6, D18)
        sec.stats = st
        sec.caveats = caveats
        sec.reason = _paternal_reason_no_observed_call(st, path_assumed)
        return sec
    total_d = path_called + path_assumed
    path_a = len(conflicts)
    conf: _Confidence
    if path_a > y_allowed_ancestral(total_d, path_a, Y_CONF_LOW_ANCESTRAL_DENOM) \
            or total_d < Y_CONF_LOW_TOTAL_DERIVED:           # D15: proportional bands
        conf = "low"
    elif walk["counts"][res][0] >= Y_CONF_HIGH_DERIVED \
            and path_a <= y_allowed_ancestral(total_d, path_a, Y_CONF_HIGH_ANCESTRAL_DENOM) \
            and total_d >= Y_CONF_HIGH_TOTAL_DERIVED:
        conf = "high"
    else:
        conf = "moderate"
    if support.result_called == 0:
        conf = "low"
        caveats.append("The placement rests on markers assumed from the reference genome, not "
                       "on any observed call at the reported branch, so confidence is low.")
    if conflicts:
        caveats.append(f"{len(conflicts)} markers on the path show the ancestral allele "
                       "(listed as conflicting); this can be a recurrent mutation, a calling "
                       "error or a sign of a different branch.")
    if st.heterozygous_sites_ignored:
        caveats.append(f"{st.heterozygous_sites_ignored} heterozygous chrY sites in the "
                       "well-covered regions were ignored (the Y has one copy outside the "
                       "pseudo-autosomal regions, so a heterozygous call is an artefact).")
    if st.low_confidence_rows:
        caveats.append(f"{st.low_confidence_rows} of the chrY rows used have low read depth or "
                       "genotype quality.")
    if not _markers_below(ytree, res):                       # D26
        caveats.append(f"This bundle holds no marker below {ytree.names[res]}, so no narrower "
                       "branch could be named from it however well this genome was read: a "
                       "limit of the marker set, not of this genome.")
    caveats.append("This haplogroup describes the paternal line only (father's father's line), "
                   "one line of descent among many, not the person's ancestry as a whole. Depth "
                   "is limited by what the bundled marker set and this genome's coverage can "
                   "show, so the result names a branch, not a leaf. Confidence bands are "
                   "unvalidated heuristics.")
    sec.available = True
    sec.haplogroup = ytree.names[res]
    sec.label = f"{ytree.names[res]} or one of its sub-branches"
    sec.path = steps
    sec.conflicting_markers = _cap(conflicts, Y_LIST_MAX, "conflicting markers", caveats)
    sec.conflicting_markers_total = len(conflicts)
    sec.confidence = conf
    sec.stats = st
    sec.support = support
    sec.caveats = caveats
    return sec


# ── archaic heritage: panel ───────────────────────────────────────────────────────────
_ARCH_ID = re.compile(r"[a-z][a-z0-9_]{2,40}")
_ARCH_RSID = re.compile(r"rs[0-9]+")
_ARCH_SOURCES = ("neanderthal", "denisovan", "archaic_unspecified")
_ARCH_KEYS = {"id", "title", "source", "gene", "snps", "sentence", "frequency",
              "informative_populations", "evidence", "caveats", "curator_note"}
_ARCH_SNP_KEYS = {"rsid", "chrom", "pos", "ref", "alt", "strand", "archaic_allele"}
_ARCH_CHROMS = {str(i) for i in range(1, 23)}
_ARCH_ORIGIN = ("strong", "moderate", "contested")
_ARCH_PHENO = ("strong", "moderate", "weak", "none")
_ARCH_UNAVAILABLE = "the archaic-allele panel is not available on this server"
_ARCH_REASON_TEXT = {
    "no_call": "the genome has a no-call at this site",
    "unexpected_allele": "the genome shows an allele at this site that the panel does not expect",
    "ref_mismatch": "the genome's reference base at this site differs from the panel's",
    "conflicting_rows": "the genome has conflicting calls at this site",
    "no_coverage": "the coverage track says this site was not reliably read",
    "not_wgs": ("no variant is recorded at this site and this upload does not look like a "
                "whole genome, so the reference allele cannot be assumed"),
    "implausible_reference": "the reference allele is implausible at this site",
}
_ARCH_UNDETERMINED_STATUS = "Not determined: this site could not be read in this genome."
_ARCH_TAG_CONFLICT_STATUS = ("Not determined: the tag variants of this haplotype do not agree "
                             "in this genome.")
_ARCH_TAG_CONFLICT_REASON = ("the first tag of this haplotype has no stored row, so reporting "
                             "it would mean assuming the reference base, and another tag "
                             "carries an observed call that disagrees")
_ARCH_ORIGIN_WORD = {"neanderthal": "Neanderthal", "denisovan": "Denisovan",
                     "archaic_unspecified": "archaic"}
_ARCH_ASSUMED = " (inferred from no variant being recorded at this site)"
_ARCH_CONTESTED = ("The archaic origin of this allele is contested; treat the archaic label "
                   "as uncertain.")
_ARCH_DISAGREE = ("The tag variants of this haplotype disagree in this genome (recombination "
                  "or a tag that is not perfectly linked); the first tag decides.")
_ARCH_NOT_INFORMATIVE = ("For this population the item says little: the link between this "
                         "allele and archaic ancestry, and the associations described, were "
                         "established in other populations.")
_ARCH_SECTION_CAVEAT = ("These are specific alleles on single haplotypes; they say nothing "
                        "about what proportion of a genome is archaic.")


class _Tag(TypedDict):
    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    strand: Literal["+"]
    archaic_allele: Literal["ref", "alt"]


class _Evidence(TypedDict):
    archaic_origin: str
    phenotype: str
    pmids: list[str]


class _Entry(TypedDict):
    id: str
    title: str
    source: Literal["neanderthal", "denisovan", "archaic_unspecified"]
    gene: NotRequired[str]
    snps: list[_Tag]
    sentence: str
    frequency: dict[str, float]
    informative_populations: list[str]
    evidence: _Evidence
    caveats: list[str]
    curator_note: NotRequired[str]


@dataclass
class _ArchaicPanel:
    items: list[_Entry]
    skipped: list[tuple[str, str]]   # (id or #index, reason token)
    fatal: str | None
    panel_version: str | None = None


def _nb(s: object, maxlen: int | None = None) -> TypeGuard[str]:
    return isinstance(s, str) and bool(s.strip()) and (maxlen is None or len(s) <= maxlen)


def _tag_error(snps: object) -> str | None:
    if not (isinstance(snps, list) and 1 <= len(snps) <= 6):
        return "bad_snps"
    for s in snps:
        if not (isinstance(s, dict) and set(s) == _ARCH_SNP_KEYS):
            return "bad_snps"
        if not (isinstance(s["rsid"], str) and _ARCH_RSID.fullmatch(s["rsid"])):
            return "bad_snps.rsid"
        if not (isinstance(s["chrom"], str) and s["chrom"] in _ARCH_CHROMS):
            return "bad_snps.chrom"
        if not (type(s["pos"]) is int and s["pos"] > 0):
            return "bad_snps.pos"
        if s["ref"] not in ("A", "C", "G", "T") or s["alt"] not in ("A", "C", "G", "T") \
                or s["ref"] == s["alt"]:
            return "bad_snps.alleles"
        if s["strand"] != "+":
            return "bad_snps.strand"
        if s["archaic_allele"] not in ("ref", "alt"):
            return "bad_snps.archaic_allele"
    return None


def _evidence_error(e: dict[str, object]) -> str | None:
    ev = e["evidence"]
    if not (isinstance(ev, dict) and set(ev) == {"archaic_origin", "phenotype", "pmids"}):
        return "bad_evidence"
    if ev["archaic_origin"] not in _ARCH_ORIGIN or ev["phenotype"] not in _ARCH_PHENO:
        return "bad_evidence"
    pm = ev["pmids"]
    if not (isinstance(pm, list) and 1 <= len(pm) <= 8 and len(set(map(str, pm))) == len(pm)
            and all(isinstance(p, str) and re.fullmatch(r"[0-9]+", p) for p in pm)):
        return "bad_pmids"
    cv = e["caveats"]
    if not (isinstance(cv, list) and 1 <= len(cv) <= 5 and all(_nb(c, 200) for c in cv)):
        return "bad_caveats"
    if "curator_note" in e and not _nb(e["curator_note"]):
        return "bad_curator_note"
    return None


def _validate_archaic(e: object) -> tuple[_Entry | None, str | None]:
    """-> (item, None) or (None, reason token)."""
    if not isinstance(e, dict):
        return None, "not_object"
    if set(e) - _ARCH_KEYS:
        return None, "unknown_key"
    for k in ("id", "title", "source", "snps", "sentence", "frequency",
              "informative_populations", "evidence", "caveats"):
        if k not in e:
            return None, "missing_key"
    if not (isinstance(e["id"], str) and _ARCH_ID.fullmatch(e["id"])):
        return None, "bad_id"
    if not _nb(e["title"], 80):
        return None, "bad_title"
    if e["source"] not in _ARCH_SOURCES:
        return None, "bad_source"
    if "gene" in e and not _nb(e["gene"]):
        return None, "bad_gene"
    error = _tag_error(e["snps"])
    if error:
        return None, error
    if not (_nb(e["sentence"], 240) and e["sentence"].strip().endswith(".")):
        return None, "bad_sentence"
    fr = e["frequency"]
    if not (isinstance(fr, dict) and set(fr) == set(_SUPERPOPS) and all(
            not isinstance(v, bool) and isinstance(v, (int, float)) and 0 <= v <= 1
            for v in fr.values())):
        return None, "bad_frequency"
    ip = e["informative_populations"]
    if not (isinstance(ip, list) and ip and len(set(map(str, ip))) == len(ip)
            and all(p in _SUPERPOPS for p in ip)):
        return None, "bad_informative_populations"
    error = _evidence_error(e)
    if error:
        return None, error
    # All required and optional keys and their nested values have now been checked.
    return cast(_Entry, e), None


_Decision = tuple[int, Genotype]
_Basis = Literal["coverage_confirmed", "assumed_reference", "called"]


def _archaic_decide(decided: list[_Decision]) -> tuple[_Decision | None, bool]:
    """D16: a called tag outranks an assumed one. `decided` is [(copies, _Geno)] in panel
    priority order for the tags that have a genotype. -> (deciding (copies, geno) or None,
    blocked). Reporting "You do not carry the Neanderthal-origin allele (inferred from no
    variant being recorded at this site)" while a tag in near-perfect linkage carries an
    observed 1/1 call is a confident denial of an observed fact. So: an observed or
    coverage-confirmed tag decides; and when the panel's first determined tag would be an
    assumed reference while a called tag disagrees with it, nothing is reported at all
    (`blocked`), because the data does not say which is right."""
    if not decided:
        return None, False
    observed = next((d for d in decided if not d[1].assumed), None)
    if observed is None:
        return decided[0], False
    if decided[0][1].assumed and any(c != decided[0][0] for c, g in decided if not g.assumed):
        return None, True
    return observed, False


def _status_text(copies: int, source: str, assumed: bool) -> str:
    word = _ARCH_ORIGIN_WORD[source]
    base = {0: f"You do not carry the {word}-origin allele",
            1: f"You carry one copy of the {word}-origin allele",
            2: f"You carry two copies of the {word}-origin allele"}[copies]
    return base + (_ARCH_ASSUMED if assumed else "") + "."


def _load_archaic() -> _ArchaicPanel:
    global _ARCHAIC_CACHE
    if _ARCHAIC_CACHE is None:
        try:
            _ARCHAIC_CACHE = _read_archaic()
        except Exception as e:   # noqa: BLE001
            _ARCHAIC_CACHE = _ArchaicPanel([], [], f"panel unreadable ({type(e).__name__})")
        p = _ARCHAIC_CACHE
        if p.fatal or p.skipped:
            _log.warning("archaic panel: fatal=%s skipped=%s", p.fatal, p.skipped)
    return _ARCHAIC_CACHE


def _read_archaic() -> _ArchaicPanel:
    data, err = _read_json(_ARCHAIC_PATH, "archaic_panel.json")
    if err:
        return _ArchaicPanel([], [], err)
    return _parse_archaic(data)


def _parse_archaic(data: object) -> _ArchaicPanel:
    if not (isinstance(data, dict) and data.get("schema_version") == 1
            and type(data.get("schema_version")) is int and data.get("build") == "GRCh37"
            and isinstance(data.get("items"), list) and _nb(data.get("panel_version"))):
        return _ArchaicPanel([], [], "archaic_panel.json has the wrong shape")
    items, skipped = [], []
    seen_id: set[str] = set()
    seen_site: set[tuple[str, int]] = set()
    for i, e in enumerate(data["items"]):
        item, reason = _validate_archaic(e)
        if item is not None:
            sites = [(s["chrom"], s["pos"]) for s in item["snps"]]
            if item["id"] in seen_id:
                item, reason = None, "duplicate_id"
            elif len(set(sites)) != len(sites) or any(s in seen_site for s in sites):
                item, reason = None, "duplicate_site"
        if item is None:
            tid = e.get("id") if isinstance(e, dict) else None
            assert reason is not None
            skipped.append((tid if _nb(tid) else f"#{i}", reason))
            continue
        seen_id.add(item["id"])
        seen_site.update((s["chrom"], s["pos"]) for s in item["snps"])
        items.append(item)          # D27: every valid item is admitted; size is a response
    return _ArchaicPanel(items, skipped, None, data["panel_version"].strip())


class _TagCalls(NamedTuple):
    tags: list[TagSnp]
    decided: list[_Decision]
    first_reason: str | None


def _read_tags(gn: Connection, e: _Entry, fctx: GenotypeContext) -> _TagCalls:
    tags: list[TagSnp] = []
    decided: list[_Decision] = []
    first_reason = None
    for s in e["snps"]:
        snp = {"rsid": s["rsid"], "chrom": s["chrom"], "pos": s["pos"],
               "ref": s["ref"], "alt": s["alt"], "strand": s["strand"]}
        g = determine_genotype(gn, {"id": f"{e['id']}:{s['rsid']}", "snp": snp}, fctx)
        copies = None
        if g.cls is not None:
            arch_alt = s["archaic_allele"] == "alt"
            copies = {"hom_ref": 0 if arch_alt else 2, "het": 1,
                      "hom_alt": 2 if arch_alt else 0}[g.cls]
        tags.append(TagSnp(rsid=s["rsid"], copies=copies, determined=copies is not None))
        if copies is not None:
            decided.append((copies, g))
        if first_reason is None:
            first_reason = g.reason
    return _TagCalls(tags, decided, first_reason)


def _render_archaic_item(e: _Entry, pop: str | None, calls: _TagCalls) -> ArchaicItem:
    tags, decided, first_reason = calls
    first, blocked = _archaic_decide(decided)
    caveats = list(e["caveats"])
    determined = [t.copies for t in tags if t.determined]
    disagree = len(set(determined)) > 1
    if e["evidence"]["archaic_origin"] == "contested":
        caveats.append(_ARCH_CONTESTED)
    if disagree:
        caveats.append(_ARCH_DISAGREE)
    freq = informative = None
    if pop:
        freq = float(e["frequency"][pop])
        informative = pop in e["informative_populations"]
        if not informative:
            caveats.append(_ARCH_NOT_INFORMATIVE)
    copies = None
    basis: _Basis | None = None
    reason = None
    if blocked:                                     # D16: never a carrier status here
        reason = _ARCH_TAG_CONFLICT_REASON
        status = _ARCH_TAG_CONFLICT_STATUS
    elif first is None:
        reason = _ARCH_REASON_TEXT.get(first_reason or "", "this site could not be read")
        status = _ARCH_UNDETERMINED_STATUS
    else:
        copies, g = first
        basis = ("coverage_confirmed" if g.confirmed else
                 "assumed_reference" if g.assumed else "called")
        status = _status_text(copies, e["source"], g.assumed)
    return ArchaicItem(
        id=e["id"], title=e["title"], source=e["source"], sentence=e["sentence"],
        allele_frequency=freq, frequency_population=pop, informative_in_population=informative,
        evidence=ArchaicEvidence(**e["evidence"]), caveats=caveats,
        tag_snps=tags, tags_disagree=disagree, copies=copies, determined=copies is not None,
        basis=basis, reason=reason, status=status)


def _section_archaic(gn: Connection, ctx: _Ctx) -> ArchaicSection:
    panel = _load_archaic()
    if panel.fatal:
        return ArchaicSection(reason=_ARCH_UNAVAILABLE)
    pop = ctx.population
    sec = ArchaicSection(population_used=pop, panel_version=panel.panel_version)
    if not panel.items:
        sec.reason = ("the archaic-allele panel on this server has no usable items"
                      + (f" ({len(panel.skipped)} skipped as malformed)" if panel.skipped else ""))
        return sec
    sec.available = True
    sec.items = [_render_archaic_item(e, pop, _read_tags(gn, e, ctx.fun_ctx)) for e in panel.items]
    sec.caveats = [_ARCH_SECTION_CAVEAT]
    return sec


# ── finer ancestry ────────────────────────────────────────────────────────────────────
def _section_finer_ancestry(gn: Connection, ctx: _Ctx) -> FinerAncestrySection:
    """Places the genome among the merged reference groups of the finer-ancestry panel, or
    says why it cannot (specs/finer-ancestry/spec.md).

    The rule, every number and every sentence live in `finer_ancestry`, which reads them
    from the panel db; this body only passes the two facts about the genome that the
    section needs and turns the returned fields into the response model."""
    return FinerAncestrySection(**finer_ancestry.compute(
        gn, looks_wgs=ctx.looks_wgs(gn), has_track=ctx.has_track))


# ── tool ──────────────────────────────────────────────────────────────────────────────
@dataclass
class _Ctx:
    population: str | None
    fun_ctx: GenotypeContext
    has_track: bool = False

    def looks_wgs(self, gn: Connection) -> bool:
        return self.fun_ctx.looks_wgs(gn)


_SectionT = TypeVar("_SectionT", bound=_Section)


def _isolated(
    name: str, fn: Callable[[Connection, _Ctx], _SectionT], model: type[_SectionT],
    gn: Connection, ctx: _Ctx, notes: list[str],
) -> _SectionT:
    try:
        return fn(gn, ctx)
    except Exception as e:   # noqa: BLE001 - one section never fails the tool
        _log.warning("lineage %s section failed: %s: %s", name, type(e).__name__, e)
        notes.append(f"{name} section failed: {type(e).__name__}")
        return model(reason=f"this section could not be computed ({type(e).__name__})")


def _id_list(ids: list[str], budget: int) -> str:
    """`a, b, c` or `a, b and N more` so the line fits `budget` characters."""
    for k in range(len(ids), 0, -1):
        s = ", ".join(ids[:k]) + (f" and {len(ids) - k} more" if k < len(ids) else "")
        if len(s) <= budget:
            return s
    return f"{len(ids)} items"


def _finish_notes(lines: list[str]) -> list[str]:
    out = []
    for ln in lines:
        out.append(ln if len(ln) <= NOTE_MAX_CHARS else ln[:NOTE_MAX_CHARS - 1] + "…")
    if len(out) > NOTES_MAX_LINES:
        out = out[:NOTES_MAX_LINES - 1] + [f"{len(out) - (NOTES_MAX_LINES - 1)} further notes omitted"]
    return out


def _panel_notes(panel: _ArchaicPanel) -> list[str]:
    lines = []
    if panel.skipped:
        ids = [str(i) for i, _ in panel.skipped]
        reasons = sorted({r for _, r in panel.skipped})
        head = f"{len(panel.skipped)} archaic panel items skipped as malformed ("
        tail = "): " + ", ".join(reasons)
        tail = tail if len(head) + len(tail) + 20 <= NOTE_MAX_CHARS else ")"
        lines.append(head + _id_list(ids, NOTE_MAX_CHARS - len(head) - len(tail)) + tail)
    return lines


def _next_calls(out: LineageOut) -> list[str]:
    nxt = []
    if out.population_source != "caller" and has_pop_freq():
        nxt.append("infer_ancestry()")
    yc = out.paternal.y_check
    if yc is not None and not yc.y_detected:
        nxt.append("genome_summary()")
    if hint("fun panel", lambda: bool(load_panel().traits)):
        nxt.append("discover(lens='fun')")
    return nxt[:NEXT_MAX]


def _enforce_budget(out: LineageOut, notes: list[str]) -> LineageOut | ErrorOut:
    """Last guard (a bug path, not a design path): drop archaic items from the end until
    the serialised result fits, saying so in `notes`; everything is measured with the note
    already in place. D22: if it still does not fit, the result is **not** returned with
    `truncated: true` as though it fitted - the structured `response_too_large` error is,
    because the sections that remain are the ones the shrink loop cannot touch."""
    budget = config.max_response_chars()
    if len(out.model_dump_json()) <= budget:
        return out
    out.truncated = True                     # set before measuring, so it is counted
    out.truncation = "archaic items dropped to fit the response size limit"
    dropped: list[str] = []
    while out.archaic.items and len(out.model_dump_json()) > budget:
        dropped.insert(0, out.archaic.items.pop().id)
        head = f"{len(dropped)} archaic items dropped to fit the response size limit: "
        out.notes = _finish_notes(notes + [head + _id_list(dropped, NOTE_MAX_CHARS - len(head))])
    size = len(out.model_dump_json())
    if size > budget:
        _log.warning("lineage: response still over the size limit (%d > %d) with no archaic "
                     "items left to drop", size, budget)
        return ErrorOut(
            error_type="response_too_large",
            message=f"the lineage result is {size} characters, over the {budget}-char "
                    "response cap, even with every archaic item dropped",
            suggestion="this is a server-side bound; raise GENOSCOPE_MAX_RESPONSE_CHARS")
    return out


def _lineage(population: str | None) -> LineageOut | ErrorOut:
    pop_in = None
    if population is not None:
        pop_in = str(population).strip().upper()
        if pop_in not in _SUPERPOPS:
            raise GenoscopeError(f"unknown population {population!r}; use one of "
                                 + ", ".join(_SUPERPOPS),
                                 entity="population",
                                 suggestion="e.g. population='EUR', or omit it to use the "
                                            "inferred superpopulation")
    notes: list[str] = []
    pop: str | None
    source: Literal["caller", "inferred"] | None
    with closing(config.connect_ro("genome")) as gn:          # NotFound -> ErrorOut
        if pop_in:
            pop, source = pop_in, "caller"
        else:
            pop = source = None
            try:
                inferred = infer_population().superpopulation
                if inferred:
                    pop, source = inferred, "inferred"
            except Exception as e:   # noqa: BLE001 - inference is optional here
                _log.info("lineage: ancestry inference unavailable: %s", type(e).__name__)
            if pop is None:
                notes.append("population could not be inferred; archaic allele frequencies "
                             "and the informative-population check are not shown")
        ctx = _Ctx(population=pop, fun_ctx=GenotypeContext(),
                   has_track=has_table(gn, "callable_regions"))
        maternal = _isolated("maternal", _section_maternal, MaternalSection, gn, ctx, notes)
        paternal = _isolated("paternal", _section_paternal, PaternalSection, gn, ctx, notes)
        archaic = _isolated("archaic", _section_archaic, ArchaicSection, gn, ctx, notes)
        finer = _isolated("finer_ancestry", _section_finer_ancestry,
                          FinerAncestrySection, gn, ctx, notes)
    try:
        notes += _panel_notes(_load_archaic())
    except Exception:   # noqa: BLE001
        pass
    out = LineageOut(maternal=maternal, paternal=paternal, archaic=archaic,
                     finer_ancestry=finer, population=pop, population_source=source)
    out.next = _next_calls(out)
    out.notes = _finish_notes(notes)
    return _enforce_budget(out, notes)


@mcp.tool()
@tool_guard
async def lineage(population: str | None = None) -> LineageOut | ErrorOut:
    """Use when the person asks about deep ancestry: their maternal line, paternal line,
    or Neanderthal and Denisovan heritage. About 2s.
    Four independent sections; each has a result or says `available: false` with a plain
    `reason`, so read every reason and caveat:
    - `maternal`: mtDNA haplogroup against PhyloTree Build 17, with score, confidence,
      runner-up and the supporting, missing and private mutations.
    - `paternal`: Y haplogroup, worded as a branch "or one of its sub-branches", with
      the derived-marker path, conflicting markers and confidence; only when the data
      contains a Y. Unstored markers may be assumed reference, said in a caveat.
    - `archaic`: zero, one or two copies of specific verified archaic-origin alleles,
      each with its sentence and frequency. Specific alleles, not a percentage of
      archaic ancestry: never add them up.
    - `finer_ancestry`: the closest of 13 merged 1000 Genomes groups, its measured
      accuracy, a flag for one between or outside the groups, and no answer on weak
      evidence. Read `statements` as given.
    A haplogroup describes one line of descent, not the person's ancestry as a whole.
    `population` (AFR, AMR, EAS, EUR, SAS, case-insensitive; default none) sets the
    population for archaic frequencies; otherwise infer_ancestry()'s superpopulation is
    used, and `population_source` says which.
    Failures: an invalid code is an error naming the five; a failed section sets
    `available: false` plus a `notes` line, never failing the tool.
    Limits are in the server instructions."""
    return await asyncio.to_thread(_lineage, population)
