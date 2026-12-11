"""The three local-only v1 tools (mcp.spec.md §8). All SQLite work runs off the
event loop via asyncio.to_thread (we share the webapp's loop). On a GenoscopeError
`tool_guard` returns a structured `ErrorOut`; otherwise tools return their typed
success model, so FastMCP emits outputSchema + structuredContent (spec §6)."""

from __future__ import annotations

import asyncio
import bisect
import functools
import json
import logging
import math
import os
import re
import sqlite3
import time
from contextlib import closing
from dataclasses import dataclass, field
from decimal import ROUND_HALF_UP, Decimal

from . import config, frequencies, usage
from .app import mcp
from .errors import GenoscopeError, NotFound
from .schemas import (AncestryOut, AncestrySummary, AnnotationSummary, Article, BaseRate,
                      CallQuality, CallQualityStats, Capped, CoverageSummary, DiscoverOut,
                      ErrorOut, Evidence, Finding, FindingsOut, FrequencyBands,
                      FrequencyOut, FrequencyPopulation, FrequencySummary,
                      GenomeSummaryOut, GwasStatement, Insight, LiteratureOut,
                      PrsHeadline, PrsOut,
                      PrsValidation, Rarity, RiskFactor, SexCheck, SnpediaCounts,
                      SummarySubject, VariantCounts, VariantOut, VariantsOut)

_log = logging.getLogger("genoscope.tools")

_RSID = re.compile(r"(?:rs)?(\d+)$", re.IGNORECASE)

# BM25 column weights for relevance ranking (relevance-ranking spec §1-2). Named
# constants, tuned against the eval set — not magic numbers. A title hit must
# outrank a body-only hit, so title is weighted far above the body/abstract.
BM25_TITLE_W = 10.0
BM25_ABSTRACT_W = 1.0


def _norm_rsid(v) -> str | None:
    if not v:
        return None
    m = _RSID.search(str(v).strip())
    return f"rs{int(m.group(1))}" if m else None


_GENOSET = re.compile(r"gs(\d+)", re.IGNORECASE)


def _norm_genoset(v) -> str | None:
    """The canonical genoset id (`gs123`) for a caller-supplied value, or None when the
    value is not one.

    D47: STRICT where `_norm_rsid` is deliberately permissive. `_norm_rsid` SEARCHES for
    trailing digits, so `gs1` becomes `rs1` — a confident answer about an unrelated
    variant, which is the silent wrongness D45 exists to prevent and the reason the
    genoset parameter cannot be routed through it. So the whole value must be `gs` and
    digits: no prefixless digits (a pasted rsID's digits would resolve to a real but
    unrelated genoset), no `rs`, nothing embedded in other text. Case is free, because
    the catalog writes the id `gs123` and its page title `Gs123`."""
    m = _GENOSET.fullmatch(str(v or "").strip())
    return f"gs{int(m.group(1))}" if m else None


def _norm_chrom(c) -> str:
    """Canonical chromosome key — drop a leading 'chr'. The genome stores 'chr1'
    but PGS/1000G-derived tables (prs_models) store '1'; normalize both sides so a
    position join matches regardless of prefix style."""
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def _norm_pmid(v) -> str | None:
    """Digits of a PMID, accepting 'PMID: 123' / 'pmid123' / 123; None if none."""
    m = re.search(r"\d+", str(v or ""))
    return m.group(0) if m else None


def _row(row) -> dict:
    return {k: row[k] for k in row.keys()}


def _wikitext(raw_json) -> str | None:
    try:
        j = json.loads(raw_json)
    except (json.JSONDecodeError, TypeError):
        return None
    revs = j.get("revisions") or []
    if not revs:
        return None
    r = revs[0]
    return r.get("*") or r.get("slots", {}).get("main", {}).get("*")


_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _alleles_match(user, a1, a2, orientation) -> bool:
    """True iff the user's plus-strand genotype equals the SNPedia genotype {a1,a2}
    normalised to the plus strand via SNPedia's StabilizedOrientation: when the
    rsID's orientation is 'minus', SNPedia's single-base alleles are
    reverse-complemented to the plus strand before comparison; 'plus' or unknown →
    compared directly. Being deterministic, this handles palindromic A/T and C/G
    SNPs correctly — no homozygote false positives — and matches genuine strand
    flips where orientation is known (no false negatives). Indels / multi-base
    alleles are compared directly (complement undefined)."""
    u = sorted(x.upper() for x in user)
    a1u, a2u = (a1 or "").upper(), (a2 or "").upper()
    if orientation == "minus" and a1u in _COMP and a2u in _COMP:
        sn = sorted([_COMP[a1u], _COMP[a2u]])
    else:
        sn = sorted([a1u, a2u])
    return u == sn


def _gt_alleles(gt, ref, alt):
    """User's called alleles: gt '0/1' + ref C alt T -> ['C','T']. None on no-call
    ('./.'), missing gt, or an index outside ref/alt."""
    if not gt:
        return None
    pool = [ref] + (alt.split(",") if alt else [])
    out = []
    for i in re.split(r"[/|]", gt.strip()):
        if i in (".", ""):
            return None
        try:
            out.append(pool[int(i)])
        except (ValueError, IndexError):
            return None
    return out


def tool_guard(fn):
    """The tool edge. Converts a raised GenoscopeError into a structured ErrorOut
    (never raise across the MCP boundary), then enforces the response-size cap on the
    success payload (response-size-limit spec)."""
    @functools.wraps(fn)
    async def wrapper(*a, **k):
        t0 = time.perf_counter()
        try:
            result = await fn(*a, **k)
            final = _cap_response(result, k)
        except GenoscopeError as e:
            final = ErrorOut(error_type=e.error_type, message=e.message,
                             entity=e.entity, suggestion=e.suggestion)
        usage.record(fn.__name__, k, final, (time.perf_counter() - t0) * 1000)
        return final
    return wrapper


def _cap_response(result, kwargs):
    """Hold a tool response to config.max_response_chars() (response-size-limit spec).
    Exact by-id results are cap-exempt and pass through whole; non-list responses
    (ErrorOut) too. A list response over budget sheds trailing items
    (surfaced via `truncated`/`truncation`); if even its first item overflows, that
    single item can't be returned inline, so we hard-error and name its by-id path."""
    if getattr(result, "_cap_exempt", False) or not isinstance(result, Capped):
        return result
    budget = config.max_response_chars()
    if len(result.model_dump_json()) <= budget:
        return result
    offending = result.cap(budget, kwargs.get("offset", 0) or 0)
    if offending is not None:
        hint = getattr(offending, "by_id_hint", lambda: None)()
        return ErrorOut(
            error_type="response_too_large",
            message=f"a single result exceeds the {budget}-char response cap "
                    "and cannot be returned inline",
            suggestion=(f"fetch that record directly: {hint}" if hint
                        else "fetch the individual record by its id"))
    return result


# ─── query_variant ────────────────────────────────────────────────────────
@mcp.tool()
@tool_guard
async def query_variant(rsid: str | None = None, chrom: str | None = None,
                        pos: int | None = None,
                        build: str = "GRCh37") -> VariantsOut | ErrorOut:
    """Use when you need the raw call at one site: the person's genotype for a known
    rsID or position, to check a finding or answer "do I carry X?". Milliseconds.
    Returns every matching record (usually one), PASS rows first: ref/alt, genotype
    (`gt`), depth (`dp`), genotype quality (`gq`), `qual`, `filter`, a `frequency`
    object and `next` calls. A position can hold several co-located records; an rsID
    miss retries at the rsID's GRCh37 position, keeping allele-compatible rows. With no
    variant stored and the coverage track over the site, `status` says which case it is,
    with `region_mean_dp`: `homozygous_reference` (read, matches the reference) or
    `no_coverage` (not reliably read; never report this as "you don't carry it").
    `frequency` holds the 1000 Genomes allele frequency overall and by superpopulation,
    or a status of `not_seen`, `no_reference` (contig not covered, e.g. chrM) or
    `not_built`; unseen is not proof of a new variant.
    Parameters: `rsid`, or both `chrom` and `pos` (1-based); all three default to none.
    `build` (default 'GRCh37', the genome's own build) is the build of a supplied
    chrom/pos; 'GRCh38' is lifted to GRCh37 first and `lifted_from` records the input.
    rsIDs are never lifted.
    Failures: neither form given -> error "provide either rsid, or both chrom and pos".
    No record and no coverage track -> `not_found`, which is not proof of absence
    either. An unmappable GRCh38 coordinate -> `not_found`, never a wrong-build hit.
    Limits are in the server instructions."""
    if not rsid and not (chrom and pos is not None):
        raise GenoscopeError(
            "provide either rsid, or both chrom and pos",
            suggestion="e.g. rsid='rs53576', or chrom='3' and pos=8762685")
    return await asyncio.to_thread(_query_variant, rsid, chrom, pos, build)


def _has_table(conn, name) -> bool:
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                        "AND name=?", (name,)).fetchone() is not None


def _has_columns(conn, table, *cols) -> bool:
    """True iff `table` exists and carries every named column. Lets the tier/
    retraction features degrade gracefully when build_pubtypes.py hasn't run:
    no evidence_tier column -> no signal; no retracted column -> no filter. Also
    guards the relevance search's defensive read of `articles.evidence_tier`."""
    have = {r["name"] for r in conn.execute(f"PRAGMA table_info({table})")}
    return bool(have) and all(c in have for c in cols)


def _terms(value) -> list[str]:
    """Normalize a keyword argument (None | str | list[str]) to a list of non-empty,
    stripped item strings. Each item is one AND-group (its whitespace tokens combine
    with AND); callers OR the items together. A bare string is a single item, so
    string callers keep today's exact behaviour."""
    if value is None:
        return []
    items = value if isinstance(value, (list, tuple)) else [value]
    return [s for s in (str(x).strip() for x in items) if s]


def _fts_phrases(item: str) -> list[str]:
    """Tokenize ONE keyword item into safe FTS5 phrase tokens: split on whitespace,
    escape embedded `"`, re-quote each token as a phrase. A user's explicit "quoted
    phrase" is kept as one token (adjacency). The tokens an item yields combine with
    FTS5's implicit AND."""
    tokens, buf, in_quote = [], [], False
    for ch in item:
        if ch == '"':
            in_quote = not in_quote
            if not in_quote:  # closing quote -> flush the phrase (may be empty)
                tokens.append("".join(buf))
                buf = []
        elif ch.isspace() and not in_quote:
            if buf:
                tokens.append("".join(buf)); buf = []
        else:
            buf.append(ch)
    if buf:  # trailing token / unterminated quote -> treat the rest as one token
        tokens.append("".join(buf))
    return ['"' + t.replace('"', '""') + '"' for t in tokens if t.strip()]


def _fts_query(text) -> str | None:
    """Sanitize a keyword argument (str | list[str]) into a safe FTS5 MATCH expression
    (relevance-ranking spec §3). Each list item is an AND-group of its whitespace
    tokens; the groups combine with OR — so `['resistance training', 'hypertension']`
    -> `("resistance" "training") OR ("hypertension")`. A bare string is a single
    item (today's behaviour). Metachars like `-786 T/C` become quoted phrases instead
    of FTS5 operators, so the query can't raise `fts5: syntax error`. Returns None
    when there are no real tokens (caller treats that as "no results", not an error)."""
    groups = []
    for item in _terms(text):
        phrases = _fts_phrases(item)
        if phrases:
            groups.append("(" + " ".join(phrases) + ")")
    return " OR ".join(groups) or None


def _qdisplay(value) -> str:
    """A human-readable echo of a keyword argument for output models (` OR `-joined
    items); the empty string when there are no terms."""
    return " OR ".join(_terms(value))


def _reformulate_suggestion(value) -> str:
    """In-band nudge on a zero-result keyword search: steer the client to reformulate
    a lay term to formal MeSH vocabulary and retry (mesh-entry-expansion.spec — the
    local steering chosen over a built-in synonym map)."""
    q = _qdisplay(value) or "your query"
    return (f"No matches for '{q}'. This corpus indexes formal biomedical (MeSH) "
            "vocabulary — reformulate lay terms to their clinical name (e.g. 'heart "
            "attack' -> 'myocardial infarction', 'sugar diabetes' -> 'type 2 diabetes') "
            "and retry; the genome://mesh resource lists the vocabulary.")


def _like_or(terms, *columns) -> tuple[str, list]:
    """SQL `(clause, params)` matching ANY term as a substring in ANY of `columns`:
    per term a `(col LIKE ? [OR col2 LIKE ?])` group, the groups OR'd. Substring per
    item preserves the legs' current LIKE behaviour; the OR is across the list items.
    `terms` must be non-empty."""
    groups, params = [], []
    for t in terms:
        groups.append("(" + " OR ".join(f"{c} LIKE ?" for c in columns) + ")")
        params += [f"%{t}%"] * len(columns)
    return "(" + " OR ".join(groups) + ")", params


def _snpedia_loci(rsid):
    """All GRCh37 (chrom,pos,ref,alt) dbSNP records for an rsID from snpedia_loci,
    or [] if the table/rsID is absent. Lets query_variant recover when the genome's
    stored rsID differs from the queried one (co-located dbSNP records / merges) —
    they share the position; ref/alt let the fallback drop allele-incompatible
    co-located variants."""
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            if not _has_table(sn, "snpedia_loci"):
                return []
            return [(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in sn.execute(
                "SELECT chrom,pos,ref,alt FROM snpedia_loci WHERE rsid=?", (rsid,))]
    except GenoscopeError:
        return []


def _allele_compatible(g_ref, g_alt, records) -> bool:
    """True iff the genome row (g_ref,g_alt) matches any (ref,alt) in `records`:
    same REF and an overlapping ALT allele. dbSNP and genome alleles are both
    plus-strand reference coordinates, so this is a direct compare (no
    StabilizedOrientation). Drops co-located variants with different alleles (e.g.
    an INDEL sharing the site). The genome VCF is decomposed (one ALT/row), so the
    comma-split only matters for multiallelic dbSNP ALT like 'C,A'."""
    g_alts = set((g_alt or "").split(","))
    return any(ref == g_ref and g_alts & set((alt or "").split(","))
               for ref, alt in records)


def _callable_status(conn, sites):
    """Resolve a no-variant lookup to a coverage status via the genome's optional
    `callable_regions` track (mcp.spec.md §7.2), or None if the table is
    absent or no interval covers any of `sites` (an iterable of (chrom, pos)).
    A 'callable' interval means the genome was sequenced here and matches the
    reference -> ('homozygous_reference', mean_dp); a low/no-coverage interval ->
    ('no_coverage', mean_dp) (the site wasn't reliably read). Intervals are 1-based
    inclusive (the builder converts 0-based half-open BED). Returns the first hit,
    preferring a 'callable' interval when several overlap."""
    if not _has_table(conn, "callable_regions"):
        return None
    for ch, p in sites:
        row = conn.execute(
            "SELECT status, mean_dp FROM callable_regions "
            "WHERE chrom=? AND ? BETWEEN start AND end "
            "ORDER BY (status='callable') DESC LIMIT 1",
            (str(ch), int(p))).fetchone()
        if row:
            st = ("homozygous_reference" if row["status"] == "callable"
                  else "no_coverage")
            return (st, row["mean_dp"])
    return None


_BUILDS = {"grch37": "GRCh37", "hg19": "GRCh37", "b37": "GRCh37", "37": "GRCh37",
           "grch38": "GRCh38", "hg38": "GRCh38", "b38": "GRCh38", "38": "GRCh38"}
_LIFTOVER: dict = {}  # chain_path -> LiftOver (cached; chain load is ~tens of MB)


def _normalize_build(build) -> str:
    key = str(build).strip().lower()
    if key not in _BUILDS:
        raise GenoscopeError(f"unknown build {build!r}; use GRCh37 or GRCh38",
                             suggestion="GRCh37 (hg19) is this genome's build")
    return _BUILDS[key]


def _lift_to_grch37(chrom, pos):
    """Lift a GRCh38 (chrom, pos) to GRCh37 via pyliftover + the UCSC chain
    (mcp.spec.md §8). Returns (chrom37, pos37). Raises a structured NotFound
    — never a silent wrong-build lookup — when pyliftover/the chain is missing or the
    coordinate is unmappable. The chromosome name's 'chr' prefix style is preserved
    from the input; only the position (and, rarely, the chromosome) changes."""
    try:
        from pyliftover import LiftOver
    except ImportError:
        raise NotFound("GRCh38->GRCh37 liftover unavailable: pyliftover not installed",
                       entity="liftover", suggestion="pip install pyliftover")
    chain = config.liftover_chain_path()
    if not os.path.exists(chain):
        raise NotFound(f"liftover chain not found: {chain}", entity="liftover_chain",
                       suggestion="place ref/hg38ToHg19.over.chain.gz or set $LIFTOVER_CHAIN")
    lo = _LIFTOVER.get(chain) or _LIFTOVER.setdefault(chain, LiftOver(chain))
    has_chr = str(chrom).startswith("chr")
    res = lo.convert_coordinate(str(chrom) if has_chr else f"chr{chrom}",
                                int(pos) - 1)  # pyliftover is 0-based; VCF POS is 1-based
    if not res:
        raise NotFound(f"{chrom}:{pos} does not lift from GRCh38 to GRCh37",
                       entity="liftover", suggestion="the coordinate may fall in an "
                       "assembly gap or inversion; try querying by rsID instead")
    new_chrom, new_pos0 = res[0][0], res[0][1]
    if not has_chr and new_chrom.startswith("chr"):
        new_chrom = new_chrom[3:]
    return (new_chrom, new_pos0 + 1)


def _row_frequencies(c, rows) -> dict:
    """{(chrom,pos,ref,alt): frequency dict} for the stored rows; a database error in the
    frequency tables degrades every record to `not_built` and never fails the tool."""
    try:
        state = frequencies.freq_state(c)
        return {(v["chrom"], v["pos"], v["ref"], v["alt"]): (
            frequencies.not_built_result() if state is None else
            frequencies.lookup_frequency(c, v["chrom"], v["pos"], v["ref"], v["alt"],
                                         state=state)) for v in rows}
    except sqlite3.Error:
        return {(v["chrom"], v["pos"], v["ref"], v["alt"]): frequencies.not_built_result(
            "allele frequencies could not be read for this genome") for v in rows}


def _query_variant(rsid, chrom, pos, build="GRCh37") -> VariantsOut:
    b = _normalize_build(build)
    lifted_from = None
    if chrom is not None and pos is not None and b == "GRCh38":
        lifted_from = f"GRCh38 {chrom}:{pos}"  # record the input before we overwrite it
        chrom, pos = _lift_to_grch37(chrom, pos)
    cols = "chrom,pos,rsid,ref,alt,gt,gq,dp,qual,filter"
    cover = None
    with closing(config.connect_ro("genome")) as c:
        if rsid:
            ent = _norm_rsid(rsid)
            rows = c.execute(f"SELECT {cols} FROM variants WHERE rsid=?",
                             (ent,)).fetchall()
            sites = []
            if not rows:  # rsID miss: recover via the rsID's GRCh37 locus (the
                by_loc = {}  # genome may key a co-located rsID here). Group dbSNP
                for ch, p, ref, alt in _snpedia_loci(ent):  # records by position,
                    by_loc.setdefault((str(ch), int(p)), []).append((ref, alt))
                rows = []  # then keep only genome rows whose alleles match this
                for (ch, p), recs in by_loc.items():  # rsID — drops co-located
                    cand = c.execute(  # decoys with different alleles.
                        f"SELECT {cols} FROM variants WHERE chrom=? AND pos=?",
                        (ch, p)).fetchall()
                    rows += [v for v in cand
                             if _allele_compatible(v["ref"], v["alt"], recs)]
                sites = list(by_loc.keys())  # candidate positions for coverage check
        else:
            ent = f"{chrom}:{pos}"
            sites = [(str(chrom), int(pos))]
            rows = c.execute(f"SELECT {cols} FROM variants WHERE chrom=? AND pos=?",
                             (str(chrom), int(pos))).fetchall()
        if not rows:  # no ALT call here — is the site callable (hom-ref) or unread?
            cover = _callable_status(c, sites)
        else:
            freq = _row_frequencies(c, rows)
    if not rows:
        if cover:
            return VariantsOut(total_matches=0, variants=[], status=cover[0],
                               region_mean_dp=cover[1], query_build=b,
                               lifted_from=lifted_from)
        raise NotFound(f"variant {ent} not found in this genome", entity="variant",
                       suggestion="check the rsID / position (genome build is GRCh37)")
    rows.sort(key=lambda r: r["filter"] != "PASS")  # PASS first; stable otherwise
    return VariantsOut(total_matches=len(rows),
                       variants=[VariantOut(**_row(v), frequency=FrequencyOut(
                           **freq[(v["chrom"], v["pos"], v["ref"], v["alt"])]))
                           for v in rows],
                       query_build=b, lifted_from=lifted_from,
                       next=_variant_next(ent if rsid else rows[0]["rsid"]))


# ─── query_findings ───────────────────────────────────────────────────────
# Each key ends with `id` so the order is TOTAL (deterministic ties) — required for
# stable offset pagination: without it, tied findings could reshuffle between pages.
_ORDER = {
    "magnitude_desc": lambda f: (-(f.magnitude or 0.0), f.id),
    "magnitude_asc": lambda f: ((f.magnitude or 0.0), f.id),
    "gene": lambda f: ((f.gene or ""), f.id),
    "chrom_pos": lambda f: (str(f.chrom), f.pos or 0, f.id),
}


@mcp.tool()
@tool_guard
async def query_findings(rsid: str | None = None, gene: str | None = None,
                         chrom: str | None = None,
                         min_magnitude: float | None = None,
                         max_magnitude: float | None = None,
                         repute: str | None = None,
                         keyword: list[str] | str | None = None,
                         limit: int = 25, offset: int = 0,
                         order_by: str = "magnitude_desc",
                         clump: bool = False,
                         include_retracted: bool = False,
                         population: str | None = None,
                         genoset: str | None = None) -> FindingsOut | ErrorOut:
    """Use when you want the person's annotated genotypes for an rsID, gene, chromosome,
    genoset or keyword. For open-ended "what is interesting" use `discover`: this sorts
    by SNPedia magnitude, a wiki editor's subjective score.
    About 6s, the slowest drill-down.
    Returns `Finding`s by `type`: "snpedia" (an annotated genotype carried: id=rsID,
    magnitude, repute, cited `pmids`, `call` with dp/gq/filter, `low_confidence`);
    "genoset" (a SNPedia rule over several genotypes that fires; only without
    rsid/gene/chrom); and, with `keyword`, "pmid" (a matching paper a carried
    variant cites: id=PMID, `variant_id`, `evidence_tier` 1-4, `evidence_label`).
    `content` is plain text, `total_matches` the full count; results carry `next`.
    Parameters, default none unless said: `rsid` (one variant; a bare rsID query is
    by-id, exempt from the cap); `gene` (dbSNP symbol); `chrom`; `genoset` ('gs12', that
    rule alone, by-id); `min_magnitude`/`max_magnitude`; `repute` ('Good' or 'Bad');
    `keyword`, a string or a list (items OR'd, words within an item AND'd), which
    snpedia and genoset findings must match too; `population` EUR/EAS/AFR/SAS/AMR from
    `infer_ancestry`, adding `population_geno_freq`, a `rarity_phrase` to quote as given
    and `frequency_flag`; `limit` 25, clamped 1-100, with `offset` 0; `order_by`
    'magnitude_desc' (default), 'magnitude_asc', 'gene', 'chrom_pos'; `clump` false
    (true keeps one lead per clump); `include_retracted` false, `retracted_excluded`
    counts those dropped.
    Keyword terms are MeSH (`genome://mesh`); retry a lay term with the clinical name.
    Limits, clumping included, are in the server instructions.
    Failures: invalid `order_by` -> the choices; a bad, unknown or site-filtered
    `genoset` -> error; `keyword` matching nothing -> no findings plus a `suggestion`; an
    unknown `repute` matches nothing and an unknown `population` adds no frequency
    fields, neither rejected."""
    if order_by not in _ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_ORDER)}")
    gs = None
    if genoset is not None:
        # D47. Strict, and refused rather than reinterpreted beside a site filter: both
        # halves exist so this parameter can never become the silently-wrong call D45
        # describes (`rsid='gs1'` answering about rs1).
        gs = _norm_genoset(genoset)
        if gs is None:
            raise GenoscopeError(f"invalid genoset {genoset!r}; a genoset id is 'gs' "
                                 "and digits", suggestion="e.g. genoset='gs123'")
        if rsid or gene or chrom:
            raise GenoscopeError(
                "genoset cannot be combined with rsid, gene or chrom: a genoset is a "
                "rule over several variants, so a single-site filter selects nothing",
                suggestion=f"query_findings(genoset={gs!r})")
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(
        _query_findings, rsid, gene, chrom, min_magnitude, max_magnitude,
        repute, keyword, limit, offset, order_by, clump, include_retracted,
        population, gs)
    if _terms(keyword) and out.total_matches == 0:
        out.suggestion = _reformulate_suggestion(keyword)
    return out


@mcp.tool()
@tool_guard
async def infer_ancestry() -> AncestryOut | ErrorOut:
    """Use when the person asks about their ancestry, or when how common a finding is
    depends on it. Estimates the most likely superpopulation (AFR, AMR, EAS, EUR or SAS)
    locally, by naive Bayes over SNPedia's HapMap genotype frequencies. About a second.
    No parameters. Returns `superpopulation` and `confidence`, the `runner_up`, all five
    `posteriors`, `markers_used`, a `note` and `next` calls.
    Treat it as a hint, not a label: it works only at superpopulation level, its markers
    are correlated so the confidence is overstated, and real people are often admixed.
    Pass the result as `population=` to `query_findings` (rarity phrases and frequency
    flags), `discover` or `polygenic_scores` (the reference panel).
    `genome_summary` already includes this estimate; `lineage` goes deeper.
    Failures: with too few informative markers `superpopulation` is null and the `note`
    says so, which is not a tool error. Limits are in the server instructions."""
    return await asyncio.to_thread(_infer_ancestry_hooked)


_CLUMP_WINDOW = 500_000  # bp; fallback grouping span when no LD block covers a site


def _load_ld_blocks(sn, population="EUR"):
    """chrom -> [(start, end, block_id)] from the optional `ld_blocks` table
    (mcp.spec.md §7.2), 1-based inclusive. Prefers the given population; falls
    back to all rows if that population is absent. {} if the table isn't built."""
    if not _has_table(sn, "ld_blocks"):
        return {}
    rows = sn.execute("SELECT chrom,start,end,block_id FROM ld_blocks "
                      "WHERE population=?", (population,)).fetchall()
    if not rows:
        rows = sn.execute("SELECT chrom,start,end,block_id FROM ld_blocks").fetchall()
    blocks = {}
    for r in rows:
        blocks.setdefault(str(r["chrom"]), []).append(
            (r["start"], r["end"], r["block_id"]))
    return blocks


def _clump_key(f, blocks):
    """Group key for a finding: its LD block if one covers it, else its gene, else a
    coarse positional window (clearly weaker than LD — flagged in the note)."""
    for s, e, bid in blocks.get(str(f.chrom), []):
        if f.pos is not None and s <= f.pos <= e:
            return ("block", bid)
    if f.gene:
        return ("gene", f.gene)
    return ("win", str(f.chrom), (f.pos or 0) // _CLUMP_WINDOW)


def _assign_clumps(findings, blocks):
    """Stamp clump_id (a stable small int per group) + clump_size on each finding."""
    from collections import Counter
    keys = [_clump_key(f, blocks) for f in findings]
    sizes, ids = Counter(keys), {}
    for f, k in zip(findings, keys):
        f.clump_id = ids.setdefault(k, len(ids))
        f.clump_size = sizes[k]


def _collapse_clumps(findings):
    """One lead per clump (highest magnitude); the lead lists its suppressed
    members + a note. Findings must already carry clump_id (via _assign_clumps)."""
    groups = {}
    for f in findings:
        groups.setdefault(f.clump_id, []).append(f)
    leads = []
    for members in groups.values():
        members.sort(key=lambda f: -(f.magnitude or 0.0))
        lead = members[0]
        if len(members) > 1:
            lead.clump_members = sorted(m.id for m in members[1:])
            lead.clump_note = (f"{len(members)} correlated findings in this LD "
                               "block/locus — treat as one signal; do not multiply "
                               "their odds ratios")
        leads.append(lead)
    return leads


def _findings_pmids(sn, rsids):
    """rsid -> sorted distinct SNPedia-cited PMIDs, for the given rsIDs (mcp.spec.md
    §8). Joins each rsID's SNPedia page (title 'Rs<digits>') to
    `snpedia_references`, so a finding ships with its evidence
    handles. {} if the citation tables aren't present."""
    if not (_has_table(sn, "snpedia_references") and _has_table(sn, "snpedia_pages")):
        return {}
    title_to_rsid = {f"Rs{r[2:]}": r for r in rsids}
    titles, out = list(title_to_rsid), {}
    for i in range(0, len(titles), 900):
        chunk = titles[i:i + 900]
        ph = ",".join("?" * len(chunk))
        for row in sn.execute(
                f"SELECT p.title AS title, r.pmid AS pmid FROM snpedia_pages p "
                "JOIN snpedia_references r ON r.page_id=p.page_id "
                f"WHERE p.title IN ({ph}) AND r.pmid IS NOT NULL AND r.pmid<>''",
                chunk):
            rs = title_to_rsid.get(row["title"])
            if rs:
                out.setdefault(rs, set()).add(str(row["pmid"]))
    return {k: sorted(v) for k, v in out.items()}


def _snpedia_keyword_rsids(sn, keyword) -> set:
    """rsIDs whose SNPedia annotation matches `keyword` — its genotype `summary`
    OR its page (matched over the EXTRACTED wikitext via `snpedia_fts`, not
    raw_json; relevance-ranking spec §5). Membership only — order is irrelevant
    here (query_findings keeps its own order_by). Routing the page leg through
    the FTS index matches real prose (porter-stemmed) instead of raw_json keys/
    markup: better recall, fewer false positives. Falls back to the raw_json LIKE
    scan when `snpedia_fts` is absent. The abstract layer is handled separately
    (a cited paper whose abstract matches becomes its own type='pmid' finding).
    `keyword` is str | list[str]: list items are OR'd, whitespace within an item is
    AND (the page leg) / a substring (the summary leg) — see `_fts_query`/`_like_or`."""
    terms = _terms(keyword)
    if not terms:
        return set()
    rsids = set()
    sclause, sparams = _like_or(terms, "summary")
    for (r,) in sn.execute(
            f"SELECT DISTINCT rsid FROM genotype_attrs WHERE {sclause}", sparams):
        if r:
            rsids.add(r)
    if _has_table(sn, "snpedia_fts"):
        match = _fts_query(keyword)
        if match:
            try:
                for (rsid,) in sn.execute(
                        "SELECT rsid FROM snpedia_fts WHERE snpedia_fts MATCH ?",
                        (match,)):
                    rr = _norm_rsid(rsid)
                    if rr:
                        rsids.add(rr)
            except sqlite3.OperationalError:
                pass  # malformed MATCH -> no page-text matches (summary leg stands)
    elif _has_table(sn, "snpedia_pages"):
        pclause, pparams = _like_or(terms, "title", "raw_json")
        for (title,) in sn.execute(
                f"SELECT title FROM snpedia_pages WHERE {pclause}", pparams):
            rr = _norm_rsid(title)
            if rr:
                rsids.add(rr)
    return rsids


def _mesh_match_pmids(pm, keyword) -> set | None:
    """PMIDs whose MeSH descriptors match `keyword` — curated-vocabulary recall
    (mesh-enrichment spec, Consumer A: tag match, not thesaurus expansion). Prefers
    the `mesh_fts` index (porter-stemmed, AND-tokenized via `_fts_query`, same
    surface as the title/abstract search); falls back to a token-AND LIKE over the
    `mesh` table when the index isn't built. Returns the matching PMID set, an empty
    set when the keyword has no usable tokens, or None when the corpus carries no
    MeSH data at all (so the caller skips the MeSH leg rather than claiming a miss)."""
    if _has_table(pm, "mesh_fts"):
        m = _fts_query(keyword)
        if not m:
            return set()
        try:
            return {r[0] for r in pm.execute(
                "SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?", (m,))}
        except sqlite3.OperationalError:
            pass  # malformed MATCH -> fall through to the LIKE scan
    if _has_table(pm, "mesh"):
        # per item: token-AND over descriptor; items OR'd (mirrors _fts_query).
        groups, params = [], []
        for item in _terms(keyword):
            toks = [t for t in re.split(r"\s+", item) if t]
            if not toks:
                continue
            groups.append("(" + " AND ".join(["descriptor LIKE ?"] * len(toks)) + ")")
            params += [f"%{t}%" for t in toks]
        if not groups:
            return set()
        return {r[0] for r in pm.execute(
            f"SELECT DISTINCT pmid FROM mesh WHERE {' OR '.join(groups)}", params)}
    return None


def _pmid_findings(carried, keyword, include_retracted=False):
    """type='pmid' findings: papers cited by the user's carried variants whose title
    or abstract matches `keyword` — OR whose MeSH descriptors match it (curated-
    vocabulary recall, mesh-enrichment spec; `_mesh_match_pmids`). Each is anchored
    to a carried variant (variant_id, the highest-magnitude one citing it); content =
    the abstract; year/journal/
    pub_types/evidence_tier carry the evidence signal. `pmids` (this paper's own
    reference list) is deferred until reference extraction (mcp.spec.md §8) — null
    for now. Retracted papers are excluded by default (include_retracted to keep
    them). `keyword` is str | list[str]: list items OR'd, whitespace within an item
    AND (MeSH) / a substring (title/abstract). Returns (findings, retracted_excluded)."""
    terms = _terms(keyword)
    if not carried or not terms:
        return [], 0
    anchor = {}  # rsid -> carried finding to anchor to (highest magnitude)
    for f in carried:
        cur = anchor.get(f.id)
        if cur is None or (f.magnitude or 0.0) > (cur.magnitude or 0.0):
            anchor[f.id] = f
    titles = {f"Rs{r[2:]}": r for r in anchor}
    cited = {}  # pmid -> set(rsid) of carried variants citing it
    with closing(config.connect_ro("snpedia")) as sn:
        if not (_has_table(sn, "snpedia_pages")
                and _has_table(sn, "snpedia_references")):
            return [], 0
        page_rsid = {}  # page_id -> rsid
        tl = list(titles)
        for i in range(0, len(tl), 900):
            ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute(f"SELECT page_id,title FROM snpedia_pages "
                                  f"WHERE title IN ({ph})", ch):
                rr = titles.get(row["title"])
                if rr:
                    page_rsid[row["page_id"]] = rr
        pids = list(page_rsid)
        for i in range(0, len(pids), 900):
            ch = pids[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute("SELECT page_id,pmid FROM snpedia_references "
                                  f"WHERE page_id IN ({ph}) AND pmid IS NOT NULL "
                                  "AND pmid<>''", ch):
                rr = page_rsid.get(row["page_id"])
                if rr:
                    cited.setdefault(str(row["pmid"]), set()).add(rr)
    if not cited:
        return [], 0
    meta, ptypes = {}, {}
    retracted_excluded = 0
    allp = sorted(cited)
    try:
        with closing(config.connect_ro("pubmed")) as pm:
            # evidence_tier/retracted only when build_pubtypes.py has run; otherwise
            # degrade — no tier signal, no retraction filter (graceful fallback).
            has_tier = _has_columns(pm, "articles", "evidence_tier", "retracted")
            extra = ",evidence_tier,retracted" if has_tier else ""
            # MeSH-tag recall: cited papers whose descriptors match the keyword, even
            # when the title/abstract don't (mesh-enrichment spec). Scoped to the
            # cited set so the per-batch predicate stays bounded.
            mesh_hit = _mesh_match_pmids(pm, keyword)
            mesh_hit = (mesh_hit & set(cited)) if mesh_hit else set()
            like_clause, like_params = _like_or(terms, "abstract", "title")
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]; ph = ",".join("?" * len(ch))
                mh = [p for p in ch if p in mesh_hit]
                cond = like_clause
                params = [*ch, *like_params]
                if mh:
                    cond += f" OR pmid IN ({','.join('?' * len(mh))})"
                    params += mh
                for r in pm.execute(
                        f"SELECT pmid,title,abstract,year,journal{extra} FROM articles "
                        f"WHERE pmid IN ({ph}) AND ({cond})", params):
                    if (has_tier and not include_retracted
                            and r["retracted"]):
                        retracted_excluded += 1
                        continue
                    meta[str(r["pmid"])] = (
                        r["title"], r["abstract"], r["year"], r["journal"],
                        r["evidence_tier"] if has_tier else None)
            if meta and _has_table(pm, "pub_types"):
                matched = sorted(meta)
                for i in range(0, len(matched), 900):
                    ch = matched[i:i + 900]; ph = ",".join("?" * len(ch))
                    for r in pm.execute("SELECT pmid,pub_type FROM pub_types "
                                        f"WHERE pmid IN ({ph})", ch):
                        ptypes.setdefault(str(r["pmid"]), []).append(r["pub_type"])
    except GenoscopeError:
        return [], 0
    out = []
    for pmid in sorted(meta):
        title, abstract, year, journal, tier = meta[pmid]
        a = max((anchor[r] for r in cited[pmid]),
                key=lambda f: (f.magnitude or 0.0))
        out.append(Finding(
            type="pmid", id=pmid, variant_id=a.id, summary=title, content=abstract,
            pmids=None, gene=a.gene, chrom=a.chrom, pos=a.pos, genotype=a.genotype,
            year=year, journal=journal, pub_types=ptypes.get(pmid) or None,
            evidence_tier=tier, evidence_label=_tier_label(tier)))
    return out, retracted_excluded


def _attach_content_and_pmids(snpedia_findings):
    """For type='snpedia' findings (the returned set): content = the SNPedia page
    prose as plain text (`_wikitext_to_text`, always), pmids = the page's cited PMIDs (evidence handles)."""
    if not snpedia_findings:
        return
    by_title = {f"Rs{f.id[2:]}": f for f in snpedia_findings}
    with closing(config.connect_ro("snpedia")) as sn:
        if _has_table(sn, "snpedia_pages"):
            tl = list(by_title)
            for i in range(0, len(tl), 900):
                ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
                for row in sn.execute("SELECT title,raw_json FROM snpedia_pages "
                                      f"WHERE title IN ({ph})", ch):
                    f = by_title.get(row["title"])
                    if f:
                        f.content = _wikitext_to_text(_wikitext(row["raw_json"]))
        pmids = _findings_pmids(sn, [f.id for f in snpedia_findings])
    for f in snpedia_findings:
        f.pmids = pmids.get(f.id)


# ─── genosets: SNPedia boolean rules over multiple genotypes ─────────────────
_GS_ATOM = re.compile(r"(rs\d+|gs\d+|i\d+)", re.I)


def _parse_criteria(s, i=0):
    """Parse a genoset /criteria expression into a node, returning (node, next_index):
      ('op', 'and'|'or'|'not'|'atleast', [nodes], threshold)  — combinator (threshold
                                          is the N for atleast(N, ...); None otherwise)
      ('geno', rsid, a1, a2)             — exact genotype atom   rs123(A;B)
      ('allele', rsid, a)                — allele-presence atom   rs123(A)
      ('gs', id)                         — nested genoset ref     gs123
    Tolerant of whitespace/newlines and trailing commas (both occur in the mirror)."""
    n = len(s)

    def ws(j):
        while j < n and s[j] in " \t\r\n":
            j += 1
        return j

    i = ws(i)
    m = re.match(r"(and|or|not|atleast)\b", s[i:], re.I)
    if m:
        op = m.group(1).lower(); i = ws(i + m.end())
        if i >= n or s[i] != "(":
            raise ValueError("expected '(' after operator")
        i += 1
        threshold = None
        if op == "atleast":                # atleast(N, expr, expr, ...)
            i = ws(i)
            mm = re.match(r"\d+", s[i:])
            if not mm:
                raise ValueError("atleast expects a count")
            threshold = int(mm.group()); i = ws(i + mm.end())
            if i < n and s[i] == ",":
                i += 1
        args = []
        while True:
            i = ws(i)
            if i < n and s[i] == ")":      # end / trailing comma
                break
            node, i = _parse_criteria(s, i)
            args.append(node)
            i = ws(i)
            if i < n and s[i] == ",":
                i += 1
                continue
            break
        i = ws(i)
        if i >= n or s[i] != ")":
            raise ValueError("expected ')'")
        return ("op", op, args, threshold), i + 1
    m = _GS_ATOM.match(s[i:])
    if not m:
        raise ValueError(f"unexpected token: {s[i:i + 20]!r}")
    ident = m.group(1).lower(); i += m.end(); j = ws(i)
    if j < n and s[j] == "(":          # rs/gs atom carrying a genotype/allele
        k = s.index(")", j)
        arg = s[j + 1:k].strip()
        i = k + 1
        if ";" in arg:
            a1, a2 = (x.strip() for x in arg.split(";", 1))
            return ("geno", ident, a1, a2), i
        return ("allele", ident, arg), i
    return ("gs", ident), i            # bare reference (a nested genoset)


def _allele_carried(user, allele, orientation) -> bool:
    """True iff the user's plus-strand genotype carries `allele`, normalising the
    SNPedia allele to the plus strand via StabilizedOrientation (reverse-complement
    when 'minus'; single-base only) — same convention as `_alleles_match`."""
    a = allele.upper()
    if orientation == "minus" and a in _COMP:
        a = _COMP[a]
    return a in [x.upper() for x in user]


def _eval_node(node, alleles, orient, gcrit, cache, stack) -> bool:
    kind = node[0]
    if kind == "op":
        op, args = node[1], node[2]
        if op == "not":
            return not _eval_node(args[0], alleles, orient, gcrit, cache, stack)
        vals = [_eval_node(a, alleles, orient, gcrit, cache, stack) for a in args]
        if op == "and":
            return all(vals)
        if op == "or":
            return any(vals)
        if op == "atleast":              # >= N of the listed sub-expressions true
            return sum(1 for v in vals if v) >= (node[3] or 0)
        return False
    if kind == "geno":
        _, rsid, a1, a2 = node
        u = alleles.get(rsid)
        return bool(u) and _alleles_match(u, a1, a2, orient.get(rsid))
    if kind == "allele":
        _, rsid, a = node
        u = alleles.get(rsid)
        return bool(u) and _allele_carried(u, a, orient.get(rsid))
    if kind == "gs":
        return _gs_fires(node[1], alleles, orient, gcrit, cache, stack)
    return False


def _gs_fires(gs, alleles, orient, gcrit, cache, stack) -> bool:
    """Whether genoset `gs` fires for the user's genotypes. Memoised; a missing
    criteria or a reference cycle counts as not-fired (never raises)."""
    if gs in cache:
        return cache[gs]
    crit = gcrit.get(gs)
    if not crit or gs in stack:
        cache[gs] = False
        return False
    stack.add(gs)
    try:
        node, _ = _parse_criteria(crit)
        res = bool(_eval_node(node, alleles, orient, gcrit, cache, stack))
    except (ValueError, IndexError):
        res = False
    stack.discard(gs)
    cache[gs] = res
    return res


def _genoset_findings(min_mag, max_mag, repute, keyword, genoset=None) -> list:
    """type='genoset' Findings for SNPedia genosets that FIRE against the genome —
    boolean rules (`genoset_attrs.criteria`) over the user's genotypes, looked up by
    rsID. Filtered by magnitude/repute and (by summary) keyword. [] when genoset_attrs
    isn't built. Content + cited PMIDs are attached later, for the paged set only.

    D47: `genoset` (an already-canonical `gs123`) evaluates that ONE rule instead of all
    of them, and an id the catalog does not carry is a loud `NotFound` rather than an
    empty page — an explicit by-id fetch that answers "nothing" for a typo is the kind of
    silence Rule 11 forbids. A rule that is in the catalog and does not fire still
    returns []: the rule exists, it simply is not true of this genome. The criteria map
    is NOT pruned to the one id, because a genoset's criteria may reference other
    genosets and pruning would make a nested rule silently false."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not _has_table(sn, "genoset_attrs"):
            if genoset:
                raise NotFound("genoset table not built", entity="genoset_attrs",
                               suggestion="run build_snpedia.py")
            return []
        rows = sn.execute("SELECT genoset,magnitude,repute,summary,criteria "
                          "FROM genoset_attrs").fetchall()
        gcrit = {r["genoset"]: r["criteria"] for r in rows if r["criteria"]}
        if genoset and genoset not in gcrit:
            known = any(r["genoset"] == genoset for r in rows)
            raise NotFound(
                f"genoset {genoset} has no criteria in this SNPedia catalog, so it "
                "cannot be evaluated" if known else
                f"genoset {genoset} is not in this SNPedia catalog",
                entity="genoset",
                suggestion="query_findings() lists the genosets that fire for this "
                           "genome, each with its id")
        if not gcrit:
            return []
        attrs = {r["genoset"]: r for r in rows}
        orient = {r["rsid"]: r["orientation"] for r in
                  sn.execute("SELECT DISTINCT rsid,orientation FROM genotype_attrs")}
    # The genome genotypes the criteria reference (by rsID).
    rsids = {r for c in gcrit.values()
             for r in (_norm_rsid(x) for x in re.findall(r"rs\d+", c, re.I)) if r}
    alleles = {}  # rsid -> [allele, allele] (the user's plus-strand genotype)
    try:
        with closing(config.connect_ro("genome")) as gn:
            rl = sorted(rsids)
            for i in range(0, len(rl), 900):
                ch = rl[i:i + 900]; ph = ",".join("?" * len(ch))
                for v in gn.execute(f"SELECT rsid,ref,alt,gt FROM variants "
                                    f"WHERE rsid IN ({ph})", ch):
                    al = _gt_alleles(v["gt"], v["ref"], v["alt"])
                    if al and len(al) == 2:
                        alleles[v["rsid"]] = al
    except GenoscopeError:
        if genoset:
            raise      # D47: a by-id fetch must not read "no genome" as "it did not fire"
        return []
    terms = _terms(keyword)
    cache, out = {}, []
    for gs in ([genoset] if genoset else gcrit):
        if not _gs_fires(gs, alleles, orient, gcrit, cache, set()):
            continue
        a = attrs[gs]
        mag = a["magnitude"]
        if min_mag is not None and (mag is None or mag < min_mag):
            continue
        if max_mag is not None and (mag is None or mag > max_mag):
            continue
        if repute and (a["repute"] or "").lower() != repute.lower():
            continue
        if terms:
            hay = (a["summary"] or "").lower()
            if not any(all(t in hay for t in item.lower().split()) for item in terms):
                continue
        out.append(Finding(type="genoset", id=gs, summary=a["summary"],
                           magnitude=mag, repute=a["repute"]))
    return out


def _attach_genoset_content(genoset_findings):
    """For type='genoset' findings (the returned set): content = the genoset page
    as plain text (lists its constituent genotypes), pmids = the page's cited PMIDs."""
    if not genoset_findings:
        return
    by_title = {f"Gs{f.id[2:]}": f for f in genoset_findings}
    with closing(config.connect_ro("snpedia")) as sn:
        if not _has_table(sn, "snpedia_pages"):
            return
        page_f = {}  # page_id -> finding
        tl = list(by_title)
        for i in range(0, len(tl), 900):
            ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute("SELECT page_id,title,raw_json FROM snpedia_pages "
                                  f"WHERE title IN ({ph})", ch):
                f = by_title.get(row["title"])
                if f:
                    f.content = _wikitext_to_text(_wikitext(row["raw_json"]))
                    page_f[row["page_id"]] = f
        if page_f and _has_table(sn, "snpedia_references"):
            pids = list(page_f)
            for i in range(0, len(pids), 900):
                ch = pids[i:i + 900]; ph = ",".join("?" * len(ch))
                for row in sn.execute("SELECT page_id,pmid FROM snpedia_references "
                                      f"WHERE page_id IN ({ph}) AND pmid IS NOT NULL "
                                      "AND pmid<>''", ch):
                    f = page_f.get(row["page_id"])
                    if f is not None:
                        f.pmids = (f.pmids or []) + [str(row["pmid"])]
    for f in genoset_findings:
        if f.pmids:
            f.pmids = sorted(set(f.pmids))


# ─── ancestry + ancestry-matched frequencies (ancestry-frequencies.spec) ─────
_SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
_ANCESTRY_MIN_MARKERS = 20      # below this, report "uncertain" (Rule 11)
_FREQ_EPS = 0.005              # floor for log-likelihood / "absent" genotypes


def _user_plus_genotypes(rsids):
    """rsid -> the user's plus-strand genotype as a sorted 'A;G' key, for the given
    rsIDs, from the genome (by rsID). Missing/ no-call rsIDs are omitted."""
    out = {}
    if not rsids:
        return out
    with closing(config.connect_ro("genome")) as gn:
        rl = sorted(rsids)
        for i in range(0, len(rl), 900):
            ch = rl[i:i + 900]; ph = ",".join("?" * len(ch))
            for v in gn.execute(f"SELECT rsid,ref,alt,gt FROM variants "
                                f"WHERE rsid IN ({ph})", ch):
                al = _gt_alleles(v["gt"], v["ref"], v["alt"])
                if al and len(al) == 2:
                    out[v["rsid"]] = ";".join(sorted(x.upper() for x in al))
    return out


def _score_ancestry(user_genos, freq) -> AncestryOut:
    """Pure naive-Bayes scoring. `user_genos`: rsid -> plus-strand 'A;G' genotype;
    `freq`: rsid -> {genotype -> {superpop -> af}}. Uses only markers with data for
    ALL five superpops (so coverage doesn't bias the result), scoring the user's
    genotype under each. Returns AncestryOut (uncertain below the marker floor)."""
    full = {rs for rs, gm in freq.items()
            if set(_SUPERPOPS) <= {p for g in gm.values() for p in g}}
    logp = {p: 0.0 for p in _SUPERPOPS}
    used = 0
    for rs, geno in user_genos.items():
        if rs not in full:
            continue
        gmap = freq[rs].get(geno)
        if gmap is None:        # the user's genotype isn't a recorded label here
            continue
        used += 1
        for p in _SUPERPOPS:
            logp[p] += math.log(max(gmap.get(p, 0.0), _FREQ_EPS))
    if used < _ANCESTRY_MIN_MARKERS:
        return AncestryOut(superpopulation=None, confidence=0.0, markers_used=used,
                           note="too few ancestry-informative markers in the genome")
    mx = max(logp.values())
    exp = {p: math.exp(logp[p] - mx) for p in _SUPERPOPS}
    z = sum(exp.values())
    post = {p: exp[p] / z for p in _SUPERPOPS}
    ranked = sorted(_SUPERPOPS, key=lambda p: post[p], reverse=True)
    return AncestryOut(
        superpopulation=ranked[0], confidence=round(post[ranked[0]], 3),
        runner_up=ranked[1], markers_used=used,
        posteriors={p: round(post[p], 3) for p in _SUPERPOPS},
        note="approximate, superpopulation-level (naive Bayes over SNPedia HapMap "
             "frequencies); markers are LD-correlated so confidence is overstated")


def _infer_ancestry() -> AncestryOut:
    """Load SNPedia's `pop_freq` + the genome's genotypes at those markers, then score
    (via `_score_ancestry`). NotFound when pop_freq isn't built."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not _has_table(sn, "pop_freq"):
            raise NotFound("population frequencies not built", entity="pop_freq",
                           suggestion="run build_pop_freq.py")
        freq = {}            # rsid -> {genotype -> {pop -> af}}
        for r in sn.execute("SELECT rsid,population,genotype,freq FROM pop_freq"):
            freq.setdefault(r["rsid"], {}).setdefault(r["genotype"], {})[
                r["population"]] = r["freq"]
    return _score_ancestry(_user_plus_genotypes(set(freq)), freq)


def _attach_population_freq(snpedia_findings, population):
    """Annotate snpedia findings with the user's genotype frequency in `population`
    (a superpopulation: EUR/EAS/AFR/SAS/AMR) and a frequency_flag when it's rare/
    absent there. Uses the genome's plus-strand genotype at each finding's position,
    matched to plus-strand `pop_freq`. No-ops when pop_freq is absent."""
    pop = (population or "").upper()
    if not snpedia_findings or pop not in _SUPERPOPS:
        return
    geno = _user_plus_genotypes([f.id for f in snpedia_findings])
    with closing(config.connect_ro("snpedia")) as sn:
        if not _has_table(sn, "pop_freq"):
            return
        rsids = [f.id for f in snpedia_findings]
        freq = {}  # rsid -> {genotype -> af}
        for i in range(0, len(rsids), 900):
            ch = rsids[i:i + 900]; ph = ",".join("?" * len(ch))
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *ch]):
                freq.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
    for f in snpedia_findings:
        gmap = freq.get(f.id)
        g = geno.get(f.id)
        if not gmap or g is None:
            continue
        f.population = pop
        af = gmap.get(g, 0.0)        # genotype present in this pop's labels? else ~0
        f.population_geno_freq = af
        if af > 0:
            f.rarity_phrase = _rarity_phrase(af, pop)
        if af <= 0:
            f.frequency_flag = "absent_in_population"
        elif af < 0.01:
            f.frequency_flag = "rare_in_population"


def _carried_genotypes(rsid, gene, chrom, min_mag, max_mag, repute):
    """The SNPedia genotypes the genome carries under the gene/chrom/magnitude/repute/
    rsid filters (NOT keyword): returns (pairs, blocks, n_candidates) where `pairs` is
    [(Finding(type='snpedia'), genome_row), ...] (the genome row that matched, so callers
    can read dp/gq/filter), `blocks` the LD blocks and `n_candidates` the number of
    `genotype_attrs` candidate rows before the genome join (0 -> nothing matched the
    filters at all). Shared by `_query_findings` and `discover`."""
    with closing(config.connect_ro("snpedia")) as sn:
        has_genes = _has_table(sn, "gene_lookup")
        where, params = [], []
        if rsid:
            where.append("g.rsid=?"); params.append(_norm_rsid(rsid))
        if repute:
            where.append("g.repute=?"); params.append(repute)
        if min_mag is not None:
            where.append("g.magnitude>=?"); params.append(min_mag)
        if max_mag is not None:
            where.append("g.magnitude<=?"); params.append(max_mag)
        if gene:
            if not has_genes:
                raise NotFound("gene lookup table not built", entity="gene_lookup",
                               suggestion="run build_gene_lookup.py")
            where.append("gl.gene=?"); params.append(gene)
        # Candidates are filtered by gene/magnitude/repute/rsid but NOT keyword: the
        # keyword splits the *result* into snpedia + pmid findings below, and pmid
        # findings depend on papers cited by ALL the carried variants (a paper can
        # match while the citing variant's own annotation doesn't).
        gsel = "gl.gene" if has_genes else "NULL"
        join = " LEFT JOIN gene_lookup gl ON gl.rsid=g.rsid" if has_genes else ""
        sql = (f"SELECT g.rsid,g.allele1,g.allele2,g.magnitude,g.repute,g.summary,"
               f"g.orientation,{gsel} AS gene FROM genotype_attrs g{join}")
        if where:
            sql += " WHERE " + " AND ".join(where)
        cand = sn.execute(sql, params).fetchall()
        blocks = _load_ld_blocks(sn)  # for LD clumping (mcp.spec.md §7.2)
        if not cand:
            return [], blocks, 0
        # Resolve each candidate rsID to its GRCh37 locus so we can join to the
        # genome by POSITION, not rsID: the genome's stored rsID can differ from
        # SNPedia's at co-located dbSNP sites / merges (e.g. ACTN3 rs1815739 vs the
        # genome's rs1857733425 at chr11:66328095). dbSNP is GRCh37 = genome build.
        has_loci = _has_table(sn, "snpedia_loci")
        rsids = sorted({r["rsid"] for r in cand})
        loci = {}  # rsid -> set[(chrom, pos)]
        if has_loci:
            for i in range(0, len(rsids), 900):  # SQLite variable limit
                chunk = rsids[i:i + 900]
                ph = ",".join("?" * len(chunk))
                for lr in sn.execute("SELECT rsid,chrom,pos FROM snpedia_loci "
                                     f"WHERE rsid IN ({ph})", chunk):
                    loci.setdefault(lr["rsid"], set()).add(
                        (str(lr["chrom"]), int(lr["pos"])))

    # Genome variants keyed by position (for loci-resolved rsIDs) and by rsID (a
    # fallback for rsIDs dbSNP didn't place — preserves the pre-position behaviour).
    positions = sorted({p for ps in loci.values() for p in ps})
    no_locus = sorted(r for r in rsids if r not in loci)
    by_pos, by_rsid = {}, {}
    with closing(config.connect_ro("genome")) as gn:
        cols = "rsid,chrom,pos,ref,alt,gt,filter" + (
            ",dp,gq" if _has_columns(gn, "variants", "dp", "gq") else "")
        by_chrom = {}  # chrom -> [pos, ...]
        for c, p in positions:
            by_chrom.setdefault(c, []).append(p)
        for c, ps in by_chrom.items():
            for i in range(0, len(ps), 900):
                chunk = ps[i:i + 900]
                ph = ",".join("?" * len(chunk))
                for v in gn.execute(f"SELECT {cols} FROM variants WHERE chrom=? "
                                    f"AND pos IN ({ph})", [c, *chunk]):
                    by_pos.setdefault((str(v["chrom"]), int(v["pos"])), []).append(v)
        for i in range(0, len(no_locus), 900):
            chunk = no_locus[i:i + 900]
            ph = ",".join("?" * len(chunk))
            for v in gn.execute(f"SELECT {cols} FROM variants WHERE rsid IN ({ph})",
                                chunk):
                by_rsid.setdefault(v["rsid"], []).append(v)

    carried = []  # (type='snpedia' Finding, genome row) under the (non-keyword) filters
    for r in cand:
        locs = loci.get(r["rsid"])
        rows = ([v for cp in locs for v in by_pos.get(cp, [])] if locs
                else by_rsid.get(r["rsid"], []))
        for v in rows:  # match against every genome row at the site, not just one
            alleles = _gt_alleles(v["gt"], v["ref"], v["alt"])
            if not alleles or len(alleles) != 2:
                continue
            if not _alleles_match(alleles, r["allele1"], r["allele2"],
                                  r["orientation"]):
                continue
            if chrom and str(v["chrom"]) != str(chrom):
                continue
            carried.append((Finding(
                type="snpedia", id=r["rsid"], variant_id=r["rsid"], gene=r["gene"],
                chrom=v["chrom"], pos=v["pos"],
                genotype=f"({r['allele1']};{r['allele2']})",
                magnitude=r["magnitude"], repute=r["repute"], summary=r["summary"]), v))
            break  # one finding per SNPedia genotype row; avoid duplicate genome rows
    return carried, blocks, len(cand)


def _query_findings(rsid, gene, chrom, min_mag, max_mag, repute, keyword,
                    limit, offset, order_by, clump=False,
                    include_retracted=False, population=None,
                    genoset=None) -> FindingsOut:
    if genoset:
        # D47: a by-id genoset fetch. The snpedia and pmid legs are about carried
        # genotypes at a site, which this query is not asking for, so they are skipped
        # rather than filtered to nothing; the genoset leg below does the work.
        pairs, blocks = [], {}
    else:
        pairs, blocks, n_candidates = _carried_genotypes(
            rsid, gene, chrom, min_mag, max_mag, repute)
        if not n_candidates:
            return FindingsOut(total_matches=0, findings=[], clumped=clump)
    carried = []  # every type='snpedia' finding under the filters, with its call quality
    for f, row in pairs:
        keys = row.keys()
        dp = row["dp"] if "dp" in keys else None
        gq = row["gq"] if "gq" in keys else None
        filt = row["filter"] if "filter" in keys else None
        f.call = CallQuality(dp=dp, gq=gq, filter=filt,
                             low_confidence=_low_confidence(dp, gq, filt))
        carried.append(f)
    # A genoset query carries no genotypes to split, so the keyword legs (the snpedia
    # page index and the cited abstracts) have nothing to read; `keyword` still filters
    # the genoset's own summary, inside `_genoset_findings`.
    kw_terms = bool(_terms(keyword)) and not genoset
    kw_snpedia = None
    if kw_terms:
        with closing(config.connect_ro("snpedia")) as sn:
            kw_snpedia = _snpedia_keyword_rsids(sn, keyword)

    # Keyword splits the result: snpedia findings whose own annotation matches, PLUS
    # pmid findings for cited papers whose abstract/title matches (both returned).
    retracted_excluded = 0
    if kw_terms:
        results = [f for f in carried if f.id in kw_snpedia]
        pmid_findings, retracted_excluded = _pmid_findings(
            carried, keyword, include_retracted)
        results += pmid_findings
    else:
        results = carried

    # Genosets: SNPedia boolean rules over multiple genotypes that fire as their own
    # type='genoset' findings. They span several variants, so they're included only
    # for whole-genome queries (no single-variant rsid/gene/chrom filter) — or, with
    # `genoset`, as the one rule the caller named (D47).
    if genoset or not (rsid or gene or chrom):
        results = results + _genoset_findings(min_mag, max_mag, repute, keyword, genoset)

    snp = [f for f in results if f.type == "snpedia"]
    _assign_clumps(snp, blocks)  # clumping is a SNPedia odds-ratio concept (pmid: n/a)
    if clump:
        results = _collapse_clumps(snp) + [f for f in results if f.type != "snpedia"]

    total = len(results)
    results.sort(key=_ORDER[order_by])
    returned = results[offset:offset + limit]  # stable page (id tiebreaker, above)
    # content (full wikitext) + cited pmids for the returned snpedia findings; pmid
    # findings already carry content (the abstract); genosets get the genoset page.
    _attach_content_and_pmids([f for f in returned if f.type == "snpedia"])
    _attach_genoset_content([f for f in returned if f.type == "genoset"])
    if population:  # ancestry-matched genotype frequency + rarity flag (snpedia only)
        _attach_population_freq([f for f in returned if f.type == "snpedia"], population)
    out = FindingsOut(total_matches=total, findings=returned, clumped=clump,
                      retracted_excluded=retracted_excluded,
                      next=_findings_next(returned, rsid, gene, chrom, keyword,
                                          population, genoset))
    # A bare rsID query is an exact by-id fetch (the by-id retrieval Finding.by_id_hint
    # names): the caller asked for that one variant's findings in full, so it's the
    # uncapped escape hatch — never trimmed by the response-size cap, even when a
    # single finding's wikitext overflows the budget. A `genoset` query is the same kind
    # of fetch over a genoset page, and D43's withheld pointer leads here, so the source
    # text it promises must arrive whole rather than shed (D47).
    if (rsid or genoset) and not _terms(keyword):
        out._cap_exempt = True
    return out


# ─── search_literature (local PubMed metadata; NOT the external PubMed API) ──
_LIT_ORDER = ("relevance", "year", "evidence")


@mcp.tool()
@tool_guard
async def search_literature(query: list[str] | str | None = None,
                            max_results: int = 10,
                            include_abstract: bool = True, pmid: str | None = None,
                            offset: int = 0,
                            include_retracted: bool = False,
                            order_by: str = "relevance") -> LiteratureOut | ErrorOut:
    """Use when you need the paper behind a claim: fetch a PMID a result cites, or
    search the local literature on a topic. Local only, about a second; the mirror is a
    subset of PubMed, so say so when it has nothing.
    `pmid` fetches one article from the whole mirror (the `genome://literature/{pmid}`
    record; exempt from the response cap). `query` searches title, abstract and MeSH
    terms but returns only papers whose full text is cached locally, so an empty result
    is weak evidence of absence; papers cited by the person's variants are better
    reached with `query_findings(keyword=...)`. An article carries title, journal, year,
    authors, PMID, DOI, abstract, a BM25 `score` (query only) and `evidence_tier` 1-4
    with a plain-words `evidence_label` for saying how strong it is; `has_fulltext`
    only means a PMCID exists.
    Parameters: `query`, default none, a string or a list (items OR'd, words within an
    item AND'd); `pmid`, default none, digits with or without a 'PMID:' prefix;
    `order_by` 'relevance' (default), 'year' or 'evidence'; `max_results` 10, clamped
    1-50, with `offset` 0, paging `query`; `include_abstract` true;
    `include_retracted` false, `retracted_excluded` counting those dropped.
    A lay `query` term that finds nothing should be retried with the clinical name.
    Failures: neither `query` nor `pmid` -> "provide query or pmid"; a `pmid` with no
    digits -> error with an example; an invalid `order_by` -> error listing the choices;
    a `query` matching nothing -> no articles plus a `suggestion`."""
    if pmid:
        p = _norm_pmid(pmid)
        if not p:
            raise GenoscopeError(f"invalid pmid {pmid!r}",
                                 suggestion="e.g. pmid='22499569'")
        return await asyncio.to_thread(_fetch_article, p, include_abstract)
    if not _terms(query):
        raise GenoscopeError("provide query or pmid")
    if order_by not in _LIT_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_LIT_ORDER)}")
    max_results = max(1, min(int(max_results), 50))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(_search_literature, query,
                                  max_results, offset, include_abstract,
                                  order_by, include_retracted)
    if out.total_matches == 0:
        out.suggestion = _reformulate_suggestion(query)
    return out


_ART_COLS = "pmid,title,abstract,journal,year,doi,pmcid"


def _art_cols(pm) -> str:
    """`_ART_COLS` plus `evidence_tier` when build_pubtypes.py has added it (so the
    field flows through), or the base list otherwise — keeps the SELECT valid on a
    pre-build DB."""
    return (_ART_COLS + ",evidence_tier"
            if _has_columns(pm, "articles", "evidence_tier") else _ART_COLS)


def _evidence_tier(pm, r):
    """`evidence_tier` from an `articles` row when build_pubtypes.py has populated
    the column, else None (graceful degradation — the row may predate the build)."""
    keys = r.keys() if hasattr(r, "keys") else ()
    return r["evidence_tier"] if "evidence_tier" in keys else None


def _article_from_row(pm, r, include_abstract, score=None,
                      evidence_tier=None) -> Article:
    """Build an Article from an `articles` row + its authors. `has_fulltext` reflects
    only whether a PMCID exists — NOT whether full text is actually cached (a PMCID
    can still be `no_pmcid`/`not_open_access` in the fulltext manifest). `score`
    (BM25 relevance) and `evidence_tier` ride along when the keyword search supplies
    them; null for an exact-PMID fetch or when the FTS index / tier column is
    absent."""
    authors = [f"{a['last_name']} {a['initials'] or ''}".strip()
               for a in pm.execute(
                   "SELECT last_name,initials FROM authors WHERE pmid=? "
                   "ORDER BY ord LIMIT 20", (r["pmid"],)) if a["last_name"]]
    return Article(
        pmid=r["pmid"], title=r["title"], journal=r["journal"],
        year=r["year"], authors=authors, doi=r["doi"], pmcid=r["pmcid"],
        has_fulltext=bool(r["pmcid"]),
        abstract=r["abstract"] if include_abstract else None,
        score=score, evidence_tier=evidence_tier,
        evidence_label=_tier_label(evidence_tier))


def _fetch_article(pmid, include_abstract) -> LiteratureOut:
    """Exact fetch of one article by PMID — the addressable counterpart to the
    keyword search. NotFound when the PMID isn't in the local mirror (a curated
    subset, not all of PubMed)."""
    with closing(config.connect_ro("pubmed")) as pm:
        r = pm.execute(f"SELECT {_art_cols(pm)} FROM articles WHERE pmid=?",
                       (pmid,)).fetchone()
        if not r:
            raise NotFound(f"PMID {pmid} not in the local PubMed mirror",
                           entity="article", suggestion="the mirror is a curated "
                           "subset; use search_literature(query=...) to find PMIDs")
        art = _article_from_row(pm, r, include_abstract,
                                evidence_tier=_evidence_tier(pm, r))
    out = LiteratureOut(query=f"pmid:{pmid}", total_matches=1, returned=1,
                        articles=[art])
    # Exact by-PMID fetch: the caller asked for this one record in full, so it's
    # the uncapped escape hatch — never trimmed by the response-size cap.
    out._cap_exempt = True
    return out


def _search_literature(query, max_results, offset, include_abstract,
                       order_by="relevance",
                       include_retracted=False) -> LiteratureOut:
    with closing(config.connect_ro("pubmed")) as pm:
        # Restrict to papers whose full text is actually CACHED (manifest
        # status='downloaded'). Without a reachable manifest, no paper qualifies as
        # full-text, so the search returns nothing rather than silently widening.
        man = config.manifest_db_path()
        if man and os.path.exists(man):
            pm.execute("ATTACH ? AS man", (man,))
            ft = (" AND a.pmid IN (SELECT pmid FROM man.fulltext "
                  "WHERE status='downloaded')")
        else:
            ft = " AND 0"
        # Default hard filter on retractions (evidence-tier.spec.md §3): drop
        # retracted=1, surface the count, never silently. Degrades to no filter when
        # build_pubtypes.py hasn't added the column. Qualified as `a.retracted` so it
        # composes with both the FTS join and the LIKE scan (both alias articles AS a).
        has_ret = _has_columns(pm, "articles", "retracted")
        ret = (" AND COALESCE(a.retracted,0)=0"
               if has_ret and not include_retracted else "")
        if _has_table(pm, "articles_fts"):
            out = _search_literature_fts(pm, query, max_results, offset,
                                         include_abstract, order_by, ft, ret,
                                         has_ret, include_retracted)
            if out is not None:
                out.next = _literature_next(out, query, include_abstract)
                return out
        # Fallback: no FTS index -> the original LIKE scan, newest-first. No
        # relevance/evidence signal is available, so those modes degrade to this
        # ordering rather than claim a ranking they can't produce. Terms OR'd,
        # substring per item; MeSH is not matched here (it needs mesh_fts).
        terms = _terms(query)
        like_clause, like_params = _like_or(terms, "a.title", "a.abstract")
        # `ft`/`ret` reference `a.*`; the LIKE scan aliases articles AS a too.
        base = f"FROM articles a WHERE {like_clause}{ft}"
        total = pm.execute(f"SELECT count(*) {base}{ret}", like_params).fetchone()[0]
        retracted_excluded = 0
        if has_ret and not include_retracted:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {base} AND a.retracted=1", like_params).fetchone()[0]
        # `pmid` as a tiebreaker makes the year-desc order TOTAL -> stable paging.
        rows = pm.execute(
            f"SELECT {_art_cols(pm)} {base}{ret} "
            "ORDER BY a.year DESC NULLS LAST, a.pmid LIMIT ? OFFSET ?",
            [*like_params, max_results, offset]).fetchall()
        arts = [_article_from_row(pm, r, include_abstract,
                                  evidence_tier=_evidence_tier(pm, r)) for r in rows]
    out = LiteratureOut(query=_qdisplay(query), total_matches=total,
                        returned=len(arts), articles=arts,
                        retracted_excluded=retracted_excluded)
    out.next = _literature_next(out, query, include_abstract)
    return out


def _search_literature_fts(pm, query, max_results, offset, include_abstract,
                           order_by, ft, ret, has_ret, include_retracted):
    """FTS5/BM25 keyword search over `articles_fts`, widened by MeSH-tag recall
    (mesh-enrichment spec). A paper matches when its title/abstract match the query
    (scored by bm25, title ×10 > abstract ×1) OR — when `mesh_fts` is built — when a
    MeSH descriptor matches the same keyword (curated-vocabulary recall, no extra
    parameter). The bm25 score rides a LEFT JOIN so text hits keep their score and
    rank first; MeSH-only hits have score=null and sort after (by year). Joins back
    to `articles` for the surfaced columns + the full-text restriction (`ft`) + the
    retraction filter (`ret`). Consumes `articles.evidence_tier` defensively (sibling
    evidence-tier spec): surfaced always, the primary sort only for
    order_by="evidence", degrading to relevance when the column is absent. Drops
    retracted papers by default and surfaces the count (`retracted_excluded`).
    Returns None on a malformed MATCH so the caller falls back to LIKE (no FTS5
    syntax error escapes)."""
    match = _fts_query(query)
    if match is None:
        return LiteratureOut(query=_qdisplay(query), total_matches=0, returned=0,
                             articles=[])
    mesh_on = _has_table(pm, "mesh_fts")
    has_tier = _has_columns(pm, "articles", "evidence_tier")
    tier_sel = "a.evidence_tier AS evidence_tier" if has_tier else "NULL AS evidence_tier"
    # Candidate = text hit (LEFT JOIN matched -> t.rowid not null) OR MeSH hit.
    cand = "t.rowid IS NOT NULL"
    mesh_p = []
    if mesh_on:
        cand += " OR a.pmid IN (SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?)"
        mesh_p = [match]
    # `t.score IS NULL` == MeSH-only hit -> always ranked after scored text hits.
    if order_by == "year":
        order = "a.year DESC NULLS LAST, (t.score IS NULL), t.score, a.pmid"
    elif order_by == "evidence" and has_tier:
        order = ("a.evidence_tier DESC NULLS LAST, (t.score IS NULL), t.score, "
                 "a.year DESC NULLS LAST, a.pmid")
    else:  # relevance (default), or evidence degraded to relevance (no tier column)
        order = "(t.score IS NULL), t.score, a.year DESC NULLS LAST, a.pmid"
    cnt_join = ("LEFT JOIN (SELECT rowid FROM articles_fts WHERE articles_fts MATCH ?) "
                "t ON t.rowid = a.rowid")
    sel_join = ("LEFT JOIN (SELECT rowid, bm25(articles_fts, ?, ?) AS score "
                "FROM articles_fts WHERE articles_fts MATCH ?) t ON t.rowid = a.rowid")
    try:
        cbase = f"FROM articles a {cnt_join} WHERE ({cand}){ft}"
        total = pm.execute(f"SELECT count(*) {cbase}{ret}",
                           [match, *mesh_p]).fetchone()[0]
        retracted_excluded = 0
        if has_ret and not include_retracted:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {cbase} AND a.retracted=1",
                [match, *mesh_p]).fetchone()[0]
        rows = pm.execute(
            f"SELECT {', '.join('a.' + c for c in _ART_COLS.split(','))}, "
            f"t.score AS score, {tier_sel} FROM articles a {sel_join} "
            f"WHERE ({cand}){ft}{ret} ORDER BY {order} LIMIT ? OFFSET ?",
            [BM25_TITLE_W, BM25_ABSTRACT_W, match, *mesh_p,
             max_results, offset]).fetchall()
    except sqlite3.OperationalError:
        return None  # malformed MATCH -> caller's LIKE fallback (no syntax error out)
    arts = [_article_from_row(pm, r, include_abstract, score=r["score"],
                              evidence_tier=r["evidence_tier"]) for r in rows]
    return LiteratureOut(query=_qdisplay(query), total_matches=total,
                         returned=len(arts), articles=arts,
                         retracted_excluded=retracted_excluded)


# ─── polygenic_scores ([[prs-scoring]]) ──────────────────────────────────────
# Ordering keys end in score_id so each is total/stable -> offset pagination is safe.
_PRS_ORDER = {
    # interpretable block first (has a percentile), most-elevated risk first; then the
    # percentile=null scores by coverage desc; score_id the final tiebreaker.
    "percentile_then_coverage": lambda f: (
        f.percentile is None, -(f.percentile or 0.0), -(f.coverage or 0.0), f.score_id),
    "coverage_desc": lambda f: (-(f.coverage or 0.0), f.score_id),
    "trait": lambda f: ((f.trait_efo or ""), f.score_id),
}
_PRS_LOW_COVERAGE = 0.95  # clears min_coverage but still incomplete -> low_coverage caveat
# A score whose in-panel sites are >= this fraction effect==ref is reference-allele-
# dominated, so on a genome WITHOUT a callable-regions track its uncalled sites are
# assumed hom-ref (dosage 2 where effect==ref) and an extreme percentile may be a
# coverage artifact, not real signal -> "homref_sensitive" caveat. (Empirically extreme
# scores averaged ~0.33 effect==ref vs ~0.14 mid; see prs-percentile-calibration.)
_PRS_HOMREF_FRAC = 0.3


def _effect_dosage(alleles, effect, other):
    """Copies (0/1/2) of `effect` in the user's called `alleles`, strand-aware. Returns
    (dosage, palindromic); dosage is None when the call is incompatible with this SNP
    (caller mean-imputes). Palindromic A/T,C/G SNPs can't be strand-resolved by
    complement, so they're scored on the reported strand and flagged — not silently
    mis-dosed. This is a directional per-allele COUNT, distinct from `_alleles_match`'s
    unordered-pair equality."""
    e, o = (effect or "").upper(), (other or "").upper()
    palindromic = e in _COMP and o in _COMP and _COMP[e] == o
    ua = [x.upper() for x in alleles]
    if all(x in (e, o) for x in ua):
        return ua.count(e), palindromic
    ce, co = _COMP.get(e), _COMP.get(o)
    if ce and co and not palindromic and all(x in (ce, co) for x in ua):
        return ua.count(ce), palindromic            # opposite strand
    return None, palindromic


def _prs_percentile(raw, lattice) -> float:
    """Percentile (0..100) of `raw` against a sorted `lattice` of reference raw scores."""
    n = len(lattice)
    if n == 0:
        return 0.0
    return round(100.0 * bisect.bisect_right(lattice, raw) / n, 1)


def _prs_candidates(prs, topics, score_id, trait):
    """The prs_scores rows under the filters (topic membership / score_id / trait)."""
    where, params = [], []
    if score_id:
        where.append("s.score_id=?"); params.append(score_id)
    if trait:
        # Match either an exact ontology-id token in trait_efo OR the human-readable
        # trait_reported label (case-insensitive substring). Clients rarely know the
        # catalog's exact id — and it isn't always EFO (height is OBA_VT0001253) — so a
        # plain word like "height" must still find "Height" scores.
        where.append("((',' || s.trait_efo || ',') LIKE ? "
                     "OR lower(s.trait_reported) LIKE '%' || lower(?) || '%')")
        params.append(f"%,{trait},%"); params.append(trait)
    sql = "SELECT s.* FROM prs_scores s"
    if topics:
        ph = ",".join("?" * len(topics))
        sql += (" JOIN (SELECT DISTINCT score_id FROM prs_score_topics "
                f"WHERE topic IN ({ph})) t ON t.score_id=s.score_id")
        params = list(topics) + params
    if where:
        sql += " WHERE " + " AND ".join(where)
    return prs.execute(sql, params).fetchall()


def _by_score(prs, sids, sql_tmpl):
    """Run `sql_tmpl` (a single {ph} placeholder for an IN list) over sids in chunks."""
    for i in range(0, len(sids), 900):
        chunk = sids[i:i + 900]
        ph = ",".join("?" * len(chunk))
        yield from prs.execute(sql_tmpl.format(ph=ph), chunk)


_PERF_MISSING_NOTE = ("PGS Catalog performance data not built (run "
                      "build_prs_performance.py); validation omitted and grades do not "
                      "account for it")
_PERF_UNREADABLE_NOTE = ("PGS Catalog performance data is unreadable (rebuild with "
                         "build_prs_performance.py); validation omitted and grades do not "
                         "account for it")


def _pop_known(population) -> str | None:
    """The person's superpopulation for validation purposes: `population` stripped and
    upper-cased when it is one of the five codes, else None (unknown). Used only by the
    validation logic; reference-panel selection still compares `population` as given."""
    p = (population or "").strip().upper()
    return p if p in _SUPERPOPS else None


def _headline_row(rows, pop_known):
    """D5: the evaluation matching the person's superpopulation, then one by a different
    publication, then the largest sample (NULL last), then the smallest ppm_id."""
    def key(r):
        n = r["n_individuals"]
        return (0 if pop_known and r["superpop"] == pop_known else 1,
                0 if r["external"] else 1, -(n if n is not None else -1), r["ppm_id"])
    return min(rows, key=key)


def _validation_of(rows, pop_known) -> PrsValidation:
    n_ext = sum(1 for r in rows if r["external"])
    anc = sorted({(r["superpop"] or (r["ancestry"] or "").strip() or "not reported")
                  for r in rows})
    matches = None if pop_known is None else any(r["superpop"] == pop_known for r in rows)
    a = ", ".join(anc)
    if not rows:
        note = "no published evaluation in the PGS Catalog"
    elif matches is False:
        note = f"evaluated only in {a} samples; none in {pop_known}"
    else:
        note = f"{len(rows)} evaluations ({n_ext} by another publication) in {a}"
    head = None
    if rows:
        h = _headline_row(rows, pop_known)
        head = PrsHeadline(metric=h["metric"], estimate=h["estimate"],
                           ci_lower=h["ci_lower"], ci_upper=h["ci_upper"],
                           n=h["n_individuals"], ancestry=h["ancestry"],
                           external=bool(h["external"]), pmid=h["pmid"])
    return PrsValidation(evaluations=len(rows), external_evaluations=n_ext,
                         ancestries=anc, matches_population=matches, headline=head,
                         note=note)


def _prs_validation(score_ids, pop_known):
    """-> ({score_id: PrsValidation}, missing_note | None). Reads only the small
    prs_performance file (never prs_models). Presence is checked on every call, whatever
    the id list. NEVER raises: genome_summary reads NotFound(entity != 'prs') as "not
    precomputed", so a leaked NotFound here would produce a false note there."""
    try:
        with closing(config.connect_ro("prs_performance")) as pf:
            if not _has_table(pf, "prs_performance"):
                return {}, _PERF_MISSING_NOTE
            by: dict[str, list] = {sid: [] for sid in score_ids}
            ids = list(by)
            for i in range(0, len(ids), 900):
                chunk = ids[i:i + 900]
                ph = ",".join("?" * len(chunk))
                for r in pf.execute(
                        "SELECT ppm_id,score_id,pmid,external,ancestry,superpop,"
                        "n_individuals,metric,estimate,ci_lower,ci_upper "
                        f"FROM prs_performance WHERE score_id IN ({ph})", chunk):
                    by[r["score_id"]].append(r)
            return {sid: _validation_of(rows, pop_known) for sid, rows in by.items()}, None
    except (GenoscopeError, sqlite3.Error, OSError):
        return {}, _PERF_MISSING_NOTE
    except (TypeError, ValueError, KeyError, AttributeError):
        return {}, _PERF_UNREADABLE_NOTE   # file present but its values are malformed


def _build_callable_lookup(conn):
    """Build an in-memory `(norm_chrom, pos) -> bool` lookup from the genome's optional
    `callable_regions` track (see `_callable_status`), for `_score_models`. Returns None
    when the table is absent (callers then keep the assume-hom-ref default). Only
    `status='callable'` intervals count as "sequenced"; low/no-coverage intervals and
    gaps are treated as no-data, so the caller mean-imputes there instead of asserting
    hom-ref. Intervals are 1-based inclusive and (per the builder's PK) non-overlapping,
    so a sorted-starts bisect resolves a position in O(log n)."""
    if not _has_table(conn, "callable_regions"):
        return None
    starts, ends = {}, {}
    for chrom, start, end in conn.execute(
            "SELECT chrom,start,end FROM callable_regions WHERE status='callable' "
            "ORDER BY chrom,start"):
        nc = _norm_chrom(chrom)
        starts.setdefault(nc, []).append(int(start))
        ends.setdefault(nc, []).append(int(end))

    def callable_at(nc, pos):
        s = starts.get(nc)
        if not s:
            return False
        i = bisect.bisect_right(s, pos) - 1   # rightmost interval with start <= pos
        return i >= 0 and pos <= ends[nc][i]
    return callable_at


def _score_models(model_rows, by_pos, wtype, callable_at=None):
    """Sum the per-variant effect dosages for one score against the genome's calls in
    `by_pos` ({(_norm_chrom(chrom), pos): [variant rows]}). Returns
    (raw, used, mapped, palindromic, effect_eq_ref_frac). THE single source of truth for
    PRS raw scoring —
    shared by the polygenic_scores query path and build_prs_precomputed, so the
    precomputed table can never drift from what a live query would compute.

    `callable_at(norm_chrom, pos) -> bool` (from `_build_callable_lookup`, optional)
    distinguishes genuine hom-ref from no-coverage at uncalled in-panel sites. Without
    it, every uncalled in-panel site is scored hom-ref (the only option for a coverage-
    less variant-only genome). With it, hom-ref is asserted ONLY where the genome was
    actually sequenced; no-coverage sites fall through to mean-imputation — matching how
    the panel mean-imputes a sample's missing genotype, so no-coverage sites don't pin
    effect==ref scores to the distribution extremes."""
    raw = 0.0
    used = 0
    palindromic = False
    n_panel = 0       # in-panel sites (ref_allele set) + how many have effect==ref. A high
    n_effeqref = 0    # fraction means the (coverage-blind) hom-ref assumption drives the
    for m in model_rows:  # score, so its percentile is fragile when there's no callable track
        w = m["weight"]
        if wtype in ("OR", "HR"):  # raw ratio -> log space; log(OR)/log(HR) weights
            # are already additive and fall through to be summed directly
            try:
                w = math.log(w)
            except (ValueError, TypeError):
                continue
        if m["ref_allele"]:
            n_panel += 1
            n_effeqref += (m["effect_allele"] or "").upper() == (m["ref_allele"]).upper()
        nc, pos = _norm_chrom(m["chrom"]), int(m["pos"])
        dosage = None
        for v in by_pos.get((nc, pos), []):
            al = _gt_alleles(v["gt"], v["ref"], v["alt"])
            if al and len(al) == 2:
                d, pal = _effect_dosage(al, m["effect_allele"], m["other_allele"])
                if d is not None:
                    dosage, palindromic = d, palindromic or pal
                    break
        if dosage is None and m["ref_allele"] and (
                callable_at is None or callable_at(nc, pos)):
            # Uncalled site that IS in the reference panel -> homozygous reference (a
            # variant-only store omits hom-ref sites; the panel carries 0|0 rows, so this
            # matches its observation model). Gated on `callable_at` so a no-coverage site
            # is treated as no-data (mean-imputed below), not silently asserted hom-ref.
            d, pal = _effect_dosage(
                (m["ref_allele"], m["ref_allele"]),
                m["effect_allele"], m["other_allele"])
            if d is not None:
                dosage, palindromic = d, palindromic or pal
        if dosage is not None:
            used += 1
        else:  # mean-impute, never silently 0 (coverage still reports it)
            dosage = 2.0 * (m["effect_allele_freq"] or 0.0)
        raw += w * dosage
    return raw, used, len(model_rows), palindromic, (n_effeqref / n_panel if n_panel else 0.0)


def _polygenic_scores(topics, score_id, trait, min_coverage, population,
                      order_by, limit, offset, best_per_trait=False) -> PrsOut:
    pop_known = _pop_known(population)
    with closing(config.connect_ro("prs")) as prs:
        valid = {r["topic"] for r in prs.execute(
            "SELECT DISTINCT topic FROM prs_score_topics")}
        if topics:
            bad = [t for t in topics if t not in valid]
            if bad:
                raise GenoscopeError(
                    f"unknown topic(s): {bad}", entity="topics",
                    suggestion=("read the genome://prs/topics resource and pass only "
                                f"its values; valid topics: {sorted(valid)}"))
        scores = _prs_candidates(prs, topics, score_id, trait)
        if not scores:
            _, note = _prs_validation([], pop_known)
            return PrsOut(total_matches=0, factors=[], notes=[note] if note else [])
        sids = [r["score_id"] for r in scores]
        topic_map: dict[str, list[str]] = {}
        for r in _by_score(prs, sids, "SELECT score_id,topic FROM prs_score_topics "
                                       "WHERE score_id IN ({ph})"):
            topic_map.setdefault(r["score_id"], []).append(r["topic"])
        dists: dict[str, dict] = {}
        for r in _by_score(prs, sids,
                           "SELECT score_id,reference_population,stats_json,n "
                           "FROM prs_distributions WHERE score_id IN ({ph})"):
            try:
                lat = json.loads(r["stats_json"])
            except (TypeError, json.JSONDecodeError):
                lat = []
            dists.setdefault(r["score_id"], {})[r["reference_population"]] = (lat, r["n"])

    # Raw scores are precomputed per-genome by build_prs_precomputed (stamped with this
    # catalog's signature), so the query is a keyed lookup — never the multi-million-row
    # prs_models scan + genome position-join that used to hang. A score with no fresh
    # precompute is skipped (graceful degradation); but if NONE of the matched scores are
    # precomputed, the precompute is stale/absent for this catalog — that's an operator
    # error, not "no matches", so we raise instead of silently returning empty.
    sig = config.catalog_sig(config.prs_db_path())
    pre: dict = {}
    with closing(config.connect_ro("genome")) as gn:
        # A callable-regions track means no-coverage sites were mean-imputed (not assumed
        # hom-ref) at precompute, so percentiles are calibrated. Without it, reference-
        # allele-dominated scores (high precomputed ref_frac) can be skewed toward the
        # extremes by the hom-ref assumption -> flag with a "homref_sensitive" caveat.
        has_callable = _has_table(gn, "callable_regions")
        cols = ("score_id,raw_score,variants_used,variants_mapped,palindromic"
                + (",ref_frac" if _has_columns(gn, "prs_precomputed", "ref_frac") else ""))
        try:
            for r in gn.execute(
                    f"SELECT {cols} FROM prs_precomputed WHERE catalog_sig=?", (sig,)):
                pre[r["score_id"]] = r
        except sqlite3.OperationalError:
            pass  # no prs_precomputed table yet -> every score is an all-miss below
    has_ref_frac = "ref_frac" in cols
    if not any(sid in pre for sid in sids):
        raise GenoscopeError(
            "matched PRS scores are not precomputed for the current catalog",
            entity="prs_precomputed",
            suggestion=("run build_prs_precomputed.py for this genome against the served "
                        "prs.db (precompute is stale or missing)"))

    factors = []
    for s in scores:
        sid = s["score_id"]
        p = pre.get(sid)
        if p is None:
            continue  # not precomputed for this catalog signature -> skip
        raw = p["raw_score"]
        used, mapped = p["variants_used"], p["variants_mapped"]
        palindromic = bool(p["palindromic"])
        total = s["variants_number"] or mapped or 1
        coverage = used / total if total else 0.0
        if coverage < min_coverage:
            continue  # too sparse for even an imputed score to be trustworthy
        pct = ref_pop = ancestry_flag = None
        caveats: list[str] = []
        sd = dists.get(sid, {})
        if sd:
            if population and population in sd:
                ref_pop = population
            else:
                ref_pop = max(sd, key=lambda q: sd[q][1] or 0)  # most-populated panel
                if population:
                    ancestry_flag = "reference_population_mismatch"
            pct = _prs_percentile(raw, sd[ref_pop][0])
        else:
            caveats.append("no_reference_distribution")
        if coverage < _PRS_LOW_COVERAGE:
            caveats.append("low_coverage")
        if palindromic:
            caveats.append("palindromic")
        # No coverage track + reference-allele-dominated + an extreme percentile: the
        # extreme is likely a hom-ref-assumption artifact (uncalled sites scored dosage 2
        # where effect==ref), not real signal. Flag it; a callable track removes the bias.
        if (not has_callable and has_ref_frac and pct is not None
                and (pct >= 99 or pct <= 1) and (p["ref_frac"] or 0) >= _PRS_HOMREF_FRAC):
            caveats.append("homref_sensitive")
        factors.append(RiskFactor(
            score_id=sid, trait_reported=s["trait_reported"], trait_efo=s["trait_efo"],
            topics=sorted(topic_map.get(sid, [])), weight_type=s["weight_type"],
            raw_score=round(raw, 6), variants_used=used, variants_mapped=mapped,
            variants_total=total, coverage=round(coverage, 4), percentile=pct,
            reference_population=ref_pop, ancestry_flag=ancestry_flag, caveats=caveats))

    # PGS Catalog evaluations (separate small file; absent -> validation null, grades as
    # before, one note). Looked up for every surviving factor because the new caveats feed
    # the grade, which the per-trait collapse below ranks by.
    vals, perf_note = _prs_validation([f.score_id for f in factors], pop_known)
    for f in factors:
        v = vals.get(f.score_id)
        if v is None:
            continue
        f.validation = v
        if v.evaluations == 0:
            f.caveats.append("no_published_evaluation")
        elif v.matches_population is False:
            f.caveats.append("not_evaluated_in_population")
    notes = [perf_note] if perf_note else []
    if best_per_trait:
        kept = _collapse_best_per_trait(factors, _prs_grade)
        for f, k in kept:
            f.other_scores_for_trait = k
        factors = [f for f, _ in kept]
        if any(k > 0 for _, k in kept):
            notes.append("results collapsed to one score per trait (the best-graded, then "
                         "highest coverage); call without best_per_trait for every score "
                         "of a trait (see other_scores_for_trait)")
    factors.sort(key=_PRS_ORDER[order_by])
    return PrsOut(total_matches=len(factors), factors=factors[offset:offset + limit],
                  notes=notes)


@mcp.tool()
@tool_guard
async def polygenic_scores(topics: list[str] | str | None = None,
                           score_id: str | None = None, trait: str | None = None,
                           min_coverage: float = 0.9, population: str | None = None,
                           order_by: str = "percentile_then_coverage",
                           limit: int = 25, offset: int = 0,
                           best_per_trait: bool = False) -> PrsOut | ErrorOut:
    """Use when the person asks about the polygenic score for a specific trait or
    condition, or a topic's scores. For "where do I stand out" across all traits use
    `discover(lens='polygenic_extremes')` (tails and `base_rate`). Under a second.
    Returns one `RiskFactor` per published PGS Catalog score: `raw_score` (weight x
    effect-allele count, OR/HR in log space), `coverage` (used / total variants, the
    reliability), a `percentile` in a 1000 Genomes `reference_population` when one
    exists, `topics`, `caveats` (low_coverage, no_reference_distribution, palindromic,
    homref_sensitive, no_published_evaluation, not_evaluated_in_population),
    `validation` (PGS Catalog evaluation count and ancestries) and `next`.
    Parameters, default none unless said: `topics` (a string or list; values from
    `genome://prs/topics` or `list_vocabulary`), `score_id`, `trait` (an EFO id like
    EFO_0001645, or a label word like 'height'), `population` (EUR/EAS/AFR/SAS/AMR,
    from `infer_ancestry`; picks the reference panel), `min_coverage` 0.9 (drops
    sparser scores), `order_by` 'percentile_then_coverage' (default), 'coverage_desc'
    or 'trait', `limit` 25 (clamped 1-100) with `offset` 0, `best_per_trait` false
    (true keeps the best-graded score per trait).
    Failures: an unknown topic -> rejected with the valid list; an invalid `order_by`
    -> error listing the choices; a `population` no stored panel has is not rejected:
    the most populated panel is used and `ancestry_flag` marks it. A percentile is a
    rank, not a diagnosis."""
    if order_by not in _PRS_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_PRS_ORDER)}")
    if isinstance(topics, str):
        topics = [topics]
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    return await asyncio.to_thread(
        _polygenic_scores_hooked, topics, score_id, trait, float(min_coverage), population,
        order_by, limit, offset, bool(best_per_trait))


# ─── genome_summary (summary-hooks spec) ─────────────────────────────────────
# Opening overview of the genome, `next` follow-up hints on the older tools, and the
# plain-text converter for SNPedia page content. Everything here is deterministic code;
# it may CALL discover's pure helpers (_rarity_phrase, _TIER_LABEL, _direction,
# _SUPERPOPS) but never edits the discover section below.

def _tier_label(tier) -> str | None:
    """Plain-words label of an evidence tier (1..4), else None (no fabricated label)."""
    return _TIER_LABEL.get(tier) if isinstance(tier, int) else None


def _hint(label, fn):
    """Run a `next` prerequisite check. Never raises (D9): the hint is optional and the
    tool's own data was already read. A GenoscopeError means the source is simply absent
    (silent); anything else (e.g. 'database is locked') is logged and the hint omitted."""
    try:
        return fn()
    except GenoscopeError:
        return None
    except Exception:  # noqa: BLE001 — optional hint must never fail the tool
        _log.warning("next hint %r suppressed", label, exc_info=True)
        return None


def _has_genotype_attrs(rsid=None) -> bool:
    """snpedia.db has `genotype_attrs` (and, given `rsid`, a row for it)."""
    def check():
        with closing(config.connect_ro("snpedia")) as sn:
            if not _has_table(sn, "genotype_attrs"):
                return False
            if rsid is None:
                return True
            return sn.execute("SELECT 1 FROM genotype_attrs WHERE rsid=? LIMIT 1",
                              (rsid,)).fetchone() is not None
    return bool(_hint("genotype_attrs", check))


def _has_pop_freq() -> bool:
    def check():
        with closing(config.connect_ro("snpedia")) as sn:
            return _has_table(sn, "pop_freq")
    return bool(_hint("pop_freq", check))


def _has_precomputed_prs() -> bool:
    """prs.db present AND prs_precomputed rows in the genome for the served catalog.
    prs.db first: catalog_sig does a bare os.stat and would raise on an absent file."""
    def check():
        with closing(config.connect_ro("prs")):
            pass
        with closing(config.connect_ro("genome")) as gn:
            if not _has_table(gn, "prs_precomputed"):
                return False
            return gn.execute(
                "SELECT 1 FROM prs_precomputed WHERE catalog_sig=? LIMIT 1",
                (config.catalog_sig(config.prs_db_path()),)).fetchone() is not None
    return bool(_hint("prs_precomputed", check))


def _pmids_in_corpus(pmids) -> set:
    """The subset of `pmids` present in the pubmed `articles` table (chunked by 900).
    Empty when there is no corpus or the check fails."""
    def check():
        want = sorted({str(p) for p in pmids})
        found = set()
        with closing(config.connect_ro("pubmed")) as pm:
            if not _has_table(pm, "articles"):
                return found
            for i in range(0, len(want), 900):
                ch = want[i:i + 900]
                ph = ",".join("?" * len(ch))
                found |= {str(r[0]) for r in pm.execute(
                    f"SELECT pmid FROM articles WHERE pmid IN ({ph})", ch)}
        return found
    return _hint("articles", check) or set()


# ── `next` builders (each takes the finished result and the call arguments) ──
def _variant_next(rsid) -> list[str]:
    rsid = _norm_rsid(rsid)
    if rsid and _has_genotype_attrs(rsid):
        return [f"query_findings(rsid={rsid!r})"]
    return []


def _findings_next(returned, rsid, gene, chrom, keyword, population,
                   genoset=None) -> list[str]:
    """First-item-only rules, so the strings are stable when the response cap sheds
    trailing findings. An empty page gives []."""
    if not returned:
        return []
    first, nxt = returned[0], []
    if not population and first.type == "snpedia" and _has_pop_freq():
        nxt.append("infer_ancestry()")
    if first.pmids:
        present = _pmids_in_corpus(first.pmids)
        p = next((str(p) for p in first.pmids if str(p) in present), None)
        if p:
            nxt.append(f"search_literature(pmid={p!r})")
    # `discover()` is offered to a whole-genome query only, and a `genoset` query is as
    # narrow as a by-rsID one (D47).
    if (not (rsid or gene or chrom or genoset or _terms(keyword))
            and _has_genotype_attrs()):
        nxt.append("discover()")
    return nxt[:3]


def _literature_next(out, query, include_abstract) -> list[str]:
    if not out.articles:
        return []
    nxt = []
    if not include_abstract:
        nxt.append(f"search_literature(pmid={out.articles[0].pmid!r})")
    if _has_genotype_attrs():
        nxt.append(f"query_findings(keyword={query!r})")
    return nxt


def _infer_ancestry_hooked() -> AncestryOut:
    out = _infer_ancestry()
    pop = out.superpopulation
    if pop:
        has_gt = _has_genotype_attrs()
        if has_gt:
            out.next.append(f"query_findings(population={pop!r})")
            # the ancestry hooks exist to show RARITY, which the new default lens no
            # longer foregrounds, so they name the lens that does (claim-evidence §11)
            out.next.append(f"discover(lens='surprising', population={pop!r})")
        if _has_precomputed_prs():
            out.next.append(f"polygenic_scores(population={pop!r})")
    return out


def _polygenic_scores_hooked(topics, score_id, trait, min_coverage, population,
                             order_by, limit, offset, best_per_trait=False) -> PrsOut:
    out = _polygenic_scores(topics, score_id, trait, min_coverage, population,
                            order_by, limit, offset, best_per_trait)
    if out.factors:
        if not population and _has_pop_freq():
            out.next.append("infer_ancestry()")
        pop = (population or "").strip().upper()
        out.next.append("discover(lens='polygenic_extremes', population=%r)" % pop
                        if pop in _SUPERPOPS else "discover(lens='polygenic_extremes')")
    return out


# ── plain-text converter for SNPedia / genoset page content (spec 2.2) ──────
_SENT_OPEN, _SENT_CLOSE = "", ""      # opaque-text placeholders
_CLNSIG_WORDS = {"0": "uncertain significance", "1": "not provided", "2": "benign",
                 "3": "likely benign", "4": "likely pathogenic", "5": "pathogenic",
                 "6": "drug response", "7": "histocompatibility", "255": "other"}
_LINK_DROP = ("file:", "image:", "category:")
_EXT_LINK = re.compile(r"\[(https?://[^\s\]]+)(?:\s+([^\]]*))?\]")


def _match_close(text, i, opener, closer):
    """Index just past the closer matching the opener at text[i], depth-counted; None
    when unbalanced (the caller then treats the opener as literal text)."""
    depth, j, n = 0, i, len(text)
    while j < n:
        if text.startswith(opener, j):
            depth += 1; j += len(opener)
        elif text.startswith(closer, j):
            depth -= 1; j += len(closer)
            if depth == 0:
                return j
        else:
            j += 1
    return None


def _replace_templates(text, fn) -> str:
    """Replace each balanced `{{...}}` by fn(body); an unbalanced `{{` stays literal."""
    out, i, n = [], 0, len(text)
    while i < n:
        if text.startswith("{{", i):
            end = _match_close(text, i, "{{", "}}")
            if end is not None:
                out.append(fn(text[i + 2:end - 2]))
                i = end
                continue
            out.append("{{"); i += 2
            continue
        out.append(text[i]); i += 1
    return "".join(out)


def _links(text) -> str:
    """Rule 4: `[[target|label]]` -> label, `[[target]]` -> target, File/Image/Category
    links dropped, external links to their label (or URL). Unbalanced `[[` stays literal."""
    out, i, n = [], 0, len(text)
    while i < n:
        if text.startswith("[[", i):
            end = _match_close(text, i, "[[", "]]")
            if end is None:
                out.append("[["); i += 2
                continue
            inner = text[i + 2:end - 2]
            if not inner.strip().lower().startswith(_LINK_DROP):
                target, _, label = inner.partition("|")
                out.append(_links(label.strip() or target.strip()))
            i = end
            continue
        out.append(text[i]); i += 1
    return _EXT_LINK.sub(lambda m: (m.group(2) or m.group(1)).strip(), "".join(out))


def _split_template(body) -> list[str]:
    """Split a template body on top-level `|` (nesting-aware for `{{ }}` and `[[ ]]`)."""
    parts, cur, depth, i, n = [], [], 0, 0, len(body)
    while i < n:
        two = body[i:i + 2]
        if two in ("{{", "[["):
            depth += 1; cur.append(two); i += 2
        elif two in ("}}", "]]"):
            depth = max(0, depth - 1); cur.append(two); i += 2
        elif body[i] == "|" and depth == 0:
            parts.append("".join(cur)); cur = []; i += 1
        else:
            cur.append(body[i]); i += 1
    parts.append("".join(cur))
    return parts


def _clean_arg(value) -> str:
    """A template argument value as plain text: nested templates dropped, links per
    rule 4, quote marks removed, whitespace collapsed. 'None' counts as empty."""
    v = _links(_replace_templates(value, lambda _b: ""))
    v = re.sub(r"'''|''", "", v)
    v = " ".join(v.split())
    return "" if v.lower() == "none" else v


def _parse_args(parts, continuation=False):
    """(named, positional) from split args. Named keys lower-cased and trimmed, split at
    the first `=` (only when the key part holds no markup). With `continuation`
    (ClinVar), a positional argument after a named one is re-joined to it with `|`."""
    named, pos, last = {}, [], None
    for p in parts:
        k, eq, v = p.partition("=")
        if eq and "{{" not in k and "[[" not in k and k.strip():
            last = " ".join(k.lower().split())
            named.setdefault(last, v)
        elif continuation and last is not None:
            named[last] += "|" + p
        elif not continuation:
            pos.append(p)
    return ({k: _clean_arg(v) for k, v in named.items()},
            [_clean_arg(p) for p in pos])


def _digits(v) -> str:
    m = re.search(r"\d+", v or "")
    return m.group(0) if m else ""


def _seg_line(head, segs, n, no_n_head) -> str:
    """`<head> (PMID n): s1; s2` / `<head> (PMID n)` / `<no_n_head>: s1; s2`; '' if empty."""
    segs = [s for s in segs if s]
    if n:
        return f"{head} (PMID {n})" + (": " + "; ".join(segs) if segs else "")
    return f"{no_n_head}: " + "; ".join(segs) if segs else ""


def _vals(raw) -> list[str]:
    """`|`-joined ClinVar value parts: empty and not_provided dropped, deduplicated."""
    out = []
    for p in (raw or "").split("|"):
        p = p.strip()
        if p and p.lower().replace("_", " ") != "not provided" and p not in out:
            out.append(p)
    return out


def _clinvar_line(a) -> str:
    sig = "/".join(_CLNSIG_WORDS.get(p.strip(), p.strip())
                   for p in a.get("clnsig", "").split("|") if p.strip())
    cond = ", ".join(_vals(a.get("clndbn") or a.get("disease")))
    rev = ", ".join(_vals(a.get("clnrevstat")))
    acc = ", ".join(_vals(a.get("clnacc")))
    if not sig and not cond:
        return ""
    fwd = a.get("reversed", "").strip().lower() in ("true", "yes", "1")
    allele = (a.get("fwdalt") if fwd else a.get("alt")) or ""
    head = f"ClinVar (SNPedia snapshot, allele {allele})" if allele else \
        "ClinVar (SNPedia snapshot)"
    body = (f"{sig} for {cond}" if sig and cond else sig or f"condition: {cond}")
    return f"{head}: {body}" + (f"; review: {rev}" if rev else "") + \
        (f"; {acc}" if acc else "")


def _render_template(body):
    """(text, is_block) for an allow-listed template, else None (dropped, never raw)."""
    parts = _split_template(body)
    name = " ".join(parts[0].strip().lower().split())
    if name.startswith(":"):                       # transclusion `{{:ClinGen Actionability X}}`
        name, parts = name[1:].strip(), [parts[0].strip()[1:]]
    if name == "include":                          # `{{Include|ClinGen Actionability X}}`
        named, pos = _parse_args(parts[1:])
        if not pos:
            return None
        name, parts = " ".join(pos[0].lower().split()), [pos[0]]
    if name.startswith("clingen actionability"):
        rest = " ".join(parts[0].split())[len("clingen actionability"):].strip()
        return ("ClinGen actionability list" + (f": {rest}" if rest else ""), True)
    if name == "clinvar":
        named, _ = _parse_args(parts[1:], continuation=True)
        line = _clinvar_line(named)
        return (line, True) if line else None
    named, pos = _parse_args(parts[1:])
    first = named.get("pmid") or (pos[0] if pos else "")
    if name == "pmid auto":
        n = _digits(first)
        t = named.get("title", "")
        return (f"PMID {n}" + (f": {t}" if t else ""), True) if n else None
    if name == "pmid":
        n = _digits(first)
        return (f"PMID {n}", False) if n else None
    if name == "pmid auto gwas":
        segs = [named.get("trait", ""),
                f"p={named['pval']}" if named.get("pval") else "",
                f"OR {named['or']}" if named.get("or") else "",
                f"risk allele {named['riskallele']}" if named.get("riskallele") else ""]
        line = _seg_line("GWAS", segs, _digits(named.get("pmid")), "GWAS")
        return (line, True) if line else None
    if name == "gwas summary":
        segs = [named.get("condition", ""),
                f"p={named['pvalue']}" if named.get("pvalue") else "",
                f"OR {named['or']}" if named.get("or") else "",
                f"95% CI {named['95ci']}" if named.get("95ci") else "",
                f"risk allele {named['risk allele']}" if named.get("risk allele") else ""]
        line = _seg_line("GWAS summary", segs, _digits(named.get("pubmedid")),
                         "GWAS summary")
        return (line, True) if line else None
    if name == "report ge":
        segs = [named.get("disease", ""),
                f"OR {named['oddsratioall']}" if named.get("oddsratioall") else "",
                f"risk allele {named['riskallele']}" if named.get("riskallele") else "",
                f"population {named['riskpopulation']}"
                if named.get("riskpopulation") else ""]
        line = _seg_line("Association report", segs, _digits(named.get("pubmed")),
                         "Association report")
        return (line, True) if line else None
    if name == "omim":
        oid = named.get("omim") or named.get("id") or (pos[0] if pos else "")
        if not oid:
            return None
        d = named.get("desc", "")
        return (f"OMIM {oid}" + (f": {d}" if d else ""), True)
    if name == "doi":
        v = named.get("doi") or (pos[0] if pos else "")
        return (f"doi:{v}", False) if v else None
    if name == "hgsnp":
        segs = [f"{lab} {named[k]}" for k, lab in (
            ("derived_haplogroup", "derived haplogroup"),
            ("ancestral_allele", "ancestral allele"),
            ("derived_allele", "derived allele")) if named.get(k)]
        return ("Haplogroup SNP: " + "; ".join(segs), True) if segs else None
    if name == "haplogroup":
        return (f"haplogroup {pos[0]}", False) if pos and pos[0] else None
    return None            # Rsnum, Genotype, on chip, population diversity, Genoset,
    #                        #show:, and every unrecognised name


_LIST_RUN = re.compile(r"^[*#;:]+")
_HEADING = re.compile(r"^(={1,5})\s*(.*?)\s*\1\s*$")


def _line_text(line) -> str:
    """Rule 5 for one line (line-start constructs only)."""
    m = _HEADING.match(line.strip())
    if m:
        return f"{m.group(2)}:" if m.group(2) else ""
    run = _LIST_RUN.match(line)
    if not run:
        return line
    rest = line[run.end():].strip()
    chars = run.group(0)
    if "*" in chars or "#" in chars:
        return f"- {rest}" if rest else ""
    if chars[0] == ":":
        return rest
    term, sep, definition = rest.partition(" : ")      # `;` definition
    return f"{term.strip()}: {definition.strip()}" if sep else (
        f"{rest}:" if rest else "")


def _wikitext_to_text(wikitext) -> str | None:
    """SNPedia / genoset page wikitext -> plain text (spec 2.2). Pure, deterministic and
    total: scanners with explicit depth counters, an unbalanced opener stays literal,
    unknown templates are dropped (never rendered raw). None when nothing is left."""
    if not wikitext:
        return None
    text = str(wikitext).replace(_SENT_OPEN, "").replace(_SENT_CLOSE, "")
    m = re.match(r"\s*#redirect\s*\[\[([^\]|]*)", text, re.IGNORECASE)
    if m:                                                           # rule 0
        return f"Redirect: {m.group(1).strip()}"
    text = re.sub(r"<!--.*?-->", "", text, flags=re.DOTALL)         # rule 1
    text = re.sub(r"<ref\b[^>]*/>|<ref\b[^>]*>.*?</ref\s*>", "", text,
                  flags=re.DOTALL | re.IGNORECASE)
    text = re.sub(r"<(nowiki|gallery)\b[^>]*/>|<(nowiki|gallery)\b[^>]*>.*?</\2\s*>",
                  "", text, flags=re.DOTALL | re.IGNORECASE)
    text = re.sub(r"__[A-Z]+__", "", text)
    pieces: list[tuple[str, bool]] = []

    def tpl(body):                                                  # rule 2
        r = _render_template(body)
        if r is None or not r[0]:
            return ""
        pieces.append(r)
        return f"{_SENT_OPEN}{len(pieces) - 1}{_SENT_CLOSE}"
    text = _replace_templates(text, tpl)
    text = re.sub(r"(?m)^\{\|.*?^\|\}[ \t]*$", "", text, flags=re.DOTALL)   # rule 3
    text = _links(text)                                             # rule 4
    text = "\n".join(_line_text(ln) for ln in text.split("\n"))     # rule 5
    text = re.sub(r"'''|''", "", text)
    text = re.sub(r"<br\s*/?>", "\n", text, flags=re.IGNORECASE)
    text = re.sub(r"</?[A-Za-z][^>]*>", "", text)

    def put(mm):
        t, block = pieces[int(mm.group(1))]
        return f"\n{t}\n" if block else t
    text = re.sub(f"{_SENT_OPEN}(\\d+){_SENT_CLOSE}", put, text)
    lines = (" ".join(ln.split()) for ln in text.split("\n"))        # rule 6
    text = "\n".join(ln for ln in lines if ln != "-")  # marker left by a block-only item
    text = re.sub(r"\n{3,}", "\n\n", text).strip()
    return text or None


# ── variant statistics (spec 1.3, 1.4) ───────────────────────────────────────
STATS_VERSION = 2       # bump whenever the set or meaning of the statistics changes
# Sex-check bands (D8). With two X chromosomes the het share among non-reference calls
# on non-PAR X is expected near the autosomal share (ratio near 1); with one X every het
# call is a diploid-calling artefact (paralogous / X-transposed regions), measured 0.28 on
# the one male genome available. The edges leave a wide gap either side of that single
# measurement and chrY must agree. Bands rest on one male genome plus this reasoning, are
# reported as "inferred" only, and never alter any other result.
X_RATIO_MALE_MAX = 0.4
X_RATIO_FEMALE_MIN = 0.7
Y_CALLS_MALE_MIN = 1000
_PAR_GRCH37 = {"X": ((60001, 2699520), (154931044, 155260560)),
               "Y": ((10001, 2649520), (59034050, 59363566))}
_NO_RSID_NOTE = ("variants not matched to a dbSNP record by the annotation step; this "
                 "includes genuinely uncatalogued variants and annotation misses, so it "
                 "is not a count of novel or private mutations.")
_BASES = "('A','C','G','T','a','c','g','t')"
_HET = "('0/1','1/0','0|1','1|0')"
_HAP = ("gt IS NOT NULL AND gt NOT IN ('','.') "
        "AND instr(gt,'/')=0 AND instr(gt,'|')=0")


def _variant_stats(gn) -> dict:
    """Every variant statistic from one grouped scan (plus four indexed PAR range
    queries); the single implementation shared by build_genome_summary.py and the live
    fallback. JSON-safe dict (the stored form, spec 1.3)."""
    has_dp = _has_columns(gn, "variants", "dp")
    has_gq = _has_columns(gn, "variants", "gq")
    snv = f"ref IN {_BASES} AND alt IN {_BASES}"
    sql = ("SELECT chrom, COUNT(*) n, "
           f"SUM({snv}) snv, "
           f"SUM(upper(ref||alt) IN ('AG','GA','CT','TC') AND {snv}) ti, "
           f"SUM(gt IN {_HET}) het, SUM(gt IN ('1/1','1|1')) homalt, "
           f"SUM(gt IN ('0/0','0|0')) homref, SUM({_HAP}) hap, "
           "SUM(rsid IS NULL OR rsid IN ('','.')) norsid"
           + (", SUM(dp) dp_sum, COUNT(dp) dp_n" if has_dp else "")
           + (", SUM(gq) gq_sum, COUNT(gq) gq_n" if has_gq else "")
           + " FROM variants GROUP BY chrom")
    chroms = []
    for r in gn.execute(sql):
        d = {k: (r[k] or 0) for k in r.keys() if k != "chrom"}
        d["chrom"] = r["chrom"]
        for k in ("dp_sum", "dp_n", "gq_sum", "gq_n"):
            d.setdefault(k, 0)
        d["par"] = None
        key = _norm_chrom(r["chrom"]).upper()
        if key in _PAR_GRCH37:
            par = {"n": 0, "het": 0, "homalt": 0, "hap": 0}
            for lo, hi in _PAR_GRCH37[key]:
                q = gn.execute(
                    f"SELECT COUNT(*), SUM(gt IN {_HET}), SUM(gt IN ('1/1','1|1')), "
                    f"SUM({_HAP}) FROM variants WHERE chrom=? AND pos BETWEEN ? AND ?",
                    (r["chrom"], lo, hi)).fetchone()
                for k, v in zip(("n", "het", "homalt", "hap"), q):
                    par[k] += v or 0
            d["par"] = par
        chroms.append(d)
    freq, freq_built_at = None, None
    try:                      # a missing or damaged variant_freq must not fail the stats
        fstate = frequencies.freq_state(gn)
        if fstate is not None:
            freq, freq_built_at = frequencies.band_counts(gn, fstate), fstate.built_at
    except sqlite3.Error:
        freq, freq_built_at = None, None
    return {"stats_version": STATS_VERSION, "row_count": sum(c["n"] for c in chroms),
            "chroms": chroms, "has_dp": has_dp, "has_gq": has_gq,
            "frequency": freq, "freq_built_at": freq_built_at}


def _fold_stats(stats):
    """Pure fold of the stats dict into (VariantCounts, sex-check inputs,
    CallQualityStats, notes); shared by the stored and live paths."""
    t = {k: 0 for k in ("n", "snv", "ti", "het", "homalt", "homref", "hap", "norsid",
                        "dp_sum", "dp_n", "gq_sum", "gq_n")}
    cls = {"A": 0, "X": 0, "Y": 0, "M": 0, "O": 0}
    sx = {"x_rows": 0, "x_n": 0, "x_het": 0, "x_homalt": 0, "x_hap": 0,
          "y_calls": 0, "a_het": 0, "a_homalt": 0}
    autosomes = {str(i) for i in range(1, 23)}
    for c in stats["chroms"]:
        for k in t:
            t[k] += c.get(k, 0)
        key = _norm_chrom(c["chrom"]).upper()
        par = c.get("par") or {"n": 0, "het": 0, "homalt": 0, "hap": 0}
        if key in autosomes:
            cls["A"] += c["n"]; sx["a_het"] += c["het"]; sx["a_homalt"] += c["homalt"]
        elif key == "X":
            cls["X"] += c["n"]; sx["x_rows"] += c["n"]
            sx["x_n"] += c["n"] - par["n"]; sx["x_het"] += c["het"] - par["het"]
            sx["x_homalt"] += c["homalt"] - par["homalt"]
            sx["x_hap"] += c["hap"] - par["hap"]
        elif key == "Y":
            cls["Y"] += c["n"]; sx["y_calls"] += c["n"] - par["n"]
        elif key in ("M", "MT"):
            cls["M"] += c["n"]
        else:
            cls["O"] += c["n"]
    tv = t["snv"] - t["ti"]
    counts = VariantCounts(
        total=t["n"], snv=t["snv"], indel_other=t["n"] - t["snv"],
        heterozygous=t["het"], homozygous_alt=t["homalt"], hom_ref_rows=t["homref"],
        other_gt=t["n"] - t["het"] - t["homalt"] - t["homref"], haploid=t["hap"],
        transitions=t["ti"], transversions=tv,
        ti_tv=round(t["ti"] / tv, 3) if tv else None,
        autosomes=cls["A"], chr_x=cls["X"], chr_y=cls["Y"], chr_m=cls["M"],
        other_contigs=cls["O"], no_rsid=t["norsid"], no_rsid_note=_NO_RSID_NOTE)
    notes = []
    if not stats.get("has_dp"):
        notes.append("the genome has no dp column; mean read depth is not available")
    if not stats.get("has_gq"):
        notes.append("the genome has no gq column; mean genotype quality is not available")
    quality = CallQualityStats(
        mean_dp=round(t["dp_sum"] / t["dp_n"], 1) if t["dp_n"] else None,
        mean_gq=round(t["gq_sum"] / t["gq_n"], 1) if t["gq_n"] else None,
        rows_with_dp=t["dp_n"], rows_with_gq=t["gq_n"])
    return counts, sx, quality, notes


def _sex_kind(recorded):
    r = (recorded or "").strip().lower()
    if not r:
        return "missing"
    return "male" if r in ("m", "male") else "female" if r in ("f", "female") else "other"


def _sex_check(sx, recorded) -> SexCheck:
    """Inferred sex from non-PAR X het share vs autosomes and the non-PAR chrY row
    count (spec 1.4). A heuristic hint beside the recorded value, never a label."""
    x_called = sx["x_het"] + sx["x_homalt"] + sx["x_hap"]
    a_called = sx["a_het"] + sx["a_homalt"]
    ratio = None
    if x_called and a_called and sx["a_het"]:
        ratio = round((sx["x_het"] / x_called) / (sx["a_het"] / a_called), 3)
    y = sx["y_calls"]
    if sx["x_rows"] == 0:
        inferred = None
    elif ratio is None:
        inferred = "undetermined"
    elif ratio < X_RATIO_MALE_MAX and y >= Y_CALLS_MALE_MIN:
        inferred = "male"
    elif ratio >= X_RATIO_FEMALE_MIN and y < Y_CALLS_MALE_MIN:
        inferred = "female"
    else:
        inferred = "undetermined"
    kind = _sex_kind(recorded)
    rec = recorded if (recorded or "").strip() else None
    I = inferred
    if kind in ("male", "female"):
        if I in ("male", "female"):
            note = (f"inferred sex ({I}) matches the recorded sex" if I == kind else
                    f"inferred sex ({I}) differs from the recorded sex ({kind}); the "
                    "inference is heuristic (X heterozygosity and chrY call count), so "
                    "treat a mismatch as a prompt to check the sample, not as a finding")
        elif I == "undetermined":
            note = (f"recorded sex is {kind}; the chrX/chrY signal is ambiguous, so it "
                    "can neither confirm nor contradict it")
        else:
            note = f"recorded sex is {kind}; the genome has no chrX rows to infer from"
    elif kind == "other":
        if I in ("male", "female"):
            note = (f"recorded sex '{rec}' is not recognised; inferred sex from "
                    f"chrX/chrY is {I} (heuristic)")
        elif I == "undetermined":
            note = f"recorded sex '{rec}' is not recognised; the chrX/chrY signal is ambiguous"
        else:
            note = (f"recorded sex '{rec}' is not recognised and the genome has no "
                    "chrX rows to infer from")
    else:
        if I in ("male", "female"):
            note = ("no sex recorded for this genome; inferred sex from chrX/chrY is "
                    f"{I} (heuristic)")
        elif I == "undetermined":
            note = "no sex recorded for this genome; the chrX/chrY signal is ambiguous"
        else:
            note = ("no sex recorded for this genome and it has no chrX rows to infer "
                    "from")
    consistent = (I == kind) if kind in ("male", "female") and I in ("male", "female") \
        else None
    return SexCheck(recorded=rec, inferred=I, x_het_ratio=ratio, y_calls=y,
                    x_haploid_calls=sx["x_hap"], consistent=consistent, note=note)


# ── genome_summary tool ──────────────────────────────────────────────────────
_LIVE_NOTE = ("variant statistics were computed live because they are not precomputed "
              "for this genome (or are out of date); run `python "
              "build_genome_summary.py --genome <path>` to precompute them")


def _meta_values(gn) -> dict:
    """The `meta` keys the summary uses ({} when the table is absent)."""
    if not _has_table(gn, "meta"):
        return {}
    keys = ("subject_name", "subject_sex", "subject_age", "genome_summary_stats",
            "total_variants", "variants_with_rsid")
    return {r["key"]: r["value"] for r in gn.execute(
        f"SELECT key,value FROM meta WHERE key IN ({','.join('?' * len(keys))})", keys)}


def _row_count_matches(gn, stored) -> bool:
    """Does `variants` still hold the `stored` rows the statistics were computed from?
    (D30) `count(*) FROM variants` answers it by scanning an index over every row - 2.02 s
    cold at 10 million rows against 0.011 s for the `max(rowid)` seek below, and seconds
    more at 85 million - and this is the path taken *because*
    the statistics are precomputed, so the cost would be paid exactly where it was meant to
    be saved. Three bounded facts decide it instead:

    - `meta.total_variants`, the row count the uploader wrote with the rows themselves:
      free, and it catches a reload that rewrote the table;
    - `max(rowid)`, one b-tree seek: rows are inserted in one sequential pass and nothing
      in this codebase deletes a variant row, so `max(rowid) == count` on every genome it
      writes. Below `stored` it proves rows are missing whatever the ids look like;
    - for anything else (ids with gaps, or rows added), a count bounded at `stored + 1`,
      which decides exactly as the full count did at a cost bounded by the stats' own claim.

    The contract is kept for every change these statistics can see: a different row count,
    a reloaded genome, a truncated table. The one case the full count caught and this does
    not is a hand-made deletion that leaves the greatest rowid in place (ids with gaps are
    otherwise counted); an in-place UPDATE of a row was invisible to the full count too."""
    if not isinstance(stored, int) or stored < 0:
        return False
    if _has_table(gn, "meta"):
        r = gn.execute("SELECT value FROM meta WHERE key='total_variants'").fetchone()
        if r is not None and re.fullmatch(r"[0-9]+", str(r[0]).strip()):
            if int(str(r[0]).strip()) != stored:
                return False
    m = gn.execute("SELECT max(rowid) FROM variants").fetchone()[0]
    if m == stored:                 # the dense table every upload produces
        return True
    if m is None:                   # no rows at all
        return stored == 0
    if m < stored:                  # fewer rows than the statistics claim
        return False
    return gn.execute("SELECT count(*) FROM (SELECT 1 FROM variants LIMIT ?)",
                      (stored + 1,)).fetchone()[0] == stored


def _stored_stats(gn, raw):
    """The stored stats dict when it parses, carries this STATS_VERSION and still describes
    a table of the same size (`_row_count_matches`, bounded - D30); else None."""
    if not raw:
        return None
    try:
        st = json.loads(raw)
    except (TypeError, ValueError):
        return None
    if not isinstance(st, dict) or st.get("stats_version") != STATS_VERSION:
        return None
    if not _row_count_matches(gn, st.get("row_count")):
        return None
    current = None            # frequencies built (or rebuilt) after the stats were stored
    if _has_table(gn, "meta"):
        r = gn.execute("SELECT value FROM meta WHERE key='variant_freq_built_at'"
                       ).fetchone()
        current = r[0] if r else None
    if st.get("freq_built_at") != current:
        return None
    return st if isinstance(st.get("chroms"), list) else None


def _int_or_none(v):
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return None


def _coverage(gn) -> CoverageSummary:
    if not _has_table(gn, "callable_regions"):
        return CoverageSummary(
            available=False,
            note="no coverage track for this genome: a site absent from the variant "
                 "list may be homozygous reference or may not have been sequenced, "
                 "and the two cannot be told apart")
    cov = low = 0
    for r in gn.execute("SELECT status, SUM(end-start+1) FROM callable_regions "
                        "GROUP BY status"):
        if r[0] == "callable":
            cov += r[1] or 0
        else:
            low += r[1] or 0
    if cov + low == 0:
        return CoverageSummary(available=True, callable_bases=0,
                               low_or_no_coverage_bases=0,
                               note="the coverage track is present but lists no regions")
    return CoverageSummary(
        available=True, callable_bases=cov, low_or_no_coverage_bases=low,
        fraction_callable=round(cov / (cov + low), 4),
        note="coverage is measured over the listed regions only")


def _annotation(notes) -> AnnotationSummary:
    """Live annotation counts; each part degrades on GenoscopeError only (spec 1.5)."""
    snp = pgs = arts = anc = None
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            has_gt = _has_table(sn, "genotype_attrs")
            has_gs = has_gt and _has_table(sn, "genoset_attrs")
    except NotFound:
        has_gt = has_gs = False
    if has_gt:
        try:
            pairs, _, _ = _carried_genotypes(None, None, None, None, None, None)
            d = [_direction(f.repute) for f, _ in pairs]
            firing = len(_genoset_findings(None, None, None, None)) if has_gs else None
            if not has_gs:
                notes.append("genoset rules are not available in this SNPedia build; "
                             "firing genosets were not evaluated")
            snp = SnpediaCounts(
                genotypes_carried=len(pairs), good=d.count("good"), bad=d.count("bad"),
                other_repute=d.count("unknown"),
                magnitude_ge_1=sum(1 for f, _ in pairs if (f.magnitude or 0) >= 1),
                genosets_firing=firing)
        except GenoscopeError:
            notes.append("SNPedia data is not available")
    else:
        notes.append("SNPedia data is not available")
    try:
        pgs = _polygenic_scores(None, None, None, 0.9, None, "coverage_desc", 1,
                                0).total_matches
    except NotFound as e:
        notes.append("no polygenic score catalog on this server" if e.entity == "prs"
                     else "polygenic scores are not precomputed for this genome")
    except GenoscopeError:
        notes.append("polygenic scores are not precomputed for this genome")
    try:
        with closing(config.connect_ro("pubmed")) as pm:
            if _has_table(pm, "articles"):
                arts = pm.execute("SELECT count(*) FROM articles").fetchone()[0]
    except GenoscopeError:
        pass
    if arts is None:
        notes.append("no literature corpus for this genome")
    try:
        a = _infer_ancestry()
        anc = AncestrySummary(superpopulation=a.superpopulation,
                              confidence=a.confidence, markers_used=a.markers_used)
        if a.superpopulation is None:
            notes.append("ancestry could not be inferred: too few ancestry-informative "
                         "markers in the genome")
    except GenoscopeError:
        notes.append("ancestry inference is not available: no ancestry frequency "
                     "table on this server")
    return AnnotationSummary(snpedia=snp, polygenic_scores_evaluated=pgs,
                             literature_articles=arts, ancestry=anc)


def _frequency_summary(stats, state, anc, notes) -> FrequencySummary | None:
    """The `frequency` section from the stats' band counts, the build's stamps and the
    ancestry already inferred for this response. None (plus a note) when not built."""
    fq = stats.get("frequency")
    try:
        if not fq or state is None:
            raise ValueError("not built")
        pop = None
        if anc is None:
            notes.append("population view unavailable: ancestry inference is not "
                         "available on this server")
        elif anc.superpopulation is None or anc.superpopulation not in fq:
            notes.append("population view unavailable: ancestry could not be inferred")
        else:
            pop = FrequencyPopulation(superpopulation=anc.superpopulation,
                                      confidence=anc.confidence,
                                      bands=FrequencyBands(**fq[anc.superpopulation]))
        return FrequencySummary(
            source=state.source, samples=state.samples, built_at=state.built_at,
            wording=frequencies.not_seen_sentence(state.samples),
            rows=stats["row_count"], overall=FrequencyBands(**fq["overall"]),
            population=pop, notes=[frequencies.INDEL_CAVEAT[0].upper()
                                   + frequencies.INDEL_CAVEAT[1:] + "."])
    except (ValueError, TypeError, KeyError):
        notes.append(frequencies.NOT_BUILT_NOTE)
        return None


def _pgx_bundle_loads() -> bool:
    """Whether the pharmacogenomics bundle parses, without calling any gene (D10). A
    cheap check: `load_bundle` caches on (path, mtime)."""
    try:
        from . import pgx                   # function-local: pgx imports .tools
        pgx.load_bundle()
        return True
    except GenoscopeError:
        return False
    except Exception:                       # noqa: BLE001 — an optional hint
        _log.exception("pharmacogenomics bundle check failed")
        return False


def _any_highlights_source(annotation) -> bool:
    """`discover()` is offered when ANY source of the default deck works (D10), not only
    SNPedia: the deck is a blend, so one working source already makes it useful."""
    return bool(annotation.snpedia is not None
                or _load_panel().traits
                or (annotation.polygenic_scores_evaluated or 0) > 0
                or _pgx_bundle_loads())


def _genome_summary() -> GenomeSummaryOut:
    notes: list[str] = []
    with closing(config.connect_ro("genome")) as gn:       # NotFound -> standard ErrorOut
        meta = _meta_values(gn)
        stats = _stored_stats(gn, meta.get("genome_summary_stats"))
        if stats is None:
            stats = _variant_stats(gn)
            notes.append(_LIVE_NOTE)
        coverage = _coverage(gn)
        try:
            fstate = frequencies.freq_state(gn)
        except sqlite3.Error:
            fstate = None
    counts, sx, quality, fold_notes = _fold_stats(stats)
    notes += fold_notes
    mt, mr = _int_or_none(meta.get("total_variants")), _int_or_none(
        meta.get("variants_with_rsid"))
    if mt is not None and mr is not None and (
            mt != counts.total or mt - mr != counts.no_rsid):
        notes.append(f"meta totals (total_variants={mt}, variants_with_rsid={mr}) "
                     f"differ from the scanned counts (total={counts.total}, "
                     f"no_rsid={counts.no_rsid}); the scanned counts are reported")
    parts = [(meta.get(k) or "") for k in
             ("subject_name", "subject_sex", "subject_age")]
    if any(p.strip() for p in parts):
        name, sex, age = (p if p.strip() else None for p in parts)
        subject = SummarySubject(
            name=name, sex=sex, age=age,
            line=", ".join(x for x in (name, sex, f"age {age}" if age else None) if x))
    else:
        subject = None
        notes.append("subject details are not recorded in this genome")
    sex_check = _sex_check(sx, meta.get("subject_sex"))
    annotation = _annotation(notes)
    frequency = _frequency_summary(stats, fstate, annotation.ancestry, notes)
    nxt = []
    if _any_highlights_source(annotation):
        nxt.append("discover()")
    if _load_panel().traits:    # the fun lens needs only the panel and the genome
        nxt.append("discover(lens='fun')")
    if annotation.snpedia is not None:
        nxt.append("discover(lens='good_news')")
    if (annotation.polygenic_scores_evaluated or 0) > 0:
        nxt.append("discover(lens='polygenic_extremes')")
    return GenomeSummaryOut(subject=subject, variants=counts, sex_check=sex_check,
                            call_quality=quality, coverage=coverage,
                            annotation=annotation, frequency=frequency, notes=notes,
                            next=nxt[:3])


@mcp.tool()
@tool_guard
async def genome_summary() -> GenomeSummaryOut | ErrorOut:
    """Use first when the user asks about their genome in general or you do not know
    what to look up. No parameters. An overview: stored variant-row counts and kinds
    (SNV/indel, het/hom, Ti/Tv, rows not matched to dbSNP), an inferred sex check beside
    the recorded sex, call quality, coverage, how much annotated material exists
    (SNPedia genotypes, polygenic scores, literature, ancestry), a `frequency` section
    (how many variants are common, rare or not seen in the 1000 Genomes reference set),
    degradation `notes` and `next` calls to make.
    Cost: milliseconds when the variant statistics are precomputed and stored, about 20
    seconds when they are not and the scan runs live. Call it once, at the start.
    Failures: a source that is not built degrades to a null section plus a `notes` line
    rather than failing the tool. Local data only; limits are in the server
    instructions."""
    return await asyncio.to_thread(_genome_summary)


# ─── discover (insight-discover spec) ────────────────────────────────────────
# Deterministic code ranks and words everything; the model only narrates. Every string
# (title, why, basis, notes, caveats, next) is built from the spec templates.
import logging
_panel_log = logging.getLogger('genoscope.panel')
_DP_MIN = 10   # low-confidence call thresholds (genotype-confidence backlog spec reuses
_GQ_MIN = 20   # these names and `_low_confidence`)
_DISCOVER_RARE_FREQ = 0.05
_DISCOVER_MIN_MAGNITUDE = 1.0
_DISCOVER_TAIL_PERCENT = 5.0
_DISCOVER_LIMIT_MAX = 25
_DISCOVER_LENSES = ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
                    "highlights", "actionable")
_GRADE_ORDER = {"A": 0, "B": 1, "C": 2, "D": 3}   # ascending = best first; null -> 4
_GRADE_NULL = 4
_TIER_LABEL = {4: "a meta-analysis, systematic review or guideline",
               3: "a controlled or comparative study",
               2: "a review or case report",
               1: "an untyped paper"}
_PRS_KNOWN_CAVEATS = ("low_coverage", "palindromic", "no_published_evaluation",
                      "not_evaluated_in_population")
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
_ACTIONABILITIES = ("none", "lifestyle", "discuss_with_clinician")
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
# A deck built from real polygenic scores showed two cancers while holding back the third.
# Substring matching also makes the old plural/possessive suffix machinery unnecessary and
# fixes the documented "cancerous" false negative.
# D22 adds the severe recessive conditions a CARRIER finding names: `CFTR: Cystic fibrosis
# carrier` and `HBB: Sickle cell trait carrier; 1 in 4 children affected if partner is a
# carrier` both reached the default deck. Carrier status for a severe condition is
# reproductive information with real consequences and belongs behind the same hold-back as
# the condition itself.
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
# stale. Every exception here hides a real GWAS or SNPedia trait when it is missing (the
# finding is shown as `serious` and so held out of the default deck), so the direction of
# an error here is a lost light finding, not a leaked heavy one (D33).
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
# D26/D32. Advice about a medicine in RENDERED text, from any source, whatever template
# produced it. THREE independent clauses, because the first one alone let the plainest and
# most dangerous form through: requiring a dose word near the verb meant "Avoid codeine"
# and "Stop taking simvastatin" were shown verbatim.
#
#   1. an advice verb within four words of a DOSE word, either order
#      ("Reduce warfarin dose", "the dose should be reduced");
#   2. an advice verb within three words of a MEDICINE NAME, either order, whether or not
#      a dose is mentioned ("Avoid codeine", "Stop taking simvastatin", "Reduce warfarin
#      by half");
#   3. a QUANTIFIED dose phrase on its own, whether or not it names a drug ("may require a
#      higher dose", "Half the usual dose is recommended") — a dose word qualified by a
#      quantity or a comparison is only ever said as an instruction.
#
# What the clauses must NOT catch is why none of them is just "an advice verb": "increased
# risk", "decreased function", "increased drug clearance", "avoid alcohol" and "stop
# smoking" are ordinary genetics and lifestyle wording, and withholding every one of them
# would empty the deck and teach nobody anything. Each list below is pinned in a test
# (D32), because an unpinned list is a list that drifts.
_ADVICE_VERBS = ("reduc", "lower", "rais", "increas", "decreas", "adjust", "chang",
                 "switch", "stop", "start", "discontinu", "avoid", "halv", "doubl",
                 "titrat", "withhold", "omit", "tak", "us", "prescrib", "administer",
                 "substitut", "replac", "requir", "need", "recommend", "consider",
                 "begin", "cease", "limit", "restrict")
_DOSE_WORDS = ("dose", "doses", "dosage", "dosing", "mg", "microgram", "micrograms",
               "milligram", "milligrams", "prescription", "tablet", "tablets", "capsule",
               "capsules", "infusion", "injection")
# Clause 3's qualifiers: a dose word next to one of these is a prescribing instruction,
# never a statement about biology.
_DOSE_QUANTIFIERS = ("high", "low", "small", "larg", "great", "less", "lesser", "reduc",
                     "increas", "standard", "usual", "normal", "initial", "starting",
                     "maximum", "minimum", "half", "double", "alternative", "different",
                     "full", "loading", "maintenance")
# Clause 2's medicine names come from the shipped CPIC bundle itself (D32) — see
# `_medicine_names` — so they cannot drift from the data. The bundle covers only the
# eleven genes this server calls, so it does not know codeine, oxycodone or atenolol;
# these INN stems cover the drug families it misses. They are MORPHEMES, not drug names:
# every one of them is a World Health Organization International Nonproprietary Name stem
# that is never an ordinary English word. `purine`, `pyrimidine` and `idine` are
# deliberately ABSENT: they are biochemistry words, and including them would read
# "thiopurine methyltransferase" (TPMT's own name, in the bundle's caveats) and "pyrimidine
# metabolism" as drugs. `terol` (salbuterol, salmeterol) is absent for the same reason:
# `cholesterol` ends in it, and hiding every cholesterol finding to catch an inhaler is
# the wrong trade. Measured over every trait, panel, bundle, spec and fixture string
# reachable offline (4,750 of them), plus 125 adversarial biochemistry words, these stems
# match 41 words: the 28 bundle drug names that appear in the corpus, eight further genuine
# medicines the bundle does not cover (atenolol, codeine, oxycodone, lidocaine,
# benzocaine, procaine, bupivacaine, diazepam) and five bare morphemes quoted in the spec
# and the tests (statin, prazole, coumarol, floxacin, azepam). Not one false positive.
_MEDICINE_STEMS = ("statin", "prazole", "sartan", "pril", "olol", "mycin", "cillin",
                   "cycline", "codone", "codeine", "morphine", "caine", "azepam",
                   "zolam", "triptan", "gliptin", "glitazone", "coumarol", "coumarin",
                   "platin", "rubicin", "taxel", "tinib", "ximab", "floxacin", "navir",
                   "ciclovir", "citabine", "afil", "setron", "dipine",
                   "solone", "onide", "profen", "oxib", "icam", "barbital", "phylline",
                   "semide", "thiazide", "fibrate", "oxetine", "pramine", "traline",
                   "talopram", "conazole", "parin")
# D41. Words the stems match that are NOT medicines. Measured over 80 recreational,
# dietary and biochemical substances: `cocaine` is the ONLY non-prescription substance any
# stem reaches (through `caine`), and the four other `-caine` words it finds — lidocaine,
# benzocaine, procaine, bupivacaine — are prescription local anaesthetics worth keeping.
# So `caine` stays and cocaine is excluded by name. The filter exists to catch advice about
# a MEDICINE: "avoid cocaine" is a statement about a recreational drug, of the same kind as
# "avoid alcohol" and "stop smoking", which this filter deliberately passes.
_NOT_MEDICINES = frozenset({"cocaine"})
# A stem match shorter than this is not a drug name: `April` ends in the `pril` stem.
# Six, not seven: over the 4,750 offline strings the two differ only by the bare class
# nouns `statin` and `azepam`, which six catches and seven misses, and both are correct.
_MEDICINE_MIN_LEN = 6
_ADVICE_VERB = f"(?:{'|'.join(_ADVICE_VERBS)})\\w*"
_DOSE_WORD = f"(?:{'|'.join(_DOSE_WORDS)})"
_MEDICINE_STEM_RE = re.compile(r"\b[a-z]*(?:" + "|".join(_MEDICINE_STEMS) + r")\b",
                               re.IGNORECASE)
_MEDICINE_ADVICE_RE = re.compile(          # clauses 1 and 3
    rf"\b{_ADVICE_VERB}(?:\W+\w+){{0,4}}\W+{_DOSE_WORD}\b"
    rf"|\b{_DOSE_WORD}\b(?:\W+\w+){{0,4}}\W+{_ADVICE_VERB}"
    rf"|\b(?:{'|'.join(_DOSE_QUANTIFIERS)})\w*(?:\W+\w+){{0,2}}\W+{_DOSE_WORD}\b",
    re.IGNORECASE)
# D41. Instruction versus description, measured against the REAL SNPedia vocabulary on
# the deployment, where the three clauses above withheld four candidates and two of them
# were plain risk statements a user should see:
#
#   rs1057910  "reduction in warfarin"               withhold — a dose change
#   rs2279343  "Lower doses"                         withhold — a dose instruction
#   rs4363657  "increased myopathy risk for statin"  SHOW — the SLCO1B1 association, one
#                                                    of the most useful pgx facts there is
#   rs16969968 "lower risk for cocaine"              SHOW — a risk statement
#
# A string that REPORTS — a risk, an association, a response, a level — and gives the
# reader no instruction is not advice, whatever medicine or quantifier it names. The
# offline corpus could not show this: the risk-statement idiom lives in the real catalog
# vocabulary, not in a spec or a fixture, which is why it survived three rounds.
#
# The reporting idioms are the ones D41 names, and no more: inventing further ones here
# would be guessing at a vocabulary that only the deployment can measure.
_DESCRIPTIVE_RE = re.compile(r"\b(?:risks?|associat\w*|response to|levels? of)\b",
                             re.IGNORECASE)
# An instruction aimed at the reader overrides the reporting idiom ("Avoid codeine;
# increased risk of respiratory depression" is still advice). One form counts: a
# clause-opening IMPERATIVE — the bare verb form, which is what an English imperative is.
# "Increased", "reduction" and "lowering" are inflected and so are not imperatives, which
# is exactly how "increased myopathy risk" is told apart from "Reduce the dose". The
# negative lookahead keeps "lower risk for cocaine" out: a verb whose object is a
# reporting word is not an instruction either.
#
# D46 (owner) WITHDREW the second form, a dose word inside the matched phrase. Naming a
# dose does not by itself make a sentence advice: "higher doses are associated with
# increased myopathy risk" is a fact about a published association, and withholding it was
# the conservative half D41 flagged for exactly this revisit. The withdrawal changes none
# of the four measured verdicts (they are re-asserted in a test): "reduction in warfarin"
# and "Lower doses" carry no reporting idiom at all, so the first clause of
# `_reports_rather_than_instructs` already withholds them. What it DOES cost is measured
# and recorded rather than patched around: an instruction that also reports and does not
# open a clause in the bare verb form ("Patients at risk should take a lower dose") is now
# shown. That limit is pinned by name in a test and tabled in the spec; the owner decides
# whether the real catalog words anything that way.
_IMPERATIVE_VERBS = ("avoid", "stop", "start", "take", "use", "reduce", "lower", "raise",
                     "increase", "decrease", "halve", "double", "switch", "discontinue",
                     "withhold", "omit", "adjust", "change", "titrate", "substitute",
                     "replace", "limit", "restrict", "begin", "cease", "consider",
                     "prescribe", "administer")
_IMPERATIVE_RE = re.compile(
    r"(?:^|[.;:!?])\W*(?:do\s+not\s+|don'?t\s+|never\s+|always\s+)?"
    rf"(?:{'|'.join(_IMPERATIVE_VERBS)})\b"
    r"(?!\W+(?:risks?|associat\w*|response|levels?)\b)", re.IGNORECASE)
_MEDICINE_NAMES_CACHE = None    # frozenset of lowercase names; tests reset to None


def _medicine_names() -> frozenset:
    """D32. The medicine names clause 2 looks for, READ FROM THE SHIPPED CPIC BUNDLE's own
    gene-drug pairs (`drugs[].drug`), never hand-typed: a hand-typed list drifts from the
    data it claims to describe, and this one is checked by a test that derives it the same
    way. 44 names in the bundle as shipped.

    A bundle that cannot be read degrades to the empty set and is logged: clause 2 then
    rests on `_MEDICINE_STEMS` alone and clauses 1 and 3 are unaffected, so the filter
    gets weaker rather than failing the call. It must never raise — it runs on the way out
    of every `discover`."""
    global _MEDICINE_NAMES_CACHE
    if _MEDICINE_NAMES_CACHE is not None:
        return _MEDICINE_NAMES_CACHE
    names: set = set()
    try:
        from . import pgx               # function-local: pgx imports .tools
        for gd in pgx.load_bundle().genes.values():
            for pair in gd.drugs:
                drug = (pair.get("drug") or "").strip().lower()
                if len(drug) > 2 and drug not in _NOT_MEDICINES:
                    names.add(drug)
    except Exception:                   # noqa: BLE001 — a filter must never fail a call
        _log.exception("CPIC drug names unavailable; medicine filter uses stems only")
    _MEDICINE_NAMES_CACHE = frozenset(names)
    return _MEDICINE_NAMES_CACHE


def _medicine_words(text) -> list:
    """Every word of `text` that names a medicine: a bundle drug name, or a word of at
    least `_MEDICINE_MIN_LEN` characters ending in an INN stem."""
    low = text.lower()
    found = [w for w in _medicine_names() if re.search(rf"\b{re.escape(w)}\b", low)]
    found += [m.group(0) for m in _MEDICINE_STEM_RE.finditer(text)
              if len(m.group(0)) >= _MEDICINE_MIN_LEN]
    return sorted({w.lower() for w in found} - _NOT_MEDICINES)   # D41


def _medicine_advice_text(*texts):
    """The matched phrase when ANY of `texts` reads as advice about a medicine, else None.
    The single entry point for both the candidate filter (before paging) and the insight
    filter, so the two cannot diverge about the same item."""
    for text in texts:
        phrase = _medicine_advice_phrase(text)
        if phrase:
            return phrase
    return None


def _reports_rather_than_instructs(text) -> bool:
    """D41. True when `text` REPORTS a risk, an association, a response or a level and
    gives the reader no instruction, so the match is a description and not advice. See the
    comment on `_DESCRIPTIVE_RE` for the four measured cases this exists for.

    D46 (owner): naming a dose is no longer a veto, so a report that names one is shown.
    The matched phrase was the only thing the withdrawn clause read, so it is no longer an
    argument: the verdict now depends on the whole string and nothing else."""
    if not _DESCRIPTIVE_RE.search(text):
        return False                # nothing marks this as a report
    return not _IMPERATIVE_RE.search(text)


def _medicine_advice_phrase(text):
    """The matched phrase when `text` reads as advice about a medicine, else None. Clause 2
    is built per call because the medicine list is read from the bundle at run time; the
    reporting test (D41/D46) is applied last, once some clause has matched."""
    if not text:
        return None
    m = _MEDICINE_ADVICE_RE.search(text)          # clauses 1 and 3
    if m is None:
        names = _medicine_words(text)             # clause 2
        if not names:
            return None
        alt = "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
        m = re.search(rf"\b{_ADVICE_VERB}(?:\W+\w+){{0,3}}\W+(?:{alt})\b"
                      rf"|\b(?:{alt})\b(?:\W+\w+){{0,3}}\W+{_ADVICE_VERB}",
                      text, re.IGNORECASE)
        if m is None:
            return None
    phrase = m.group(0)
    return None if _reports_rather_than_instructs(text) else phrase


_ACMG_GENES_CACHE = None        # ((path, mtime), frozenset of symbols); tests reset to None


def _acmg_genes() -> frozenset:
    """The bundled ACMG SF gene symbols (spec §4.2). Unlike `clinical._load_acmg`, which
    degrades to None so `clinical_variants` can still report findings without ACMG status,
    a missing or unparsable list is a loud `GenoscopeError` here: `sensitivity` must never
    quietly decide that an ACMG gene is not serious. Cached by (path, mtime)."""
    global _ACMG_GENES_CACHE
    from . import clinical           # function-local: clinical imports .tools
    path = clinical.ACMG_PATH
    try:
        key = (path, os.path.getmtime(path))
    except OSError:
        key = (path, None)
    if _ACMG_GENES_CACHE is not None and _ACMG_GENES_CACHE[0] == key:
        return _ACMG_GENES_CACHE[1]
    acmg, problem = clinical._read_acmg(path)
    if acmg is None:
        raise GenoscopeError(
            f"the ACMG SF gene list at {path} could not be loaded ({problem}), so "
            "`discover` cannot tell which findings are serious",
            suggestion="restore mcp_server/acmg_sf.json")
    _ACMG_GENES_CACHE = (key, frozenset(acmg.genes))
    return _ACMG_GENES_CACHE[1]


def _gene_tokens(gene) -> list[str]:
    """Gene symbols inside a panel-style gene string: `LCT (MCM6 enhancer)` -> LCT, MCM6,
    enhancer; `HERC2/OCA2` -> HERC2, OCA2. Compared case-sensitively against the sets."""
    return [t for t in re.split(r"[^A-Za-z0-9]+", gene or "") if t]


def _serious_keyword(text) -> bool:
    """D21: substring match, with the measured false positives struck out of the text
    first. The exception pass runs before the keyword pass, so a string that is ONLY a
    false positive stays `health` while one that also names a real condition does not."""
    if not text:
        return False
    stripped = _SERIOUS_EXCEPTION_RE.sub(" ", text)
    return bool(_SERIOUS_RE.search(stripped) or _SERIOUS_ALS_RE.search(stripped))


def _actionability(source, panel_id=None) -> str:
    """Whether a source this server reads defines something to do (spec §4.1). `panel_id`
    is the traits_panel.json entry id, not `Insight.id`."""
    if source == "cpic":
        return "discuss_with_clinician"
    if source == "curated_panel" and panel_id in _LIFESTYLE_PANEL_IDS:
        return "lifestyle"
    return "none"


def _sensitivity(source, title=None, gene=None, rsid=None, summary=None,
                 gwas_traits=()) -> str:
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


def _dec(x) -> Decimal:
    """Exact decimal of a float/int via its shortest repr — never Decimal(float)
    (Decimal(0.08) is 0.08000000000000000166..., so 1/x would round the wrong way)."""
    return Decimal(str(x))


def _round_half_up(d: Decimal, places: int = 0) -> Decimal:
    return d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def _sig2(d: Decimal) -> Decimal:
    """`d` (> 0) rounded half-up to 2 significant figures."""
    return d.quantize(Decimal(1).scaleb(d.adjusted() - 1), rounding=ROUND_HALF_UP)


def _rarity_phrase(freq, pop) -> str:
    """Plain-language rarity of a genotype with frequency `freq` (0 < freq <= 1) in
    superpopulation `pop`. freq < 0.1 -> 'about 1 in N people' (N = 1/freq, 2 s.f.,
    half-up, plain digits); else 'about P% of people'. Never called with freq <= 0."""
    if not freq or freq <= 0:
        raise ValueError("_rarity_phrase requires freq > 0")
    f = _dec(freq)
    if f < Decimal("0.1"):
        n = int(_sig2(Decimal(1) / f))
        return f"about 1 in {n} people of {pop} ancestry"
    return f"about {int(_round_half_up(f * 100))}% of people of {pop} ancestry"


def _prs_rarity_phrase(percentile, pop) -> str:
    q = int(_round_half_up(_dec(percentile)))
    if q >= 50:
        return f"higher than about {q}% of {pop} reference individuals"
    return f"lower than about {100 - q}% of {pop} reference individuals"


def _direction(repute) -> str:
    r = (repute or "").strip().lower()
    return r if r in ("good", "bad") else "unknown"


def _low_confidence(dp, gq, filt) -> bool:
    """Single low-confidence-call predicate (None dp/gq = unknown, not low)."""
    return bool((filt not in (None, "PASS")) or (dp is not None and dp < _DP_MIN)
                or (gq is not None and gq < _GQ_MIN))


def _genotype_title(gene, rsid, genotype, summary) -> str:
    head = f"{gene or rsid} {genotype}"
    s = (summary or "").strip()
    return f"{head}: {s}" if s else head


def _genoset_title(summary, gsid) -> str:
    return (summary or "").strip() or gsid


def _prs_title(trait_reported, trait_efo, score_id) -> str:
    return (trait_reported or "").strip() or (trait_efo or "").strip() or score_id


def _why(lens, kind=None, magnitude=None, pop=None, rarity_phrase=None,
         percentile=None, reference_population=None) -> str:
    """The deterministic one-liner for why an item surfaced under `lens`."""
    if lens == "surprising":
        return (f"Rare in {pop} ancestry ({rarity_phrase}); "
                f"SNPedia magnitude {magnitude:g}.")
    if lens in ("good_news", "risks"):
        what = "genotype combination" if kind == "genoset" else "genotype"
        rating = "Good" if lens == "good_news" else "Bad"
        return f"SNPedia rates this {what} {rating} (magnitude {magnitude:g})."
    p = _dec(percentile)
    outside = p <= 0 or p >= 100
    if outside:
        x = "<0.1"
    else:
        x = format(float(Decimal(100) - p if p >= 50 else p), "g")
    side = "top" if p >= 50 else "bottom"
    text = (f"In the {side} {x}% of {reference_population} reference individuals "
            f"for this score (percentile {format(float(p), 'g')}).")
    return text + _ARTIFACT_SENTENCE if outside else text


def _grade_from_tiers(usable_tiers) -> str:
    """A/B/C/D from the tiers of the non-retracted, in-corpus cited papers."""
    if not usable_tiers:
        return "D"
    t = max(usable_tiers)
    return "A" if t >= 4 else "B" if t == 3 else "C"


def _snpedia_basis(n, m, r, best_tier) -> str:
    """The exact genotype/genoset evidence basis string (spec §4). n = distinct cited
    PMIDs, m = those in the corpus (retracted included), r = retracted among m,
    best_tier = max tier over the usable (m - r) papers or None."""
    if n == 0:
        return "cites no papers"
    head = f"cites {n} {'paper' if n == 1 else 'papers'}"
    if m == 0:
        return f"{head}; none in local corpus"
    out = f"{head}; {m} in local corpus"
    if r > 0:
        out += f" ({r} retracted, excluded)"
    if m - r <= 0 or best_tier is None:
        return out + ", none usable"
    return out + f", best is {_TIER_LABEL[best_tier]} (tier {best_tier})"


def _grade_prs(caveats, ancestry_flag) -> str:
    """B..D (never A) for a PGS Catalog score; D fails closed on an unknown caveat."""
    if any(c not in _PRS_KNOWN_CAVEATS for c in caveats):
        return "D"
    if ("low_coverage" in caveats or "no_published_evaluation" in caveats
            or "not_evaluated_in_population" in caveats or ancestry_flag):
        return "C"
    return "B"


def _prs_basis(coverage, caveats, ancestry_flag, validation=None, population=None) -> str:
    """`validation` (a PrsValidation, present only when the performance file is built)
    replaces the fixed "no validation metric stored" with what was measured; metric values
    never appear here. `population` is the normalised superpopulation (see _pop_known)."""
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
    if ancestry_flag:
        out += ("; reference population mismatch (genome population differs from the "
                "reference panel used)")
    for c in caveats:
        if c not in _PRS_KNOWN_CAVEATS:
            out += f"; unrecognised caveat '{c}' (graded D, fail closed)"
    return out


def _trait_key(trait_efo, trait_reported, score_id) -> str:
    """Collapse key for scores of one trait: the full sorted EFO id set, else the
    lower-cased trait_reported, else the score itself (never merges distinct traits)."""
    ids = sorted({t.strip().upper() for t in (trait_efo or "").split(",") if t.strip()})
    if ids:
        return "efo:" + ",".join(ids)
    rep = (trait_reported or "").strip().lower()
    return "rep:" + rep if rep else "score:" + score_id


def _prs_grade(f) -> str:
    """The evidence grade of one RiskFactor (shared by discover and best_per_trait)."""
    return _grade_prs(f.caveats, f.ancestry_flag)


def _collapse_best_per_trait(factors, grade_of):
    """One score per trait key: -> [(kept, K)] in first-seen trait order, K = number of
    other members sharing the key. Winner = min over (grade, -coverage, score_id). The
    single implementation behind both `discover(lens='polygenic_extremes')` and
    `polygenic_scores(best_per_trait=True)`, so the two cannot disagree. `grade_of` maps a
    RiskFactor to its grade letter."""
    groups: dict[str, list] = {}
    for f in factors:
        groups.setdefault(_trait_key(f.trait_efo, f.trait_reported, f.score_id),
                          []).append(f)
    return [(min(members, key=lambda f: (_GRADE_ORDER[grade_of(f)], -(f.coverage or 0.0),
                                         f.score_id)), len(members) - 1)
            for members in groups.values()]


def _pmid_sort(pmid) -> int:
    return int(pmid) if str(pmid).isdigit() else 10 ** 18


def _ancestry_decisive(anc) -> bool:
    """True when an inferred superpopulation is sure enough to open an ancestry gate
    (traits-v2 D14). The naive-Bayes posterior is overstated (LD-correlated markers), so
    the gate demands the model's own claimed error to be at most 1%: the top posterior at
    least 0.99 and no more than 0.01 of it on AFR (the population the ABO gate guards)."""
    post = anc.posteriors or {}
    return bool(anc.superpopulation and anc.confidence >= _ANCESTRY_DECISIVE_MIN
                and post.get("AFR", 0.0) <= _ANCESTRY_DECISIVE_MAX_AFR)


def _discover_population(population, lens):
    """-> (population, source, notes, pop_freq_present, gate_population). Caller value
    wins; else infer the superpopulation; when neither resolves, population is None
    (rarity is never invented). `gate_population` is what an ancestry gate may rely on:
    the caller's value, or the inferred one only when `_ancestry_decisive`, else None.
    Missing snpedia.db / pop_freq degrade, they do not raise."""
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            present = _has_table(sn, "pop_freq")
    except NotFound:
        present = False
    if population:
        return (population, "caller", ([] if present else [_MISSING_POP_FREQ_NOTE]),
                present, population)
    try:
        anc = _infer_ancestry()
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


def _plus_genotype(row):
    al = _gt_alleles(row["gt"], row["ref"], row["alt"])
    return ";".join(sorted(a.upper() for a in al)) if al else None


def _discover_rarity(pairs, pop):
    """Per pair (aligned list): (Rarity | None, caveat | None) for the user's plus-strand
    genotype in `pop`, from the SAME genome row that matched (not an rsID lookup).
    No pop_freq rows for the rsid -> (None, None); rows exist but the genotype label has
    freq <= 0 (missing or stored 0.0) -> (None, 'genotype_not_in_population_table')."""
    rsids = sorted({f.id for f, _ in pairs})
    freq = {}  # rsid -> {genotype label -> freq}
    with closing(config.connect_ro("snpedia")) as sn:
        for i in range(0, len(rsids), 900):
            ch = rsids[i:i + 900]; ph = ",".join("?" * len(ch))
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *ch]):
                freq.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
    out = []
    for f, row in pairs:
        gmap = freq.get(f.id)
        g = _plus_genotype(row)
        if not gmap or g is None:
            out.append((None, None))
            continue
        af = gmap.get(g, 0.0) or 0.0
        if af <= 0:
            out.append((None, "genotype_not_in_population_table"))
            continue
        out.append((Rarity(population=pop, genotype_freq=af,
                           phrase=_rarity_phrase(af, pop)), None))
    return out


def _pubmed_tier_map(pmids):
    """pmid -> (tier, retracted) for the PMIDs found in the corpus (NULL tier -> 1, NULL
    retracted -> False); None when tier data is unavailable (file absent, or the
    evidence_tier / retracted columns not built)."""
    try:
        with closing(config.connect_ro("pubmed")) as pm:
            if not _has_columns(pm, "articles", "evidence_tier", "retracted"):
                return None
            out = {}
            allp = sorted(pmids)
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]; ph = ",".join("?" * len(ch))
                for r in pm.execute("SELECT pmid,evidence_tier,retracted FROM articles "
                                    f"WHERE pmid IN ({ph})", ch):
                    t = r["evidence_tier"]
                    out[str(r["pmid"])] = (int(t) if t is not None else 1,
                                           bool(r["retracted"]))
            return out
    except NotFound:
        return None


def _evidence_for(cited, tiers) -> Evidence:
    """Evidence for one genotype/genoset from its cited PMIDs and the tier map."""
    found = {p: tiers[p] for p in cited if p in tiers}
    usable = {p: t for p, (t, ret) in found.items() if not ret}
    r = len(found) - len(usable)
    best = max(usable.values()) if usable else None
    pmids = sorted(usable, key=lambda p: (-usable[p], _pmid_sort(p)))
    return Evidence(grade=_grade_from_tiers(list(usable.values())),
                    basis=_snpedia_basis(len(cited), len(found), r, best), pmids=pmids)


def _discover_evidence(rsids, genoset_findings):
    """-> (ev_by_rsid, ev_by_genoset_id, notes). Degrades (grade None, min_evidence not
    applied, a note) when the citation tables or the pubmed tier data are unavailable —
    detected by table/column checks, never by an empty result."""
    if not rsids and not genoset_findings:
        return {}, {}, []
    with closing(config.connect_ro("snpedia")) as sn:
        cite_ok = _has_table(sn, "snpedia_pages") and _has_table(sn, "snpedia_references")
        cited = _findings_pmids(sn, rsids) if (cite_ok and rsids) else {}
    gcited = {}
    if cite_ok and genoset_findings:
        _attach_genoset_content(genoset_findings)  # content is discarded, never emitted
        gcited = {f.id: sorted(set(f.pmids or [])) for f in genoset_findings}
    notes = []
    tiers = None
    if cite_ok:
        allp = {p for v in cited.values() for p in v} | {p for v in gcited.values() for p in v}
        tiers = _pubmed_tier_map(allp)
    if not cite_ok:
        basis = ("citation tables unavailable (snpedia_references / snpedia_pages "
                 "not built)")
        notes.append(basis + "; evidence grades are null and min_evidence was not applied")
    elif tiers is None:
        basis = "evidence tiers unavailable (pubmed.sqlite / evidence_tier not built)"
        notes.append(basis + "; evidence grades are null and min_evidence was not applied")
    if not cite_ok or tiers is None:
        deg = Evidence(grade=None, basis=basis, pmids=[])
        return ({r: deg for r in rsids},
                {f.id: deg for f in genoset_findings}, notes)
    return ({r: _evidence_for(cited.get(r, []), tiers) for r in rsids},
            {f.id: _evidence_for(gcited.get(f.id, []), tiers) for f in genoset_findings},
            notes)


# ─── GWAS Catalog mirror (claim-evidence spec §1.3, §9) ─────────────────────
_GWAS_MAX_STATEMENTS = 3
def _gwas_absent_note() -> str:
    """D30: names the path actually resolved, not a hand-typed `data/gwas.db`. With
    $GWAS_DB set (tests, local runs) the old text sent the reader to a file that was
    never consulted."""
    return (f"GWAS Catalog mirror not built ({config.gwas_db_path()}); SNPedia insights "
            "carry no GWAS statement")


def _gwas_unreadable_note(cls_name) -> str:
    return (f"GWAS Catalog mirror unreadable ({cls_name}); SNPedia insights carry no "
            "GWAS statement")


def _gwas_basis(trait, publications, best_p, release) -> str:
    """Spec §2, verbatim. "Distinct publications" is deliberate: counting PMIDs measures
    distinct reports, not independent samples (consortium re-analyses share cohorts)."""
    return (f"{_CLAIM_PREFIX}GWAS Catalog (release {release}) reports this variant "
            f"associated with {trait} at p < 5e-8 in {publications} distinct "
            f"publications (best p {best_p}); this grades that association, not the "
            "SNPedia summary above; the reported allele and direction are not used")


def _gwas_select(gw, rsids) -> dict:
    """Indexed `rsid IN (...)` lookups on gwas_assoc, chunked. -> rsid -> [sqlite3.Row]."""
    out: dict = {}
    for i in range(0, len(rsids), 900):
        ch = rsids[i:i + 900]
        ph = ",".join("?" * len(ch))
        for r in gw.execute("SELECT rsid,efo_id,trait,n_pmids,best_mlog,best_p FROM "
                            f"gwas_assoc WHERE rsid IN ({ph})", ch):
            out.setdefault(r["rsid"], []).append(r)
    return out


def _gwas_for_rsids(rsids):
    """-> ({rsid -> [GwasStatement]}, note | None) for the replicated associations of
    `rsids`. NEVER raises into `discover`: an absent or broken mirror only costs the
    statements and says so in a note (spec §1.3). A direct rsID hit always wins over an
    alias (the mirror's alias table can carry a merged dbSNP id)."""
    want = sorted({r for r in rsids if r})
    if not want:
        return {}, None
    try:
        with closing(config.connect_ro("gwas")) as gw:
            rel = gw.execute("SELECT value FROM gwas_meta WHERE key='release'").fetchone()
            if rel is None:
                raise KeyError("release")
            release = rel[0]
            rows = _gwas_select(gw, want)
            missing = [r for r in want if r not in rows]
            alias = {}
            for i in range(0, len(missing), 900):
                ch = missing[i:i + 900]
                ph = ",".join("?" * len(ch))
                for r in gw.execute("SELECT alias,rsid FROM gwas_rsid_alias WHERE "
                                    f"alias IN ({ph})", ch):
                    alias[r["alias"]] = r["rsid"]
            by_target = _gwas_select(gw, sorted(set(alias.values()))) if alias else {}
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


@dataclass
class _Cand:
    """One genotype/genoset candidate on its way from grading to the envelope."""
    kind: str                       # "genotype" | "genoset"
    id: str
    title: str
    evidence: Evidence
    magnitude: float | None
    repute: str | None
    gene: str | None = None
    genotype: str | None = None
    finding: Finding | None = None
    rarity: Rarity | None = None
    caveats: list = field(default_factory=list)
    call: CallQuality | None = None
    clump_size: int = 1
    # The SNPedia blurb (genotype) or the genoset summary: `_sensitivity` reads it, and it
    # is not recoverable from the finished Insight (there it is folded into `title`).
    summary: str | None = None
    associations: list = field(default_factory=list)   # GwasStatement; genotypes only

    @property
    def low_conf(self) -> bool:
        return bool(self.call and self.call.low_confidence)

    @property
    def grade_ord(self) -> int:
        g = self.evidence.grade
        return _GRADE_ORDER[g] if g else _GRADE_NULL


def _lens_key(lens, c):
    """Total order per lens (low-confidence calls last, then the lens keys, ending in id)."""
    mag = -(c.magnitude or 0.0)
    if lens == "surprising":
        return (c.low_conf, c.rarity.genotype_freq, c.grade_ord, mag, c.id)
    if lens == "good_news":
        return (c.low_conf, c.grade_ord, mag, c.id)
    return (c.low_conf, mag, c.grade_ord, c.id)       # risks


def _withheld_note(n, min_evidence) -> str:
    """D30: the suggested bar is the NEXT LOWER grade, not a hard-coded 'C'. At
    min_evidence='A' the old text told the caller to pass 'C', skipping 'B'; at 'C' it
    suggested 'C', which changes nothing. 'D' admits nothing below it, so no caller ever
    reaches this with 'D' (every grade is A-D and a null grade is never filtered)."""
    return (f"{n} more candidates graded below {min_evidence} were withheld; "
            f"pass min_evidence='{_LOWER_GRADE[min_evidence]}' to include them")


def _shortfall(notes, shortfall, text):
    """Append a SHORTFALL note (one about this lens's own page: how many were withheld,
    or that it found nothing) to both lists. `highlights` and `actionable` drop exactly
    these, because each is computed against the source's own limit=25 list rather than
    the deck's page, and replace them with their own counts (spec §6 step 8)."""
    notes.append(text)
    shortfall.append(text)


@dataclass
class _LensResult:
    insights: list
    total_matches: int
    withheld_below_evidence: int
    notes: list
    # The subset of `notes` appended through `_shortfall`: a lens's own "withheld ...
    # pass min_evidence=" / "no candidates for lens X" / panel-has-no-valid-entries
    # notes. `highlights` and `actionable` DROP these (they are computed against the
    # source's own limit=25 list, not the deck's page) and keep everything else, which is
    # a degradation note. Classification is structural, never a substring match on text.
    shortfall_notes: list = field(default_factory=list)
    # Set by `_discover_fun` when the panel itself is unusable: the deck then reports one
    # "fun source unavailable" note instead of the lens's own wording, and suppresses its
    # empty-deck note (spec §6 step 3).
    unavailable: str | None = None
    # The GWAS mirror note (spec §1.3), kept OUT of `notes` so `highlights` can emit it
    # once even though two of its sources look the mirror up.
    gwas_note: str | None = None
    # D42: the ids whose text read as medicine advice, so the SINGLE-LENS path can name
    # them. The decks do not name them: `surprising` and `good_news` read the same
    # candidates, so a note carrying ids would differ between the two sources and defeat
    # `_deck_notes`'s de-duplication, printing the hold-back twice.
    medicine_withheld_ids: list = field(default_factory=list)
    # D30: the IDS withheld below `min_evidence`, not just how many. `surprising` and
    # `good_news` grade the SAME SNPedia candidates, so summing the per-source counts
    # reported one rsID twice; the deck counts distinct ids instead. `None` means the
    # source reports no ids and the deck must fall back to its count.
    withheld_ids: list | None = None


@dataclass
class _PrsResult(_LensResult):
    base_rate: BaseRate | None = None


def _drill_next(c, evidence_pmids, pop) -> list:
    nxt = []
    if c.kind == "genotype":
        arg = f", population={pop!r}" if pop else ""
        nxt.append(f"query_findings(rsid={c.id!r}{arg})")
    if evidence_pmids:
        nxt.append(f"search_literature(pmid={evidence_pmids[0]!r})")
    return nxt


def _cand_insight(c, lens, pop) -> Insight:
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
        genotype=c.genotype, direction=_direction(c.repute), magnitude=c.magnitude,
        rarity=c.rarity, evidence=evidence, call=c.call, caveats=caveats,
        actionability=_actionability("snpedia"),
        sensitivity=_sensitivity("snpedia", title=c.title, gene=c.gene, rsid=c.id,
                                 summary=c.summary,
                                 gwas_traits=[a.trait for a in c.associations]),
        clump_size=c.clump_size, next=_drill_next(c, c.evidence.pmids, pop))


def _discover_genotype_lenses(lens, min_evidence, pop, has_pf, limit, offset):
    repute = {"surprising": None, "good_news": "Good", "risks": "Bad"}[lens]
    pairs, blocks, _ = _carried_genotypes(
        None, None, None, _DISCOVER_MIN_MAGNITUDE, None, repute)
    genosets = ([] if lens == "surprising" else
                _genoset_findings(_DISCOVER_MIN_MAGNITUDE, None, repute, None))
    rar = (_discover_rarity(pairs, pop) if (pop and has_pf and pairs)
           else [(None, None)] * len(pairs))
    cands = []
    for (f, row), (rarity, rcav) in zip(pairs, rar):
        if lens == "surprising" and not (
                rarity and 0 < rarity.genotype_freq < _DISCOVER_RARE_FREQ):
            continue
        keys = row.keys()
        dp = row["dp"] if "dp" in keys else None
        gq = row["gq"] if "gq" in keys else None
        filt = row["filter"] if "filter" in keys else None
        low = _low_confidence(dp, gq, filt)
        caveats = ([rcav] if rcav else []) + (["low_confidence_call"] if low else [])
        cands.append(_Cand(
            kind="genotype", id=f.id, title=_genotype_title(f.gene, f.id, f.genotype,
                                                           f.summary),
            evidence=None, magnitude=f.magnitude, repute=f.repute, gene=f.gene,
            genotype=f.genotype, finding=f, rarity=rarity, caveats=caveats,
            summary=f.summary,
            call=CallQuality(dp=dp, gq=gq, filter=filt, low_confidence=low)))
    gs_by_id = {g.id: g for g in genosets}
    for g in genosets:
        cands.append(_Cand(kind="genoset", id=g.id, title=_genoset_title(g.summary, g.id),
                           evidence=None, magnitude=g.magnitude, repute=g.repute,
                           summary=g.summary))
    ev_rs, ev_gs, notes = _discover_evidence(
        sorted({c.id for c in cands if c.kind == "genotype"}),
        [gs_by_id[c.id] for c in cands if c.kind == "genoset"])
    for c in cands:
        c.evidence = (ev_rs if c.kind == "genotype" else ev_gs)[c.id]
    # min_evidence: keep grade >= it; a null grade (degraded) is never filtered.
    bar = _GRADE_ORDER[min_evidence]
    kept = [c for c in cands if c.evidence.grade is None or _GRADE_ORDER[c.evidence.grade] <= bar]
    withheld = len(cands) - len(kept)
    kept_ids = {id(c) for c in kept}
    withheld_ids = [c.id for c in cands if id(c) not in kept_ids]
    # D34: the medicine check runs HERE, before clumping, ordering and paging, so a
    # withheld item neither shortens the page nor is counted in `total_matches`. It is
    # deliberately after the min_evidence filter: an item below the bar is already out,
    # and counting it twice would make the two notes disagree.
    med_ids: list = []                                   # D42
    kept = _withhold_medicine_candidates(kept, notes, "snpedia", med_ids)
    # One lead per clump (the lens's best, not the highest magnitude); genosets unclumped.
    geno = [c for c in kept if c.kind == "genotype"]
    _assign_clumps([c.finding for c in geno], blocks)
    groups = {}
    for c in geno:
        groups.setdefault(c.finding.clump_id, []).append(c)
    leads = []
    for members in groups.values():
        lead = min(members, key=lambda c: _lens_key(lens, c))
        lead.clump_size = len(members)
        leads.append(lead)
    ordered = sorted(leads + [c for c in kept if c.kind == "genoset"],
                     key=lambda c: _lens_key(lens, c))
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
    shortfall = []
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
                       shortfall_notes=shortfall, medicine_withheld_ids=med_ids,
                       gwas_note=gwas_note)


def _discover_prs(pop, min_evidence, limit, offset) -> _PrsResult:
    """polygenic_extremes (spec §8). A GenoscopeError from `_polygenic_scores` (no
    prs.db / not precomputed) propagates: the user asked for this lens, so fail loud."""
    out = _polygenic_scores(None, None, None, 0.9, pop, "coverage_desc", 10 ** 9, 0)
    notes = []
    scored = [f for f in out.factors if f.percentile is not None]
    homref = [f for f in scored if "homref_sensitive" in f.caveats]
    scored = [f for f in scored if "homref_sensitive" not in f.caveats]
    if homref:
        notes.append(f"{len(homref)} score(s) flagged homref_sensitive were excluded "
                     "(an extreme percentile there may be an artifact); all were "
                     "extreme (percentile >= 99 or <= 1), so traits_in_tails is "
                     "slightly biased low relative to expected_in_tails and the "
                     "base-rate comparison is slightly conservative")
    grade = {f.score_id: _grade_prs(f.caveats, f.ancestry_flag) for f in scored}
    traits = _collapse_best_per_trait(scored, lambda f: grade[f.score_id])  # (kept, K)
    lo, hi = _DISCOVER_TAIL_PERCENT, 100 - _DISCOVER_TAIL_PERCENT
    tails = [(f, k) for f, k in traits if f.percentile >= hi or f.percentile <= lo]
    n = len(traits)
    expected = n * 2 * _DISCOVER_TAIL_PERCENT / 100
    base = BaseRate(
        traits_evaluated=n, traits_in_tails=len(tails), expected_in_tails=expected,
        tail_percent=_DISCOVER_TAIL_PERCENT,
        statement=(f"{len(tails)} of {n} traits are in the top/bottom "
                   f"{_DISCOVER_TAIL_PERCENT:g}% of the reference distribution; about "
                   f"{expected:.1f} would be expected for anyone by chance (more if "
                   "scores are correlated). Being extreme on some traits is normal."))
    bar = _GRADE_ORDER[min_evidence]
    eligible = [(f, k) for f, k in tails if _GRADE_ORDER[grade[f.score_id]] <= bar]
    withheld = [(f, k) for f, k in tails if _GRADE_ORDER[grade[f.score_id]] > bar]
    eligible.sort(key=lambda fk: (-abs(fk[0].percentile - 50),
                                  _GRADE_ORDER[grade[fk[0].score_id]], fk[0].score_id))
    # D34: before `total` and before the slice. A polygenic insight renders its trait
    # name and a percentile sentence, so only the trait text can carry advice.
    med_ids: list = []                                           # D42
    dropped_adv = [fk for fk in eligible
                   if _medicine_advice_text(fk[0].trait_reported, fk[0].trait_efo)]
    if dropped_adv:
        for f, _k in dropped_adv:
            _log.warning("withheld score %s: trait text reads as medicine advice",
                         f.score_id)
        eligible = [fk for fk in eligible if fk not in dropped_adv]
        notes.append(_medicine_withhold_note(len(dropped_adv), {"pgs_catalog"}))
        med_ids += [f.score_id for f, _k in dropped_adv]         # D42
        if not eligible:
            # D40. `base_rate` describes the evaluated set and survives an empty page in
            # general (a tightened bar keeps it: see `test_afr_on_eur_only_panel_...`).
            # This case is different: the filter has removed the very traits the base rate
            # would be read against, and the response must not carry a lifetime risk for
            # traits it has decided not to name.
            base = None
    total = len(eligible)
    insights = []
    for f, k in eligible[offset:offset + limit]:
        p = f.percentile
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
                     reference_population=f.reference_population),
            percentile=p, raw_score=f.raw_score,
            rarity=Rarity(population=f.reference_population, genotype_freq=None,
                          phrase=_prs_rarity_phrase(p, f.reference_population)),
            evidence=Evidence(grade=grade[f.score_id],
                              basis=_SCORE_PREFIX + _prs_basis(
                                  f.coverage, f.caveats, f.ancestry_flag,
                                  f.validation, _pop_known(pop)),
                              pmids=[]),
            actionability=_actionability("pgs_catalog"),
            sensitivity=_sensitivity("pgs_catalog",
                                     title=_prs_title(f.trait_reported, f.trait_efo,
                                                      f.score_id),
                                     summary=f.trait_reported),
            caveats=caveats, next=nxt))
    shortfall = []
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
        _shortfall(notes, shortfall,
                   "no candidates for lens 'polygenic_extremes': no trait in a tail")
    for n in (_PERF_MISSING_NOTE, _PERF_UNREADABLE_NOTE):
        if n in out.notes:   # grading happened without the validation signal
            notes.append(n)
    return _PrsResult(insights, total, len(withheld), notes,
                      withheld_ids=[f.score_id for f, _ in withheld],
                      shortfall_notes=shortfall, medicine_withheld_ids=med_ids,
                      base_rate=base)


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
# D14 puts the prescriber clause in `why`, not only in `caveats`: a client that shows only
# `title` and `why` must still show it.
# D24: the level is stated PER DRUG. The old template put the best level on every drug in
# the list, so "guidance (level A) for amitriptyline, brivaracetam, citalopram ..." was
# false for each level-B drug in it, and `basis` repeated the same claim.
_PGX_WHY = ("{phenotype} for {gene}; CPIC has prescribing guidance at {levels}; raise it "
            "with a prescriber or pharmacist before or when one of them is prescribed")
_PGX_BASIS = ("CPIC guidance for {n} gene-drug pair(s) ({counts}); grades the guideline, "
              "not this genotype call")
_PGX_PLACEHOLDERS = ("{gene}", "{phenotype}", "{levels}", "{counts}", "{n}")
_PGX_NOT_A_PRESCRIPTION = "this is not a prescribing instruction"
# D23(b): said on the insight itself, not only in the response notes.
_PGX_OTHER_GENE_RE = re.compile(r"; see the ([^;]*?) result in this response")
_PGX_ASSUMED_CAVEAT = ("phenotype_from_assumed_reference: no site of this gene was "
                       "measured in this upload; the result is read from the absence of "
                       "variant rows, so it is not graded A and names no action")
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
        from . import pgx               # function-local: pgx imports .tools
        names = sorted(pgx.NOT_CALLABLE)
    except Exception:                   # noqa: BLE001 — a note must never fail a call
        _log.exception("pharmacogenomics not-callable list unavailable")
        return _PGX_GAP_FALLBACK
    if not names:
        return _PGX_GAP_FALLBACK
    return (f"{len(names)} gene(s) with CPIC guidance are not called by this server at "
            f"all ({', '.join(names)}); pharmacogenomics() says why for each")


def _pgx_drug_list(drugs) -> str:
    shown = ", ".join(drugs[:_PGX_MAX_DRUGS])
    extra = len(drugs) - _PGX_MAX_DRUGS
    return f"{shown} and {extra} more" if extra > 0 else shown


def _pgx_level_phrase(pairs) -> str:
    """D24: the level PER DRUG, never the best level applied to all. "level A for
    amitriptyline, brivaracetam, citalopram ... and 10 more" was false for every level-B
    drug in that list. -> "A for x and y; B for z", capped like the old drug list, with
    the best level first."""
    by_level: dict = {}
    for d in pairs:
        by_level.setdefault(d.level, set()).add(d.drug)
    parts = []
    for level in sorted(by_level, key=lambda v: _PGX_LEVEL_RANK[v]):
        parts.append(f"{level} for {_pgx_drug_list(sorted(by_level[level]))}")
    return "; ".join(parts)


def _pgx_level_counts(pairs) -> str:
    """D24 for `basis`: the pair count AT EACH LEVEL, best level first."""
    by_level: dict = {}
    for d in pairs:
        by_level.setdefault(d.level, set()).add(d.drug)
    return ", ".join(f"{len(by_level[lv])} at level {lv}"
                     for lv in sorted(by_level, key=lambda v: _PGX_LEVEL_RANK[v]))


def _pgx_modal_allele_phenotype(gd, pgx):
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
    votes: dict = {}
    for pop in sorted({p for f in gd.freq.values() for p in f}):
        best, best_f = None, -1.0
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


def _pgx_insight(g, bundle, pgx) -> Insight | None:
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
    caveats = [f"call_confidence:{g.confidence}", _PGX_NOT_A_PRESCRIPTION]
    # D23(b). A phenotype resting ENTIRELY on assumed-reference sites is an inference from
    # the absence of rows, not a measurement: it never carries grade A and never carries
    # `discuss_with_clinician`, because a card that invites a conversation with a
    # prescriber must rest on something the sequencing actually saw.
    assumed_only = g.sites_measured == 0 and g.sites_assumed > 0
    grade = "B" if (assumed_only or best != "A") else "A"
    if assumed_only:
        caveats.append(_PGX_ASSUMED_CAVEAT)
    # D30: `pharmacogenomics()` says "see the ABCG2 result in this response", which is
    # true there and false here — the deck shows at most one pharmacogene per round and
    # may not show that gene at all. Point at the call that does have it.
    caveats += [_PGX_OTHER_GENE_RE.sub(r"; \1 is reported by pharmacogenomics()", c)
                for c in g.caveats if c not in caveats]
    return Insight(
        id=g.gene, kind="pharmacogene", source="cpic", title=title,
        why=_PGX_WHY.format(phenotype=g.phenotype, gene=g.gene,
                            levels=_pgx_level_phrase(pairs)),
        gene=g.gene,
        evidence=Evidence(grade=grade,
                          basis=_CLAIM_PREFIX + _PGX_BASIS.format(
                              counts=_pgx_level_counts(pairs), n=len(pairs)),
                          pmids=[]),
        actionability="none" if assumed_only else _actionability("cpic"),
        sensitivity=_sensitivity("cpic", title=title, gene=g.gene),
        caveats=caveats, next=[f'pharmacogenomics(gene="{g.gene}")'])


def _discover_pgx(min_evidence) -> _LensResult:
    """At most one insight per gene, from ONE `pharmacogenomics()` evaluation (no new
    genome work). A `GenoscopeError` (bundle unavailable, genome error) propagates: the
    deck turns it into one "source unavailable" note, never a partial insight."""
    from . import pgx                   # function-local: pgx imports .tools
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
    notes: list = []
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
    bar = _GRADE_ORDER[min_evidence]
    kept = sorted((i for i in cands if _GRADE_ORDER[i.evidence.grade] <= bar),
                  key=lambda i: (_GRADE_ORDER[i.evidence.grade], i.id))
    # `withheld_below_evidence` is measured HERE, before the medicine filter, so the two
    # reasons stay separate: an item the filter removes has its own note, and counting it
    # under the evidence bar as well would make the two notes disagree about the same card
    # (the same ordering as `_discover_genotype_lenses`).
    below_bar = [i.id for i in cands if _GRADE_ORDER[i.evidence.grade] > bar]
    med_ids: list = []                                   # D42
    kept = _withhold_medicine_advice(kept, notes, med_ids)  # D34, before the deck pages
    # total_matches is the count AFTER the min_evidence filter, as every other source
    # reports it (`total = len(ordered)` / `len(eligible)` / `len(ranked)`).
    return _LensResult(kept, len(kept), len(below_bar), notes,
                       withheld_ids=below_bar, medicine_withheld_ids=med_ids)


# ─── fun lens: curated traits panel (fun-traits spec) ────────────────────────
_PANEL_PATH = os.path.join(os.path.dirname(__file__), "traits_panel.json")
_PANEL_CACHE = None             # the cached _Panel; tests reset it
_REF_MISMATCH_LOGGED = set()    # trait ids already logged for ref_mismatch (per process)
_WGS_MIN_VARIANTS = 2_000_000   # "looks like a whole genome": total variant rows at least this
_ASSUMED_REF_MIN_FREQ = 0.02    # below this (ref;ref) frequency a missing row is not read as reference
_FUN_CATEGORIES = ("taste_food", "senses", "sleep", "sport", "appearance", "metabolism",
                   "immunity", "blood_group")
_FUN_POPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
_FUN_CLASSES = ("hom_ref", "het", "hom_alt")
_FUN_TRAIT_KEYS = {"id", "title", "category", "gene", "snp", "outcomes", "self_check",
                   "evidence", "populations", "caveats", "curator_note"}
_FUN_REQUIRED_KEYS = ("id", "title", "category", "snp", "outcomes", "self_check",
                      "evidence", "populations", "caveats")
_FUN_SNP_KEYS = ("rsid", "chrom", "pos", "ref", "alt", "strand")
_FUN_EVIDENCE_KEYS = ("grade", "basis", "pmids")
_FUN_OUTCOME_KEYS = ("label", "sentence")
_FUN_ID = re.compile(r"[a-z][a-z0-9_]{2,40}")
_FUN_RSID = re.compile(r"rs[0-9]+")
_FUN_CHROMS = {str(i) for i in range(1, 23)}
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
_PLACEHOLDER_ALTS = {".", "<NON_REF>", "<*>"}
# multi-site models (traits-v2 spec)
_INDEL_EVIDENCE_MIN = 10_000    # indel rows a genome must store before indel sites are read
_MODEL_OVERLAP_WINDOW = 1000    # rows starting this far upstream of a site are still looked at
_FUN_MODEL_UNDETERMINED_ORDER = _FUN_UNDETERMINED_ORDER + ("no_indel_evidence",
                                                           "all_sites_assumed")
_FUN_MODEL_KEYS = {"id", "title", "category", "gene", "sites", "counters", "rule",
                   "pre_checks", "outcomes", "self_check", "evidence", "populations",
                   "caveats", "curator_note"}
_FUN_MODEL_REQUIRED = ("id", "title", "category", "sites", "counters", "rule", "outcomes",
                       "self_check", "evidence", "populations", "caveats")
_FUN_MODEL_SITE_KEYS = ("rsid", "chrom", "pos", "ref", "alt", "strand", "role")
_FUN_RULE_KEYS = {"lookup": {"type", "counters", "rows", "default"},
                  "thresholds": {"type", "counter", "bands"},
                  "any_allele": {"type", "counter", "present", "absent"}}
_FUN_ROW_KEYS = {"when", "outcome", "outcome_if_ancestry", "note"}
_FUN_MODEL_OUTCOME_KEYS = {"label", "sentence", "indeterminate"}
_FUN_MAX_POS = 2 ** 31          # site positions must stay far below SQLite's integer range
_ANCESTRY_DECISIVE_MIN = 0.99   # see `_ancestry_decisive`
_ANCESTRY_DECISIVE_MAX_AFR = 0.01
_FUN_COUNTER_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,15}")
_FUN_OUTCOME_KEY = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,30}")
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


@dataclass
class _Panel:
    traits: list      # validated trait dicts in file order, each with `file_index`
    skipped: list     # [(id_or_#index, reason)]
    fatal: str | None
    models: list = field(default_factory=list)   # validated model dicts, `file_index` after traits


def _nonblank(s, maxlen=None) -> bool:
    """String rule: non-empty after strip, length measured on the stripped string."""
    return (isinstance(s, str) and bool(s.strip())
            and (maxlen is None or len(s.strip()) <= maxlen))


def _validate_common_tail(entry):
    """Checks shared by traits and models, in order -> first failing token | None."""
    sc = entry["self_check"]
    if not (_nonblank(sc, 160) and sc.strip().endswith("?")):
        return "bad_self_check"
    ev = entry["evidence"] if isinstance(entry["evidence"], dict) else {}
    if ev.get("grade") not in ("A", "B") or not isinstance(ev.get("grade"), str):
        return "bad_grade"
    if not _nonblank(ev.get("basis")):
        return "bad_basis"
    pm = ev.get("pmids")
    if not (isinstance(pm, list) and pm and len(set(map(str, pm))) == len(pm)
            and all(isinstance(p, str) and re.fullmatch(r"[0-9]+", p) for p in pm)):
        return "bad_pmids"
    pops = entry["populations"]
    if not (isinstance(pops, list) and pops and len(set(map(str, pops))) == len(pops)
            and all(isinstance(p, str) and p in _FUN_POPS for p in pops)):
        return "bad_populations"
    cv = entry["caveats"]
    if not (isinstance(cv, list) and cv and all(_nonblank(c) for c in cv)):
        return "bad_caveats"
    if "curator_note" in entry and not _nonblank(entry["curator_note"]):
        return "bad_curator_note"
    return None


def _validate_trait(entry, file_index):
    """-> (trait dict | None, reason | None); reason is the first failing rule."""
    if not isinstance(entry, dict):
        return None, "not_object"
    nested = [(entry.get("snp"), _FUN_SNP_KEYS), (entry.get("evidence"), _FUN_EVIDENCE_KEYS)]
    outs = entry.get("outcomes")
    if isinstance(outs, dict):
        nested.append((outs, _FUN_CLASSES))
        nested += [(o, _FUN_OUTCOME_KEYS) for o in outs.values()]
    if (set(entry) - _FUN_TRAIT_KEYS
            or any(isinstance(o, dict) and set(o) - set(keys) for o, keys in nested)):
        return None, "unknown_key"
    if any(k not in entry for k in _FUN_REQUIRED_KEYS):
        return None, "missing_key"
    if not (isinstance(entry["id"], str) and _FUN_ID.fullmatch(entry["id"])):
        return None, "bad_id"
    if not _nonblank(entry["title"], 80):
        return None, "bad_title"
    if entry["category"] not in _FUN_CATEGORIES or not isinstance(entry["category"], str):
        return None, "bad_category"
    if "gene" in entry and not _nonblank(entry["gene"]):
        return None, "bad_gene"
    snp = entry["snp"] if isinstance(entry["snp"], dict) else {}
    if not (isinstance(snp.get("rsid"), str) and _FUN_RSID.fullmatch(snp["rsid"])):
        return None, "bad_snp.rsid"
    if not (isinstance(snp.get("chrom"), str) and snp["chrom"] in _FUN_CHROMS):
        return None, "bad_snp.chrom"
    if not (type(snp.get("pos")) is int and 0 < snp["pos"] < _FUN_MAX_POS):
        return None, "bad_snp.pos"
    if not (isinstance(snp.get("ref"), str) and snp["ref"] in ("A", "C", "G", "T")):
        return None, "bad_snp.ref"
    if (not (isinstance(snp.get("alt"), str) and snp["alt"] in ("A", "C", "G", "T"))
            or snp["alt"] == snp["ref"]):
        return None, "bad_snp.alt"
    if snp.get("strand") != "+":
        return None, "bad_snp.strand"
    outcomes = entry["outcomes"] if isinstance(entry["outcomes"], dict) else {}
    for cls in _FUN_CLASSES:
        o = outcomes.get(cls)
        if not (isinstance(o, dict) and _nonblank(o.get("label"), 40)
                and _nonblank(o.get("sentence"), 220)
                and o["sentence"].strip().endswith(".")):
            return None, f"bad_outcomes.{cls}"
    reason = _validate_common_tail(entry)
    if reason:
        return None, reason
    return {**entry, "file_index": file_index}, None


def _is_int(v) -> bool:
    return type(v) is int


def _validate_model_site(site) -> str | None:
    """-> token | None for one model site (keys already checked for unknowns)."""
    if not (isinstance(site.get("rsid"), str) and _FUN_RSID.fullmatch(site["rsid"])):
        return "bad_site.rsid"
    if not (isinstance(site.get("chrom"), str) and site["chrom"] in _FUN_CHROMS):
        return "bad_site.chrom"
    if not (_is_int(site.get("pos")) and 0 < site["pos"] < _FUN_MAX_POS):
        return "bad_site.pos"
    ref, alt = site.get("ref"), site.get("alt")
    bases = lambda a: (isinstance(a, str) and 1 <= len(a) <= 50 and set(a) <= set("ACGT"))
    if not bases(ref):
        return "bad_site.ref"
    if not bases(alt) or alt == ref:
        return "bad_site.alt"
    if len(ref) > 1 or len(alt) > 1:                  # indel site: anchored, unequal length
        if ref[0] != alt[0] or len(ref) == len(alt):
            return "bad_site.alt"
    if site.get("strand") != "+":
        return "bad_site.strand"
    if "role" in site and not _nonblank(site["role"]):
        return "bad_site.role"
    return None


def _validate_model_counters(counters, rsids) -> str | None:
    if not (isinstance(counters, list) and counters):
        return "bad_counters"
    names, covered = set(), set()
    for c in counters:
        if not (isinstance(c, dict) and isinstance(c.get("name"), str)
                and _FUN_COUNTER_NAME.fullmatch(c["name"]) and c["name"] not in names
                and isinstance(c.get("terms"), list) and c["terms"]):
            return "bad_counters"
        names.add(c["name"])
        in_counter = set()
        for t in c["terms"]:
            if not (isinstance(t, dict) and isinstance(t.get("site"), str)
                    and t["site"] in rsids and t["site"] not in in_counter
                    and t.get("allele") in ("alt", "ref")):
                return "bad_counters"
            in_counter.add(t["site"])
        covered |= in_counter
    return None if covered == rsids else "bad_counters"


def _validate_model_rule(rule, model) -> str | None:
    """Rule structure and outcome references; first failing token wins."""
    counters = {c["name"]: 2 * len(c["terms"]) for c in model["counters"]}
    outcomes = model["outcomes"] if isinstance(model["outcomes"], dict) else {}
    rtype = rule.get("type") if isinstance(rule, dict) else None
    if not isinstance(rtype, str) or rtype not in _FUN_RULE_KEYS:
        return "bad_rule.type"
    refs = []       # well-typed outcome references, checked against `outcomes` below
    if rtype == "lookup":
        names = rule.get("counters")
        if not (isinstance(names, list) and names and len(set(map(str, names))) == len(names)
                and all(isinstance(n, str) and n in counters for n in names)):
            return "bad_rule.counters"
        rows = rule.get("rows")
        if not isinstance(rows, list):
            return "bad_rule.rows"
        seen = set()
        for r in rows:
            if not isinstance(r, dict):
                return "bad_rule.rows"
            when = r.get("when")
            if not (isinstance(when, list) and len(when) == len(names)
                    and all(_is_int(v) and 0 <= v <= counters[n]
                            for v, n in zip(when, names))
                    and tuple(when) not in seen):
                return "bad_rule.rows"
            seen.add(tuple(when))
            if not isinstance(r.get("outcome"), str):
                return "bad_rule.rows"
            refs.append(r["outcome"])
            if "note" in r and not _nonblank(r["note"]):
                return "bad_rule.rows"
            if "outcome_if_ancestry" in r:
                oa = r["outcome_if_ancestry"]
                if not (isinstance(oa, dict) and oa
                        and all(k in _FUN_POPS or k == "unknown" for k in oa)
                        and all(isinstance(v, str) for v in oa.values())):
                    return "bad_rule.rows"
                refs += list(oa.values())
        if not isinstance(rule.get("default"), str):
            return "bad_rule.default"
        refs.append(rule["default"])
    else:
        if not (isinstance(rule.get("counter"), str) and rule["counter"] in counters):
            return "bad_rule.counter"
        if rtype == "thresholds":
            bands = rule.get("bands")
            if not (isinstance(bands, list) and bands
                    and all(isinstance(b, dict) and _is_int(b.get("min"))
                            and isinstance(b.get("outcome"), str) for b in bands)):
                return "bad_rule.bands"
            mins = [b["min"] for b in bands]
            if (mins[0] != 0 or any(a >= b for a, b in zip(mins, mins[1:]))
                    or mins[-1] > counters[rule["counter"]]):
                return "bad_rule.bands"
            refs += [b["outcome"] for b in bands]
        else:
            for k in ("present", "absent"):
                if not isinstance(rule.get(k), str):
                    return "bad_rule.outcome"
                refs.append(rule[k])
    if any(r not in outcomes for r in refs):
        return "bad_rule.outcome"
    if set(outcomes) - set(refs):
        return "bad_rule.unused_outcome"
    return None


def _validate_model(entry, file_index):
    """-> (model dict | None, reason | None); same contract as `_validate_trait`."""
    if not isinstance(entry, dict):
        return None, "not_object"
    nested = [(entry.get("evidence"), set(_FUN_EVIDENCE_KEYS))]
    for s in (entry.get("sites") if isinstance(entry.get("sites"), list) else []):
        nested.append((s, set(_FUN_MODEL_SITE_KEYS)))
    for c in (entry.get("counters") if isinstance(entry.get("counters"), list) else []):
        nested.append((c, {"name", "terms"}))
        for t in (c.get("terms") if isinstance(c, dict) and isinstance(c.get("terms"), list)
                  else []):
            nested.append((t, {"site", "allele"}))
    rule = entry.get("rule")
    if isinstance(rule, dict):
        rt = rule.get("type")
        nested.append((rule, _FUN_RULE_KEYS.get(rt, set().union(*_FUN_RULE_KEYS.values()))
                       if isinstance(rt, str) else set().union(*_FUN_RULE_KEYS.values())))
        for r in (rule.get("rows") if isinstance(rule.get("rows"), list) else []):
            nested.append((r, _FUN_ROW_KEYS))
        for b in (rule.get("bands") if isinstance(rule.get("bands"), list) else []):
            nested.append((b, {"min", "outcome"}))
    for p in (entry.get("pre_checks") if isinstance(entry.get("pre_checks"), list) else []):
        nested.append((p, {"type"}))
    outs = entry.get("outcomes")
    if isinstance(outs, dict):
        nested += [(o, _FUN_MODEL_OUTCOME_KEYS) for o in outs.values()]
    if (set(entry) - _FUN_MODEL_KEYS
            or any(isinstance(o, dict) and set(o) - keys for o, keys in nested)):
        return None, "unknown_key"
    if any(k not in entry for k in _FUN_MODEL_REQUIRED):
        return None, "missing_key"
    if not (isinstance(entry["id"], str) and _FUN_ID.fullmatch(entry["id"])):
        return None, "bad_id"
    if not _nonblank(entry["title"], 80):
        return None, "bad_title"
    if not isinstance(entry["category"], str) or entry["category"] not in _FUN_CATEGORIES:
        return None, "bad_category"
    if "gene" in entry and not _nonblank(entry["gene"]):
        return None, "bad_gene"
    sites = entry["sites"]
    if not (isinstance(sites, list) and 2 <= len(sites) <= 8
            and all(isinstance(s, dict) for s in sites)
            and (lambda ids: len(set(ids)) == len(ids))(
                [s["rsid"] for s in sites if isinstance(s.get("rsid"), str)])):
        return None, "bad_sites"
    for s in sites:
        for k in _FUN_MODEL_SITE_KEYS[:-1]:
            if k not in s:
                return None, f"bad_site.{k}"
        reason = _validate_model_site(s)
        if reason:
            return None, reason
    spans = [(s["chrom"], s["pos"], s["pos"] + len(s["ref"]) - 1) for s in sites]
    if any(a[0] == b[0] and a[1] <= b[2] and b[1] <= a[2]
           for i, a in enumerate(spans) for b in spans[i + 1:]):
        return None, "overlapping_sites"
    reason = _validate_model_counters(entry["counters"], {s["rsid"] for s in sites})
    if reason:
        return None, reason
    reason = _validate_model_rule(rule, entry)
    if reason:
        return None, reason
    if "pre_checks" in entry:
        pc = entry["pre_checks"]
        if not (isinstance(pc, list)
                and all(isinstance(p, dict) and p.get("type") == "not_all_assumed"
                        for p in pc)):
            return None, "bad_pre_checks"
    outcomes = entry["outcomes"]
    for k, o in outcomes.items():
        if not (_FUN_OUTCOME_KEY.fullmatch(k) and isinstance(o, dict)
                and _nonblank(o.get("label"), 40) and _nonblank(o.get("sentence"), 220)
                and o["sentence"].strip().endswith(".")
                and ("indeterminate" not in o or o["indeterminate"] is True)):
            return None, f"bad_outcomes.{k}"
    if all(o.get("indeterminate") for o in outcomes.values()):
        return None, "bad_outcomes"
    reason = _validate_common_tail(entry)
    if reason:
        return None, reason
    return {**entry, "file_index": file_index}, None


def _load_panel() -> _Panel:
    """Load + validate the panel once per process. Never raises; never run at import."""
    global _PANEL_CACHE
    if _PANEL_CACHE is not None:
        return _PANEL_CACHE
    panel = _read_panel()
    if panel.fatal or panel.skipped:
        _panel_log.error("fun panel problems: fatal=%s skipped=%s", panel.fatal,
                         ", ".join(f"{i}: {r}" for i, r in panel.skipped) or None)
    _PANEL_CACHE = panel
    return panel


def _read_panel() -> _Panel:
    def fatal(msg):
        return _Panel([], [], msg)
    if not os.path.exists(_PANEL_PATH):
        return fatal("traits_panel.json not found")
    try:
        with open(_PANEL_PATH, encoding="utf-8") as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError):
        return fatal("traits_panel.json could not be read")
    try:
        data = json.loads(text)
    except (ValueError, RecursionError):
        return fatal("traits_panel.json is not valid JSON")
    if not isinstance(data, dict) or not isinstance(data.get("traits"), list):
        return fatal("traits_panel.json has the wrong shape (expected an object with a "
                     "traits list)")
    if type(data.get("schema_version")) is not int or data["schema_version"] != 2:
        return fatal("unsupported schema_version (expected 2)")
    if data.get("build") != "GRCh37":
        return fatal("unsupported build (expected GRCh37)")
    raw_models = data.get("models", [])
    if not isinstance(raw_models, list):
        return fatal("traits_panel.json has the wrong shape (expected an object with a "
                     "traits list)")
    if not data["traits"] and not raw_models:
        return fatal("traits_panel.json has no traits")
    traits, models, skipped = [], [], []
    seen_id, seen_rsid, seen_site = set(), set(), set()
    for i, entry in enumerate(data["traits"]):
        t, reason = _validate_trait(entry, i)
        if t is not None:       # duplicates: first valid entry in file order wins
            site = (t["snp"]["chrom"], t["snp"]["pos"])
            if t["id"] in seen_id:
                t, reason = None, "duplicate_id"
            elif t["snp"]["rsid"] in seen_rsid:
                t, reason = None, "duplicate_rsid"
            elif site in seen_site:
                t, reason = None, "duplicate_site"
        if t is None:
            tid = entry.get("id") if isinstance(entry, dict) else None
            skipped.append((tid if _nonblank(tid) else f"#{i}", reason))
            continue
        seen_id.add(t["id"]); seen_rsid.add(t["snp"]["rsid"])
        seen_site.add((t["snp"]["chrom"], t["snp"]["pos"]))
        traits.append(t)
    for i, entry in enumerate(raw_models):
        m, reason = _validate_model(entry, len(data["traits"]) + i)
        if m is not None:       # a duplicating model is skipped whole and adds nothing
            sites = [(s["chrom"], s["pos"]) for s in m["sites"]]
            if m["id"] in seen_id:
                m, reason = None, "duplicate_id"
            elif any(s["rsid"] in seen_rsid for s in m["sites"]):
                m, reason = None, "duplicate_rsid"
            elif any(s in seen_site for s in sites):
                m, reason = None, "duplicate_site"
        if m is None:
            mid = entry.get("id") if isinstance(entry, dict) else None
            skipped.append((mid if _nonblank(mid) else f"#m{i}", reason))
            continue
        seen_id.add(m["id"]); seen_rsid.update(s["rsid"] for s in m["sites"])
        seen_site.update(sites)
        models.append(m)
    return _Panel(traits, skipped, None, models)


def _looks_like_wgs(conn) -> bool:
    """Whole-genome-like upload: >= _WGS_MIN_VARIANTS rows (meta.total_variants when it
    holds a valid non-negative integer, else a count bounded at that threshold) AND every
    autosome has a row. The count stops at the threshold because the question is only
    whether the row count reaches it, and counting all 85 million rows of a real genome to
    answer it is a full table scan (D28)."""
    total = None
    if _has_table(conn, "meta"):
        r = conn.execute("SELECT value FROM meta WHERE key='total_variants'").fetchone()
        if r is not None and re.fullmatch(r"[0-9]+", str(r[0]).strip()):
            total = int(str(r[0]).strip())
    if total is None:
        total = conn.execute("SELECT count(*) FROM (SELECT 1 FROM variants LIMIT ?)",
                             (_WGS_MIN_VARIANTS,)).fetchone()[0]
    if total < _WGS_MIN_VARIANTS:
        return False
    return all(conn.execute("SELECT 1 FROM variants WHERE chrom IN (?, ?) LIMIT 1",
                            (str(c), f"chr{c}")).fetchone() is not None
               for c in range(1, 23))


def _classify_site_row(row, snp) -> str:
    """-> 'ignore' | 'match' | 'ref_mismatch' | 'unexpected_allele'. Evaluation order is
    5a, 1, 4, 2, 3, 5 (spec "Genotype determination"); the first rule that applies wins."""
    ref = snp["ref"]
    R = (row["ref"] or "").upper()
    A = (row["alt"] or "").upper()
    if "," in A:                                          # 5a: unsplit multi-allelic ALT
        return "unexpected_allele"
    if (len(R) == 1 and R in "ACGT" and R != ref) or (len(R) > 1 and R[0] != ref):
        return "ref_mismatch"                             # 1: panel ref/strand is wrong
    if R == ref and ((len(A) == 1 and A in "ACGT") or A in _PLACEHOLDER_ALTS):
        return "match"                                    # 4: substitution or placeholder
    if R[:1] == ref:
        if A == "*":                                      # 2: spanning deletion
            return "unexpected_allele"
        if A and ((len(R) > 1 and A[0] != R[0])
                  or (len(R) == 1 and len(A) > 1 and A[0] != R[0])):
            return "unexpected_allele"                    # 2: MNV / complex row
        if A and A[0] == R[0] and (len(R) > 1 or len(A) > 1):
            return "ignore"                               # 3: anchored indel
    return "unexpected_allele"                            # 5: catch-all


def _site_rows(gn, snp):
    c = snp["chrom"]
    dpgq = _has_columns(gn, "variants", "dp", "gq")
    order = "gq IS NULL, gq, dp IS NULL, dp, rowid" if dpgq else "rowid"
    return gn.execute(
        "SELECT rsid, chrom, pos, ref, alt, gt, filter" + (", dp, gq" if dpgq else "")
        + " FROM variants WHERE chrom IN (?, ?) AND pos = ? ORDER BY " + order,
        (c, f"chr{c}", snp["pos"])).fetchall()


@dataclass
class _FunCtx:
    ref_freq: dict = field(default_factory=dict)   # rsid -> freq of the (ref;ref) genotype
    _wgs: bool | None = None
    _indel_ok: bool | None = None

    def looks_wgs(self, gn) -> bool:
        if self._wgs is None:
            self._wgs = _looks_like_wgs(gn)
        return self._wgs

    def indel_evidence(self, gn) -> bool:
        """The genome stores at least _INDEL_EVIDENCE_MIN small-indel rows (bounded count)."""
        if self._indel_ok is None:
            n = gn.execute("SELECT count(*) FROM (SELECT 1 FROM variants WHERE "
                           "length(ref) <> length(alt) AND alt <> '' AND "
                           "alt NOT GLOB '*[^ACGTacgt]*' LIMIT ?)",
                           (_INDEL_EVIDENCE_MIN,)).fetchone()[0]
            self._indel_ok = n >= _INDEL_EVIDENCE_MIN
        return self._indel_ok


@dataclass
class _Geno:
    cls: str | None = None        # hom_ref | het | hom_alt | None (undetermined)
    reason: str | None = None     # undetermined reason token
    call_row: object = None       # the genome row behind a real call
    assumed: bool = False         # assumed reference, no coverage track
    confirmed: bool = False       # reference confirmed by callable_regions
    stored_chrom: str | None = None
    genotype: str | None = None   # "(A;G)"


def _class_of(pair, snp):
    if pair == (snp["ref"], snp["ref"]):
        return "hom_ref"
    return "hom_alt" if pair == (snp["alt"], snp["alt"]) else "het"


def _determine_genotype(gn, trait, ctx) -> _Geno:
    snp = trait["snp"]
    rows = _site_rows(gn, snp)
    kinds = [_classify_site_row(r, snp) for r in rows]
    if "ref_mismatch" in kinds:
        if trait["id"] not in _REF_MISMATCH_LOGGED:
            _REF_MISMATCH_LOGGED.add(trait["id"])
            _panel_log.error("panel trait %s: genome REF disagrees with panel ref %s at "
                             "%s:%s; trait not determined", trait["id"], snp["ref"],
                             snp["chrom"], snp["pos"])
        return _Geno(reason="ref_mismatch")
    if "unexpected_allele" in kinds:
        return _Geno(reason="unexpected_allele")
    matching = [r for r, k in zip(rows, kinds) if k == "match"]
    if matching:                                          # case 1
        res = _reduce_matching_rows(matching, snp["ref"], snp["alt"])
        if isinstance(res, str):
            return _Geno(reason=res)
        row, pair = res
        return _Geno(cls=_class_of(pair, snp), call_row=row, stored_chrom=row["chrom"],
                     genotype=f"({pair[0]};{pair[1]})")
    return _missing_row_geno(gn, snp, ctx)


def _reduce_matching_rows(matching, ref, alt):
    """Matching rows of one site -> (row, sorted allele pair) | reason token."""
    allowed = {ref, alt}
    pairs = [(r, _gt_alleles(r["gt"], r["ref"], r["alt"])) for r in matching]
    if any(a is None or len(a) != 2 for _, a in pairs):
        return "no_call"
    pairs = [(r, tuple(sorted(x.upper() for x in a))) for r, a in pairs]
    if any(x not in allowed for _, p in pairs for x in p):
        return "unexpected_allele"
    nonref = [(r, p) for r, p in pairs if p != (ref, ref)]
    use = nonref or pairs      # 0/0 split siblings never conflict with a non-ref row
    if len({p for _, p in use}) > 1:
        return "conflicting_rows"
    return use[0]              # rows are ordered weakest evidence first


def _missing_row_geno(gn, snp, ctx) -> _Geno:
    """A site with no usable row: the coverage track decides, else not WGS-like, else a
    rare reference genotype is implausible, else assumed reference. Shared by traits and
    models (an indel site has no ref_freq entry, so it has no plausibility guard)."""
    ref_gt = f"({snp['ref']};{snp['ref']})"
    c = snp["chrom"]
    if _has_table(gn, "callable_regions"):                # case 2: the track decides
        st = _callable_status(gn, [(c, snp["pos"]), (f"chr{c}", snp["pos"])])
        if st and st[0] == "homozygous_reference":
            r = gn.execute("SELECT chrom FROM callable_regions WHERE chrom IN (?, ?) AND "
                           "? BETWEEN start AND end AND status='callable' LIMIT 1",
                           (c, f"chr{c}", snp["pos"])).fetchone()
            return _Geno(cls="hom_ref", confirmed=True, genotype=ref_gt,
                         stored_chrom=r["chrom"] if r else c)
        return _Geno(reason="no_coverage")
    if not ctx.looks_wgs(gn):                             # case 3
        return _Geno(reason="not_wgs")
    f = ctx.ref_freq.get(snp["rsid"])
    if f is not None and f < _ASSUMED_REF_MIN_FREQ:
        return _Geno(reason="implausible_reference")
    return _Geno(cls="hom_ref", assumed=True, genotype=ref_gt)


@dataclass
class _SiteRes:
    kind: str                     # called | confirmed | assumed | unread | ref_mismatch
    copies: int = 0               # alt copies (0 for confirmed / assumed)
    reason: str | None = None     # unread reason token
    call_row: object = None
    stored_chrom: str | None = None


@dataclass
class _ModelEval:
    outcome_key: str | None = None    # set for a determinate or an indeterminate outcome
    reason: str | None = None         # set for a non-determination
    sites: list = field(default_factory=list)         # _SiteRes per model site, in order
    forced_unread: list = field(default_factory=list)  # unread rsids the outcome ignores
    call_rows: list = field(default_factory=list)
    assumed: list = field(default_factory=list)
    confirmed: list = field(default_factory=list)


def _classify_model_row(row, site) -> str:
    """-> 'match' | 'ref_mismatch' | 'unexpected_allele' for a row overlapping `site`
    (spec "Site determination"): only the exact expected REF/ALT is a match."""
    R = (row["ref"] or "").upper()
    A = (row["alt"] or "").upper()
    if "," in A:
        return "unexpected_allele"
    if row["pos"] == site["pos"] and R == site["ref"]:
        return "match" if A == site["alt"] or A in _PLACEHOLDER_ALTS else "unexpected_allele"
    if (row["pos"] == site["pos"] and len(R) == 1 and R in "ACGT"
            and len(site["ref"]) == 1):
        return "ref_mismatch"
    return "unexpected_allele"


def _model_site_rows(gn, site):
    """Rows whose span overlaps the site's span, weakest evidence first."""
    c, W = site["chrom"], _MODEL_OVERLAP_WINDOW
    end = site["pos"] + len(site["ref"]) - 1
    dpgq = _has_columns(gn, "variants", "dp", "gq")
    order = "gq IS NULL, gq, dp IS NULL, dp, rowid" if dpgq else "rowid"
    rows = gn.execute(
        "SELECT rsid, chrom, pos, ref, alt, gt, filter" + (", dp, gq" if dpgq else "")
        + " FROM variants WHERE chrom IN (?, ?) AND pos BETWEEN ? AND ? ORDER BY " + order,
        (c, f"chr{c}", site["pos"] - W, end)).fetchall()
    return [r for r in rows if r["pos"] + max(len(r["ref"] or ""), 1) - 1 >= site["pos"]]


def _determine_model_site(gn, site, ctx) -> _SiteRes:
    rows = _model_site_rows(gn, site)
    if not rows:
        g = _missing_row_geno(gn, site, ctx)
        if g.cls is None:
            return _SiteRes("unread", reason=g.reason)
        return _SiteRes("confirmed" if g.confirmed else "assumed", stored_chrom=g.stored_chrom)
    kinds = [_classify_model_row(r, site) for r in rows]
    if "ref_mismatch" in kinds:
        return _SiteRes("ref_mismatch", reason="ref_mismatch")
    if "unexpected_allele" in kinds:
        return _SiteRes("unread", reason="unexpected_allele")
    res = _reduce_matching_rows([r for r, k in zip(rows, kinds) if k == "match"],
                                site["ref"], site["alt"])
    if isinstance(res, str):
        return _SiteRes("unread", reason=res)
    row, pair = res
    return _SiteRes("called", copies=pair.count(site["alt"]), call_row=row,
                    stored_chrom=row["chrom"])


def _counter_values(model, copies) -> dict:
    """name -> summed allele count; `copies` maps rsid -> alt copies (0..2)."""
    return {c["name"]: sum(copies[t["site"]] if t["allele"] == "alt"
                           else 2 - copies[t["site"]] for t in c["terms"])
            for c in model["counters"]}


def _apply_rule(model, counters, pop) -> str:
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


def _resolve_unread(model, copies, unread, pop) -> str | None:
    """Outcome key if every 0/1/2 completion of the unread sites gives the same one."""
    combos = [()]
    for _ in unread:
        combos = [c + (v,) for c in combos for v in range(3)]
    outs = {_apply_rule(model, _counter_values(model, {**copies, **dict(zip(unread, c))}),
                        pop) for c in combos}
    return next(iter(outs)) if len(outs) == 1 else None


def _determine_model(gn, model, ctx, pop) -> _ModelEval:
    """`pop` is the gate population (see `_discover_population`), not the display one."""
    sites = model["sites"]
    if any(len(s["ref"]) > 1 or len(s["alt"]) > 1 for s in sites):       # 1: indel evidence
        if not (ctx.looks_wgs(gn) and ctx.indel_evidence(gn)):
            return _ModelEval(reason="no_indel_evidence")
    res = [_determine_model_site(gn, s, ctx) for s in sites]             # 2: sites
    ev = _ModelEval(sites=res)
    bad = next((s for s, r in zip(sites, res) if r.kind == "ref_mismatch"), None)
    if bad is not None:                                                  # 3: hard stop
        if model["id"] not in _REF_MISMATCH_LOGGED:
            _REF_MISMATCH_LOGGED.add(model["id"])
            _panel_log.error("panel model %s: genome REF disagrees with panel ref %s at "
                             "%s:%s; model not determined", model["id"], bad["ref"],
                             bad["chrom"], bad["pos"])
        ev.reason = "ref_mismatch"
        return ev
    ev.assumed = [s["rsid"] for s, r in zip(sites, res) if r.kind == "assumed"]
    ev.confirmed = [s["rsid"] for s, r in zip(sites, res) if r.kind == "confirmed"]
    ev.call_rows = [r.call_row for r in res if r.kind == "called"]
    if (any(p["type"] == "not_all_assumed" for p in model.get("pre_checks", []))
            and ev.assumed and not ev.call_rows and not ev.confirmed):   # 4: pre-check
        ev.reason = "all_sites_assumed"
        return ev
    copies = {s["rsid"]: r.copies for s, r in zip(sites, res) if r.kind != "unread"}
    unread = [s["rsid"] for s, r in zip(sites, res) if r.kind == "unread"]
    key = _resolve_unread(model, copies, unread, pop)                    # 5: monotone rule
    if key is None:
        reasons = {r.reason for r in res if r.kind == "unread"}
        ev.reason = next((t for t in _FUN_UNDETERMINED_ORDER if t in reasons), "no_call")
        return ev
    ev.outcome_key, ev.forced_unread = key, unread
    return ev


def _fun_pop_freq(pop, rsids):
    """rsid -> {genotype label -> freq} in `pop`; {} without a population or table."""
    if not pop:
        return {}
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            if not _has_table(sn, "pop_freq"):
                return {}
            ph = ",".join("?" * len(rsids))
            out = {}
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *rsids]):
                out.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
            return out
    except NotFound:
        return {}


def _fun_corpus(pmids):
    """-> (in_corpus set, retracted set, available). Plain `articles` lookup by pmid."""
    try:
        with closing(config.connect_ro("pubmed")) as pm:
            if not _has_table(pm, "articles"):
                return set(), set(), False
            has_ret = _has_columns(pm, "articles", "retracted")
            ph = ",".join("?" * len(pmids))
            rows = pm.execute(f"SELECT pmid{', retracted' if has_ret else ''} FROM "
                              f"articles WHERE pmid IN ({ph})", sorted(pmids)).fetchall()
    except NotFound:
        return set(), set(), False
    found = {str(r["pmid"]) for r in rows}
    return found, ({str(r["pmid"]) for r in rows if r["retracted"]} if has_ret else set()), True


def _model_insight(model, ev, pop, in_corpus, retracted):
    """-> (sort key, Insight, assumed flag) for one evaluated model (spec "Insight fields")."""
    evid = model["evidence"]
    det = ev.outcome_key is not None
    outcome = model["outcomes"][ev.outcome_key] if det else None
    indeterminate = bool(outcome and outcome.get("indeterminate"))
    caveats = list(model["caveats"])
    call, outside = None, False
    if det:
        cqs = []
        for r in ev.call_rows:
            keys = r.keys()
            dp = r["dp"] if "dp" in keys else None
            gq = r["gq"] if "gq" in keys else None
            cqs.append(CallQuality(dp=dp, gq=gq, filter=r["filter"],
                                   low_confidence=_low_confidence(dp, gq, r["filter"])))
        if cqs:     # weakest: a low-confidence row first, then the lowest gq (no gq = weakest)
            call = min(cqs, key=lambda c: (not c.low_confidence,
                                           -1 if c.gq is None else c.gq))
            if call.low_confidence:
                caveats.append("low_confidence_call")
        if ev.assumed:
            caveats.append("assumed_reference_no_coverage_track")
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
    pmids = [p for p in evid["pmids"] if p not in retracted]
    if len(pmids) < len(evid["pmids"]):
        caveats.append("curated_citation_retracted")
    nxt = []
    if det:
        called = [(s, r) for s, r in zip(model["sites"], ev.sites) if r.kind == "called"]
        nxt = [f"query_variant(chrom={r.stored_chrom!r}, pos={s['pos']})"
               for s, r in called[:3]]
        lit = next((p for p in pmids if p in in_corpus), None)
        if lit:
            nxt.append(f"search_literature(pmid={lit!r})")
        if indeterminate:
            caveats.append("indeterminate_result")
    else:
        caveats.append(f"not_determined_{ev.reason}")
    low = bool(call and call.low_confidence)
    ins = Insight(
        id=model["id"], kind="trait", source="curated_panel",
        title=f"{model['title']}: " + (outcome["label"] if det else "not determined"),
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
        outcome=(outcome["sentence"] if det
                 else f"Not determined: {_FUN_MODEL_REASON_TEXT[ev.reason]}."),
        self_check=model["self_check"] if det and not indeterminate else None,
        category=model["category"])
    key = (not det or indeterminate, low, outside, _GRADE_ORDER[evid["grade"]],
           model["file_index"])
    return key, ins, bool(det and ev.assumed)


def _is_undetermined(ins) -> bool:
    """A panel insight the genome could not resolve, by its structured caveat token (not
    by note text). `highlights` and `actionable` leave these out (spec §4.1)."""
    return any(c.startswith("not_determined_") for c in ins.caveats)


def _discover_fun(pop, gate_pop, min_evidence, limit, offset, only_ids=None,
                  held_back_wording=False) -> _LensResult:
    """`only_ids` restricts the panel to those entry ids BEFORE grading and genotype
    determination, so `actionable`'s counts and undetermined notes are scoped to the
    entries that lens can ever show (spec §7). `held_back_wording` swaps the
    model-undetermined note for the one the decks need, where those insights are not
    shown at all (spec §4.1)."""
    panel = _load_panel()
    if panel.fatal:
        return _LensResult([], 0, 0, [f"fun panel unavailable: {panel.fatal}; the other "
                                      "lenses are unaffected"], unavailable=panel.fatal)
    notes = []
    if panel.skipped:
        notes.append(f"{len(panel.skipped)} panel entries were skipped as malformed ("
                     + ", ".join(f"{i}: {r}" for i, r in panel.skipped)
                     + "); the rest are shown")
    traits = [t for t in panel.traits if only_ids is None or t["id"] in only_ids]
    models = [m for m in panel.models if only_ids is None or m["id"] in only_ids]
    bar = _GRADE_ORDER[min_evidence]
    kept = [t for t in traits if _GRADE_ORDER[t["evidence"]["grade"]] <= bar]
    kept_models = [m for m in models if _GRADE_ORDER[m["evidence"]["grade"]] <= bar]
    withheld = len(traits) + len(models) - len(kept) - len(kept_models)
    kept_ids = {e["id"] for e in kept} | {e["id"] for e in kept_models}
    withheld_ids = [e["id"] for e in [*traits, *models] if e["id"] not in kept_ids]
    sites = [t["snp"] for t in kept] + [s for m in kept_models for s in m["sites"]]
    freqs = _fun_pop_freq(pop, [s["rsid"] for s in sites]) if sites else {}
    ctx = _FunCtx()
    for sn in sites:
        if len(sn["ref"]) > 1 or len(sn["alt"]) > 1:    # no single-base label for an indel
            continue
        f = freqs.get(sn["rsid"], {}).get(f"{sn['ref']};{sn['ref']}")
        if f is not None:
            ctx.ref_freq[sn["rsid"]] = f
    eligible, undetermined, evals = [], {}, []
    if kept or kept_models:
        with closing(config.connect_ro("genome")) as gn:
            for t in kept:
                g = _determine_genotype(gn, t, ctx)
                if g.cls is None:
                    undetermined[g.reason] = undetermined.get(g.reason, 0) + 1
                else:
                    eligible.append((t, g))
            evals = [(m, _determine_model(gn, m, ctx, gate_pop)) for m in kept_models]
    model_und = {}
    for _, e in evals:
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
    all_pmids = ({p for t, _ in eligible for p in t["evidence"]["pmids"]}
                 | {p for m, _ in evals for p in m["evidence"]["pmids"]})
    in_corpus, retracted, _avail = (_fun_corpus(all_pmids) if all_pmids
                                    else (set(), set(), False))
    ranked = []
    for t, g in eligible:
        snp, ev = t["snp"], t["evidence"]
        out = t["outcomes"][g.cls]
        caveats = list(t["caveats"])
        call = None
        if g.call_row is not None:
            r = g.call_row
            keys = r.keys()
            dp = r["dp"] if "dp" in keys else None
            gq = r["gq"] if "gq" in keys else None
            call = CallQuality(dp=dp, gq=gq, filter=r["filter"],
                               low_confidence=_low_confidence(dp, gq, r["filter"]))
            if call.low_confidence:
                caveats.append("low_confidence_call")
        if g.assumed:
            caveats.append("assumed_reference_no_coverage_track")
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
            label = g.genotype.strip("()")
            af = gmap.get(label, 0.0) or 0.0
            if af <= 0:
                caveats.append("genotype_not_in_population_table")
            else:
                rarity = Rarity(population=pop, genotype_freq=af,
                                phrase=_rarity_phrase(af, pop))
        pmids = [p for p in ev["pmids"] if p not in retracted]
        if len(pmids) < len(ev["pmids"]):
            caveats.append("curated_citation_retracted")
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
        ranked.append(((False, bool(call and call.low_confidence), outside,
                        _GRADE_ORDER[ev["grade"]], t["file_index"]), ins, g.assumed))
    for m, e in evals:
        ranked.append(_model_insight(m, e, pop, in_corpus, retracted))
    ranked.sort(key=lambda x: x[0])
    # D34: before `total` and before the slice.
    med_ids: list = []                                   # D42
    kept_ins = _withhold_medicine_advice([i for _, i, _ in ranked], notes, med_ids)
    kept_set = {id(i) for i in kept_ins}
    ranked = [r for r in ranked if id(r[1]) in kept_set]
    total = len(ranked)
    insights = [i for _, i, _ in ranked[offset:offset + limit]]
    n_assumed = sum(1 for _, _, assumed in ranked if assumed)
    if n_assumed:
        notes.append(f"{n_assumed} result(s) assume a homozygous-reference genotype "
                     "because the genome has no variant at the site and no coverage track "
                     "to confirm it (caveat assumed_reference_no_coverage_track)")
    shortfall = []
    if withheld and len(insights) < limit:
        _shortfall(notes, shortfall,
                   f"{withheld} more candidates graded below {min_evidence} were "
                   "withheld; pass min_evidence='B' to include them")
    if total == 0 and not n_und and not withheld:
        _shortfall(notes, shortfall,
                   "no candidates for lens 'fun': the panel has no valid entries")
    return _LensResult(insights, total, withheld, notes, shortfall_notes=shortfall,
                       withheld_ids=withheld_ids, medicine_withheld_ids=med_ids)


# ─── lens 'highlights' (the default) and lens 'actionable' (spec §6, §7) ─────
_HIGHLIGHT_SOURCES = ("fun", "surprising", "pharmacogenomics", "good_news",
                      "polygenic_extremes")        # D9: the fixed deck order
_ACTIONABLE_SOURCES = ("pharmacogenomics", "fun")
_DECK_SOURCE_LIMIT = 25     # each source is cut here BEFORE the deck is built (§6 step 2)
_HIGHLIGHTS_LIMIT = 8       # D8; every other lens keeps 5
_LENS_LIMIT = 5
_LOWER_GRADE = {"A": "B", "B": "C", "C": "D"}
_ACTIONABLE_VALUES = ("discuss_with_clinician", "lifestyle")
_RISKS_NEXT = "discover(lens='risks')"
_CLINICAL_NEXT = "clinical_variants()"


@dataclass
class _DeckResult:
    """What `highlights`/`actionable` hand back: they resolve the population themselves
    (once, before the sources run), so they return it with the rest."""
    insights: list
    total_matches: int
    withheld_below_evidence: int
    notes: list
    next: list
    population: str | None
    population_source: str | None
    base_rate: BaseRate | None = None


def _deck_withheld(results) -> int:
    """D30. DISTINCT ids withheld below the bar across the deck's sources. `surprising`
    and `good_news` grade the same SNPedia candidate set, so the plain sum reported the
    same rsID twice and the deck said more was held back than existed. A source that
    reports no ids (none do today, but the field is optional) still contributes its
    count."""
    ids: set = set()
    extra = 0
    for r in results.values():
        if r.withheld_ids is None:
            extra += r.withheld_below_evidence
        else:
            ids |= set(r.withheld_ids)
    return len(ids) + extra


def _deck_withheld_note(w, min_evidence) -> str:
    return (f"{w} more candidate(s) graded below {min_evidence} were withheld; pass "
            f"min_evidence='{_LOWER_GRADE[min_evidence]}' to include them")


def _deck_prelude(population):
    """Spec §6 step 0 and the ACMG load. Both must fail the WHOLE call: each source opens
    the genome itself and `_discover_population` swallows genome errors, so without the
    up-front check a missing genome would return five "source unavailable" notes and an
    empty, non-error deck; and `_sensitivity` is called inside every source, so a broken
    acmg_sf.json would do the same. -> what `_discover_population` returns."""
    with closing(config.connect_ro("genome")):
        pass
    _acmg_genes()
    return _discover_population(population, "surprising")


def _deck_run(name, min_evidence, pop, has_pf, gate_pop, only_ids):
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


def _deck_sources(names, min_evidence, pop, has_pf, gate_pop, only_ids=None):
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


def _deck_notes(names, results, unavailable):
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


def _round_robin(lists):
    """One item per source per round, in the fixed source order, each source keeping its
    own order; no scores are compared across sources. When a source's next item has an id
    already taken (the same rsID can be both `surprising` and `good_news`), it advances to
    its following item WITHIN THE SAME ROUND, so a duplicate costs the deck no slot."""
    pos = [0] * len(lists)
    taken, out = set(), []
    while True:
        progressed = False
        for k, lst in enumerate(lists):
            while pos[k] < len(lst):
                item = lst[pos[k]]
                pos[k] += 1
                if item.id in taken:
                    continue
                taken.add(item.id)
                out.append(item)
                progressed = True
                break
        if not progressed:
            return out


def _discover_highlights(min_evidence, population, limit, offset) -> _DeckResult:
    """The default lens (D13): a short, varied, LIGHT deck. Items whose `sensitivity` is
    `serious` are held back and counted, so nothing about a heavy condition arrives
    unasked, and the count plus a `next` say where to ask for them (D9)."""
    pop, src, pop_notes, has_pf, gate_pop = _deck_prelude(population)
    results, unavailable = _deck_sources(_HIGHLIGHT_SOURCES, min_evidence, pop, has_pf,
                                         gate_pop)
    held: set = set()
    for r in results.values():
        keep = []
        for i in r.insights:
            (held.add(i.id) if i.sensitivity == "serious" else keep.append(i))
        r.insights = keep
    interleaved = _round_robin([results[n].insights for n in _HIGHLIGHT_SOURCES
                                if n in results])
    # `k` counts an id only when NO insight still in the deck carries it: a `serious`
    # SNPedia insight for rs671 removed while the `light` panel twin is shown counts
    # zero, so the deck never says an item was held back while showing it.
    k = len(held - {i.id for i in interleaved})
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
    if k:
        notes.append(f"{k} serious item(s) held back from this deck; "
                     "discover(lens='risks') lists SNPedia risk findings and may not "
                     "include all of them")
    truncated = [n for n in _HIGHLIGHT_SOURCES
                 if n in results and results[n].total_matches > _DECK_SOURCE_LIMIT]
    if truncated:
        notes.append(f"{', '.join(truncated)}: more than {_DECK_SOURCE_LIMIT} eligible "
                     f"items; the deck covers the top {_DECK_SOURCE_LIMIT} of each source")
    if w:
        notes.append(_deck_withheld_note(w, min_evidence))
    if total == 0 and k == 0 and w == 0 and not unavailable:
        notes.append("no candidates in any highlights source")
    prs = results.get("polygenic_extremes")
    base = (prs.base_rate if prs is not None
            and any(i.kind == "polygenic_score" for i in page) else None)
    return _DeckResult(page, total, w, notes, [_RISKS_NEXT] if k else [], pop, src,
                       base_rate=base)


def _discover_actionable(min_evidence, population, limit, offset) -> _DeckResult:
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
    items = []
    for si, name in enumerate(_ACTIONABLE_SOURCES):
        r = results.get(name)
        if r is None:
            continue
        for j, i in enumerate(r.insights):
            if i.actionability in _ACTIONABLE_VALUES:
                items.append((_ACTIONABLE_VALUES.index(i.actionability),
                              _GRADE_ORDER[i.evidence.grade], si, j, i))
    items.sort(key=lambda t: t[:4])
    insights = [t[-1] for t in items]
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
    return _DeckResult(page, total, w, notes, [_CLINICAL_NEXT], pop, src)


def _medicine_advice(ins) -> str | None:
    """D26. The matched phrase when a RENDERED insight reads as advice about a medicine,
    whatever produced it, else None. D14 is about what the person reads, not about which
    template wrote it: a SNPedia summary saying "Reduce warfarin dose; stop if bleeding"
    is medicine advice however faithfully it was copied, and it was being printed verbatim
    in the same response that said VKORC1 is not covered.

    Three clauses, in `_medicine_advice_phrase`: a verb near a dose word, a verb near a
    MEDICINE NAME (D32 — the dose word was required before, so "Avoid codeine" and "Stop
    taking simvastatin" passed), and a quantified dose phrase on its own. The CPIC template
    check (`_PGX_FORBIDDEN_RE`) cannot be reused on free text, because "increased risk" and
    "decreased function" are ordinary genetics wording that appears in most SNPedia
    summaries; running it over every string would withhold almost the whole deck and teach
    nobody anything."""
    if ins.source == "cpic":
        # The one exemption, and it is narrow (D32). The CPIC insight's `title`, `why` and
        # `basis` come from the fixed templates of spec section 5, whose wording is
        # governed by D14's own machine check (`_PGX_FORBIDDEN_RE` over the template text
        # with the substituted values removed) — a stricter rule than this heuristic, and
        # one that is tested. Those templates necessarily name drugs ("CPIC has prescribing
        # guidance at A for clopidogrel") and necessarily name a prescriber ("raise it with
        # a prescriber or pharmacist"), which is exactly what D14 asks them to do, so
        # clause 2 fires on them and would delete the one insight the decision designed.
        # Its CAVEATS are still scanned: they are copied verbatim from the bundle and are
        # not template-checked, so they are free text like any other source's.
        return _medicine_advice_text(*(ins.caveats or []))
    return _medicine_advice_text(ins.title, ins.why, ins.outcome, ins.self_check,
                                 *(ins.caveats or []))


def _medicine_withhold_note(n, sources) -> str:
    """D26. One note for the whole response: the count and the sources, never the phrase —
    repeating a prescribing instruction to explain that it was withheld defeats the
    point."""
    return (f"{n} item(s) were withheld because the source text reads as "
            f"advice about a medicine ({', '.join(sorted(sources))}); this server never "
            "relays a prescribing instruction, and never rewords one to get around that")


_MEDICINE_WITHHELD_IDS_MAX = 10     # the note names at most this many, then counts


def _withheld_next(ids, lens) -> list[str]:
    """D43. The call that REACHES the first withheld item, for `next`, so a client that
    follows `next` mechanically gets there without reading the note's prose (D42).

    The call has to suit the id, because `next` entries are copied and run: a polygenic
    score is reached through `polygenic_scores`, and `query_findings(rsid=...)` would be
    worse than nothing for one -- `_norm_rsid` reads the trailing digits of a score id and
    would silently query an unrelated rsID. A genoset is reached through
    `query_findings(genoset=...)`, the parameter D47 added for exactly this: `rsid='gs1'`
    would have answered about rs1. A gene (the pharmacogenomics source) is not a site and
    still yields no entry. Ids are taken in the note's order, so `next` names the note's
    first site -- the first one with a route, which since D47 is the first one named
    unless it is a gene."""
    distinct = sorted(set(ids))
    if not distinct:
        return []
    if lens == "polygenic_extremes":
        return [f"polygenic_scores(score_id={distinct[0]!r})"]
    for i in distinct:
        if _FUN_RSID.fullmatch(i):
            return [f"query_findings(rsid={i!r})"]
        if _norm_genoset(i):                                         # D47
            return [f"query_findings(genoset={i!r})"]
    return []


def _medicine_withheld_ids_note(ids, pointer=None) -> str:
    """D42. Name the sites whose text was withheld, so a caller can ask about the finding
    itself. The four withholdings measured on the deployment appeared only in the server
    log, so a user could not tell that a finding at a site they had asked about existed at
    all. Withholding the advice is right; hiding the existence of the finding is not, and
    the tool this note names applies no filter of this kind.

    D43: `pointer` is the same string `next` carries, so the prose and `next` can never
    name different calls. With no pointer (a withheld pharmacogene, whose id is a gene
    symbol and not a site) the note names the whole-genome query, which does reach it."""
    # DISTINCT: two lenses can withhold the same candidate, and an id listed twice reads
    # as two findings at two sites.
    distinct = sorted(set(ids))
    shown = distinct[:_MEDICINE_WITHHELD_IDS_MAX]
    more = len(distinct) - len(shown)
    return (f"the withheld item(s) are at {', '.join(shown)}"
            + (f" and {more} more" if more > 0 else "")
            + f"; {pointer or 'query_findings()'} reports the item and its source text "
              "itself, with no medicine-advice filter")


def _withhold_medicine_advice(insights, notes, ids=None) -> list:
    """Drop the insights whose own rendered text reads as medicine advice and say so
    (D26: withheld with a note, never silently reworded)."""
    keep, dropped = [], []
    for ins in insights:
        phrase = _medicine_advice(ins)
        if phrase is None:
            keep.append(ins)
        else:
            dropped.append(ins)
            _log.warning("withheld insight %s (%s): source text reads as medicine "
                         "advice (%r)", ins.id, ins.source, phrase)
    if dropped:
        notes.append(_medicine_withhold_note(len(dropped),
                                             {i.source for i in dropped}))
        if ids is not None:
            ids += [i.id for i in dropped]          # D42
    return keep


def _withhold_medicine_candidates(cands, notes, source, ids=None) -> list:
    """D34. The same check over CANDIDATES, run before the lens orders and pages them, so
    a withheld item neither shortens the page nor is counted in `total_matches`. Running it
    after the slice left a 7-item page for `limit=8` while the response still said 8
    matched. The strings scanned are the ones the candidate will render into `title` and
    `why`, so this cannot disagree with `_medicine_advice` about the same item."""
    keep, dropped = [], []
    for c in cands:
        phrase = _medicine_advice_text(getattr(c, "title", None),
                                       getattr(c, "summary", None))
        if phrase is None:
            keep.append(c)
        else:
            dropped.append(c)
            _log.warning("withheld candidate %s (%s): source text reads as medicine "
                         "advice (%r)", getattr(c, "id", "?"), source, phrase)
    if dropped:
        notes.append(_medicine_withhold_note(len(dropped), {source}))
        if ids is not None:
            ids += [getattr(c, "id", "?") for c in dropped]      # D42
    return keep


def _discover(lens, min_evidence, population, limit, offset) -> DiscoverOut:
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
        # D34: the medicine check has already run inside every source, BEFORE each one
        # ordered and paged its own list, so the deck's interleaved page cannot contain
        # an unfiltered item and re-running it here would only shorten the page again.
        notes = list(d.notes)
        insights = d.insights
        base = d.base_rate if any(i.kind == "polygenic_score" for i in insights) else None
        return DiscoverOut(
            total_matches=d.total_matches, lens=lens, population=d.population,
            population_source=d.population_source, min_evidence=min_evidence,
            withheld_below_evidence=d.withheld_below_evidence, insights=insights,
            base_rate=base, notes=notes, next=d.next)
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
    lens_notes, nxt = list(r.notes), []
    if r.medicine_withheld_ids:         # D42: single lenses name the sites, decks do not
        nxt = _withheld_next(r.medicine_withheld_ids, lens)          # D43
        lens_notes.append(_medicine_withheld_ids_note(
            r.medicine_withheld_ids, nxt[0] if nxt else None))
    if r.gwas_note:                     # single lenses: after the lens's own notes
        lens_notes.append(r.gwas_note)
    all_notes = notes + lens_notes
    insights = r.insights           # D34: filtered inside the lens, before it paged
    return DiscoverOut(
        total_matches=r.total_matches, lens=lens, population=pop, population_source=src,
        min_evidence=min_evidence, withheld_below_evidence=r.withheld_below_evidence,
        insights=insights, base_rate=base, notes=all_notes, next=nxt)


@mcp.tool()
@tool_guard
async def discover(lens: str = "highlights", min_evidence: str = "B",
                   population: str | None = None, limit: int | None = None,
                   offset: int = 0) -> DiscoverOut | ErrorOut:
    """Use when the user asks what is interesting, surprising, good or notable about
    their genome and you don't know what to look up. Returns a short, varied deck
    (title, why, evidence grade, actionability, sensitivity, `next` drill-down calls).
    1-4s by lens. Examples: discover(); discover(lens='good_news');
    discover(lens='polygenic_extremes', min_evidence='C').
    `lens` (default 'highlights'): highlights (mixed light deck, serious items held
    back and counted in `notes`), actionable (items with a source-backed action),
    surprising, good_news, risks, polygenic_extremes, fun (curated checkable traits
    such as lactose or earwax type; each has a self_check question). `min_evidence`
    (default 'B') keeps grade A-D at or above it. `population` (EUR/EAS/AFR/SAS/AMR) is
    inferred when omitted. `limit` (8 for highlights, else 5; max 25) + `offset` 0 page.
    Rules: `evidence.basis` starts claim-level: (grade is the claim's own),
    paper-type proxy: (a PROXY from cited paper types) or score-level:. Read extremes
    against `base_rate`. A `low_confidence_call` or `clump_size`>1 is not an
    independent strong fact. `actionability` none means no
    source-backed action, not that nothing can be done. VKORC1 and CYP4F2 give no
    pharmacogene insight; use pharmacogenomics(gene=...). Limits are in the server
    instructions. Rank order is computed by the server; do not re-rank.
    Failures: an invalid `lens`, `min_evidence` or `population` -> error listing the
    choices; an empty lens says why in `notes`."""
    lens_n = (lens or "").strip().lower()
    if lens_n not in _DISCOVER_LENSES:
        raise GenoscopeError(f"invalid lens {lens!r}; choose one of "
                             f"{list(_DISCOVER_LENSES)}")
    ev = (min_evidence or "").strip().upper()
    if ev not in _GRADE_ORDER:
        raise GenoscopeError(f"invalid min_evidence {min_evidence!r}; choose one of "
                             f"{list(_GRADE_ORDER)}")
    pop = None
    if population:
        pop = str(population).strip().upper()
        if pop not in _SUPERPOPS:
            raise GenoscopeError(f"invalid population {population!r}; choose one of "
                                 f"{list(_SUPERPOPS)}")
    if limit is None:
        limit = _HIGHLIGHTS_LIMIT if lens_n == "highlights" else _LENS_LIMIT
    limit = max(1, min(int(limit), _DISCOVER_LIMIT_MAX))
    offset = max(0, int(offset))
    return await asyncio.to_thread(_discover, lens_n, ev, pop, limit, offset)
