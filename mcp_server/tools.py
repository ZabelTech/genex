"""The three local-only v1 tools (mcp.spec.md §8). All SQLite work runs off the
event loop via asyncio.to_thread (we share the webapp's loop). On a GenoscopeError
`tool_guard` returns a structured `ErrorOut`; otherwise tools return their typed
success model, so FastMCP emits outputSchema + structuredContent (spec §6)."""

from __future__ import annotations

import asyncio
import bisect
import functools
import json
import math
import os
import re
import sqlite3
import time
from contextlib import closing

from . import config, usage
from .app import mcp
from .errors import GenoscopeError, NotFound
from .schemas import (AncestryOut, Article, Capped, ErrorOut, Finding, FindingsOut,
                      LiteratureOut, PrsOut, RiskFactor, VariantOut, VariantsOut)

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
    """Retrieve raw sequencing data for genomic variant(s) by rsID or by
    chromosomal position: ref/alt, genotype (GT), depth, quality, filter.
    Returns all matches (usually one): a position can hold several co-located
    records, and on an rsID miss the lookup retries by the rsID's GRCh37 position
    (recovering co-located/merged rsIDs), keeping only allele-compatible rows.
    `build` is the build of a supplied chrom/pos: GRCh37 (default; the genome's
    build) or GRCh38, which is lifted to GRCh37 before lookup. rsIDs are
    build-independent and never lifted."""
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
    if not rows:
        if cover:
            return VariantsOut(total_matches=0, variants=[], status=cover[0],
                               region_mean_dp=cover[1], query_build=b,
                               lifted_from=lifted_from)
        raise NotFound(f"variant {ent} not found in this genome", entity="variant",
                       suggestion="check the rsID / position (genome build is GRCh37)")
    rows.sort(key=lambda r: r["filter"] != "PASS")  # PASS first; stable otherwise
    return VariantsOut(total_matches=len(rows),
                       variants=[VariantOut(**_row(v)) for v in rows],
                       query_build=b, lifted_from=lifted_from)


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
                         population: str | None = None) -> FindingsOut | ErrorOut:
    """Findings for the user's genome — generic `Finding` objects with a `type`:
    "snpedia" (a genotype you carry that SNPedia annotates: id=rsid, content=page
    wikitext, magnitude/repute, pmids=papers the page cites), "pmid" (a paper
    cited by a variant you carry whose title/abstract OR MeSH descriptors matched
    `keyword`: id=PMID, content=abstract, year/journal/pub_types, anchored to the
    variant via variant_id), and "genoset" (a SNPedia boolean rule over MULTIPLE of
    your genotypes that fires: id=gsNNN, content=the genoset page listing its
    constituent genotypes, magnitude/repute, pmids=papers it cites). Genosets are
    returned only for whole-genome queries (no rsid/gene/chrom filter). Without
    `keyword` only snpedia + genoset findings are returned.
    With `keyword` you get snpedia findings whose own annotation (summary or page)
    matches PLUS pmid findings for cited papers whose abstract/title OR MeSH terms
    match — both. MeSH adds curated-vocabulary recall (e.g. keyword "hypertension"
    catches papers NLM tagged with that descriptor though the word is absent from the
    abstract; see the `genome://mesh` resource for the vocabulary). The corpus indexes
    FORMAL biomedical (MeSH) vocabulary, so if a lay term returns nothing, reformulate
    to the clinical name ("heart attack" -> "myocardial infarction") and retry — a
    zero-result keyword search returns a `suggestion` reminding you. Filter by gene,
    magnitude range, repute, chromosome. `keyword` is a string OR a list of strings:
    list items are OR'd, while whitespace WITHIN an item stays AND-bound (e.g.
    ["resistance training", "hypertension"] = (resistance AND training) OR hypertension).
    `content` (full wikitext/abstract) is always
    populated for the returned set. Snpedia findings carry a clump_id/clump_size
    grouping correlated odds ratios (don't multiply); `clump=True` collapses each
    clump to its lead. `gene` is the canonical dbSNP GENEINFO gene (null if dbSNP
    assigns none). `total_matches` is the full count; page the ordered result with
    `limit` (≤100) + `offset`. pmid findings carry `evidence_tier` (1..4, study-type
    strength) and exclude retracted papers by default (count surfaced as
    `retracted_excluded`); `include_retracted=True` keeps them. `population` (a
    superpopulation: EUR/EAS/AFR/SAS/AMR — get it from `infer_ancestry`) annotates each
    snpedia finding with `population_geno_freq` (how common your genotype is there) and
    a `frequency_flag` ("rare_in_population"/"absent_in_population") — flagging when a
    European-derived odds ratio likely doesn't transfer to your ancestry."""
    if order_by not in _ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_ORDER)}")
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(
        _query_findings, rsid, gene, chrom, min_magnitude, max_magnitude,
        repute, keyword, limit, offset, order_by, clump, include_retracted,
        population)
    if _terms(keyword) and out.total_matches == 0:
        out.suggestion = _reformulate_suggestion(keyword)
    return out


@mcp.tool()
@tool_guard
async def infer_ancestry() -> AncestryOut | ErrorOut:
    """Infer the genome's most likely **superpopulation** (AFR/AMR/EAS/EUR/SAS) from
    its genotypes — a LOCAL, approximate estimate via naive Bayes over SNPedia's
    HapMap population-genotype frequencies (no external call). Returns the top
    superpopulation + `confidence`, the `runner_up`, all five `posteriors`, and
    `markers_used`. APPROXIMATE and superpopulation-level: markers are LD-correlated
    so confidence is overstated, and real people are admixed — treat it as a hint, not
    a label. Pass the result as `query_findings(population=...)` to flag findings whose
    risk allele is rare/absent in your ancestry (a European odds ratio may not
    transfer)."""
    return await asyncio.to_thread(_infer_ancestry)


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
            evidence_tier=tier))
    return out, retracted_excluded


def _attach_content_and_pmids(snpedia_findings):
    """For type='snpedia' findings (the returned set): content = the SNPedia page
    wikitext (always), pmids = the page's cited PMIDs (evidence handles)."""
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
                        f.content = _wikitext(row["raw_json"])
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


def _genoset_findings(min_mag, max_mag, repute, keyword) -> list:
    """type='genoset' Findings for SNPedia genosets that FIRE against the genome —
    boolean rules (`genoset_attrs.criteria`) over the user's genotypes, looked up by
    rsID. Filtered by magnitude/repute and (by summary) keyword. [] when genoset_attrs
    isn't built. Content + cited PMIDs are attached later, for the paged set only."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not _has_table(sn, "genoset_attrs"):
            return []
        rows = sn.execute("SELECT genoset,magnitude,repute,summary,criteria "
                          "FROM genoset_attrs").fetchall()
        gcrit = {r["genoset"]: r["criteria"] for r in rows if r["criteria"]}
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
        return []
    terms = _terms(keyword)
    cache, out = {}, []
    for gs in gcrit:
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
    wikitext (lists its constituent genotypes), pmids = the page's cited PMIDs."""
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
                    f.content = _wikitext(row["raw_json"])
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
        if af <= 0:
            f.frequency_flag = "absent_in_population"
        elif af < 0.01:
            f.frequency_flag = "rare_in_population"


def _query_findings(rsid, gene, chrom, min_mag, max_mag, repute, keyword,
                    limit, offset, order_by, clump=False,
                    include_retracted=False, population=None) -> FindingsOut:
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
        if not cand:
            return FindingsOut(total_matches=0, findings=[], clumped=clump)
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
        blocks = _load_ld_blocks(sn)  # for LD clumping (mcp.spec.md §7.2)
        kw_snpedia = _snpedia_keyword_rsids(sn, keyword) if _terms(keyword) else None

    # Genome variants keyed by position (for loci-resolved rsIDs) and by rsID (a
    # fallback for rsIDs dbSNP didn't place — preserves the pre-position behaviour).
    positions = sorted({p for ps in loci.values() for p in ps})
    no_locus = sorted(r for r in rsids if r not in loci)
    by_pos, by_rsid = {}, {}
    cols = "rsid,chrom,pos,ref,alt,gt,filter"
    with closing(config.connect_ro("genome")) as gn:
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

    carried = []  # every type='snpedia' finding under the (non-keyword) filters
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
            carried.append(Finding(
                type="snpedia", id=r["rsid"], variant_id=r["rsid"], gene=r["gene"],
                chrom=v["chrom"], pos=v["pos"],
                genotype=f"({r['allele1']};{r['allele2']})",
                magnitude=r["magnitude"], repute=r["repute"], summary=r["summary"]))
            break  # one finding per SNPedia genotype row; avoid duplicate genome rows

    # Keyword splits the result: snpedia findings whose own annotation matches, PLUS
    # pmid findings for cited papers whose abstract/title matches (both returned).
    retracted_excluded = 0
    if _terms(keyword):
        results = [f for f in carried if f.id in kw_snpedia]
        pmid_findings, retracted_excluded = _pmid_findings(
            carried, keyword, include_retracted)
        results += pmid_findings
    else:
        results = carried

    # Genosets: SNPedia boolean rules over multiple genotypes that fire as their own
    # type='genoset' findings. They span several variants, so they're included only
    # for whole-genome queries (no single-variant rsid/gene/chrom filter).
    if not (rsid or gene or chrom):
        results = results + _genoset_findings(min_mag, max_mag, repute, keyword)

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
                      retracted_excluded=retracted_excluded)
    # A bare rsID query is an exact by-id fetch (the by-id retrieval Finding.by_id_hint
    # names): the caller asked for that one variant's findings in full, so it's the
    # uncapped escape hatch — never trimmed by the response-size cap, even when a
    # single finding's wikitext overflows the budget.
    if rsid and not _terms(keyword):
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
    """Search this genome's literature (title + abstract + MeSH terms) — titles,
    journals, authors, abstracts, PMIDs. Fully local — no external API call. A
    `query` keyword search matches the title/abstract AND the paper's MeSH descriptors
    (curated-vocabulary recall — no extra parameter; the `genome://mesh` resource
    lists the vocabulary), and returns ONLY papers whose full text is cached locally
    (the deep layer; abstract-only papers are reached via query_findings instead),
    ranked by relevance (BM25, title weighted above abstract; MeSH-only hits rank
    after scored text hits) by default. `query` is a string OR a list of strings:
    list items are OR'd, while whitespace WITHIN an item stays AND-bound (e.g.
    ["resistance training", "hypertension"] = (resistance AND training) OR
    hypertension). The corpus indexes FORMAL biomedical (MeSH) vocabulary, so if a lay
    term returns nothing, reformulate to the clinical name ("heart attack" ->
    "myocardial infarction") and retry — a zero-result search returns a `suggestion`
    reminding you. Page with
    `max_results` (≤50) + `offset` (`total_matches` is the full count). `order_by`:
    "relevance" (default), "year" (newest first), or "evidence" (evidence tier
    desc, then relevance). Each result carries a `score` (BM25 relevance) and
    `evidence_tier` (1..4, study-type strength). The `query` search excludes
    retracted papers by default (count surfaced as `retracted_excluded`);
    `include_retracted=True` keeps them. `pmid` fetches one specific article by
    PubMed ID (unrestricted — same record as the `genome://literature/{pmid}`
    resource; always returns the record). `has_fulltext` reflects only whether a
    PMCID exists, not whether full text was actually cached."""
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
        score=score, evidence_tier=evidence_tier)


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
    return LiteratureOut(query=_qdisplay(query), total_matches=total,
                         returned=len(arts), articles=arts,
                         retracted_excluded=retracted_excluded)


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
# A score whose effect allele is the REF allele at >= this fraction of in-panel sites is
# effectively an ALT-allele count, so it is sensitive to systematic genotype-calling
# differences between the user's platform (e.g. 30x DeepVariant) and the low-coverage
# 1000G phase-3 reference panel — with or without a coverage track. Seen on a real 30x
# WGS: random-orientation scores on the same sites were calibrated (null z ~ N(0,1)),
# but these were extreme 37% of the time vs 18% for others, all toward low ALT burden.
# Catalog ref_frac is bimodal (368/2,697 scores >= 0.95, only 11 in 0.7-0.95), so the
# threshold sits in the gap -> extreme percentile gets a "platform_sensitive" caveat.
# Percentile is left unchanged. Proper fix: a high-coverage panel (backlog spec
# prs-high-coverage-panel).
_PRS_PLATFORM_REF_FRAC = 0.95


def _effect_dosage(alleles, effect, other, site=None):
    """Copies (0/1/2) of `effect` in the user's called `alleles`, strand-aware. Returns
    (dosage, palindromic); dosage is None when the call is incompatible with this SNP
    (caller mean-imputes). Palindromic A/T,C/G SNPs can't be strand-resolved by
    complement, so they're scored on the reported strand and flagged — not silently
    mis-dosed. This is a directional per-allele COUNT, distinct from `_alleles_match`'s
    unordered-pair equality.

    `other` may be one allele, a multi-allelic set ('C/A' or 'C,A' — PGS Catalog rows do
    this), or missing (None/''). An `other` equal to `effect` carries no information and
    is dropped, so 'A'/'A' is the missing case.
      - other set O (one or more alleles): same strand if every called allele is in
        {effect} ∪ O; else opposite strand if every called allele is in the complements
        of {effect} ∪ O and the site is not palindromic; else None. Palindromic means
        complement(effect) ∈ O (A vs T/…, C vs G/…): scored on the reported strand only.
      - other missing: never guess across strands. A call with an allele of a different
        length than `effect` is None. Else if the call contains `effect` count it
        (reported strand); else if it contains complement(effect) it could be `effect`
        on the other strand -> None; else 0 (no `effect` on either strand). Not flagged
        palindromic (the pair is unknown).
    `site` = (ref, alt) of the VCF record the call came from. An indel model (its alleles
    differ in length; with other missing: len(effect) > 1) only matches an indel record
    (REF/ALTs differ in length), and a SNV/MNV model only a non-indel record — else None.
    Stops e.g. effect G / other GC (an insertion) counting the G of a C>G SNV call, or a
    SNP's effect matching an indel record's anchor base."""
    e = (effect or "").upper()
    others = {x for x in (other or "").upper().replace(",", "/").split("/") if x} - {e}
    ua = [x.upper() for x in alleles]
    palindromic = _COMP.get(e) in others
    if site is not None:
        model_indel = (len({len(x) for x in others | {e}}) > 1 if others
                       else len(e) > 1)
        rec = [site[0]] + (site[1].split(",") if site[1] else [])
        if model_indel != (len({len(x) for x in rec}) > 1):
            return None, palindromic
    if not others:
        if any(len(x) != len(e) for x in ua):
            return None, False
        if e in ua:
            return ua.count(e), False
        if _COMP.get(e) in ua:
            return None, False                      # maybe `effect` on the other strand
        return 0, False
    if all(x == e or x in others for x in ua):
        return ua.count(e), palindromic
    ce, cos = _COMP.get(e), {_COMP.get(o) for o in others}
    if ce and None not in cos and not palindromic and all(
            x == ce or x in cos for x in ua):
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


# Version of the scoring semantics below. It is part of the prs_precomputed signature, so
# rows written by older scoring code read as stale (config.catalog_sig alone only tracks
# the prs.db file). Bump on any change that alters raw scores. v2: multi-allelic/missing/
# ==effect other_allele matched; indel vs SNV record-kind check; hom-ref fallback only
# where the genome has no record.
_PRS_SCORING_VERSION = 2


def _prs_precompute_sig(prs_path) -> str:
    """Signature stamped on / required of prs_precomputed rows: catalog + scoring code."""
    return f"{config.catalog_sig(prs_path)}:v{_PRS_SCORING_VERSION}"


def _prs_freq_expr(conn) -> str:
    """SQL for a prs_models row's imputation frequency: the catalog's effect_allele_freq,
    else the reference panel's (panel_eaf, written by build_prs_distributions
    --fill-eaf; absent on catalogs built before it). Every reader that imputes — the
    panel build and the genome precompute — must use this, so both sides impute with
    the same number. Kept in a separate column so a panel rebuild can refresh it without
    ever touching catalog-supplied values."""
    cols = {r[1] for r in conn.execute("PRAGMA table_info(prs_models)")}
    return ("COALESCE(effect_allele_freq, panel_eaf)" if "panel_eaf" in cols
            else "effect_allele_freq")


def _prs_distributions_current(conn) -> bool:
    """True iff prs.db's reference distributions were built for the current scoring
    version (prs_meta, written by build_prs_distributions --fill-eaf). Distributions
    from older scoring code impute differently from the genome side, so percentiles
    against them are miscalibrated — the tool withholds them instead (fail safe when
    new code is deployed before the rebuilt prs.db)."""
    try:
        row = conn.execute(
            "SELECT value FROM prs_meta WHERE key='distributions_version'").fetchone()
    except sqlite3.OperationalError:   # pre-prs_meta catalog
        return False
    return row is not None and row[0] == str(_PRS_SCORING_VERSION)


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
        recs = by_pos.get((nc, pos), [])
        for v in recs:
            al = _gt_alleles(v["gt"], v["ref"], v["alt"])
            if al and len(al) == 2:
                d, pal = _effect_dosage(al, m["effect_allele"], m["other_allele"],
                                        (v["ref"], v["alt"]))
                if d is not None:
                    dosage, palindromic = d, palindromic or pal
                    break
        if dosage is None and not recs and m["ref_allele"] and (
                callable_at is None or callable_at(nc, pos)):
            # Uncalled site that IS in the reference panel -> homozygous reference (a
            # variant-only store omits hom-ref sites; the panel carries 0|0 rows, so this
            # matches its observation model). Gated on `callable_at` so a no-coverage site
            # is treated as no-data (mean-imputed below), not silently asserted hom-ref.
            # Only when the genome has NO record here: a record we couldn't match (no-call,
            # haploid, an indel at a SNP site, an allele outside the model's set) means
            # the site is not an omitted hom-ref, so it is mean-imputed instead.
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
                      order_by, limit, offset) -> PrsOut:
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
            return PrsOut(total_matches=0, factors=[])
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
        dists_current = _prs_distributions_current(prs)

    # Raw scores are precomputed per-genome by build_prs_precomputed (stamped with this
    # catalog's signature), so the query is a keyed lookup — never the multi-million-row
    # prs_models scan + genome position-join that used to hang. A score with no fresh
    # precompute is skipped (graceful degradation); but if NONE of the matched scores are
    # precomputed, the precompute is stale/absent for this catalog — that's an operator
    # error, not "no matches", so we raise instead of silently returning empty.
    sig = _prs_precompute_sig(config.prs_db_path())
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
        # Stale/missing after a deploy or prs.db swap: start the background refresh
        # (no-op if one is already running) so the next query in ~30 min succeeds.
        from mcp_server.prs_refresh import refresh_prs_precompute
        running = refresh_prs_precompute()
        raise GenoscopeError(
            "matched PRS scores are not precomputed for the current catalog",
            entity="prs_precomputed",
            suggestion=("a background precompute for this genome is running — retry in "
                        "~30 minutes" if running else
                        "run build_prs_precomputed.py for this genome against the served "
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
        if sd and not dists_current:
            # Built by older scoring code (prs_meta): imputes differently from the genome
            # side, so a percentile would be miscalibrated — withhold it until prs.db is
            # rebuilt (build_prs_distributions --fill-eaf).
            caveats.append("reference_distribution_outdated")
        elif sd:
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
        # Reference-allele-dominated + extreme: uncertain regardless of coverage track
        # (platform vs low-coverage-panel calling differences), see _PRS_PLATFORM_REF_FRAC.
        if (has_ref_frac and pct is not None and (pct >= 99 or pct <= 1)
                and (p["ref_frac"] or 0) >= _PRS_PLATFORM_REF_FRAC):
            caveats.append("platform_sensitive")
        factors.append(RiskFactor(
            score_id=sid, trait_reported=s["trait_reported"], trait_efo=s["trait_efo"],
            topics=sorted(topic_map.get(sid, [])), weight_type=s["weight_type"],
            raw_score=round(raw, 6), variants_used=used, variants_mapped=mapped,
            variants_total=total, coverage=round(coverage, 4), percentile=pct,
            reference_population=ref_pop, ancestry_flag=ancestry_flag, caveats=caveats))

    factors.sort(key=_PRS_ORDER[order_by])
    return PrsOut(total_matches=len(factors), factors=factors[offset:offset + limit])


@mcp.tool()
@tool_guard
async def polygenic_scores(topics: list[str] | str | None = None,
                           score_id: str | None = None, trait: str | None = None,
                           min_coverage: float = 0.9, population: str | None = None,
                           order_by: str = "percentile_then_coverage",
                           limit: int = 25, offset: int = 0) -> PrsOut | ErrorOut:
    """Rank this genome against published **PGS Catalog** polygenic scores — an ordered
    list of evaluated **risk factors**, one `RiskFactor` per score (raw_score, coverage,
    and a percentile vs a 1000 Genomes reference when available). `raw_score` is
    `Σ wᵢ·dosageᵢ` over the score's variants (OR/HR weights summed in log space); a
    variant the genome doesn't call is **mean-imputed** at `2·effect_allele_freq`, not
    dropped, so `coverage = variants_used/variants_total` is a separate reliability signal
    (`variants_total` = the published variant count). Scores below `min_coverage`
    (default 0.9) are dropped; those still incomplete carry a `low_coverage` caveat.
    An extreme percentile on a reference-allele-dominated score carries a
    `platform_sensitive` caveat: treat it as uncertain (see RiskFactor.caveats).
    `reference_distribution_outdated` means no percentile until the reference is rebuilt.
    **`topics`** filters by trait category (membership — a score under any matching
    category is kept). **Pass only topics from the `genome://prs/topics` resource;
    unknown topics are rejected** with the valid set. `score_id` selects one score;
    `trait` matches either an ontology id (`trait_efo`, e.g. `EFO_0001645`) or the
    human trait label (`trait_reported`, case-insensitive substring — e.g. `height`).
    `population` (a superpopulation EUR/EAS/AFR/
    SAS/AMR — from `infer_ancestry`) picks the reference distribution and flags an
    ancestry mismatch. `order_by` ∈ {percentile_then_coverage (default — interpretable
    scores first, then by coverage), coverage_desc, trait}; page with `limit` (≤100) +
    `offset`; `total_matches` is the full count. Percentiles are relative to the
    reference panel, **not** a clinical diagnosis — informational only."""
    if order_by not in _PRS_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_PRS_ORDER)}")
    if isinstance(topics, str):
        topics = [topics]
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    return await asyncio.to_thread(
        _polygenic_scores, topics, score_id, trait, float(min_coverage), population,
        order_by, limit, offset)
