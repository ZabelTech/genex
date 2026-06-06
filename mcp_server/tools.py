"""The four local-only v1 tools (mcp.spec.md §8). All SQLite work runs off the
event loop via asyncio.to_thread (we share the webapp's loop). On a GenoscopeError
`tool_guard` returns a structured `ErrorOut`; otherwise tools return their typed
success model, so FastMCP emits outputSchema + structuredContent (spec §6)."""

from __future__ import annotations

import asyncio
import functools
import json
import os
import re
import sqlite3
from contextlib import closing

from . import config
from .app import mcp
from .errors import GenoscopeError, NotFound
from .schemas import (Article, Capped, ErrorOut, Finding, FindingsOut,
                      LiteratureOut, SnpediaMatch, SnpediaPageOut, SnpediaSearchOut,
                      VariantOut, VariantsOut)

ATTRIB = "Source: SNPedia (snpedia.com), CC-BY-NC-SA 3.0"
_RSID = re.compile(r"(?:rs)?(\d+)$", re.IGNORECASE)

# BM25 column weights for relevance ranking (relevance-ranking spec §1-2). Named
# constants, tuned against the eval set — not magic numbers. A title hit must
# outrank a body-only hit, so title is weighted far above the body/abstract.
BM25_TITLE_W = 10.0
BM25_ABSTRACT_W = 1.0
# SNPedia: an rsid token is a near-identifier match (> title mention > body).
BM25_SNP_RSID_W = 10.0
BM25_SNP_TITLE_W = 5.0
BM25_SNP_BODY_W = 1.0


def _norm_rsid(v) -> str | None:
    if not v:
        return None
    m = _RSID.search(str(v).strip())
    return f"rs{int(m.group(1))}" if m else None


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
        try:
            result = await fn(*a, **k)
        except GenoscopeError as e:
            return ErrorOut(error_type=e.error_type, message=e.message,
                            entity=e.entity, suggestion=e.suggestion)
        return _cap_response(result, k)
    return wrapper


def _cap_response(result, kwargs):
    """Hold a tool response to config.max_response_chars() (response-size-limit spec).
    Exact by-id results are cap-exempt and pass through whole; non-list responses
    (ErrorOut, SnpediaPageOut) too. A list response over budget sheds trailing items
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


def _fts_query(text) -> str | None:
    """Sanitize raw user keyword input into a safe FTS5 MATCH expression
    (relevance-ranking spec §3). Tokenize on whitespace, escape embedded `"`, and
    re-quote each token as a phrase; tokens combine with FTS5's implicit AND. A
    user's explicit "quoted phrase" is preserved as one phrase token. Metachars
    like `-786 T/C` become quoted phrases instead of FTS5 operators, so the query
    can't raise `fts5: syntax error`. Returns None when there are no real tokens
    (caller treats that as "no results", not an error)."""
    if not text:
        return None
    tokens, buf, in_quote = [], [], False
    for ch in str(text):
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
    phrases = ['"' + t.replace('"', '""') + '"' for t in tokens if t.strip()]
    return " ".join(phrases) or None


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
                         repute: str | None = None, keyword: str | None = None,
                         limit: int = 25, offset: int = 0,
                         order_by: str = "magnitude_desc",
                         clump: bool = False,
                         include_retracted: bool = False) -> FindingsOut | ErrorOut:
    """Findings for the user's genome — generic `Finding` objects with a `type`:
    "snpedia" (a genotype you carry that SNPedia annotates: id=rsid, content=page
    wikitext, magnitude/repute, pmids=papers the page cites) and "pmid" (a paper
    cited by a variant you carry whose title/abstract matched `keyword`: id=PMID,
    content=abstract, year/journal/pub_types, anchored to the variant via
    variant_id). Without `keyword` only snpedia findings are returned. With `keyword`
    you get snpedia findings whose own annotation (summary or page) matches PLUS pmid
    findings for cited papers whose abstract/title matches — both. Filter by gene,
    magnitude range, repute, chromosome. `content` (full wikitext/abstract) is always
    populated for the returned set. Snpedia findings carry a clump_id/clump_size
    grouping correlated odds ratios (don't multiply); `clump=True` collapses each
    clump to its lead. `gene` is the canonical dbSNP GENEINFO gene (null if dbSNP
    assigns none). `total_matches` is the full count; page the ordered result with
    `limit` (≤100) + `offset`. pmid findings carry `evidence_tier` (1..4, study-type
    strength) and exclude retracted papers by default (count surfaced as
    `retracted_excluded`); `include_retracted=True` keeps them."""
    if order_by not in _ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_ORDER)}")
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    return await asyncio.to_thread(
        _query_findings, rsid, gene, chrom, min_magnitude, max_magnitude,
        repute, keyword, limit, offset, order_by, clump, include_retracted)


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
    §8). Joins each rsID's SNPedia page (title 'Rs<digits>', as `_search_snpedia`
    builds it) to `snpedia_references`, so a finding ships with its evidence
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
    (a cited paper whose abstract matches becomes its own type='pmid' finding)."""
    like = f"%{keyword}%"
    rsids = set()
    for (r,) in sn.execute("SELECT DISTINCT rsid FROM genotype_attrs "
                           "WHERE summary LIKE ?", (like,)):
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
        for (title,) in sn.execute("SELECT title FROM snpedia_pages "
                                   "WHERE title LIKE ? OR raw_json LIKE ?",
                                   (like, like)):
            rr = _norm_rsid(title)
            if rr:
                rsids.add(rr)
    return rsids


def _pmid_findings(carried, keyword, include_retracted=False):
    """type='pmid' findings: papers cited by the user's carried variants whose title
    or abstract matches `keyword`. Each is anchored to a carried variant (variant_id,
    the highest-magnitude one citing it); content = the abstract; year/journal/
    pub_types/evidence_tier carry the evidence signal. `pmids` (this paper's own
    reference list) is deferred until reference extraction (mcp.spec.md §8) — null
    for now. Retracted papers are excluded by default (include_retracted to keep
    them). Returns (findings, retracted_excluded)."""
    if not carried or not keyword:
        return [], 0
    like = f"%{keyword}%"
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
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]; ph = ",".join("?" * len(ch))
                for r in pm.execute(
                        f"SELECT pmid,title,abstract,year,journal{extra} FROM articles "
                        f"WHERE pmid IN ({ph}) AND (abstract LIKE ? OR title LIKE ?)",
                        [*ch, like, like]):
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


def _query_findings(rsid, gene, chrom, min_mag, max_mag, repute, keyword,
                    limit, offset, order_by, clump=False,
                    include_retracted=False) -> FindingsOut:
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
        kw_snpedia = _snpedia_keyword_rsids(sn, keyword) if keyword else None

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
    if keyword:
        results = [f for f in carried if f.id in kw_snpedia]
        pmid_findings, retracted_excluded = _pmid_findings(
            carried, keyword, include_retracted)
        results += pmid_findings
    else:
        results = carried

    snp = [f for f in results if f.type == "snpedia"]
    _assign_clumps(snp, blocks)  # clumping is a SNPedia odds-ratio concept (pmid: n/a)
    if clump:
        results = _collapse_clumps(snp) + [f for f in results if f.type == "pmid"]

    total = len(results)
    results.sort(key=_ORDER[order_by])
    returned = results[offset:offset + limit]  # stable page (id tiebreaker, above)
    # content (full wikitext) + cited pmids for the returned snpedia findings; pmid
    # findings already carry content (the abstract).
    _attach_content_and_pmids([f for f in returned if f.type == "snpedia"])
    return FindingsOut(total_matches=total, findings=returned, clumped=clump,
                       retracted_excluded=retracted_excluded)


# ─── search_snpedia ───────────────────────────────────────────────────────
@mcp.tool()
@tool_guard
async def search_snpedia(rsid: str | None = None, keyword: str | None = None,
                         extract_pmids: bool = True, limit: int = 20,
                         offset: int = 0
                         ) -> SnpediaPageOut | SnpediaSearchOut | ErrorOut:
    """Full SNPedia wiki content for a variant by rsID (with cited PMIDs), or a
    keyword search across SNPedia returning excerpts. The keyword search reports
    `total_matches` and pages with `limit` (≤50) + `offset`."""
    if not rsid and not keyword:
        raise GenoscopeError("provide rsid or keyword")
    limit = max(1, min(int(limit), 50))
    offset = max(0, int(offset))
    return await asyncio.to_thread(_search_snpedia, rsid, keyword, extract_pmids,
                                   limit, offset)


def _search_snpedia(rsid, keyword, extract_pmids, limit=20, offset=0):
    with closing(config.connect_ro("snpedia")) as sn:
        if rsid:
            r = _norm_rsid(rsid)
            title = "Rs" + r[2:]
            row = sn.execute("SELECT page_id,fetched_at,raw_json FROM snpedia_pages "
                             "WHERE title=? COLLATE NOCASE", (title,)).fetchone()
            if not row:
                raise NotFound(f"no SNPedia entry for {r}", entity="snpedia",
                               suggestion="try search_snpedia with a keyword")
            pmids = None
            if extract_pmids:
                pmids = [str(x["pmid"]) for x in sn.execute(
                    "SELECT DISTINCT pmid FROM snpedia_references "
                    "WHERE page_id=? AND pmid IS NOT NULL AND pmid<>''",
                    (row["page_id"],))]
            return SnpediaPageOut(rsid=r, content=_wikitext(row["raw_json"]) or "",
                                  scraped_at=row["fetched_at"], pmids=pmids,
                                  attribution=ATTRIB)
        # Relevance-ranked, paginated keyword search over the EXTRACTED wikitext
        # (snpedia_fts), ranked by bm25 with rsid > title > body (relevance-ranking
        # spec §2). Falls back to the raw_json LIKE scan when the index is absent.
        match = _fts_query(keyword) if _has_table(sn, "snpedia_fts") else None
        if _has_table(sn, "snpedia_fts"):
            try:
                if match is None:  # no real tokens -> no results (not an error)
                    return SnpediaSearchOut(keyword=keyword, total_matches=0,
                                            matches=[], attribution=ATTRIB)
                total = sn.execute("SELECT count(*) FROM snpedia_fts "
                                   "WHERE snpedia_fts MATCH ?", (match,)).fetchone()[0]
                rows = sn.execute(
                    "SELECT rsid, title, body, "
                    "bm25(snpedia_fts, ?, ?, ?) AS score FROM snpedia_fts "
                    "WHERE snpedia_fts MATCH ? "
                    "ORDER BY score, title LIMIT ? OFFSET ?",
                    (BM25_SNP_RSID_W, BM25_SNP_TITLE_W, BM25_SNP_BODY_W,
                     match, limit, offset)).fetchall()
                matches = []
                for r in rows:
                    wt = r["body"] or ""
                    i = wt.lower().find(keyword.lower())
                    ex = wt[max(0, i - 60):i + 140] if i >= 0 else wt[:200]
                    matches.append(SnpediaMatch(
                        rsid=_norm_rsid(r["title"]) or r["title"],
                        excerpt=" ".join(ex.split())[:200], score=r["score"]))
                return SnpediaSearchOut(keyword=keyword, total_matches=total,
                                        matches=matches, attribution=ATTRIB)
            except sqlite3.OperationalError:
                pass  # malformed MATCH -> empty result set, not an FTS5 syntax error
            return SnpediaSearchOut(keyword=keyword, total_matches=0, matches=[],
                                    attribution=ATTRIB)
        # Fallback: unranked raw_json LIKE scan (no FTS index built).
        like = f"%{keyword}%"
        total = sn.execute("SELECT count(*) FROM snpedia_pages WHERE raw_json LIKE ?",
                           (like,)).fetchone()[0]
        rows = sn.execute("SELECT title,raw_json FROM snpedia_pages "
                          "WHERE raw_json LIKE ? ORDER BY page_id LIMIT ? OFFSET ?",
                          (like, limit, offset)).fetchall()
        matches = []
        for r in rows:
            wt = _wikitext(r["raw_json"]) or ""
            i = wt.lower().find(keyword.lower())
            ex = wt[max(0, i - 60):i + 140] if i >= 0 else wt[:200]
            matches.append(SnpediaMatch(rsid=_norm_rsid(r["title"]) or r["title"],
                                        excerpt=" ".join(ex.split())[:200]))
        return SnpediaSearchOut(keyword=keyword, total_matches=total, matches=matches,
                                attribution=ATTRIB)


# ─── search_literature (local PubMed metadata; NOT the external PubMed API) ──
_LIT_ORDER = ("relevance", "year", "evidence")


@mcp.tool()
@tool_guard
async def search_literature(query: str | None = None, max_results: int = 10,
                            include_abstract: bool = True, pmid: str | None = None,
                            offset: int = 0,
                            include_retracted: bool = False,
                            order_by: str = "relevance") -> LiteratureOut | ErrorOut:
    """Search this genome's literature (title + abstract) — titles, journals,
    authors, abstracts, PMIDs. Fully local — no external API call. A `query` keyword
    search returns ONLY papers whose full text is cached locally (the deep layer;
    abstract-only papers are reached via query_findings instead), ranked by
    relevance (BM25, title weighted above abstract) by default; page with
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
    if not query or not query.strip():
        raise GenoscopeError("provide query or pmid")
    if order_by not in _LIT_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_LIT_ORDER)}")
    max_results = max(1, min(int(max_results), 50))
    offset = max(0, int(offset))
    return await asyncio.to_thread(_search_literature, query.strip(),
                                   max_results, offset, include_abstract,
                                   order_by, include_retracted)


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
        # ordering rather than claim a ranking they can't produce.
        like = f"%{query}%"
        # `ft`/`ret` reference `a.*`; the LIKE scan aliases articles AS a too.
        base = f"FROM articles a WHERE (a.title LIKE ? OR a.abstract LIKE ?){ft}"
        total = pm.execute(f"SELECT count(*) {base}{ret}",
                           (like, like)).fetchone()[0]
        retracted_excluded = 0
        if has_ret and not include_retracted:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {base} AND a.retracted=1",
                (like, like)).fetchone()[0]
        # `pmid` as a tiebreaker makes the year-desc order TOTAL -> stable paging.
        rows = pm.execute(
            f"SELECT {_art_cols(pm)} {base}{ret} "
            "ORDER BY a.year DESC NULLS LAST, a.pmid LIMIT ? OFFSET ?",
            (like, like, max_results, offset)).fetchall()
        arts = [_article_from_row(pm, r, include_abstract,
                                  evidence_tier=_evidence_tier(pm, r)) for r in rows]
    return LiteratureOut(query=query, total_matches=total,
                         returned=len(arts), articles=arts,
                         retracted_excluded=retracted_excluded)


def _search_literature_fts(pm, query, max_results, offset, include_abstract,
                           order_by, ft, ret, has_ret, include_retracted):
    """FTS5/BM25 keyword search over `articles_fts`. Joins each match back to
    `articles` for the surfaced columns + the full-text restriction (`ft`) + the
    retraction filter (`ret`). Ranks by bm25 (title ×10 > abstract ×1) so a title
    hit outranks a body-only hit; `year` is the tiebreaker (and the primary key for
    order_by="year"). Consumes `articles.evidence_tier` defensively (sibling
    evidence-tier spec): surfaced as a field always, used as the primary sort only
    for order_by="evidence", and if that column is absent the evidence mode degrades
    to pure relevance — never references a missing column. Drops retracted papers by
    default and surfaces the count (`retracted_excluded`), mirroring the LIKE path.
    Returns None on a malformed MATCH so the caller falls back to LIKE (no FTS5
    syntax error escapes)."""
    match = _fts_query(query)
    if match is None:
        return LiteratureOut(query=query, total_matches=0, returned=0, articles=[])
    has_tier = _has_columns(pm, "articles", "evidence_tier")
    tier_sel = "a.evidence_tier AS evidence_tier" if has_tier else "NULL AS evidence_tier"
    # bm25() is more-negative = more-relevant; ascending puts best first.
    rank = "bm25(articles_fts, ?, ?)"
    if order_by == "year":
        order = "a.year DESC NULLS LAST, score, a.pmid"
    elif order_by == "evidence" and has_tier:
        # tier desc, then relevance (best bm25), then year — explicit quality-first.
        order = "a.evidence_tier DESC NULLS LAST, score, a.year DESC NULLS LAST, a.pmid"
    else:  # relevance (default), or evidence degraded to relevance (no tier column)
        order = "score, a.year DESC NULLS LAST, a.pmid"
    base = ("FROM articles_fts JOIN articles a ON a.rowid = articles_fts.rowid "
            f"WHERE articles_fts MATCH ?{ft}")
    try:
        total = pm.execute(f"SELECT count(*) {base}{ret}", (match,)).fetchone()[0]
        retracted_excluded = 0
        if has_ret and not include_retracted:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {base} AND a.retracted=1", (match,)).fetchone()[0]
        rows = pm.execute(
            f"SELECT {', '.join('a.' + c for c in _ART_COLS.split(','))}, "
            f"{rank} AS score, {tier_sel} {base}{ret} "
            f"ORDER BY {order} LIMIT ? OFFSET ?",
            (BM25_TITLE_W, BM25_ABSTRACT_W, match, max_results, offset)).fetchall()
    except sqlite3.OperationalError:
        return None  # malformed MATCH -> caller's LIKE fallback (no syntax error out)
    arts = [_article_from_row(pm, r, include_abstract, score=r["score"],
                              evidence_tier=r["evidence_tier"]) for r in rows]
    return LiteratureOut(query=query, total_matches=total,
                         returned=len(arts), articles=arts,
                         retracted_excluded=retracted_excluded)
