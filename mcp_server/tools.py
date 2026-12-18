"""The three local-only v1 tools (mcp.spec.md §8). All SQLite work runs off the
event loop via asyncio.to_thread (we share the webapp's loop). On a GenoscopeError
`tool_guard` returns a structured `ErrorOut`; otherwise tools return their typed
success model, so FastMCP emits outputSchema + structuredContent (spec §6)."""

from __future__ import annotations

import asyncio
import json
import logging
import os
import re
import sqlite3
import string
from contextlib import closing
from dataclasses import dataclass, field
from decimal import ROUND_HALF_UP, Decimal

from . import (ancestry_inference, availability, call_quality, config, coordinates, coverage,
               frequencies, genome_context, genotype_calls, prs_store, retrieval, scoring,
               sqlite_checks, summary_checks, trait_panel, trait_rules)
from .variant_stats import (fold_stats, int_or_none, meta_values, stored_stats, variant_stats)
from .sqlite_checks import has_table
from .app import mcp
from .tool_guard import tool_guard
from .coverage import chrom_aliases, chrom_key, coverage_source
from .errors import GenoscopeError, NotFound
from .genotypes import COMPLEMENT, gt_alleles
from .schemas import (AncestryOut, AncestrySummary, AnnotationSummary, Article, BaseRate,
                      CallQuality, CoverageSummary, DiscoverOut,
                      ErrorOut, Evidence, Finding, FindingsOut, FrequencyBands,
                      FrequencyOut, FrequencyPopulation, FrequencySummary,
                      GenomeSummaryOut, GwasStatement, Insight, LiteratureOut,
                      PrsHeadline, PrsOut,
                      PrsValidation, Rarity, RiskFactor, SnpediaCounts,
                      SummarySubject, VariantOut, VariantsOut)

# Remaining imports used by clinical, lineage, PGx, resources, vocabulary and the evaluator.
from .ancestry_inference import infer_population as _infer_ancestry
from .availability import has_pop_freq as _has_pop_freq, hint as _hint
from .call_quality import low_confidence as _low_confidence
from .coordinates import lift_to_grch37 as _lift_to_grch37, normalize_build as _normalize_build
from .coverage import callable_status as _callable_status
from .genome_context import (GenotypeContext as _FunCtx,
                             determine_genotype as _determine_genotype,
                             looks_like_wgs as _looks_like_wgs)
from .genotype_calls import PLACEHOLDER_ALTS as _PLACEHOLDER_ALTS
from .retrieval import fts_query as _fts_query, pubmed as _pubmed
from .sqlite_checks import row_dict as _row
from .summary_checks import (LIVE_NOTE as _LIVE_NOTE, NO_RSID_NOTE as _NO_RSID_NOTE,
                             Y_CALLS_MALE_MIN as Y_CALLS_MALE_MIN, sex_check as _sex_check)
from .trait_panel import load_panel as _load_panel

_log = logging.getLogger("genoscope.tools")

_GENOSET = re.compile(r"gs(\d+)", re.IGNORECASE | re.ASCII)


def _norm_genoset(v) -> str | None:
    """The canonical genoset id (`gs123`) for a caller-supplied value, or None when the
    value is not one.

    D47: STRICT where `coordinates.norm_rsid` is deliberately permissive. `coordinates.norm_rsid` SEARCHES for
    trailing digits, so `gs1` becomes `rs1` — a confident answer about an unrelated
    variant, which is the silent wrongness D45 exists to prevent and the reason the
    genoset parameter cannot be routed through it. So the whole value must be `gs` and
    digits: no prefixless digits (a pasted rsID's digits would resolve to a real but
    unrelated genoset), no `rs`, nothing embedded in other text. Case is free, because
    the catalog writes the id `gs123` and its page title `Gs123`."""
    m = _GENOSET.fullmatch(str(v or "").strip())
    if m:
        try:
            return f"gs{int(m.group(1))}"
        except ValueError:  # Python's integer conversion limit
            pass
    return None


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
    miss retries at its GRCh37 position with compatible alleles. Without a variant,
    `status` and `region_mean_dp` distinguish `homozygous_reference` from `no_coverage`,
    `filtered` (failed call) and `estimated_coverage` (interpolated depth). The last
    three leave the genotype unknown.
    `frequency` holds the 1000 Genomes allele frequency overall and by superpopulation,
    or a status of `not_seen`, `no_reference` (contig not covered, e.g. chrM) or
    `not_built`; unseen is not proof of a new variant.
    Parameters: `rsid` (digits, optional 'rs' prefix), or both `chrom` and `pos` (1-based);
    all three default to none.
    `build` (default 'GRCh37', the genome's own build) is the build of a supplied
    chrom/pos; 'GRCh38' is lifted to GRCh37 first and `lifted_from` records the input.
    rsIDs are never lifted.
    Failures: neither form given -> error "provide either rsid, or both chrom and pos".
    No record and no coverage track -> `not_found`, which is not proof of absence
    either. An unmappable GRCh38 coordinate -> `not_found`, never a wrong-build hit.
    Limits are in the server instructions."""
    if rsid is not None:
        rsid = coordinates.public_rsid(rsid)
    if not rsid and not (chrom and pos is not None):
        raise GenoscopeError(
            "provide either rsid, or both chrom and pos",
            suggestion="e.g. rsid='rs53576', or chrom='3' and pos=8762685")
    return await asyncio.to_thread(_query_variant, rsid, chrom, pos, build)


def _snpedia_loci(rsid):
    """All GRCh37 (chrom,pos,ref,alt) dbSNP records for an rsID from snpedia_loci,
    or [] if the table/rsID is absent. Lets query_variant recover when the genome's
    stored rsID differs from the queried one (co-located dbSNP records / merges) —
    they share the position; ref/alt let the fallback drop allele-incompatible
    co-located variants."""
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            if not has_table(sn, "snpedia_loci"):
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


def _query_variant(rsid, chrom, pos, build="GRCh37") -> VariantsOut:
    b = coordinates.normalize_build(build)
    lifted_from = None
    if chrom is not None and pos is not None and b == "GRCh38":
        lifted_from = f"GRCh38 {chrom}:{pos}"  # record the input before we overwrite it
        chrom, pos = coordinates.lift_to_grch37(chrom, pos)
    cols = "chrom,pos,rsid,ref,alt,gt,gq,dp,qual,filter"

    def at_position(conn, ch, p):
        names = chrom_aliases(ch)
        marks = ",".join("?" for _ in names)
        return conn.execute(f"SELECT {cols} FROM variants WHERE chrom IN ({marks}) AND pos=?",
                            (*names, int(p))).fetchall()

    cover = None
    with closing(config.connect_ro("genome")) as c:
        if rsid:
            ent = coordinates.norm_rsid(rsid)
            rows = c.execute(f"SELECT {cols} FROM variants WHERE rsid=?",
                             (ent,)).fetchall()
            sites = []
            if not rows:  # rsID miss: recover via the rsID's GRCh37 locus (the
                by_loc = {}  # genome may key a co-located rsID here). Group dbSNP
                for ch, p, ref, alt in _snpedia_loci(ent):  # records by position,
                    by_loc.setdefault((chrom_key(ch), int(p)), []).append((ref, alt))
                rows = []  # then keep only genome rows whose alleles match this
                for (ch, p), recs in by_loc.items():  # rsID — drops co-located
                    cand = at_position(c, ch, p)
                    rows += [v for v in cand
                             if _allele_compatible(v["ref"], v["alt"], recs)]
                    # A different ALT at this position rules out inferring a
                    # reference genotype from coverage alone.
                    if not cand:
                        sites.append((ch, p))
        else:
            ent = f"{chrom}:{pos}"
            sites = [(str(chrom), int(pos))]
            rows = at_position(c, chrom, pos)
        if not rows:  # no ALT call here — is the site callable (hom-ref) or unread?
            cover = coverage.callable_status(c, sites)
        else:
            freq = genotype_calls.row_frequencies(c, rows)
    if not rows:
        if cover:
            return VariantsOut(total_matches=0, variants=[], status=cover[0],
                               region_mean_dp=cover[1], query_build=b,
                               lifted_from=lifted_from)
        raise NotFound(f"variant {ent} not found in this genome", entity="variant",
                       suggestion="check the rsID / position (genome build is GRCh37)")
    rows.sort(key=lambda r: r["filter"] != "PASS")  # PASS first; stable otherwise
    return VariantsOut(total_matches=len(rows),
                       variants=[VariantOut(**sqlite_checks.row_dict(v), frequency=FrequencyOut(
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
                         include_retracted: bool = True,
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
    Parameters default to none unless noted. `rsid` (digits, optional 'rs' prefix, uncapped alone);
    `gene` (dbSNP symbol); `chrom`; `genoset` ('gs123', that rule alone, by-id);
    `min_magnitude`/`max_magnitude`; `repute` ('Good' or 'Bad', case-insensitive);
    `keyword`, a string or a list (items OR'd, words within an item AND'd), which
    snpedia and genoset findings must match too; `population` EUR/EAS/AFR/SAS/AMR from
    `infer_ancestry`, adding `population_geno_freq`, a `rarity_phrase` to quote as given
    and `frequency_flag`; `limit` 25, clamped 1-100, + `offset` 0 (`more_results` gives the next call);
    `order_by`
    'magnitude_desc' (default), 'magnitude_asc', 'gene', 'chrom_pos'; `clump` false
    (uses the population's LD map, default EUR, or warns and leaves sites ungrouped);
    `include_retracted` true, flagged `retracted`;
    false drops them, counted.
    Keyword terms are MeSH (`genome://mesh`); retry a lay term with the clinical name.
    Limits, clumping included, are in the server instructions.
    Failures: invalid `order_by` -> the choices; a bad, unknown or site-filtered
    `genoset` -> error; `keyword` matching nothing -> no findings plus a `suggestion`; an
    unknown `repute` matches nothing and an unknown `population` adds no frequency
    fields, neither rejected."""
    if order_by not in _ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_ORDER)}")
    if repute and repute.lower() in ("good", "bad"):
        repute = repute.capitalize()  # SNPedia's genotype lookup is case-sensitive
    if rsid is not None:
        rsid = coordinates.public_rsid(rsid)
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
    if retrieval.terms(keyword) and out.total_matches == 0:
        out.suggestion = retrieval.reformulate_suggestion(keyword)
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


def _ld_population(population):
    return (population or "EUR").strip().upper()


def _load_ld_blocks(sn, population=None):
    """Return one population's blocks, {} if missing or None for conflicting maps."""
    if not has_table(sn, "ld_blocks"):
        return {}
    rows = sn.execute("SELECT chrom,start,end,block_id,population FROM ld_blocks "
                      "WHERE trim(population, ?)=? COLLATE NOCASE",
                      (string.whitespace, _ld_population(population)))
    blocks = {}
    labels = set()
    for r in rows:
        # Legacy imports could keep both EUR and eur. There is no timestamp
        # to identify the current map, so never merge the two sets of blocks.
        labels.add(r["population"])
        if len(labels) > 1:
            return None
        blocks.setdefault(chrom_key(r["chrom"]), []).append(
            (r["start"], r["end"], r["block_id"]))
    return blocks


def _clump_key(f, blocks):
    """An uncovered marker has no known LD block, even if another shares its gene."""
    chrom = chrom_key(f.chrom)
    for s, e, bid in blocks.get(chrom, []):
        if f.pos is not None and s <= f.pos <= e:
            return ("block", chrom, bid)  # block IDs can restart on each chromosome
    return None


def _assign_clumps(findings, blocks, population):
    """Stamp only mapped findings, returning a warning for sites left ungrouped."""
    from collections import Counter
    if not findings:
        return None
    if blocks is None:
        return (f"Conflicting {_ld_population(population)} LD maps. SNPedia genotype "
                "findings are ungrouped until this population is reimported.")
    keys = [_clump_key(f, blocks) for f in findings]
    sizes, ids = Counter(keys), {}
    for f, k in zip(findings, keys):
        if k is None:
            continue
        f.clump_id = ids.setdefault(k, len(ids))
        f.clump_size = sizes[k]
    if None in sizes:
        pop = _ld_population(population)
        if not blocks:
            return f"No {pop} LD map is available. SNPedia genotype findings are ungrouped."
        return f"Genotype findings outside the {pop} LD map are ungrouped."
    return None


def _collapse_clumps(findings):
    """One lead per clump (highest magnitude); the lead lists its suppressed
    members + a note. Findings must already carry clump_id (via _assign_clumps)."""
    groups, leads = {}, []
    for f in findings:
        if f.clump_id is None:
            leads.append(f)
        else:
            groups.setdefault(f.clump_id, []).append(f)
    for members in groups.values():
        members.sort(key=lambda f: (-(f.magnitude or 0.0), f.id))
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
    if not (has_table(sn, "snpedia_references") and has_table(sn, "snpedia_pages")):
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
    AND (the page leg) / a substring (the summary leg) — see `retrieval.fts_query`/`retrieval.like_or`."""
    terms = retrieval.terms(keyword)
    if not terms:
        return set()
    rsids = set()
    sclause, sparams = retrieval.like_or(terms, "summary")
    for (r,) in sn.execute(
            f"SELECT DISTINCT rsid FROM genotype_attrs WHERE {sclause}", sparams):
        if r:
            rsids.add(r)
    if has_table(sn, "snpedia_fts"):
        match = retrieval.fts_query(keyword)
        if match:
            try:
                for (rsid,) in sn.execute(
                        "SELECT rsid FROM snpedia_fts WHERE snpedia_fts MATCH ?",
                        (match,)):
                    rr = coordinates.exact_rsid(rsid)
                    if rr:
                        rsids.add(rr)
            except sqlite3.OperationalError:
                pass  # malformed MATCH -> no page-text matches (summary leg stands)
    elif has_table(sn, "snpedia_pages"):
        pclause, pparams = retrieval.like_or(terms, "title", "raw_json")
        for (title,) in sn.execute(
                f"SELECT title FROM snpedia_pages WHERE {pclause}", pparams):
            rr = coordinates.exact_rsid(title)
            if rr:
                rsids.add(rr)
    return rsids


def _mesh_match_pmids(pm, keyword) -> set | None:
    """PMIDs whose MeSH descriptors match `keyword` — curated-vocabulary recall
    (mesh-enrichment spec, Consumer A: tag match, not thesaurus expansion). Prefers
    the `mesh_fts` index (porter-stemmed, AND-tokenized via `retrieval.fts_query`, same
    surface as the title/abstract search); falls back to a token-AND LIKE over the
    `mesh` table when the index isn't built. Returns the matching PMID set, an empty
    set when the keyword has no usable tokens, or None when the corpus carries no
    MeSH data at all (so the caller skips the MeSH leg rather than claiming a miss)."""
    if has_table(pm, "mesh_fts"):
        m = retrieval.fts_query(keyword)
        if not m:
            return set()
        try:
            return {r[0] for r in pm.execute(
                "SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?", (m,))}
        except sqlite3.OperationalError:
            pass  # malformed MATCH -> fall through to the LIKE scan
    if has_table(pm, "mesh"):
        # per item: token-AND over descriptor; items OR'd (mirrors retrieval.fts_query).
        groups, params = [], []
        for item in retrieval.terms(keyword):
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


def _pmid_findings(carried, keyword, include_retracted=True):
    """type='pmid' findings: papers cited by the user's carried variants whose title
    or abstract matches `keyword` — OR whose MeSH descriptors match it (curated-
    vocabulary recall, mesh-enrichment spec; `_mesh_match_pmids`). Each is anchored
    to a carried variant (variant_id, the highest-magnitude one citing it); content =
    the abstract; year/journal/
    pub_types/evidence_tier carry the evidence signal. `pmids` (this paper's own
    reference list) is deferred until reference extraction (mcp.spec.md §8) — null
    for now. Retracted papers are returned by default and flagged `retracted`
    (include_retracted=False drops them and counts them instead). `keyword` is
    str | list[str]: list items OR'd, whitespace within an item
    AND (MeSH) / a substring (title/abstract). Returns (findings, retracted_excluded)."""
    terms = retrieval.terms(keyword)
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
        if not (has_table(sn, "snpedia_pages")
                and has_table(sn, "snpedia_references")):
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
        with retrieval.pubmed() as pm:
            # MeSH-tag recall: cited papers whose descriptors match the keyword, even
            # when the title/abstract don't (mesh-enrichment spec). Scoped to the
            # cited set so the per-batch predicate stays bounded.
            mesh_hit = _mesh_match_pmids(pm, keyword)
            mesh_hit = (mesh_hit & set(cited)) if mesh_hit else set()
            like_clause, like_params = retrieval.like_or(terms, "abstract", "title")
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]; ph = ",".join("?" * len(ch))
                mh = [p for p in ch if p in mesh_hit]
                cond = like_clause
                params = [*ch, *like_params]
                if mh:
                    cond += f" OR pmid IN ({','.join('?' * len(mh))})"
                    params += mh
                for r in pm.execute(
                        "SELECT pmid,title,abstract,year,journal,evidence_tier,retracted FROM articles "
                        f"WHERE pmid IN ({ph}) AND ({cond})", params):
                    retracted = retrieval.row_retracted(r)
                    if retracted and not include_retracted:
                        retracted_excluded += 1
                        continue
                    meta[str(r["pmid"])] = (
                        r["title"], r["abstract"], r["year"], r["journal"],
                        r["evidence_tier"], retracted)
            if meta and has_table(pm, "pub_types"):
                matched = sorted(meta)
                for i in range(0, len(matched), 900):
                    ch = matched[i:i + 900]; ph = ",".join("?" * len(ch))
                    for r in pm.execute("SELECT pmid,pub_type FROM pub_types "
                                        f"WHERE pmid IN ({ph})", ch):
                        ptypes.setdefault(str(r["pmid"]), []).append(r["pub_type"])
    except NotFound:
        return [], 0
    out = []
    for pmid in sorted(meta):
        title, abstract, year, journal, tier, retracted = meta[pmid]
        a = min((anchor[r] for r in cited[pmid]),
                key=lambda f: (-(f.magnitude or 0.0), f.id))
        out.append(Finding(
            type="pmid", id=pmid, variant_id=a.id, summary=title, content=abstract,
            pmids=None, gene=a.gene, chrom=a.chrom, pos=a.pos, genotype=a.genotype,
            year=year, journal=journal, pub_types=ptypes.get(pmid) or None,
            evidence_tier=tier, evidence_label=retrieval.tier_label(tier),
            retracted=retracted))
    return out, retracted_excluded


def _attach_content_and_pmids(snpedia_findings):
    """For type='snpedia' findings (the returned set): content = the SNPedia page
    prose as plain text (`_wikitext_to_text`, always), pmids = the page's cited PMIDs (evidence handles)."""
    if not snpedia_findings:
        return
    by_title = {f"Rs{f.id[2:]}": f for f in snpedia_findings}
    with closing(config.connect_ro("snpedia")) as sn:
        if has_table(sn, "snpedia_pages"):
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
            if i >= n or s[i] != ",":
                raise ValueError("atleast expects a comma after the count")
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
        parts = [a.strip() for a in s[j + 1:k].split(";")]
        if len(parts) > 2 or any(not re.fullmatch(r"[a-zA-Z0-9+-]+", a) for a in parts):
            raise ValueError("expected one allele or a pair separated by ';'")
        if len(parts) == 2:
            return ("geno", ident, *parts), k + 1
        return ("allele", ident, parts[0]), k + 1
    return ("gs", ident), i            # bare reference (a nested genoset)


def _allele_carried(user, allele, orientation) -> bool:
    """True iff the user's plus-strand genotype carries `allele`, normalising the
    SNPedia allele to the plus strand via StabilizedOrientation (reverse-complement
    when 'minus'; single-base only) — same convention as `genotype_calls.alleles_match`."""
    a = allele.upper()
    if orientation == "minus" and a in COMPLEMENT:
        a = COMPLEMENT[a]
    return a in [x.upper() for x in user]


def _eval_node(node, alleles, orient, gcrit, cache, stack) -> bool | None:
    """None means undetermined. Only a known mismatch can satisfy a negation."""
    kind = node[0]
    if kind == "op":
        op, args = node[1], node[2]
        if not args:
            return None
        if op == "not":
            if len(args) != 1:
                return None
            value = _eval_node(args[0], alleles, orient, gcrit, cache, stack)
            return None if value is None else not value
        vals = [_eval_node(a, alleles, orient, gcrit, cache, stack) for a in args]
        # AND and OR are threshold rules too. Unknown votes matter only if
        # they could change the result.
        threshold = {"and": len(vals), "or": 1, "atleast": node[3]}[op]
        yes = vals.count(True)
        if yes >= threshold:
            return True
        if yes + vals.count(None) < threshold:
            return False
        return None
    if kind == "geno":
        _, rsid, a1, a2 = node
        u = alleles.get(rsid)
        return genotype_calls.alleles_match(u, a1, a2, orient.get(rsid)) if u else None
    if kind == "allele":
        _, rsid, a = node
        u = alleles.get(rsid)
        return _allele_carried(u, a, orient.get(rsid)) if u else None
    if kind == "gs":
        return _gs_fires(node[1], alleles, orient, gcrit, cache, stack)
    return None


def _gs_fires(gs, alleles, orient, gcrit, cache, stack) -> bool | None:
    """Preserve unknown results through nested rules, including reference cycles."""
    if gs in cache:
        return cache[gs]
    crit = gcrit.get(gs)
    if not crit or gs in stack:
        return None
    stack.add(gs)
    try:
        node, end = _parse_criteria(crit)
        if crit[end:].strip():
            raise ValueError("unexpected text after genoset rule")
        res = _eval_node(node, alleles, orient, gcrit, cache, stack)
    except (ValueError, IndexError, RecursionError):
        res = None
    finally:
        stack.discard(gs)
    # A nested cycle can resolve once its parent is decided by another branch.
    if res is not None or not stack:
        cache[gs] = res
    return res


def _genoset_findings(min_mag, max_mag, repute, keyword, genoset=None) -> list:
    """type='genoset' Findings for SNPedia genosets that FIRE against the genome —
    boolean rules (`genoset_attrs.criteria`) over the same resolved genotypes as
    SNPedia findings. Filtered by magnitude/repute and (by summary) keyword. [] when genoset_attrs
    isn't built. Content + cited PMIDs are attached later, for the paged set only.

    D47: `genoset` (an already-canonical `gs123`) evaluates that ONE rule instead of all
    of them, and an id the catalog does not carry is a loud `NotFound` rather than an
    empty page — an explicit by-id fetch that answers "nothing" for a typo is the kind of
    silence Rule 11 forbids. A rule that is in the catalog and does not fire still
    returns []: the rule exists, but is false or undetermined. The criteria map
    is NOT pruned to the one id, because a genoset's criteria may reference other
    genosets and pruning would make a nested rule silently false."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "genoset_attrs"):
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
    # Resolve co-located aliases and split rows exactly as for direct findings.
    rsids = {r for c in gcrit.values()
             for r in (coordinates.norm_rsid(x) for x in re.findall(r"rs\d+", c, re.I)) if r}
    alleles = {}  # rsid -> [allele, allele] (the user's plus-strand genotype)
    try:
        for rsid, v in genotype_calls.resolved_genotypes(rsids).items():
            al = gt_alleles(v["gt"], v["ref"], v["alt"])
            if al and len(al) == 2:
                alleles[rsid] = al
    except GenoscopeError:
        if genoset:
            raise      # D47: a by-id fetch must not read "no genome" as "it did not fire"
        return []
    terms = retrieval.terms(keyword)
    cache, out = {}, []
    for gs in ([genoset] if genoset else gcrit):
        if _gs_fires(gs, alleles, orient, gcrit, cache, set()) is not True:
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
        if not has_table(sn, "snpedia_pages"):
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
        if page_f and has_table(sn, "snpedia_references"):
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
def _attach_population_freq(pairs, population):
    """Annotate snpedia findings with the user's genotype frequency in `population`
    (a superpopulation: EUR/EAS/AFR/SAS/AMR) and a frequency_flag when it's rare/
    absent there. Uses the genome's plus-strand genotype at each finding's position,
    matched to plus-strand `pop_freq`. No-ops when pop_freq is absent."""
    pop = (population or "").upper()
    if not pairs or pop not in ancestry_inference.SUPERPOPS:
        return
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "pop_freq"):
            return
        rsids = [f.id for f, _ in pairs]
        freq = {}  # rsid -> {genotype -> af}
        for i in range(0, len(rsids), 900):
            ch = rsids[i:i + 900]; ph = ",".join("?" * len(ch))
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *ch]):
                freq.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
    for f, row in pairs:
        gmap = freq.get(f.id)
        g = genotype_calls.plus_genotype(row)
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


def _carried_genotypes(rsid, gene, chrom, min_mag, max_mag, repute, *, ambiguous=None,
                       population=None):
    """The SNPedia genotypes the genome carries under the gene/chrom/magnitude/repute/
    rsid filters (NOT keyword): returns (pairs, blocks, n_candidates) where `pairs` is
    [(Finding(type='snpedia'), genome_row), ...] (the genome row that matched, so callers
    can read dp/gq/filter), `blocks` the LD blocks and `n_candidates` the number of
    `genotype_attrs` candidate rows before the genome join (0 -> nothing matched the
    filters at all). Shared by `_query_findings` and `discover`."""
    with closing(config.connect_ro("snpedia")) as sn:
        has_genes = has_table(sn, "gene_lookup")
        where, params = [], []
        if rsid:
            where.append("g.rsid=?"); params.append(coordinates.norm_rsid(rsid))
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
            # gene_lookup stores a slash-delimited display string. Match complete
            # symbols (including hyphens) without duplicating multi-gene findings.
            where.append("instr('/' || gl.gene || '/', '/' || ? || '/') > 0")
            params.append(gene)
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
        blocks = _load_ld_blocks(sn, population)  # for LD clumping (mcp.spec.md §7.2)
        if not cand:
            return [], blocks, 0

    calls = genotype_calls.resolved_genotypes({r["rsid"] for r in cand}, ambiguous=ambiguous)
    carried = []
    for r in cand:
        v = calls.get(r["rsid"])
        if v is None or (chrom and chrom_key(v["chrom"]) != chrom_key(chrom)):
            continue
        alleles = gt_alleles(v["gt"], v["ref"], v["alt"])
        if not genotype_calls.alleles_match(alleles, r["allele1"], r["allele2"], r["orientation"]):
            continue
        carried.append((Finding(
            type="snpedia", id=r["rsid"], variant_id=r["rsid"], gene=r["gene"],
            chrom=v["chrom"], pos=v["pos"],
            genotype=f"({r['allele1']};{r['allele2']})",
            magnitude=r["magnitude"], repute=r["repute"], summary=r["summary"]), v))
    return carried, blocks, len(cand)


def _query_findings(rsid, gene, chrom, min_mag, max_mag, repute, keyword,
                    limit, offset, order_by, clump=False,
                    include_retracted=True, population=None,
                    genoset=None) -> FindingsOut:
    ambiguous = set()
    if genoset:
        # D47: a by-id genoset fetch. The snpedia and pmid legs are about carried
        # genotypes at a site, which this query is not asking for, so they are skipped
        # rather than filtered to nothing; the genoset leg below does the work.
        pairs, blocks = [], {}
    else:
        pairs, blocks, n_candidates = _carried_genotypes(
            rsid, gene, chrom, min_mag, max_mag, repute, ambiguous=ambiguous,
            population=population)
        # Whole-genome rules have their own magnitude, repute and summary.
        if not n_candidates and (rsid or gene or chrom):
            return FindingsOut(total_matches=0, findings=[])
    carried = []  # every type='snpedia' finding under the filters, with its call quality
    for f, row in pairs:
        dp, gq, filt = row["dp"], row["gq"], row["filter"]
        f.call = CallQuality(dp=dp, gq=gq, filter=filt,
                             low_confidence=call_quality.low_confidence(dp, gq, filt))
        carried.append(f)
    # A genoset query carries no genotypes to split, so the keyword legs (the snpedia
    # page index and the cited abstracts) have nothing to read; `keyword` still filters
    # the genoset's own summary, inside `_genoset_findings`.
    kw_terms = bool(retrieval.terms(keyword)) and not genoset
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
    warning = _assign_clumps(snp, blocks, population)
    clumped = clump and (bool(genoset) or any(f.clump_id is not None for f in snp))
    if clumped:
        results = _collapse_clumps(snp) + [f for f in results if f.type != "snpedia"]

    total = len(results)
    results.sort(key=_ORDER[order_by])
    returned = results[offset:offset + limit]  # stable page (id tiebreaker, above)
    # content (full wikitext) + cited pmids for the returned snpedia findings; pmid
    # findings already carry content (the abstract); genosets get the genoset page.
    _attach_content_and_pmids([f for f in returned if f.type == "snpedia"])
    _attach_genoset_content([f for f in returned if f.type == "genoset"])
    if population:  # ancestry-matched genotype frequency + rarity flag (snpedia only)
        # Keep the exact matched row through sorting, clumping and pagination.
        page = {id(f) for f in returned if f.type == "snpedia"}
        _attach_population_freq([(f, row) for f, row in pairs if id(f) in page], population)
    out = FindingsOut(total_matches=total, findings=returned, clumped=clumped,
                      retracted_excluded=retracted_excluded,
                      next=_findings_next(returned, rsid, gene, chrom, keyword,
                                          population, genoset))
    if rsid and ambiguous:
        out.suggestion = ("No unambiguous diploid genotype could be resolved for this "
                          "site. Inspect its raw calls with query_variant.")
    elif warning and (not blocks or population or clump):
        out.suggestion = warning
    # A bare rsID query is an exact by-id fetch (the by-id retrieval Finding.by_id_hint
    # names): the caller asked for that one variant's findings in full, so it's the
    # uncapped escape hatch — never trimmed by the response-size cap, even when a
    # single finding's wikitext overflows the budget. A `genoset` query is the same kind
    # of fetch over a genoset page: a caller who names one rule asked for its source text,
    # so it must arrive whole rather than shed (D47).
    if (rsid or genoset) and not retrieval.terms(keyword):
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
                            include_retracted: bool = True,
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
    1-50, + `offset` 0 page `query` (`more_results` gives the next call); `include_abstract` true;
    `include_retracted` true, flagged `retracted`; false drops them, counted.
    A lay `query` term that finds nothing should be retried with the clinical name.
    Failures: neither `query` nor `pmid` -> "provide query or pmid"; a malformed
    `pmid` -> error with an example; an invalid `order_by` -> error listing the choices;
    a `query` matching nothing -> no articles plus a `suggestion`."""
    if pmid is not None:
        p = retrieval.norm_pmid(pmid)
        if not p:
            raise GenoscopeError(f"invalid pmid {pmid!r}",
                                 suggestion="e.g. pmid='22499569'")
        return await asyncio.to_thread(_fetch_article, p, include_abstract, include_retracted)
    if not retrieval.terms(query):
        raise GenoscopeError("provide query or pmid")
    if order_by not in _LIT_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_LIT_ORDER)}")
    max_results = max(1, min(int(max_results), 50))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(_search_literature, query,
                                  max_results, offset, include_abstract,
                                  order_by, include_retracted)
    if out.total_matches == 0:
        out.suggestion = retrieval.reformulate_suggestion(query)
    return out


_ART_COLS = "pmid,title,abstract,journal,year,doi,pmcid,evidence_tier,retracted"


def _article_from_row(pm, r, include_abstract, score=None) -> Article:
    """A PMCID identifies an article even when its full text is unavailable.
    A BM25 score is present only for keyword hits in the text index."""
    evidence_tier = r["evidence_tier"]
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
        evidence_label=retrieval.tier_label(evidence_tier),
        retracted=retrieval.row_retracted(r))


def _fetch_article(pmid, include_abstract, include_retracted=True) -> LiteratureOut:
    """Exact fetch of one article by PMID — the addressable counterpart to the
    keyword search. NotFound when the PMID isn't in the local mirror (a curated
    subset, not all of PubMed)."""
    with retrieval.pubmed() as pm:
        r = pm.execute(f"SELECT {_ART_COLS} FROM articles WHERE pmid=?",
                       (pmid,)).fetchone()
        if not r:
            raise NotFound(f"PMID {pmid} not in the local PubMed mirror",
                           entity="article", suggestion="the mirror is a curated "
                           "subset; use search_literature(query=...) to find PMIDs")
        if not include_retracted and retrieval.row_retracted(r):
            return LiteratureOut(query=f"pmid:{pmid}", total_matches=0, returned=0,
                                 articles=[], retracted_excluded=1)
        art = _article_from_row(pm, r, include_abstract)
    out = LiteratureOut(query=f"pmid:{pmid}", total_matches=1, returned=1,
                        articles=[art])
    # Exact by-PMID fetch: the caller asked for this one record in full, so it's
    # the uncapped escape hatch — never trimmed by the response-size cap.
    out._cap_exempt = True
    return out


def _search_literature(query, max_results, offset, include_abstract,
                       order_by="relevance",
                       include_retracted=True) -> LiteratureOut:
    with retrieval.pubmed() as pm:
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
        ret = "" if include_retracted else " AND COALESCE(a.retracted,0)=0"
        if has_table(pm, "articles_fts"):
            out = _search_literature_fts(pm, query, max_results, offset,
                                         include_abstract, order_by, ft, ret)
            if out is not None:
                out.next = _literature_next(out, query, include_abstract)
                return out
        # Fallback: no FTS index -> the original LIKE scan, newest-first. No
        # relevance/evidence signal is available, so those modes degrade to this
        # ordering rather than claim a ranking they can't produce. Terms OR'd,
        # substring per item; MeSH is not matched here (it needs mesh_fts).
        terms = retrieval.terms(query)
        like_clause, like_params = retrieval.like_or(terms, "a.title", "a.abstract")
        # `ft`/`ret` reference `a.*`; the LIKE scan aliases articles AS a too.
        base = f"FROM articles a WHERE {like_clause}{ft}"
        total = pm.execute(f"SELECT count(*) {base}{ret}", like_params).fetchone()[0]
        retracted_excluded = 0
        if ret:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {base} AND a.retracted=1", like_params).fetchone()[0]
        # `pmid` as a tiebreaker makes the year-desc order TOTAL -> stable paging.
        rows = pm.execute(
            f"SELECT {_ART_COLS} {base}{ret} "
            "ORDER BY a.year DESC NULLS LAST, a.pmid LIMIT ? OFFSET ?",
            [*like_params, max_results, offset]).fetchall()
        arts = [_article_from_row(pm, r, include_abstract) for r in rows]
    out = LiteratureOut(query=retrieval.qdisplay(query), total_matches=total,
                        returned=len(arts), articles=arts,
                        retracted_excluded=retracted_excluded)
    out.next = _literature_next(out, query, include_abstract)
    return out


def _search_literature_fts(pm, query, max_results, offset, include_abstract,
                           order_by, ft, ret):
    """FTS5/BM25 keyword search over `articles_fts`, widened by MeSH-tag recall
    (mesh-enrichment spec). A paper matches when its title/abstract match the query
    (scored by bm25, title ×10 > abstract ×1) OR — when `mesh_fts` is built — when a
    MeSH descriptor matches the same keyword (curated-vocabulary recall, no extra
    parameter). The bm25 score rides a LEFT JOIN so text hits keep their score and
    rank first; MeSH-only hits have score=null and sort after (by year). Joins back
    to `articles` for the surfaced columns + the full-text restriction (`ft`) + the
    optional retraction filter (`ret`). The caller can sort by evidence tier
    and see how many retracted papers were excluded.
    Returns None on a malformed MATCH so the caller falls back to LIKE (no FTS5
    syntax error escapes)."""
    match = retrieval.fts_query(query)
    if match is None:
        return LiteratureOut(query=retrieval.qdisplay(query), total_matches=0, returned=0,
                             articles=[])
    mesh_on = has_table(pm, "mesh_fts")
    # Candidate = text hit (LEFT JOIN matched -> t.rowid not null) OR MeSH hit.
    cand = "t.rowid IS NOT NULL"
    mesh_p = []
    if mesh_on:
        cand += " OR a.pmid IN (SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?)"
        mesh_p = [match]
    # `t.score IS NULL` == MeSH-only hit -> always ranked after scored text hits.
    if order_by == "year":
        order = "a.year DESC NULLS LAST, (t.score IS NULL), t.score, a.pmid"
    elif order_by == "evidence":
        order = ("a.evidence_tier DESC NULLS LAST, (t.score IS NULL), t.score, "
                 "a.year DESC NULLS LAST, a.pmid")
    else:  # relevance (default)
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
        if ret:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {cbase} AND a.retracted=1",
                [match, *mesh_p]).fetchone()[0]
        rows = pm.execute(
            f"SELECT {', '.join('a.' + c for c in _ART_COLS.split(','))}, "
            f"t.score AS score FROM articles a {sel_join} "
            f"WHERE ({cand}){ft}{ret} ORDER BY {order} LIMIT ? OFFSET ?",
            [retrieval.BM25_TITLE_W, retrieval.BM25_ABSTRACT_W, match, *mesh_p,
             max_results, offset]).fetchall()
    except sqlite3.OperationalError:
        return None  # malformed MATCH -> caller's LIKE fallback (no syntax error out)
    arts = [_article_from_row(pm, r, include_abstract, score=r["score"]) for r in rows]
    return LiteratureOut(query=retrieval.qdisplay(query), total_matches=total,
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
    return p if p in ancestry_inference.SUPERPOPS else None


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
            if not has_table(pf, "prs_performance"):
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


def _polygenic_scores(topics, score_id, trait, min_coverage, population,
                      order_by, limit, offset, best_per_trait=False) -> PrsOut:
    pop_known = _pop_known(population)
    # Pin the signature before opening the catalog. A swap must never pair
    # yesterday's distributions with today's precomputed genome scores.
    prs_path = config.prs_db_path()
    try:
        sig = prs_store.precompute_sig(prs_path)
    except OSError:
        raise NotFound("prs data is not available on this server", entity="prs",
                       suggestion="set $PRS_DB to a valid path") from None
    with closing(config.connect_ro("prs")) as prs:
        prs.execute("BEGIN")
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
                continue
            if not isinstance(lat, list) or not lat:
                continue  # no rank for an empty panel, even if a row exists
            dists.setdefault(r["score_id"], {})[r["reference_population"]] = (lat, r["n"])
        dists_current = prs_store.distributions_current(prs)

    # Raw scores are precomputed per-genome by build_prs_precomputed (stamped with this
    # catalog's signature), so the query is a keyed lookup — never the multi-million-row
    # prs_models scan + genome position-join that used to hang. A score with no fresh
    # precompute is skipped (graceful degradation); but if NONE of the matched scores are
    # precomputed, the precompute is stale/absent for this catalog — that's an operator
    # error, not "no matches", so we raise instead of silently returning empty.
    try:
        same_catalog = sig == prs_store.precompute_sig(prs_path)
    except OSError:
        same_catalog = False
    if not same_catalog:
        raise GenoscopeError("PRS catalog changed during lookup", entity="prs",
                             suggestion="retry the query against the new catalog")
    pre: dict = {}
    with closing(config.connect_ro("genome")) as gn:
        # A concurrent coverage update also invalidates the precompute. Read both
        # from a single snapshot so new coverage cannot bless stale scores.
        gn.execute("BEGIN")
        # A callable-regions track means no-coverage sites were mean-imputed (not assumed
        # hom-ref) at precompute, so percentiles are calibrated. Without it, reference-
        # allele-dominated scores (high precomputed ref_frac) can be skewed toward the
        # extremes by the hom-ref assumption -> flag with a "homref_sensitive" caveat.
        has_callable = has_table(gn, "callable_regions")
        estimated = has_callable and coverage_source(gn) == "estimated"
        try:
            pre = {r["score_id"]: r for r in gn.execute(prs_store.PRECOMPUTED_SQL, (sig,))}
        except sqlite3.OperationalError:
            pass  # missing or incomplete table -> request a fresh precompute below
    if not any(sid in pre for sid in sids):
        # A deploy or catalog swap can invalidate scores. Trigger the refresh
        # without promising a completion time.
        from mcp_server.prs_refresh import refresh_prs_precompute
        running = refresh_prs_precompute()
        raise GenoscopeError(
            "matched PRS scores are not precomputed for the current catalog",
            entity="prs_precomputed",
            suggestion=("a background precompute for this genome was started or is already "
                        "running — retry later" if running else
                        "no background precompute was started — retry the query and, if the "
                        "error persists, run build_prs_precomputed.py for this genome "
                        "against the served prs.db"))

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
            pct = scoring.prs_percentile(raw, sd[ref_pop][0], p["abs_sum"])
        else:
            caveats.append("no_reference_distribution")
        if coverage < _PRS_LOW_COVERAGE:
            caveats.append("low_coverage")
        if palindromic:
            caveats.append("palindromic")
        # Without measured coverage, missing sites scored as reference can
        # generate a spurious extreme when the reference is the effect allele.
        if estimated:
            caveats.append("estimated_coverage")
        if ((not has_callable or estimated) and pct is not None
                and (pct >= 99 or pct <= 1) and p["ref_frac"] >= _PRS_HOMREF_FRAC):
            caveats.append("homref_sensitive")
        # Reference-allele-dominated + extreme: uncertain regardless of coverage track
        # (platform vs low-coverage-panel calling differences), see _PRS_PLATFORM_REF_FRAC.
        if (pct is not None and (pct >= 99 or pct <= 1)
                and p["ref_frac"] >= _PRS_PLATFORM_REF_FRAC):
            caveats.append("platform_sensitive")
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
        kept = trait_rules.collapse_best_per_trait(factors, trait_rules.prs_grade)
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
                           min_coverage: float = 0.0, population: str | None = None,
                           order_by: str = "percentile_then_coverage",
                           limit: int = 25, offset: int = 0,
                           best_per_trait: bool = False) -> PrsOut | ErrorOut:
    """Use when the person asks about the polygenic score for a specific trait or
    condition, or a topic's scores. For "where do I stand out" across all traits use
    `discover(lens='polygenic_extremes')` (tails and `base_rate`). Under a second.
    Returns one `RiskFactor` per PGS Catalog score: `raw_score` (weight x effect-allele
    count, OR/HR in log space), `coverage` (used / total variants), a `percentile` in a
    1000 Genomes `reference_population` when one exists, `topics`, `caveats`
    (low_coverage, estimated_coverage, no_reference_distribution, palindromic, homref_sensitive,
    platform_sensitive, no_published_evaluation, not_evaluated_in_population,
    reference_distribution_outdated = no percentile), `validation` (evaluations and
    ancestries) and `next`.
    Parameters, default none unless said: `topics` (a string or list; values from
    `genome://prs/topics` or `list_vocabulary`), `score_id`, `trait` (an EFO id like
    EFO_0001645, or a label like 'height'), `population` (EUR/EAS/AFR/SAS/AMR, from
    `infer_ancestry`; picks the panel), `min_coverage` 0.0 (raise to drop sparse),
    `order_by` 'percentile_then_coverage' (default), 'coverage_desc' or 'trait',
    `limit` 25 (clamped 1-100) + `offset` 0 (`more_results` gives the next call),
    `best_per_trait` false (true keeps the
    best-graded score per trait).
    Failures: an unknown topic -> rejected with the valid list; an invalid `order_by`
    -> error with the choices; a `population` no stored panel has is not rejected:
    the most populated panel is used and `ancestry_flag` marks it. A percentile is a
    rank in the panel, counting half of equally scoring samples as below."""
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
# it may CALL discover's pure helpers (_rarity_phrase, retrieval.TIER_LABEL, trait_rules.direction,
# ancestry_inference.SUPERPOPS) but never edits the discover section below.

def _has_precomputed_prs() -> bool:
    """prs.db present AND prs_precomputed rows in the genome for the served catalog.
    prs.db first: catalog_sig does a bare os.stat and would raise on an absent file.
    The same signature `_polygenic_scores` queries with (`prs_store.precompute_sig`, catalog +
    scoring version) — a bare `config.catalog_sig` would never match a stamped row, so the
    hint would vanish on every genome."""
    def check():
        with closing(config.connect_ro("prs")):
            pass
        with closing(config.connect_ro("genome")) as gn:
            sig = prs_store.precompute_sig(config.prs_db_path())
            try:
                return gn.execute(prs_store.PRECOMPUTED_SQL + " LIMIT 1", (sig,)).fetchone() is not None
            except sqlite3.OperationalError:
                return False
    return bool(availability.hint("prs_precomputed", check))


def _pmids_in_corpus(pmids) -> set:
    """The subset of `pmids` present in the pubmed `articles` table (chunked by 900).
    Empty when there is no corpus or the check fails."""
    def check():
        want = sorted({str(p) for p in pmids})
        found = set()
        with retrieval.pubmed() as pm:
            for i in range(0, len(want), 900):
                ch = want[i:i + 900]
                ph = ",".join("?" * len(ch))
                found |= {str(r[0]) for r in pm.execute(
                    f"SELECT pmid FROM articles WHERE pmid IN ({ph})", ch)}
        return found
    return availability.hint("articles", check) or set()


# ── `next` builders (each takes the finished result and the call arguments) ──
def _variant_next(rsid) -> list[str]:
    rsid = coordinates.exact_rsid(rsid)
    if rsid and availability.has_genotype_attrs(rsid):
        return [f"query_findings(rsid={rsid!r})"]
    return []


def _findings_next(returned, rsid, gene, chrom, keyword, population,
                   genoset=None) -> list[str]:
    """First-item-only rules, so the strings are stable when the response cap sheds
    trailing findings. An empty page gives []."""
    if not returned:
        return []
    first, nxt = returned[0], []
    if not population and first.type == "snpedia" and availability.has_pop_freq():
        nxt.append("infer_ancestry()")
    if first.pmids:
        present = _pmids_in_corpus(first.pmids)
        p = next((str(p) for p in first.pmids if str(p) in present), None)
        if p:
            nxt.append(f"search_literature(pmid={p!r})")
    # `discover()` is offered to a whole-genome query only, and a `genoset` query is as
    # narrow as a by-rsID one (D47).
    if (not (rsid or gene or chrom or genoset or retrieval.terms(keyword))
            and availability.has_genotype_attrs()):
        nxt.append("discover()")
    return nxt[:3]


def _literature_next(out, query, include_abstract) -> list[str]:
    if not out.articles:
        return []
    nxt = []
    if not include_abstract:
        nxt.append(f"search_literature(pmid={out.articles[0].pmid!r})")
    if availability.has_genotype_attrs():
        nxt.append(f"query_findings(keyword={query!r})")
    return nxt


def _infer_ancestry_hooked() -> AncestryOut:
    out = ancestry_inference.infer_population()
    pop = out.superpopulation
    if pop:
        has_gt = availability.has_genotype_attrs()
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
        if not population and availability.has_pop_freq():
            out.next.append("infer_ancestry()")
        pop = (population or "").strip().upper()
        out.next.append("discover(lens='polygenic_extremes', population=%r)" % pop
                        if pop in ancestry_inference.SUPERPOPS else "discover(lens='polygenic_extremes')")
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


# ── genome_summary tool ──────────────────────────────────────────────────────
def _coverage(gn) -> CoverageSummary:
    if not has_table(gn, "callable_regions"):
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
        note=("coverage is estimated from nearby VCF depths, not measured at each site"
              if coverage_source(gn) == "estimated" else
              "coverage is measured over the listed regions only"))


def _annotation(notes) -> AnnotationSummary:
    """Live annotation counts; each part degrades on GenoscopeError only (spec 1.5)."""
    snp = pgs = arts = anc = None
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            has_gt = has_table(sn, "genotype_attrs")
            has_gs = has_gt and has_table(sn, "genoset_attrs")
    except NotFound:
        has_gt = has_gs = False
    if has_gt:
        try:
            pairs, _, _ = _carried_genotypes(None, None, None, None, None, None)
            d = [trait_rules.direction(f.repute) for f, _ in pairs]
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
        with retrieval.pubmed() as pm:
            arts = pm.execute("SELECT count(*) FROM articles").fetchone()[0]
    except GenoscopeError:
        pass
    if arts is None:
        notes.append("no literature corpus for this genome")
    try:
        a = ancestry_inference.infer_population()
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
                or trait_panel.load_panel().traits
                or (annotation.polygenic_scores_evaluated or 0) > 0
                or _pgx_bundle_loads())


def _genome_summary() -> GenomeSummaryOut:
    notes: list[str] = []
    with closing(config.connect_ro("genome")) as gn:       # NotFound -> standard ErrorOut
        meta = meta_values(gn)
        stats = stored_stats(gn, meta.get("genome_summary_stats"))
        if stats is None:
            stats = variant_stats(gn)
            notes.append(summary_checks.LIVE_NOTE)
        coverage = _coverage(gn)
        try:
            fstate = frequencies.freq_state(gn)
        except sqlite3.Error:
            fstate = None
    counts, sx, quality = fold_stats(stats, no_rsid_note=summary_checks.NO_RSID_NOTE)
    mt, mr = int_or_none(meta.get("total_variants")), int_or_none(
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
    sex_check = summary_checks.sex_check(sx, meta.get("subject_sex"))
    annotation = _annotation(notes)
    frequency = _frequency_summary(stats, fstate, annotation.ancestry, notes)
    nxt = []
    if _any_highlights_source(annotation):
        nxt.append("discover()")
    if trait_panel.load_panel().traits:    # the fun lens needs only the panel and the genome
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
_DISCOVER_RARE_FREQ = 0.05
_DISCOVER_MIN_MAGNITUDE = 1.0
_DISCOVER_TAIL_PERCENT = 5.0
_DISCOVER_LIMIT_MAX = 25
_DISCOVER_LENSES = ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
                    "highlights", "actionable")
_GRADE_NULL = 4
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
        return "prescribing"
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
    return out + f", best is {retrieval.TIER_LABEL[best_tier]} (tier {best_tier})"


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
    if "estimated_coverage" in caveats:
        out += "; coverage estimated from VCF depth, missing reference genotypes assumed"
    if ancestry_flag:
        out += ("; reference population mismatch (genome population differs from the "
                "reference panel used)")
    for c in caveats:
        if c not in trait_rules.PRS_KNOWN_CAVEATS:
            out += f"; unrecognised caveat '{c}' (graded D, fail closed)"
    return out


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
            present = has_table(sn, "pop_freq")
    except NotFound:
        present = False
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
        g = genotype_calls.plus_genotype(row)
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
    """pmid -> (tier, retracted) for local articles, or None without a corpus."""
    try:
        with retrieval.pubmed() as pm:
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
    applied, a note) when the citation tables or corpus are absent."""
    if not rsids and not genoset_findings:
        return {}, {}, []
    with closing(config.connect_ro("snpedia")) as sn:
        cite_ok = has_table(sn, "snpedia_pages") and has_table(sn, "snpedia_references")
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
        basis = "evidence tiers unavailable (no PubMed corpus)"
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
        return trait_rules.GRADE_ORDER[g] if g else _GRADE_NULL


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
    reaches this with 'D' (every grade is A-D and a null grade is never filtered), which
    is why 'D' -- now the default -- has no entry. Should a source report one anyway,
    give the count alone: suggesting the bar already in force would be no advice."""
    if min_evidence == "D":
        return f"{n} more candidates were withheld"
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
        genotype=c.genotype, direction=trait_rules.direction(c.repute), magnitude=c.magnitude,
        rarity=c.rarity, evidence=evidence, call=c.call, caveats=caveats,
        actionability=_actionability("snpedia"),
        sensitivity=_sensitivity("snpedia", title=c.title, gene=c.gene, rsid=c.id,
                                 summary=c.summary,
                                 gwas_traits=[a.trait for a in c.associations]),
        clump_size=c.clump_size, next=_drill_next(c, c.evidence.pmids, pop))


def _discover_genotype_lenses(lens, min_evidence, pop, has_pf, limit, offset):
    repute = {"surprising": None, "good_news": "Good", "risks": "Bad"}[lens]
    pairs, blocks, _ = _carried_genotypes(
        None, None, None, _DISCOVER_MIN_MAGNITUDE, None, repute, population=pop)
    genosets = ([] if lens == "surprising" else
                _genoset_findings(_DISCOVER_MIN_MAGNITUDE, None, repute, None))
    rar = (_discover_rarity(pairs, pop) if (pop and has_pf and pairs)
           else [(None, None)] * len(pairs))
    cands = []
    for (f, row), (rarity, rcav) in zip(pairs, rar):
        if lens == "surprising" and not (
                rarity and 0 < rarity.genotype_freq < _DISCOVER_RARE_FREQ):
            continue
        dp, gq, filt = row["dp"], row["gq"], row["filter"]
        low = call_quality.low_confidence(dp, gq, filt)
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
    bar = trait_rules.GRADE_ORDER[min_evidence]
    kept = [c for c in cands if c.evidence.grade is None or trait_rules.GRADE_ORDER[c.evidence.grade] <= bar]
    withheld = len(cands) - len(kept)
    kept_ids = {id(c) for c in kept}
    withheld_ids = [c.id for c in cands if id(c) not in kept_ids]
    # One lead per clump (the lens's best, not the highest magnitude); genosets unclumped.
    geno = [c for c in kept if c.kind == "genotype"]
    warning = _assign_clumps([c.finding for c in geno], blocks, pop)
    if warning:
        notes.append(warning)
    groups, leads = {}, []
    for c in geno:
        if c.finding.clump_id is None:
            leads.append(c)
        else:
            groups.setdefault(c.finding.clump_id, []).append(c)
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
                       shortfall_notes=shortfall, gwas_note=gwas_note)


def _discover_prs(pop, min_evidence, limit, offset) -> _PrsResult:
    """polygenic_extremes (spec §8). A GenoscopeError from `_polygenic_scores` (no
    prs.db / not precomputed) propagates: the user asked for this lens, so fail loud."""
    out = _polygenic_scores(None, None, None, 0.9, pop, "coverage_desc", 10 ** 9, 0)
    notes = []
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
    scored = [f for f in out.factors if f.percentile is not None]
    homref = [f for f in scored if "homref_sensitive" in f.caveats]
    scored = [f for f in scored if "homref_sensitive" not in f.caveats]
    if homref:
        notes.append(f"{len(homref)} score(s) flagged homref_sensitive were excluded "
                     "(an extreme percentile there may be an artifact); all were "
                     "extreme (percentile >= 99 or <= 1), so traits_in_tails is "
                     "slightly biased low relative to expected_in_tails and the "
                     "base-rate comparison is slightly conservative")
    grade = {f.score_id: trait_rules.grade_prs(f.caveats, f.ancestry_flag) for f in scored}
    traits = trait_rules.collapse_best_per_trait(scored, lambda f: grade[f.score_id])  # (kept, K)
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
    bar = trait_rules.GRADE_ORDER[min_evidence]
    eligible = [(f, k) for f, k in tails if trait_rules.GRADE_ORDER[grade[f.score_id]] <= bar]
    withheld = [(f, k) for f, k in tails if trait_rules.GRADE_ORDER[grade[f.score_id]] > bar]
    eligible.sort(key=lambda fk: (-abs(fk[0].percentile - 50),
                                  trait_rules.GRADE_ORDER[grade[fk[0].score_id]], fk[0].score_id))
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
        # Name the real cause when every score lost its percentile: "no trait in a tail"
        # is literally true but reads as a measured negative result (Rule 11). A non-empty
        # `outdated` is enough to mean "every score": the version stamp is a property of
        # prs.db, not of a score, so either every percentile is served or none is.
        _shortfall(notes, shortfall,
                   "no candidates for lens 'polygenic_extremes': "
                   + ("every score's percentile was withheld (reference distributions "
                      "outdated)" if outdated else "no trait in a tail"))
    for n in (_PERF_MISSING_NOTE, _PERF_UNREADABLE_NOTE):
        if n in out.notes:   # grading happened without the validation signal
            notes.append(n)
    return _PrsResult(insights, total, len(withheld), notes,
                      withheld_ids=[f.score_id for f, _ in withheld],
                      shortfall_notes=shortfall, base_rate=base)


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
_PGX_WHY = "{phenotype} for {gene}; CPIC has prescribing guidance at {levels}"
_PGX_BASIS = ("CPIC guidance for {n} gene-drug pair(s) ({counts}); grades the guideline, "
              "not this genotype call")
_PGX_PLACEHOLDERS = ("{gene}", "{phenotype}", "{levels}", "{counts}", "{n}")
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
    caveats = [f"call_confidence:{g.confidence}"]
    # D23(b). A phenotype resting ENTIRELY on assumed-reference sites is an inference from
    # the absence of rows, not a measurement: it never carries grade A and never carries
    # `prescribing`, because a card that invites a conversation with a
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
    bar = trait_rules.GRADE_ORDER[min_evidence]
    kept = sorted((i for i in cands if trait_rules.GRADE_ORDER[i.evidence.grade] <= bar),
                  key=lambda i: (trait_rules.GRADE_ORDER[i.evidence.grade], i.id))
    below_bar = [i.id for i in cands if trait_rules.GRADE_ORDER[i.evidence.grade] > bar]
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
_MODEL_OVERLAP_WINDOW = 1000    # rows starting this far upstream of a site are still looked at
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
        return "match" if A == site["alt"] or A in genotype_calls.PLACEHOLDER_ALTS else "unexpected_allele"
    if (row["pos"] == site["pos"] and len(R) == 1 and R in "ACGT"
            and len(site["ref"]) == 1):
        return "ref_mismatch"
    return "unexpected_allele"


def _model_site_rows(gn, site):
    """Rows whose span overlaps the site's span, weakest evidence first."""
    c, W = site["chrom"], _MODEL_OVERLAP_WINDOW
    end = site["pos"] + len(site["ref"]) - 1
    rows = gn.execute(
        "SELECT rsid, chrom, pos, ref, alt, gt, filter, dp, gq "
        "FROM variants WHERE chrom IN (?, ?) AND pos BETWEEN ? AND ? "
        "ORDER BY gq IS NULL, gq, dp IS NULL, dp, rowid",
        (c, f"chr{c}", site["pos"] - W, end)).fetchall()
    return [r for r in rows if r["pos"] + max(len(r["ref"] or ""), 1) - 1 >= site["pos"]]


def _determine_model_site(gn, site, ctx) -> _SiteRes:
    rows = _model_site_rows(gn, site)
    if not rows:
        g = genome_context.missing_row_geno(gn, site, ctx)
        if g.cls is None:
            return _SiteRes("unread", reason=g.reason)
        return _SiteRes("confirmed" if g.confirmed else "assumed", stored_chrom=g.stored_chrom)
    kinds = [_classify_model_row(r, site) for r in rows]
    if "ref_mismatch" in kinds:
        return _SiteRes("ref_mismatch", reason="ref_mismatch")
    if "unexpected_allele" in kinds:
        return _SiteRes("unread", reason="unexpected_allele")
    res = genome_context.reduce_matching_rows([r for r, k in zip(rows, kinds) if k == "match"],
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
        if model["id"] not in genome_context.REF_MISMATCH_LOGGED:
            genome_context.REF_MISMATCH_LOGGED.add(model["id"])
            trait_panel.panel_log.error("panel model %s: genome REF disagrees with panel ref %s at "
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
            if not has_table(sn, "pop_freq"):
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
        with retrieval.pubmed() as pm:
            ph = ",".join("?" * len(pmids))
            rows = pm.execute(f"SELECT pmid,retracted FROM articles WHERE pmid IN ({ph})",
                              sorted(pmids)).fetchall()
    except NotFound:
        return set(), set(), False
    found = {str(r["pmid"]) for r in rows}
    return found, {str(r["pmid"]) for r in rows if r["retracted"]}, True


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
            dp, gq = r["dp"], r["gq"]
            cqs.append(CallQuality(dp=dp, gq=gq, filter=r["filter"],
                                   low_confidence=call_quality.low_confidence(dp, gq, r["filter"])))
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
    key = (not det or indeterminate, low, outside, trait_rules.GRADE_ORDER[evid["grade"]],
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
    panel = trait_panel.load_panel()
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
    bar = trait_rules.GRADE_ORDER[min_evidence]
    kept = [t for t in traits if trait_rules.GRADE_ORDER[t["evidence"]["grade"]] <= bar]
    kept_models = [m for m in models if trait_rules.GRADE_ORDER[m["evidence"]["grade"]] <= bar]
    withheld = len(traits) + len(models) - len(kept) - len(kept_models)
    kept_ids = {e["id"] for e in kept} | {e["id"] for e in kept_models}
    withheld_ids = [e["id"] for e in [*traits, *models] if e["id"] not in kept_ids]
    sites = [t["snp"] for t in kept] + [s for m in kept_models for s in m["sites"]]
    freqs = _fun_pop_freq(pop, [s["rsid"] for s in sites]) if sites else {}
    ctx = genome_context.GenotypeContext()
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
                g = genome_context.determine_genotype(gn, t, ctx)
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
            dp, gq = r["dp"], r["gq"]
            call = CallQuality(dp=dp, gq=gq, filter=r["filter"],
                               low_confidence=call_quality.low_confidence(dp, gq, r["filter"]))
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
                        trait_rules.GRADE_ORDER[ev["grade"]], t["file_index"]), ins, g.assumed))
    for m, e in evals:
        ranked.append(_model_insight(m, e, pop, in_corpus, retracted))
    ranked.sort(key=lambda x: x[0])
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
                       withheld_ids=withheld_ids)


# ─── lens 'highlights' (the default) and lens 'actionable' (spec §6, §7) ─────
_HIGHLIGHT_SOURCES = ("fun", "surprising", "pharmacogenomics", "good_news",
                      "polygenic_extremes")        # D9: the fixed deck order
_ACTIONABLE_SOURCES = ("pharmacogenomics", "fun")
_DECK_SOURCE_LIMIT = 25     # each source is cut here BEFORE the deck is built (§6 step 2)
_HIGHLIGHTS_LIMIT = 8       # D8; every other lens keeps 5
_LENS_LIMIT = 5
_LOWER_GRADE = {"A": "B", "B": "C", "C": "D"}
_ACTIONABLE_VALUES = ("prescribing", "lifestyle")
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
    """At 'D' the count stands alone -- see `_withheld_note`."""
    if min_evidence == "D":
        return f"{w} more candidate(s) were withheld"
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
    interleaved = _round_robin([results[n].insights for n in _HIGHLIGHT_SOURCES
                                if n in results])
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
    return _DeckResult(page, total, w, notes, [], pop, src, base_rate=base)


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
                              trait_rules.GRADE_ORDER[i.evidence.grade], si, j, i))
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
    lens_notes = list(r.notes)
    if r.gwas_note:                     # single lenses: after the lens's own notes
        lens_notes.append(r.gwas_note)
    all_notes = notes + lens_notes
    return DiscoverOut(
        total_matches=r.total_matches, lens=lens, population=pop, population_source=src,
        min_evidence=min_evidence, withheld_below_evidence=r.withheld_below_evidence,
        insights=r.insights, base_rate=base, notes=all_notes, next=[])


@mcp.tool()
@tool_guard
async def discover(lens: str = "highlights", min_evidence: str = "D",
                   population: str | None = None, limit: int | None = None,
                   offset: int = 0) -> DiscoverOut | ErrorOut:
    """Use when the user asks what is interesting, surprising, good or notable about
    their genome and you don't know what to look up. Returns a short, varied deck
    (title, why, evidence grade, actionability, sensitivity, `next` drill-down calls).
    1-4s by lens. Examples: discover(); discover(lens='good_news');
    discover(lens='polygenic_extremes', min_evidence='C').
    `lens` (default 'highlights'): highlights (a mixed deck over all five sources),
    actionable (items with a source-backed action),
    surprising, good_news, risks, polygenic_extremes, fun (curated checkable traits
    such as lactose or earwax type; each has a self_check question). `min_evidence`
    (default 'D') keeps grade A-D at or above it. `population` (EUR/EAS/AFR/SAS/AMR) is
    inferred when omitted. Genotypes outside the population's LD map stay ungrouped
    with a warning in `notes`. `limit` (8 for highlights, else 5; max 25) + `offset` 0 page;
    `more_results` gives the next call.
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
