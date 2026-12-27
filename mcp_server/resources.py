"""genome:// resources — URI-addressable wrappers over the local tools (mcp.spec.md
§9). FastMCP resource functions return the content string; we return JSON."""

from __future__ import annotations

import asyncio
import json
import time
from collections.abc import Callable
from contextlib import closing

from . import config, coordinates, usage
from .app import mcp
from .coverage import chrom_aliases
from .errors import GenoscopeError, error_payload
from .retrieval import pubmed
from .sqlite_checks import has_table, row_dict
from .tools import query_findings, query_variant, search_literature

_REGION_LIMIT = 1000


async def _emit_resource(name: str, args: dict, thunk: Callable[[], dict]) -> dict:
    """Run a non-tool resource's blocking work off the event loop and log one usage
    event for it ([[usage-logging]]) — these bypass tool_guard, so they're instrumented
    here. Returns the payload dict unchanged."""
    t0 = time.perf_counter()
    try:
        async with config.request_scope(name, args):
            payload = await asyncio.to_thread(thunk)
    except GenoscopeError as exc:
        payload = error_payload(exc)
    usage.record_resource(name, args, payload, (time.perf_counter() - t0) * 1000)
    return payload


@mcp.resource("genome://variants/{rsid}")
async def variant_resource(rsid: str) -> str:
    """Raw sequencing data for the variant(s) at an rsID (same VariantsOut payload
    as query_variant: total_matches + a variants list, usually one)."""
    return (await query_variant(rsid=rsid)).model_dump_json()


@mcp.resource("genome://findings/{rsid}")
async def findings_resource(rsid: str) -> str:
    """SNPedia-matched findings for one rsID (same payload as query_findings)."""
    return (await query_findings(rsid=rsid)).model_dump_json()


@mcp.resource("genome://literature/{pmid}")
async def article_resource(pmid: str) -> str:
    """One article by PubMed ID — title, abstract, authors, journal, has_fulltext —
    from the local PubMed mirror (same payload as search_literature(pmid=...)).
    The addressable GET-by-PMID counterpart to the keyword search tool."""
    return (await search_literature(pmid=pmid)).model_dump_json()


@mcp.resource("genome://mesh")
async def mesh_vocabulary_resource() -> str:
    """The full MeSH controlled vocabulary present in this genome's literature corpus
    — every descriptor the keyword search matches against (mesh-enrichment spec).
    Each entry: `descriptor`, `ui` (MeSH UI, e.g. D006973), `n` (papers carrying it),
    `major_n` (papers where it's a major topic), most frequent first. Use it to pick a
    precise descriptor: search_literature / query_findings match MeSH by keyword, so a
    `query`/`keyword` of an exact descriptor is the highest-recall way in. Large; the
    response cap may trim the long tail (the most frequent are kept — see
    `truncation`)."""
    return json.dumps(await _emit_resource("genome://mesh", {}, _mesh_vocabulary))


@mcp.resource("genome://region/{chrom}/{start}/{end}")
async def region_resource(chrom: str, start: str, end: str) -> str:
    """All variants in a GRCh37 region [start, end] (capped at 1000)."""
    args = {"chrom": chrom, "start": start, "end": end, "build": "GRCh37"}
    return json.dumps(await _emit_resource(
        "genome://region", args, lambda: _region(chrom, start, end, "GRCh37")))


@mcp.resource("genome://region/{build}/{chrom}/{start}/{end}")
async def region_resource_build(build: str, chrom: str, start: str,
                                end: str) -> str:
    """All variants in a region [start, end] on the given build — GRCh37, or GRCh38
    (both endpoints are lifted to the genome's GRCh37 first; build-aware lookups,
    §8). Capped at 1000. The 3-segment form above defaults to GRCh37."""
    args = {"chrom": chrom, "start": start, "end": end, "build": build}
    return json.dumps(await _emit_resource(
        "genome://region", args, lambda: _region(chrom, start, end, build)))


def _region(chrom: str, start: str | int, end: str | int, build: str = "GRCh37") -> dict:
    lifted_from = None
    try:
        s = coordinates.public_position(start)
        e = coordinates.public_position(end)
        if s > e:
            raise GenoscopeError("region start must be less than or equal to end",
                                 entity="coordinate")
        b = coordinates.normalize_build(build)
        if b == "GRCh38":  # lift BOTH endpoints to GRCh37 before querying
            c1, s = coordinates.lift_to_grch37(chrom, s)
            c2, e = coordinates.lift_to_grch37(chrom, e)
            if str(c1) != str(c2):
                raise GenoscopeError(
                    f"region endpoints lift to different chromosomes ({c1}, {c2})",
                    suggestion="query a smaller GRCh38 region, or use GRCh37")
            lifted_from, chrom = f"GRCh38 {chrom}:{start}-{end}", c1
            # Reverse-strand mappings swap the order of valid input endpoints.
            s, e = min(s, e), max(s, e)
    except GenoscopeError as ex:
        return error_payload(ex)
    try:
        with closing(config.connect_ro("genome")) as c:
            names = chrom_aliases(chrom)
            # Merge the ordered (chrom,pos) index scans. An IN query sorts
            # the entire region before applying LIMIT on large chromosomes.
            scan = ("SELECT chrom,pos,rsid,ref,alt,gt,filter FROM variants "
                    "WHERE chrom=? AND pos BETWEEN ? AND ?")
            sql = " UNION ALL ".join([scan] * len(names)) + " ORDER BY pos LIMIT ?"
            args = [v for name in names for v in (name, s, e)]
            rows = c.execute(sql, [*args, _REGION_LIMIT + 1]).fetchall()
    except GenoscopeError as ex:
        return error_payload(ex)
    return _cap_region(
        {"chrom": chrom, "start": s, "end": e, "query_build": b,
         "lifted_from": lifted_from, "count": len(rows),
         "variants": [row_dict(r) for r in rows]},
        config.max_response_chars())


@mcp.resource("genome://prs/topics")
async def prs_topics_resource() -> str:
    """The polygenic-score topic vocabulary ([[prs-scoring]]) — the PGS Catalog
    `trait_category` labels present in this server's ingested scores. Each entry:
    `topic`, `score_count` (distinct scores under it), and `traits` (every distinct
    trait label under it), most scores first. **Pass only these values to
    `polygenic_scores(topics=…)`** — unknown topics
    are rejected. Empty `{total:0, topics:[]}` when no PRS source is built."""
    return json.dumps(await _emit_resource("genome://prs/topics", {}, _prs_topics))


def _prs_topics() -> dict:
    """PGS trait_category labels with distinct-score counts + every distinct trait
    label, most scores first. Capped to the response budget (never a silent cut)."""
    try:
        with closing(config.connect_ro("prs")) as prs:
            if not has_table(prs, "prs_score_topics"):
                return {"total": 0, "topics": [],
                        "note": "no PRS source built (run build_prs_models.py)"}
            rows = prs.execute(
                "SELECT topic, count(DISTINCT score_id) AS score_count "
                "FROM prs_score_topics GROUP BY topic "
                "ORDER BY score_count DESC, topic").fetchall()
            topics = []
            for r in rows:
                tr = prs.execute(
                    "SELECT DISTINCT s.trait_reported FROM prs_score_topics t "
                    "JOIN prs_scores s ON s.score_id=t.score_id "
                    "WHERE t.topic=? AND s.trait_reported IS NOT NULL "
                    "ORDER BY s.trait_reported", (r["topic"],)).fetchall()
                topics.append({"topic": r["topic"], "score_count": r["score_count"],
                               "traits": [e["trait_reported"] for e in tr]})
    except GenoscopeError as ex:
        return error_payload(ex)
    return _cap_list(
        {"total": len(topics), "topics": topics}, "topics", config.max_response_chars(),
        "response capped at {budget} chars: returned the {k} most common of {n} PRS "
        "topics; raise GENOSCOPE_MAX_RESPONSE_CHARS for the full list")


def _mesh_vocabulary() -> dict:
    """All MeSH descriptors in the pubmed corpus with document frequency + UI, most
    frequent first. Capped to the response budget (most-frequent kept) — never a
    silent cut. {total_descriptors:0, descriptors:[]} when the corpus has no MeSH."""
    try:
        with pubmed() as pm:
            if not has_table(pm, "mesh"):
                return {"total_descriptors": 0, "descriptors": [],
                        "note": "this corpus carries no MeSH data"}
            rows = pm.execute(
                "SELECT descriptor, MAX(ui) AS ui, count(*) AS n, "
                "COALESCE(sum(major),0) AS major_n FROM mesh "
                "GROUP BY descriptor ORDER BY n DESC, descriptor").fetchall()
    except GenoscopeError as ex:
        return error_payload(ex)
    descriptors = [{"descriptor": r["descriptor"], "ui": r["ui"],
                    "n": r["n"], "major_n": r["major_n"]} for r in rows]
    payload = {"total_descriptors": len(descriptors), "descriptors": descriptors,
               "attribution": "MeSH (Medical Subject Headings), U.S. NLM"}
    return _cap_list(
        payload, "descriptors", config.max_response_chars(),
        "response capped at {budget} chars: returned the {k} most frequent of {n} "
        "MeSH descriptors; raise GENOSCOPE_MAX_RESPONSE_CHARS for the full vocabulary")


def _cap_list(payload: dict, key: str, budget: int, note: str) -> dict:
    """Shed trailing items from `payload[key]` (already ordered most-useful-first)
    until the JSON fits `budget`, setting `truncated`/`truncation` (response-size-limit
    spec — never a silent cut). A scalar total alongside the list (e.g.
    `total_descriptors`) stays the true full count. Mirrors `_cap_region`'s binary
    search; generic over the list key so non-tool resources share the contract."""
    full = payload.get(key)
    if not full or len(json.dumps(payload)) <= budget:
        return payload
    n = len(full)

    def measure(k: int) -> int:
        payload[key] = full[:k]
        payload["truncated"] = True
        payload["truncation"] = note.format(budget=budget, k=k, n=n)
        return len(json.dumps(payload))

    lo, hi, best = 0, n, 0
    while lo <= hi:
        mid = (lo + hi) // 2
        if measure(mid) <= budget:
            best, lo = mid, mid + 1
        else:
            hi = mid - 1
    measure(best)
    return payload


def _cap_region(payload: dict, budget: int) -> dict:
    """The region resource bypasses tool_guard (it returns a dict, not a tool model),
    so enforce the same response-size cap here (response-size-limit spec): shed
    trailing variants until the JSON fits, lower `count`, and surface `truncated`/
    `truncation`. A narrower window is the way to get the rest."""
    full = payload.get("variants")
    if not full:
        return payload
    n = len(full)
    if n <= _REGION_LIMIT and len(json.dumps(payload)) <= budget:
        return payload
    # One extra row detects truncation without counting an entire chromosome.
    total = f"at least {n}" if n > _REGION_LIMIT else str(n)

    def measure(k: int) -> int:  # include the marker — it costs budget too
        payload["variants"], payload["count"] = full[:k], k
        payload["truncated"] = True
        payload["truncation"] = (
            f"Returned {k} of {total} variants under the {_REGION_LIMIT}-row and "
            f"{budget}-character limits. Query a narrower region for the rest.")
        return len(json.dumps(payload))

    lo, hi, best = 0, min(n, _REGION_LIMIT), 0
    if n > _REGION_LIMIT and measure(hi) <= budget:
        return payload
    while lo <= hi:
        mid = (lo + hi) // 2
        if measure(mid) <= budget:
            best, lo = mid, mid + 1
        else:
            hi = mid - 1
    measure(best)
    return payload
