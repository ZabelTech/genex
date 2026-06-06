"""genome:// resources — URI-addressable wrappers over the local tools (mcp.spec.md
§9). FastMCP resource functions return the content string; we return JSON."""

from __future__ import annotations

import asyncio
import json
from contextlib import closing

from . import config, tools
from .app import mcp
from .errors import GenoscopeError, error_payload
from .tools import _row, query_findings, query_variant, search_literature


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


@mcp.resource("genome://region/{chrom}/{start}/{end}")
async def region_resource(chrom: str, start: str, end: str) -> str:
    """All variants in a GRCh37 region [start, end] (capped at 1000)."""
    return json.dumps(await asyncio.to_thread(_region, chrom, start, end, "GRCh37"))


@mcp.resource("genome://region/{build}/{chrom}/{start}/{end}")
async def region_resource_build(build: str, chrom: str, start: str,
                                end: str) -> str:
    """All variants in a region [start, end] on the given build — GRCh37, or GRCh38
    (both endpoints are lifted to the genome's GRCh37 first; build-aware lookups,
    §8). Capped at 1000. The 3-segment form above defaults to GRCh37."""
    return json.dumps(await asyncio.to_thread(_region, chrom, start, end, build))


def _region(chrom, start, end, build="GRCh37") -> dict:
    try:
        s, e = int(start), int(end)
    except (ValueError, TypeError):
        return error_payload(GenoscopeError("start and end must be integers"))
    lifted_from = None
    try:
        b = tools._normalize_build(build)
        if b == "GRCh38":  # lift BOTH endpoints to GRCh37 before querying
            c1, s = tools._lift_to_grch37(chrom, s)
            c2, e = tools._lift_to_grch37(chrom, e)
            if str(c1) != str(c2):
                raise GenoscopeError(
                    f"region endpoints lift to different chromosomes ({c1}, {c2})",
                    suggestion="query a smaller GRCh38 region, or use GRCh37")
            lifted_from, chrom = f"GRCh38 {chrom}:{start}-{end}", c1
            s, e = min(s, e), max(s, e)
    except GenoscopeError as ex:
        return error_payload(ex)
    try:
        with closing(config.connect_ro("genome")) as c:
            rows = c.execute(
                "SELECT chrom,pos,rsid,ref,alt,gt,filter FROM variants "
                "WHERE chrom=? AND pos BETWEEN ? AND ? ORDER BY pos LIMIT 1000",
                (str(chrom), s, e)).fetchall()
    except GenoscopeError as ex:
        return error_payload(ex)
    return _cap_region(
        {"chrom": chrom, "start": s, "end": e, "query_build": b,
         "lifted_from": lifted_from, "count": len(rows),
         "variants": [_row(r) for r in rows]},
        config.max_response_chars())


def _cap_region(payload: dict, budget: int) -> dict:
    """The region resource bypasses tool_guard (it returns a dict, not a tool model),
    so enforce the same response-size cap here (response-size-limit spec): shed
    trailing variants until the JSON fits, lower `count`, and surface `truncated`/
    `truncation`. A narrower window is the way to get the rest."""
    full = payload.get("variants")
    if not full or len(json.dumps(payload)) <= budget:
        return payload
    n = len(full)

    def measure(k: int) -> int:  # include the marker — it costs budget too
        payload["variants"], payload["count"] = full[:k], k
        payload["truncated"] = True
        payload["truncation"] = (
            f"response capped at {budget} chars: returned {k} of {n} variants in this "
            "window; query a narrower region for the rest")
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
