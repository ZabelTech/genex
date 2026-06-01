"""genome:// resources — URI-addressable wrappers over the local tools (mcp.spec.md
§9). FastMCP resource functions return the content string; we return JSON."""

from __future__ import annotations

import asyncio
import json
from contextlib import closing

from . import config
from .app import mcp
from .errors import GenoscopeError, error_payload
from .tools import _row, query_findings, query_variant


@mcp.resource("genome://variants/{rsid}")
async def variant_resource(rsid: str) -> str:
    """Raw sequencing data for the variant(s) at an rsID (same VariantsOut payload
    as query_variant: total_matches + a variants list, usually one)."""
    return (await query_variant(rsid=rsid)).model_dump_json()


@mcp.resource("genome://findings/{rsid}")
async def findings_resource(rsid: str) -> str:
    """SNPedia-matched findings for one rsID (same payload as query_findings)."""
    return (await query_findings(rsid=rsid)).model_dump_json()


@mcp.resource("genome://region/{chrom}/{start}/{end}")
async def region_resource(chrom: str, start: str, end: str) -> str:
    """All variants in a GRCh37 region [start, end] (capped at 1000)."""
    return json.dumps(await asyncio.to_thread(_region, chrom, start, end))


def _region(chrom, start, end) -> dict:
    try:
        s, e = int(start), int(end)
    except (ValueError, TypeError):
        return error_payload(GenoscopeError("start and end must be integers"))
    try:
        with closing(config.connect_ro("genome")) as c:
            rows = c.execute(
                "SELECT chrom,pos,rsid,ref,alt,gt,filter FROM variants "
                "WHERE chrom=? AND pos BETWEEN ? AND ? ORDER BY pos LIMIT 1000",
                (str(chrom), s, e)).fetchall()
    except GenoscopeError as ex:
        return error_payload(ex)
    return {"chrom": chrom, "start": s, "end": e,
            "count": len(rows), "variants": [_row(r) for r in rows]}
