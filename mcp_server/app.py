"""The FastMCP instance, isolated in its own module so the tool/resource/prompt
modules can import it without a circular dependency (they all import `mcp` from
here, never from `server`, which is what registers them)."""

from __future__ import annotations

from mcp.server.fastmcp import FastMCP

# Server `instructions` are surfaced to the host at initialize and MAY be injected
# into the model's system prompt (advisory, not enforceable — the host decides). We
# use them to ask for evidence-backed claims; PMIDs ship inline on findings to make
# that cheap, and search_literature / genome://literature/{pmid} resolve the papers.
INSTRUCTIONS = (
    "genoscope-mcp serves one person's genome from LOCAL data only (no external "
    "lookups). When you state a genetic or biomedical claim, support it with "
    "evidence: cite the PMIDs already attached to query_findings results, and "
    "retrieve the paper via search_literature (keyword) or the "
    "genome://literature/{pmid} resource (by PMID) — quoting the abstract. If the "
    "local PubMed mirror has no supporting paper (it is a curated subset, not all "
    "of PubMed), say so explicitly rather than asserting the claim unsupported. "
    "Distinguish a negative finding from missing data: query_variant returns "
    "status=homozygous_reference vs no_coverage vs not_found — never report "
    "'no_coverage' as 'you don't carry it'. Do not multiply the odds ratios of "
    "findings that share a clump_id (they are correlated; use clump=True). This is "
    "informational, not medical advice."
)

mcp = FastMCP("genoscope-mcp", instructions=INSTRUCTIONS)
# App is mounted at /mcp by the webapp; serve at the mount root so the endpoint is
# exactly /mcp (not /mcp/mcp). Must be set before streamable_http_app() is called.
mcp.settings.streamable_http_path = "/"
