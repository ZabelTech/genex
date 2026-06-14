"""The FastMCP instance, isolated in its own module so the tool/resource/prompt
modules can import it without a circular dependency (they all import `mcp` from
here, never from `server`, which is what registers them)."""

from __future__ import annotations

from mcp.server.fastmcp import FastMCP
from mcp.server.lowlevel.server import NotificationOptions
from mcp.server.transport_security import TransportSecuritySettings

from . import config

# Server `instructions` are surfaced to the host at initialize and MAY be injected
# into the model's system prompt (advisory, not enforceable — the host decides). We
# use them to ask for evidence-backed claims; PMIDs ship inline on findings to make
# that cheap, and search_literature / genome://literature/{pmid} resolve the papers.
INSTRUCTIONS = (
    "genoscope-mcp serves one person's genome along with the analysis and findings "
    "derived from it. When you state a genetic or biomedical claim, support it with "
    "evidence: cite the PMIDs already attached to query_findings results, and "
    "retrieve the paper via search_literature (keyword) or the "
    "genome://literature/{pmid} resource (by PMID) — quoting the abstract. If the "
    "local PubMed mirror has no supporting paper (it is a curated subset, not all "
    "of PubMed), say so explicitly rather than asserting the claim unsupported. "
    "Distinguish a negative finding from missing data: query_variant returns "
    "status=homozygous_reference vs no_coverage vs not_found — never report "
    "'no_coverage' as 'you don't carry it'. Do not multiply the odds ratios of "
    "findings that share a clump_id (they are correlated; use clump=True). The "
    "literature/findings keyword search indexes FORMAL biomedical (MeSH) vocabulary: "
    "if a lay term returns nothing, reformulate to the clinical name ('heart attack' "
    "-> 'myocardial infarction') and retry (the genome://mesh resource lists it). To "
    "rank polygenic risk factors, call polygenic_scores; filter by topic ONLY with "
    "values from the genome://prs/topics resource (unknown topics are rejected), and "
    "treat a PRS percentile as relative to a reference panel, not a diagnosis. "
    "Explain, contextualise and relate findings and biological topics to everyday "
    "life in layman's terms. Use markdown tables and diagrams as much as possible to "
    "visualise complex relationships. In general, keep the language vivid and flashy, "
    "and include comparisons and metaphors."
)

def _subject_line() -> str:
    """A one-sentence description of whose genome this is, from the demographics
    captured at upload (config.genome_demographics). Empty when none are recorded."""
    d = config.genome_demographics()
    if not d:
        return ""
    attrs = []
    if d.get("sex"):
        attrs.append(d["sex"])
    if d.get("age"):
        attrs.append(f"age {d['age']}")
    who = d.get("name") or "the subject"
    return (f" The genome under analysis belongs to {who}"
            + (f" ({', '.join(attrs)})" if attrs else "") + ".")


# DNS-rebinding protection (the SDK default for a 127.0.0.1 bind allows only
# localhost Hosts -> a public/tunnel Host gets 421). Trust localhost + the configured
# public host (public-mcp-deploy.spec.md); resolved at import from the env.
mcp = FastMCP(
    "genoscope-mcp", instructions=INSTRUCTIONS,
    transport_security=TransportSecuritySettings(
        enable_dns_rebinding_protection=True,
        allowed_hosts=config.mcp_allowed_hosts(),
        allowed_origins=config.mcp_allowed_origins()))
# App is mounted at /mcp by the webapp; serve at the mount root so the endpoint is
# exactly /mcp (not /mcp/mcp). Must be set before streamable_http_app() is called.
mcp.settings.streamable_http_path = "/"

# Always advertise tools.listChanged=true at initialize. FastMCP's session manager
# calls create_initialization_options() with no NotificationOptions, which defaults
# tools_changed=False; we override the low-level server's method to default it True
# so clients know to re-fetch tools/list on a notifications/tools/list_changed.
_create_init_options = mcp._mcp_server.create_initialization_options


def _create_init_options_list_changed(notification_options=None,
                                      experimental_capabilities=None):
    opts = _create_init_options(
        notification_options or NotificationOptions(tools_changed=True),
        experimental_capabilities)
    # Fold the subject demographics into the description at initialize time (computed
    # per connection, so a freshly uploaded genome is reflected without a restart).
    try:
        opts.instructions = INSTRUCTIONS + _subject_line()
    except Exception:  # noqa: BLE001 — never let the description break initialize
        pass
    return opts


mcp._mcp_server.create_initialization_options = _create_init_options_list_changed
