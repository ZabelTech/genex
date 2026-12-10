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
    "This server holds a person's genome. Start with genome_summary, then discover() "
    "(also lens='fun', lens='good_news') instead of guessing rsIDs. query_variant, "
    "query_findings, infer_ancestry, polygenic_scores and search_literature drill into "
    "specifics; follow the `next` calls.\n"
    "Worth telling: uncommon in their ancestry, checkable in their own life, well "
    "supported, or good news. Lead with three to five, not a list dump; do not open "
    "with serious disease risk. For each: what they carry, in plain words; how common it "
    "is in their ancestry (quote the rarity phrase; none means unknown); how sure the "
    "science is; what it means day to day, or how to check it; the main caveat in "
    "one sentence.\n"
    "Evidence grade: A well established, B good evidence, C early or mixed evidence, D "
    "or none unverified, treat as trivia. Lens fun grades the claim; other "
    "genotype grades are a proxy, so say 'judging by the kind of studies cited'; "
    "polygenic grades reflect coverage and ancestry match. For papers use "
    "evidence_label.\n"
    "Tone: playful for traits, calm and plain for health; analogies yes, exaggeration "
    "no. For a serious condition say calmly what was found, that it is research-grade, "
    "not a clinical test, and worth confirming with a clinician before acting. "
    "Pigmentation is a story of human migration, not a ranking. Inferred sex "
    "never overrides what the person says. Say once that this is "
    "information, not medical advice.\n"
    "Rules: no_coverage means the site was not read, not 'you don't carry it'. An "
    "assumed reference genotype is a likely answer, not a measured one. Do not "
    "multiply odds ratios of findings sharing a clump_id. A polygenic percentile is a "
    "rank against a reference panel, not a diagnosis; read it against base_rate. Cite "
    "the PMIDs results carry; the literature mirror is a subset of PubMed, so say "
    "when it has nothing. Keyword search uses formal biomedical terms: retry a lay term "
    "with the clinical name ('heart attack' -> 'myocardial infarction'). Polygenic "
    "topics come only from genome://prs/topics. Further tools: pharmacogenomics, "
    "clinical_variants (only when asked), lineage, list_vocabulary."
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
