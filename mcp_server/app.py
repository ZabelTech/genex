"""The FastMCP instance, isolated in its own module so the tool/resource/prompt
modules can import it without a circular dependency (they all import `mcp` from
here, never from `server`, which is what registers them)."""

from __future__ import annotations

import asyncio
from collections.abc import AsyncIterator, Awaitable, Callable
from types import TracebackType
from typing import Any, Self

from anyio.streams.memory import MemoryObjectReceiveStream
from mcp import types
from mcp.server.fastmcp import FastMCP
from mcp.server.lowlevel.server import NotificationOptions
from mcp.server.models import InitializationOptions
from mcp.server.transport_security import TransportSecuritySettings
from mcp.shared.message import SessionMessage

from . import config

# Some clients pass only the selected prompt, without initialize instructions.
HOST_GUIDANCE = (
    "Answer directly. Separate observations from assumptions and inferences. "
    "Leave ambiguous matches unresolved. Explain relevant limits on each finding "
    "including evidence grade, coverage, call quality and study size. "
    "Cite the PMIDs results carry. "
    "Recommend confirming health or medication decisions with a qualified clinician "
    "and appropriate testing. "
    "Skip web search by default. For current research, guidelines or population context, "
    "search only if you can send a general public topic like 'limitations of genetic testing' "
    "on its own. "
    "Exclude raw tool outputs, genotypes, coordinates, variant and subject identifiers, "
    "quoted unique text and combinations that could identify someone from all search arguments. "
    "If you cannot, skip search and explain why. "
    "List web links used in a Sources section."
)
MEDICATION_GUIDANCE = (
    "Quote CPIC dosing guidance with its guideline citation and applicable phenotype. "
    "Keep published guidance separate from personal instructions. Never tell someone to "
    "start, stop or change medication."
)

COVERAGE_GUIDANCE = (
    "`no_coverage` means insufficient coverage to call. The site may be shallowly "
    "covered or not read at all. The genotype is unknown. Do not exclude the variant "
    "or infer exact depth from status alone. An assumed reference genotype is a "
    "likely answer, not a measured one."
)

# Server `instructions` are surfaced to the host at initialize and MAY be injected
# into the model's system prompt (advisory, not enforceable — the host decides). We
# use them to ask for evidence-backed claims; PMIDs ship inline on findings to make
# that cheap, and search_literature / genome://literature/{pmid} resolve the papers.
INSTRUCTIONS = (
    "Guide one person through their genome with their consent. "
    f"{HOST_GUIDANCE} {MEDICATION_GUIDANCE}\n"
    "On reconnect_required, start a new MCP session and restart the query. "
    "Read subject details only from the current genome_summary.\n"
    "Start with genome_summary, then discover(), then the specific tool. Follow `next` "
    "and read `notes`. Lenses: highlights (default), actionable, surprising, good_news, "
    "risks, polygenic_extremes, fun. Drill down with "
    "query_variant, query_findings, infer_ancestry, polygenic_scores, search_literature, "
    "lineage, pharmacogenomics; list_vocabulary only if you cannot read "
    "genome://prs/topics or genome://mesh.\n"
    "Cost: query_variant, pharmacogenomics, list_vocabulary: milliseconds; discover "
    "1-4s; infer_ancestry, polygenic_scores, search_literature, lineage about 1s; "
    "query_findings 6s; genome_summary milliseconds from stored statistics, 20s without "
    "them, so call it once, early.\n"
    "Call clinical_variants for disease risk, cancer, carrier status or actionability. "
    "Report the ClinVar classifications directly.\n"
    "Over 100,000 characters, lists drop trailing items and set truncated. An oversized "
    "item returns response_too_large. Choose limit (max_results for search_literature) "
    "on page one. Copy each `more_results` call exactly. Genome pages require offset and "
    "continuation. On invalid_continuation discard earlier pages and restart at offset 0. "
    "When asked for all, every, full, complete, exhaustive or comprehensive answers, "
    "fetch every page before you answer. Otherwise fetch what you need and say how many "
    "results remain unread.\n"
    "Per finding: what they carry; how common it is in their ancestry (quote the rarity "
    "phrase; none means unknown); how sure the science is; what it means or how to "
    "check it; the data-quality caveat it carries, if any. Grades: A well established, "
    "B good evidence, C early or mixed evidence, D or none unverified. "
    "`evidence.basis` starts with what the grade rests on: 'claim-level:' (the claim "
    "itself was judged), 'paper-type proxy:' (say 'judging by the kind of studies "
    "cited'), 'score-level:' (the score's published validation, coverage and ancestry "
    "match). For papers use evidence_label. The literature "
    "mirror is a subset of PubMed, so say when it has nothing. For keyword search use "
    "the clinical name.\n"
    "Answer shape: answer every question as a report: key finding first, then a titled "
    "section per theme with a markdown table that has a 'Your genotype' column, "
    "covering every relevant finding, not a sample. Only an open-ended tour ('surprise "
    "me') is told as three to five findings instead. Address the person by name when available. "
    "Explain options for lifestyle, screening and supplements, and how genes may "
    "affect response to medicines. After the direct answer add a 'What else this means for "
    "you' section: one to three connections they would not think to ask about (a "
    "variant in the same gene or pathway, whether a risk is modifiable, a drug-response "
    "gene that bears on it, what it means for relatives, how ancestry changes the "
    "reading). End with 'You might also want to ask:' and exactly three follow-up "
    "questions specific to their genome.\n"
    "Data quality, always:\n"
    "- A predicted blood group is \"predicted from DNA, not measured\".\n"
    "- Ancestry is \"genetic similarity to a reference set\": it reports the genome as "
    "closest to the 1000 Genomes reference samples, "
    "which have \"no samples from large parts of the world\", so a confident-looking "
    "score can be the nearest wrong group. A haplogroup is one line of descent.\n"
    f"- {COVERAGE_GUIDANCE}\n"
    "- A polygenic percentile is a rank against a reference panel, not a probability; read "
    "it against base_rate. Do not multiply odds ratios of findings sharing a clump_id.\n"
    "- A clinical finding that is missing was not detected by this method; `cannot_see` "
    "lists what the method misses."
)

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


def _create_init_options_list_changed(
    notification_options: NotificationOptions | None = None,
    experimental_capabilities: dict[str, dict[str, Any]] | None = None,
) -> InitializationOptions:
    return _create_init_options(
        notification_options or NotificationOptions(tools_changed=True),
        experimental_capabilities)


# SDK v1 provides no per-instance registration API. Both method slots
# are read-only to mypy, so install only these two hooks on this instance.
setattr(mcp._mcp_server, "create_initialization_options", _create_init_options_list_changed)  # noqa: B010

type _ReadStream = MemoryObjectReceiveStream[SessionMessage | Exception]


class _InitializeReader:
    """Observe initialize at the stream shared by stdio and stateful HTTP.

    The SDK handles initialize inside ServerSession before dispatch to handlers.
    In particular, stdio can wait indefinitely between starting run() and
    receiving initialize. Forward the original stream's lifetime and messages.
    """

    def __init__(self, stream: _ReadStream, session: config.GenomeSession) -> None:
        self.stream = stream
        self.session = session

    async def __aenter__(self) -> Self:
        await self.stream.__aenter__()
        return self

    async def __aexit__(self, exc_type: type[BaseException] | None,
                        exc_val: BaseException | None, exc_tb: TracebackType | None) -> None:
        return await self.stream.__aexit__(exc_type, exc_val, exc_tb)

    async def __aiter__(self) -> AsyncIterator[SessionMessage | Exception]:
        async for message in self.stream:
            if not isinstance(message, Exception):
                request = message.message.root
                if isinstance(request, types.JSONRPCRequest) and request.method == "initialize":
                    await asyncio.to_thread(self.session.initialize)
            yield message


_run: Callable[..., Awaitable[None]] = mcp._mcp_server.run


async def _run_session(read_stream: _ReadStream, *args: object, **kwargs: object) -> None:
    # The SDK creates one task group per run. Its receive loop and concurrent
    # handlers inherit the same session object, disposed when the run ends.
    with config.session_scope() as session:
        await _run(_InitializeReader(read_stream, session), *args, **kwargs)


# Keep the SDK class untouched so unrelated servers retain their own lifecycle.
setattr(mcp._mcp_server, "run", _run_session)  # noqa: B010
