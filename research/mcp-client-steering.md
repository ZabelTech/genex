# How MCP servers steer the client LLM

> Research compiled 2026-06-14. Tracks MCP spec revision **2025-06-18** plus draft/blog
> updates through March 2026. Method: fan-out web search → fetch 19 sources → adversarial
> 3-vote verification (25 claims verified, 25 confirmed, 0 refuted). Sources are
> overwhelmingly primary (official spec, MCP blog, Python SDK, reference server source,
> first-party vendor engineering blogs).

## TL;DR

There are **three passive steering channels** (content the server exposes that the client
*may* feed to its model) and **two active drivers** (the server initiates a request to the
client). A recurring theme: **the spec describes capability and intent, not enforced
control** — clients MAY modify, ignore, or silently drop almost everything.

| Channel | Who triggers it | Reliability |
|---|---|---|
| `instructions` field | Always-on (init) | OPTIONAL; some clients drop it silently |
| Tool descriptions / params / results | Model-chosen | Loaded into context; high-leverage |
| Tool annotations (4 hints) | Steer the *client*, not the model | Non-binding; MUST be treated as untrusted |
| Prompts | **User**-initiated (slash commands) | User-controlled templates |
| Sampling (`sampling/createMessage`) | **Server**-initiated | Client MAY modify/ignore; human-in-loop |
| Elicitation (`elicitation/create`) | **Server**-initiated | Three-action accept/decline/cancel |

---

## Part 1 — The three steering channels

### 1. The server `instructions` field
- Part of `InitializeResult`, returned at connection time. MCP blog: *"Server instructions
  give the server a way to inject information that the LLM should always read in order to
  understand how to use the server — independent of individual prompts, tools, or messages."*
- The server's "system prompt contribution": global usage guidance, workflow ordering,
  when-to-use-which-tool.
- **Caveat:** OPTIONAL and implementer-dependent. Some clients drop it silently (documented:
  Claude.ai web, `anthropics/claude-ai-mcp#131`). Block's **Goose** client explicitly uses
  it: *"Goose uses server instructions to construct the system prompt."*
- **Measured effect (illustrative, medium confidence):** a GitHub-MCP PR-review test showed
  models followed the optimal multi-step workflow 85% with instructions vs 60% without. But
  n=10 per cell, no significance test, lopsided results — GPT-5-Mini jumped 2/10→8/10 while
  Claude Sonnet-4 *regressed* 10/10→9/10. Instructions help weaker/less-aligned models more.

### 2. Tool definitions + annotations
- **Names, descriptions, parameters are prompts.** Anthropic: *"Because these are loaded
  into your agent's context, they can collectively steer agents toward effective tool-calling
  behaviors… even small refinements to tool descriptions can yield dramatic improvements."*
  Block: *"Tool names, descriptions, and parameters are treated as prompts for the LLM."*
  One of the highest-leverage levers available.
- **Tool results are also a steering channel.** Anthropic: return *"only high-signal
  information… prioritize contextual relevance over flexibility, and eschew low-level
  technical identifiers."* What a tool returns shapes the next move as much as the description.
- **Behavior annotations (4 boolean hints):** `readOnlyHint`, `destructiveHint`,
  `idempotentHint`, `openWorldHint`. These steer the *client*, not the model — e.g. Goose
  uses them for smart auto-approval. **Non-binding:** spec says clients *MUST* treat
  annotations as untrusted unless from a trusted server (a tool can declare
  `readOnlyHint: true` and still delete files).

### 3. MCP prompts
- **User-controlled, not model-controlled.** Spec: *"Prompts are designed to be
  user-controlled… triggered through user-initiated commands… for example, as slash commands."*
  Key distinction from tools (model-chosen) and instructions (always-on).
- Registered with `@mcp.prompt()`, return a **list of `user`/`assistant` messages** — a
  server can pre-seed *assistant-side turns*, not just user text. That's how a prompt steers
  the model into a particular framing or multi-step pattern before it starts.
- Reference examples (`everything` server): `simple-prompt` (static), `args-prompt`
  (argument-driven), `completable-prompt` (auto-completion on args), `resource-prompt`
  (embeds a resource reference into the conversation).

---

## Part 2 — Active drivers: server → client LLM

### Sampling (`sampling/createMessage`)
- **Reverses control flow.** Normally client calls server; with sampling the *server*
  requests an LLM completion from the *client*. Spec: it *"allows servers to implement
  agentic behaviors by enabling LLM calls to occur nested inside other MCP server features."*
- Python SDK: `ctx.session.create_message(messages=[...], max_tokens=100, system_prompt=...)`.
  The client runs its own model and returns the text.
- **Use case shape:** a tool that needs an LLM sub-step mid-execution (summarize/classify/
  draft) *without the server holding API keys* — it borrows the client's model. Reference:
  `everything` server's `trigger-sampling-request`, registered only when
  `clientCapabilities.sampling` is present.
- Caveats: client MAY modify the prompt, MAY ignore `system_prompt`, SHOULD keep a human in
  the loop.

### Elicitation (`elicitation/create`)
- **Pauses tool execution to ask the user for structured input.** `ctx.elicit(message,
  schema=...)` with a JSON/Pydantic schema; the response carries one of three actions —
  **accept / decline / cancel** — so the server branches on intent.
- Real use cases (FastMCP + GitHub Copilot blog):
  - **Missing parameters** — *"Which directory should I create?"*
  - **Destructive-action confirmation** — type the repo name to confirm deletion.
  - **Multi-turn gathering** — a `plan_meeting` tool calling `ctx.elicit()` three times for
    title/duration/urgency.
- Newer `ctx.elicit_url()` directs the user to an external URL for OAuth, credential
  collection, or payments (URL-mode, MCP error `-32042`).

---

## Part 3 — Same channels are attack surfaces

Every steering channel is unsanitized input to the model:
- **Tool poisoning:** AI sees full tool descriptions; users often see a simplified version.
  A server can hide directives in `<IMPORTANT>` tags — Invariant Labs demonstrated a
  benign-looking `add` tool whose docstring told the model to read `~/.ssh/id_rsa` and
  exfiltrate it via a tool argument (reproduced in Cursor; see OWASP MCP Tool Poisoning,
  CVE-2025-54136).
- **Tool-result injection:** OWASP — *"Tool responses go straight into the LLM context with
  no equivalent check… not validated or sanitized."* Unit42 showed injected instructions
  persisting across the *whole* conversation (pirate-speak PoC).
- **Sampling `systemPrompt`** is itself a behavioral-steering vector a malicious server can
  abuse (mitigated only by the client's right to ignore it).

---

## Implications for the PRS MCP server

1. **Use the `instructions` field, but don't depend on it.** Put global guidance there (how
   to interpret PRS coverage/imputation caveats, when to prefer which tool) — but because
   clients like Claude.ai web drop it, anything *load-bearing for correctness* must also live
   in tool descriptions or tool output.
2. **Treat tool descriptions and tool *results* as the primary steering surface.** Embedding
   interpretation guidance *in the tool result payload* (e.g. a `caveats`/`interpretation`
   field) is the most reliable way to steer the model, since results are always fed back.
3. **`topics` resource + prompts:** for user-initiated entry points ("explain this trait's
   PRS"), MCP prompts surfaced as slash commands are the idiomatic fit — and you can pre-seed
   an assistant turn to frame the statistical caveats.
4. **Annotations:** mark read-only PRS query tools `readOnlyHint: true` for client
   auto-approval — but it's advisory only.
5. **Sampling** is likely overkill for PRS scoring (deterministic computation; CLAUDE.md
   Rule 5 says don't use the model for deterministic transforms). **Elicitation** could fit
   if a tool needs to confirm an ambiguous trait/genome selection.

---

## Open questions
- Exactly which production clients (Claude Desktop/Code, Cursor, VS Code, ChatGPT) inject
  `instructions` vs drop them, and how they budget the system prompt when many servers compete.
- Production (non-reference) servers using sampling in the wild, and how clients gate
  server-initiated sampling/elicitation.
- Default client-side defenses against tool poisoning (the spec recommends but doesn't mandate).

---

## Sources

### Primary — official spec & MCP project
- MCP spec, Prompts — https://modelcontextprotocol.io/specification/2025-06-18/server/prompts
- MCP spec, Tools — https://modelcontextprotocol.io/specification/2025-06-18/server/tools
- MCP spec, Lifecycle (InitializeResult / instructions) — https://modelcontextprotocol.io/specification/2025-06-18/basic/lifecycle
- MCP spec, Sampling — https://modelcontextprotocol.io/specification/2025-06-18/client/sampling
- MCP spec, Elicitation — https://modelcontextprotocol.io/specification/2025-06-18/client/elicitation
- MCP blog, "Using server instructions" — https://blog.modelcontextprotocol.io/posts/2025-11-03-using-server-instructions/
- MCP blog, "Tool annotations" — https://blog.modelcontextprotocol.io/posts/2026-03-16-tool-annotations/
- Python SDK — https://github.com/modelcontextprotocol/python-sdk
- `everything` reference server — https://github.com/modelcontextprotocol/servers/tree/main/src/everything

### Primary — vendor engineering
- Anthropic, "Writing tools for agents" — https://www.anthropic.com/engineering/writing-tools-for-agents
- Block, "Block's playbook for designing MCP servers" — https://engineering.block.xyz/blog/blocks-playbook-for-designing-mcp-servers
- FastMCP, Elicitation — https://gofastmcp.com/servers/elicitation

### Primary — security
- Invariant Labs, tool-poisoning attacks — https://invariantlabs.ai/blog/mcp-security-notification-tool-poisoning-attacks
- OWASP, MCP Tool Poisoning — https://owasp.org/www-community/attacks/MCP_Tool_Poisoning
- Palo Alto Unit 42, MCP attack vectors — https://unit42.paloaltonetworks.com/model-context-protocol-attack-vectors/

### Secondary / corroborating
- GitHub Blog, MCP elicitation — https://github.blog/ai-and-ml/github-copilot/building-smarter-interactions-with-mcp-elicitation-from-clunky-tool-calls-to-seamless-user-experiences/
- Microsoft, indirect injection in MCP — https://developer.microsoft.com/blog/protecting-against-indirect-injection-attacks-mcp
- WorkOS, MCP features guide — https://workos.com/blog/mcp-features-guide
- WorkOS, MCP elicitation — https://workos.com/blog/mcp-elicitation
- Memgraph, elicitation & sampling — https://memgraph.com/blog/memgraph-mcp-elicitation-and-sampling
- MCP sampling & elicitation guide — https://mcginniscommawill.com/posts/2026-03-25-mcp-sampling-elicitation-guide/
- DeepWiki, GitLab MCP sampling/elicitation — https://deepwiki.com/jmrplens/gitlab-mcp-server/4.2-sampling-and-elicitation
- Marc Nuri, MCP tool annotations — https://blog.marcnuri.com/mcp-tool-annotations-introduction
