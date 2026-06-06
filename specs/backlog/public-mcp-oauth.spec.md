# Spec: Public MCP — OAuth 2.1 + Fly.io deployment (deferred)

Status: **proposed (backlog), external infra + new auth surface. Gated.** Exposes the
`genoscope-mcp` streamable-HTTP server (mcp.spec.md §15) to the public internet so it
can be added as a **custom connector** in Claude (web + Code/Desktop), ChatGPT, and the
Gemini CLI. This is the inverse of mcp.spec.md §16's threat model: today the leak risk
is *outbound* (external tool calls); here the risk is *inbound* — anyone who reaches the
URL reads one person's genome. **Do not build until the conditional-auth gate (§2) and
single-subject gate (§3) are in place; a public URL without them is unacceptable.**

**Auth is conditional on request origin (§2):** requests arriving from the **local
computer itself** (loopback peer) are treated as the owner and skip OAuth entirely — the
existing local single-user experience (mcp.spec.md §1) is unchanged. OAuth 2.1 is required
**only for non-local (remote) requests**. On Fly.io every genuine request is remote, so
OAuth is always enforced there; locality is decided from the real transport peer, never a
forwarded header (§2, anti-spoofing).

## Motivation

The server already speaks the only transport remote hosts accept — **Streamable HTTP**
(SSE is deprecated). What is missing is a public HTTPS URL and authentication. The user
wants to reach the genome from the hosted assistant UIs, not just a local stdio client.

## Determination — OAuth 2.1 is mandatory (not optional)

A static bearer token is **not sufficient** for the requested surfaces:

| Client surface | Remote MCP? | Auth it can send |
|---|---|---|
| **claude.ai web / Desktop connector** | yes (Pro/Max/Team/Ent) | **OAuth 2.1 only** — the connector UI has *no* token/header field |
| **ChatGPT** (Settings → Connectors, Developer Mode) | yes (Plus/Pro/Team/Ent/Edu) | OAuth 2.1 (CIMD/DCR/PKCE); static token only if the server advertises static auth |
| **Claude Code / Claude Desktop config** | yes | bearer/header **or** OAuth |
| **Gemini CLI** (→ Antigravity ~2026-06-18) | yes | bearer/header or OAuth |
| **Gemini consumer app** | **no** custom MCP | — |
| **DeepSeek** | no first-party connector | reached only as the *model* inside an MCP host (Claude Code / Gemini CLI) |

Because **claude.ai web is in scope and has no token field**, the server MUST implement
OAuth 2.1. The upside: one OAuth implementation satisfies *every* surface above at once,
so there is no per-client work.

## Scope

- In: OAuth 2.1 resource-server behaviour on the MCP app; a slim public deployment
  surface (MCP only, **not** the annotation webapp); Fly.io hosting with the read-only
  data on a volume; single-user authorization gate; hardening.
- Out: exposing the annotation pipeline / `/upload` (500 MB uploads + subprocess) to the
  internet; multi-user accounts; the external-API tools (still mcp.spec.md §17.A).

## 1. IdP — decision: **WorkOS AuthKit** (front the server, don't hand-roll)

The MCP authorization spec wants the server to behave as an OAuth **resource server** and
to point clients at an **authorization server** that supports Dynamic Client Registration
(DCR) + PKCE/S256 — Claude (`https://claude.ai/api/mcp/auth_callback`) and ChatGPT both
self-register via DCR. Hand-rolling a spec-compliant AS is multi-day work; use a managed
IdP that already does it.

**Chosen: WorkOS AuthKit.** Rationale: free tier well past a single user, **hosted login
UI** (nothing to build), first-class MCP guide, supports **DCR + PKCE/S256**, and issues
JWTs verifiable against a JWKS — which is all the resource server needs. *Alternative
flagged for cleanup (Rule 6):* **Stytch Connected Apps** is equally purpose-built for
MCP; pick it only if WorkOS's DCR/issuer URLs don't line up. Do not blend the two.

The IdP is the **authorization server**; our FastMCP app is the **resource server**. We
never see passwords or run the login screen.

## 2. Auth model — OAuth for remote requests, bypass for local

The auth decision is **per-request, keyed on the connection's transport peer**:

- **Loopback peer** (`127.0.0.1` / `::1`) → treat as the local owner; skip OAuth and the
  single-subject gate. This keeps the local single-user path (mcp.spec.md §1) friction-free
  — Claude Desktop/Code on the same machine just connects.
- **Any other peer** → require a valid bearer token (§2 step 1) **and** pass the
  single-subject gate (§2 step 3); otherwise `401` with `WWW-Authenticate` pointing at the
  PRM.

**Anti-spoofing (load-bearing).** The peer used for this decision MUST be the raw ASGI
transport peer (`scope["client"]`), **never** `X-Forwarded-For` / `Forwarded` /
`Fly-Client-IP`. Behind Fly's edge every real request arrives from Fly's internal proxy
(a non-loopback address), so a remote attacker setting `X-Forwarded-For: 127.0.0.1` must
**not** be able to claim locality. Therefore: do **not** enable uvicorn `--proxy-headers`
(or any `ProxyHeadersMiddleware`) on the path that feeds the locality gate — forwarded
headers may be read for *logging* only, never for the auth decision. Consequence: on Fly
all internet traffic is non-loopback → OAuth always enforced; the bypass only ever fires
for same-host clients (the local laptop, or someone who already has `fly ssh` on the box —
an already-trusted context).

**Why middleware, not the SDK toggle.** The official `mcp` SDK `FastMCP` `auth=` setting
enforces token auth **unconditionally** on every request — it has no "skip for loopback"
hook. So conditional enforcement is implemented as a thin ASGI middleware wrapping
`mcp.streamable_http_app()`: it inspects `scope["client"]`, short-circuits loopback to an
"owner" principal, and for remote peers runs the token verification + single-subject check
(§2 steps 1 & 3) before delegating. The discovery endpoints (§2 step 2) are always served
so remote hosts can bootstrap.

**Remote-request auth (OAuth resource server).** For non-local requests (§2), the server
behaves as an OAuth **resource server** verifying
WorkOS AuthKit-issued JWTs. The `mcp` SDK exposes the pieces (`TokenVerifier`, `AuthSettings`),
but they are invoked from the §2 middleware so loopback is exempt. Concretely:

1. A `TokenVerifier` that validates the bearer JWT against the AuthKit **JWKS** (issuer,
   audience = the public `/mcp` resource URL, expiry, signature). Pin the JWKS URL; cache
   keys. `required_scopes` minimal (single user).
2. Serve the discovery documents the spec requires so the hosts can bootstrap:
   - `/.well-known/oauth-protected-resource` → advertises the AuthKit AS (RFC 9728).
   - `/.well-known/oauth-authorization-server` is served by **AuthKit**, not us — PRM just
     points there. Confirm it advertises `"code_challenge_methods_supported": ["S256"]`.
   The SDK wires these when `auth` is set; verify the emitted PRM resource URL is exactly
   the public `/mcp` URL (cf. mcp.spec.md §15's `/mcp` vs `/mcp/mcp` footgun).
3. **Single-user gate (do not skip).** DCR lets *any* client register and AuthKit lets
   *anyone* sign up by default. After token validation, reject unless the token's subject
   is the one allowed identity (an allowlist of one `sub`/email, from env). Without this,
   "authenticated" ≠ "you" and the genome is open to any AuthKit account. Return a
   structured 403 (errors.py style), and log the rejected subject.

Unauthenticated requests must get `401` + a `WWW-Authenticate` header pointing at the PRM
(this is what triggers the host's OAuth flow). Keep the existing `instructions` text.

## 3. Slim public surface — deploy the MCP server alone, over HTTP

Two problems with shipping `webapp.py` as-is:
- It exposes `/upload` (500 MB cap, runs the annotation subprocess) — must **not** be
  public.
- The standalone runner `python -m mcp_server` uses **stdio** (`mcp.run()`), not HTTP.

**Build a dedicated ASGI entrypoint** (e.g. `mcp_server/asgi.py`) that serves *only*
`mcp.streamable_http_app()` under uvicorn, chaining the session-manager lifespan exactly
as webapp.py does (mcp.spec.md §15) — no upload route, no pipeline, no job registry. The
public app is then: `/.well-known/*` (auth discovery) + `/mcp`. Smaller image, far smaller
attack surface.

## 4. Data on Fly.io — volume, not image

The MCP server reads (config.py):

| Source | Path / env | Size | Needed publicly? |
|---|---|---|---|
| genome | `GENOME_DB` → `result.sqlite` | per-upload | yes (the genome) |
| SNPedia | `SNPEDIA_DB` → `data/snpedia.db` | **1.1 GB** | yes |
| PubMed mirror | `PUBMED_DB` → `data/pubmed.sqlite` | **4.8 GB** | yes |
| rsID→PMID | `data/snpedia_rsid2pmid.sqlite` (+ litvar) | ~5 MB (+890 MB) | yes (snpedia map; litvar if used) |
| fulltext manifest | `FULLTEXT_MANIFEST` → sibling of genome | small | optional |
| liftover chain | `LIFTOVER_CHAIN` → `ref/hg38ToHg19.over.chain.gz` | small | optional |

It does **not** need the 27 GB `ref/` genome FASTA (annotation-only). Net public payload
is ~6 GB of read-only SQLite + a small genome `result.sqlite`.

~6 GB is too large to bake into a container image. Put the SQLite files on a **Fly Volume**
mounted read-only, and set `GENOME_DB`/`SNPEDIA_DB`/`PUBMED_DB`/… to paths under the mount.
Seed the volume once (`fly volumes create` + `fly sftp` / one-off seeding machine), then the
image stays small (just code + deps). Treat the data as immutable; rebuild + reseed when the
PubMed mirror refreshes.

## 5. Fly.io topology

- **Dockerfile**: Python base, install MCP deps (no FASTA/pipeline tooling), copy
  `mcp_server/` + `asgi.py`, run `uvicorn mcp_server.asgi:app --host 0.0.0.0 --port 8080`.
- **fly.toml**: one `[http_service]` on internal port 8080. Fly's edge terminates **TLS**
  and forces HTTPS automatically (no Caddy/nginx needed) — public URL `https://<app>.fly.dev`
  (or a custom domain with auto-cert). Bind uvicorn to the Fly-internal interface only.
- **Statefulness caveat:** FastMCP's streamable-HTTP **session manager is in-memory**.
  Run a **single machine** and set `min_machines_running = 1` (avoid scale-to-zero and
  multi-machine load-balancing, which would split/drop sessions). Single-user load makes
  one small machine ample; the ~6 GB volume just needs to be in the same region.
- Secrets (`fly secrets`): WorkOS API key/client id, AuthKit issuer, the allowed-subject
  allowlist, JWKS URL.

## 6. Security hardening (mcp.spec.md §16, inbound edition)

Mandatory before the URL is live:
- **Locality gate cannot be spoofed** (§2) — decide on the raw transport peer, never a
  forwarded header; `--proxy-headers` off for the gate. A spoofable gate = full bypass.
- **Single-subject authorization** (§2 step 3) — the load-bearing control for remote requests.
- **Turn on request logging** (off by default per §16) — you need an audit trail of who
  hit the genome once it is public; log subject + tool + rsIDs queried.
- **Rate-limit / shield** — §16 notes the endpoint is DoS-able; put Fly's built-in limits
  (or Cloudflare in front of the custom domain) on it.
- Run uvicorn as a non-root user; mount the data volume **read-only**; keep any cache dir
  (§16 query history) off world-readable paths.
- Re-check that `query_findings(detail=True)` and `genome://literature/{pmid}` expose only
  what you want a remote connector to surface.

## 7. Build increments

1. Resource-server auth locally: `TokenVerifier` (JWKS) + PRM endpoint, invoked from the
   §2 middleware; verify 401→OAuth→200 against AuthKit with the MCP inspector. **No deploy yet.**
2. **Conditional gate + anti-spoof test:** loopback peer → 200 with no token; non-loopback
   peer → 401; and a request carrying `X-Forwarded-For: 127.0.0.1` from a non-loopback peer
   still gets 401 (proves the gate ignores forwarded headers — a test that fails if someone
   later turns on `--proxy-headers`).
3. Single-subject gate + rejection logging; prove a second AuthKit account gets 403.
4. `mcp_server/asgi.py` slim app (MCP only); confirm `/upload` is absent and `/mcp` works.
5. Dockerfile + fly.toml; seed the volume; deploy single-machine; add the `.fly.dev` URL
   as a custom connector in **Claude Code** first (header/OAuth, lowest risk).
6. Add to **claude.ai web**, **ChatGPT** (Developer Mode), **Gemini CLI** — each exercises
   the same OAuth path. Verify DeepSeek-as-model via an MCP host if wanted.

## 8. Open decisions

- **Trust boundary for "local" (§2)** — *decided: loopback-only.* No LAN/owner-IP
  exemption (an IP exemption would not help the web connectors, which call from
  Anthropic/OpenAI servers, and would weaken the gate). On Fly, OAuth is always enforced,
  including for the owner.
- WorkOS AuthKit vs Stytch — confirm AuthKit's DCR + issuer metadata satisfy both Claude
  and ChatGPT before committing (spike against the inspector).
- Custom domain vs `.fly.dev` — custom domain lets you layer Cloudflare; `.fly.dev` is
  zero-config TLS.
- Whether to ship `litvar_rsid2pmid.sqlite` (890 MB) — include only if the tools actually
  read it; otherwise drop it from the volume to shrink the payload (Rule 2).
- Volume seeding mechanism (sftp vs one-off machine vs object storage pull on boot).

## 9. Cost & footprint

WorkOS AuthKit: free at this scale. Fly.io: one small always-on machine + ~6 GB volume —
low single-digit USD/month. No external API calls at runtime (still local-data-only;
mcp.spec.md §1), so no per-query third-party cost.
