# Spec: MCP authentication — OAuth 2.1 resource server (deferred)

Status: **implemented (resource server + gate, local-tested); public exposure still
gated on [[public-mcp-deploy]] + a real IdP.** Adds OAuth 2.1 authentication to the
`genoscope-mcp` streamable-HTTP server (mcp.spec.md §15) so it can be exposed to remote
clients without leaving one person's genome open to anyone who reaches the URL. This is
the inbound inverse of mcp.spec.md §16's threat model: today the leak risk is *outbound*
(external tool calls); here it is *inbound*. The hosting that makes the server reachable
is a **separate** concern — [[public-mcp-deploy]] (split out so auth was built and tested
locally first).

Built: `mcp_server/auth.py` (`JwksTokenVerifier`, `RequireAuthMiddleware`,
`protected_resource_routes`), `config.require_auth()` + the `GENOSCOPE_OAUTH_*` /
`GENOSCOPE_ALLOWED_SUBJECTS` accessors, the `/mcp` gate + PRM route wired in `webapp.py`,
and `tests/test_auth.py`. Not yet done (this spec): provisioning a real WorkOS AuthKit
tenant and validating end-to-end against live Claude/ChatGPT — that lands with the
deployment.

**Auth is on by default and disabled only by an explicit env var** (§2). There is no
source-IP / loopback reasoning anywhere in the auth decision — that earlier design
failed *open* if the platform's proxy ever presented a loopback peer. Default-deny
inverts that: a misconfigured or un-configured deployment requires auth.

## Motivation

The server already speaks the only transport remote hosts accept — **Streamable
HTTP** (SSE is deprecated). What is missing is authentication. The user wants to
reach the genome from hosted assistant UIs (Claude web/Desktop, ChatGPT, Gemini CLI),
not just a local stdio client — and a reachable genome with no auth is unacceptable.

## Determination — OAuth 2.1 is mandatory (not optional)

A static bearer token is **not sufficient** for the requested surfaces:

| Client surface | Remote MCP? | Auth it can send |
|---|---|---|
| **claude.ai web / Desktop connector** | yes (Pro/Max/Team/Ent) | **OAuth 2.1 only** — the connector UI has *no* token/header field |
| **ChatGPT** (Settings → Connectors, Developer Mode) | yes (Plus/Pro/Team/Ent/Edu) | OAuth 2.1 (CIMD/DCR/PKCE); static token only if the server advertises static auth |
| **Claude Code / Claude Desktop config** | yes | bearer/header **or** OAuth |
| **Gemini CLI** | yes | bearer/header or OAuth |
| **Gemini consumer app** | **no** custom MCP | — |
| **DeepSeek** | no first-party connector | reached only as the *model* inside an MCP host |

Because **claude.ai web is in scope and has no token field**, the server MUST implement
OAuth 2.1. The upside: one OAuth implementation satisfies *every* surface above at
once, so there is no per-client work.

## 1. IdP — decision: **WorkOS AuthKit** (front the server, don't hand-roll)

The MCP authorization spec wants the server to behave as an OAuth **resource server**
and to point clients at an **authorization server** that supports Dynamic Client
Registration (DCR) + PKCE/S256 — Claude (`https://claude.ai/api/mcp/auth_callback`)
and ChatGPT both self-register via DCR. Hand-rolling a spec-compliant AS is multi-day
work; use a managed IdP that already does it.

**Chosen: WorkOS AuthKit.** Rationale: free tier well past a single user, **hosted
login UI** (nothing to build), first-class MCP guide, supports **DCR + PKCE/S256**, and
issues JWTs verifiable against a JWKS — all the resource server needs. *Alternative
flagged for cleanup (Rule 6):* **Stytch Connected Apps** is equally purpose-built for
MCP; pick it only if WorkOS's DCR/issuer URLs don't line up. Do not blend the two.

The IdP is the **authorization server**; our FastMCP app is the **resource server**. We
never see passwords or run the login screen.

## 2. Auth model — default-require, env-var override (no source-IP logic)

The auth decision is a single boolean, read from config, **fail-closed**:

- **`GENOSCOPE_REQUIRE_AUTH` — default `true`.** True whenever the variable is unset or
  is anything other than an explicit falsey value (`0`/`false`/`no`). When true, every
  request to the streamable-HTTP app must carry a valid bearer token **and** pass the
  single-subject gate (step 3); otherwise `401` with `WWW-Authenticate` pointing at the
  PRM.
- **Set it to a falsey value (`0`/`false`/`no`) to bypass OAuth entirely** — for the
  local, single-user trusted context only (the existing experience, mcp.spec.md §1).
  The bypass is the deliberate, explicitly-named opt-out; the secure mode needs no
  configuration.

Why this shape (vs. the rejected loopback-peer bypass):
- **Fail-closed.** If a deployment forgets to configure anything, it requires auth.
  The dangerous setting (no auth) is a positive, greppable opt-in — not the default and
  not inferred from a spoofable signal.
- **No anti-spoofing surface.** Because the decision never reads the connection peer or
  any forwarded header, `X-Forwarded-For` / `Forwarded` / `--proxy-headers` are
  irrelevant to auth (they may still be read for *logging*). The whole class of
  "attacker claims to be 127.0.0.1" bugs disappears.
- **stdio is unaffected.** `python -m mcp_server` (stdio, mcp.spec.md §1) has no HTTP
  request and no middleware, so it never authenticates — local stdio stays
  friction-free regardless of the flag. The flag governs only the HTTP path.
- **Local HTTP keeps working** by setting `GENOSCOPE_REQUIRE_AUTH=0` in the local
  `.env` (the webapp mount, on the owner's own machine). The public host must simply
  **never** set the bypass (see [[public-mcp-deploy]]).

**Why middleware, not the SDK toggle.** The official `mcp` SDK `FastMCP` `auth=` setting
enforces token auth on every request and has no "skip" hook. So enforcement is a thin
ASGI middleware wrapping `mcp.streamable_http_app()`:
- if `GENOSCOPE_REQUIRE_AUTH` is false → short-circuit to an "owner" principal, no
  token required;
- if true → run token verification (step 1) + the single-subject gate (step 3) before
  delegating, and always serve the discovery endpoints (step 2) so remote hosts can
  bootstrap.

**Resource-server behaviour** (when auth is required). The `mcp` SDK exposes the pieces
(`TokenVerifier`, `AuthSettings`); they are invoked from the middleware. Concretely:

1. A `TokenVerifier` that validates the bearer JWT against the AuthKit **JWKS**
   (issuer, audience = the public `/mcp` resource URL, expiry, signature). Pin the JWKS
   URL; cache keys. `required_scopes` minimal (single user).
2. Serve the discovery documents the spec requires:
   - `/.well-known/oauth-protected-resource` → advertises the AuthKit AS (RFC 9728).
   - `/.well-known/oauth-authorization-server` is served by **AuthKit**, not us — the
     PRM just points there. Confirm it advertises
     `"code_challenge_methods_supported": ["S256"]`.
   Verify the emitted PRM resource URL is exactly the public `/mcp` URL (cf. mcp.spec.md
   §15's `/mcp` vs `/mcp/mcp` footgun, `app.py:30`).
3. **Single-subject gate (do not skip).** DCR lets *any* client register and AuthKit
   lets *anyone* sign up by default. After token validation, reject unless the token's
   subject is the one allowed identity. Match on the immutable **`sub`** (an allowlist
   of one, from env); accept `email` only if AuthKit guarantees it verified — emails can
   be re-assigned. Without this gate, "authenticated" ≠ "you" and the genome is open to
   any AuthKit account. Return a structured `403` (errors.py style) and log the rejected
   subject.

Unauthenticated requests must get `401` + a `WWW-Authenticate` header pointing at the
PRM (this is what triggers the host's OAuth flow). Keep the existing `instructions`.

## 3. Security notes

- **Default-deny is the headline control.** Auth-on is the unconfigured state; the
  bypass is an explicit, auditable env var (grep the deploy config for it).
- **Single-subject authorization** (§2 step 3) is load-bearing once auth is on —
  authentication alone doesn't mean "you". Pin to `sub`.
- **Response cap is defense-in-depth, already shipped.** [[response-size-limit]] bounds
  what any remote connector can pull per call; note that the by-id exemption
  (`search_literature(pmid=...)`, `search_snpedia(rsid=...)`) is reachable remotely and
  returns a single full record uncapped — intended, but re-confirm it's acceptable to
  expose.
- **Audit logging is in [[public-mcp-deploy]] §hardening** (it's a hosting concern):
  once auth is on and the URL is live, log subject + tool + rsIDs queried.

## 4. Build increments (auth only — no deploy)

1. `TokenVerifier` (JWKS) + PRM endpoint, invoked from the §2 middleware; verify
   401 → OAuth → 200 against AuthKit with the MCP inspector.
2. **Default-require test:** with no env set, a request without a token → `401`; with a
   valid token → `200`. **Bypass test:** `GENOSCOPE_REQUIRE_AUTH=0` → `200` with no
   token. (This is the fail-closed proof; it replaces the old anti-spoof test, which is
   moot now that no IP is consulted.)
3. Single-subject gate + rejection logging; prove a second AuthKit account gets `403`.

## 5. Open decisions

- WorkOS AuthKit vs Stytch — confirm AuthKit's DCR + issuer metadata satisfy both
  Claude and ChatGPT before committing (spike against the inspector).
- Allowlist on `sub` (recommended) vs `email` — depends on whether AuthKit marks email
  verified and stable.

## 6. Cost

WorkOS AuthKit: free at this scale. No external API calls at runtime (still
local-data-only; mcp.spec.md §1), so no per-query third-party cost.
