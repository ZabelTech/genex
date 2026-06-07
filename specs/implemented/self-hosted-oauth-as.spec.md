# Spec: Minimal self-hosted OAuth 2.1 authorization server (deferred)

Status: **implemented — verified end-to-end with Claude over a tunnel** (`mcp_server/
auth_server.py`, `tests/test_auth_server.py`); only the persistent Fly hosting remains
([[public-mcp-deploy]]). **The authorization server for [[public-mcp-auth]]** — a tiny
OAuth 2.1 AS run in-process, so **no third party sits in the identity path**. Same
contract — it issues JWTs the already-implemented resource-server verifier validates
([[public-mcp-auth]]), so it drops in behind the existing gate with no code change there.
Co-hosted with the resource server + webapp ([[public-mcp-deploy]]); the **issuer is our
own public URL** and the verifier points back at our own endpoints.

Scope is deliberately minimal, enabled by two constraints: a **single owner with a
fixed credential** (no signup / change / reset / user store) and the **CIMD**
client-registration path (no Dynamic Client Registration endpoint). That removes the
bulk of a normal IdP, leaving only the OAuth protocol core — ~4 endpoints, no database.

## Motivation

[[public-mcp-auth]] needs an authorization server. Rather than delegate to a managed
IdP, this keeps identity **fully self-contained** — no vendor, no external dependency,
offline-capable, nothing third-party touching the genome's gate. The cost is owning a
security-critical OAuth implementation; the single-owner + CIMD constraints keep it
small enough to be a roughly one-day build rather than the multi-day slog a general IdP
would be.

## Determination — why this is small now (grounded in the spec + client docs)

- **CIMD removes `/register`.** The MCP authorization spec (draft) makes Client ID
  Metadata Documents the **SHOULD** path and marks DCR deprecated/optional; both Claude
  and ChatGPT support CIMD. With CIMD the client uses an HTTPS URL as its `client_id`
  and the AS fetches its metadata — no registration endpoint, no client store.
- **Single fixed credential removes user management** — the heaviest part of an IdP.
- **What can't be removed:** OAuth 2.1 + PKCE/S256, RFC 8414 metadata, RFC 9728 PRM
  (already served), RFC 8707 resource binding, RFC 9207 `iss`, and an **interactive
  login** (client-credentials / non-interactive is not allowed for these clients).

## Design

### Topology
Same process as the resource server / webapp. **Issuer = the public base URL**; the
resource-server verifier reuses `GENOSCOPE_OAUTH_ISSUER` / `_JWKS_URL` / `_RESOURCE`
([[public-mcp-auth]]) pointed at our own endpoints, and `GENOSCOPE_ALLOWED_SUBJECTS` is
the one owner subject (e.g. `owner`). **Stateless: no database.**

### Endpoints — the irreducible four (PRM already exists)
1. **`GET /.well-known/oauth-authorization-server`** (RFC 8414) — static JSON
   advertising: `issuer`, `authorization_endpoint`, `token_endpoint`, `jwks_uri`,
   `response_types_supported:["code"]`, `grant_types_supported:["authorization_code"]`,
   `code_challenge_methods_supported:["S256"]`,
   `token_endpoint_auth_methods_supported:["none"]`,
   `client_id_metadata_document_supported:true`,
   `authorization_response_iss_parameter_supported:true`.
2. **`GET /.well-known/jwks.json`** — static JWKS (the RS256 public key).
3. **`GET/POST /authorize`** — render a one-field login form (GET); on POST verify the
   fixed credential (constant-time), resolve the CIMD `client_id`, validate the
   `redirect_uri` against the client's registered set, require a PKCE `code_challenge`
   (S256), mint a short-lived **authorization code**, and `302` to `redirect_uri` with
   `code` + `state` + `iss`.
4. **`POST /token`** (`grant_type=authorization_code`, public client) — verify the code,
   verify PKCE (`BASE64URL(SHA256(verifier)) == code_challenge`), check `redirect_uri` +
   `resource`, then mint the access token. No `client_secret` required (PKCE-protected
   public client).

(The resource-server PRM at `/.well-known/oauth-protected-resource` is already served by
[[public-mcp-auth]]; AS and RS are the same app.)

### Client registration — CIMD, no `/register`
Advertise `client_id_metadata_document_supported:true` + `"none"` in
`token_endpoint_auth_methods_supported`. When `client_id` is an HTTPS URL, fetch it,
parse the client metadata, and enforce its `redirect_uris`. **SSRF guard:** only fetch
`client_id` URLs whose host is on an allowlist of known connector identities
(`GENOSCOPE_AS_CLIENT_ID_ALLOWLIST`, e.g. the Anthropic / OpenAI `client_id` hosts);
reject others. **CIMD-only — no DCR fallback** (decision below): a client lacking CIMD
is unsupported; a `/register` endpoint is an explicit non-goal here.

### Auth codes & tokens
- **Code:** a short-lived (~60 s) signed blob (HMAC or a JWT with `typ=code`) binding
  `{code_challenge, redirect_uri, resource, sub, exp, jti}`. **Single-use** is enforced
  with an in-memory seen-`jti` set — the deploy is already single-machine
  ([[public-mcp-deploy]] §3), so this needs no store and is consistent with the no-DB
  goal. A replay or an expired code → `400 invalid_grant`.
- **Access token:** an **RS256 JWT** with `iss`=issuer, `sub`=`owner`, `aud`=`resource`
  (the `/mcp` URL — RFC 8707 binding the existing verifier enforces), `exp` (TTL
  default 8 h, `GENOSCOPE_AS_TOKEN_TTL`), `iat`. **No refresh token** — re-auth on
  expiry (one click through the consent flow). `scope` minimal.
- **Signing key:** one RSA keypair from a **secret** (`GENOSCOPE_AS_SIGNING_KEY`, PEM),
  stable across restarts so issued tokens survive a redeploy. Rotation is manual:
  publish the new key in JWKS alongside the old until old tokens expire.

### Credential
A single fixed credential, **no change / reset / signup**. Username + password verified
**constant-time** against an env-provided password **hash**
(`GENOSCOPE_AS_USERNAME` + `GENOSCOPE_AS_PASSWORD_HASH`, argon2/bcrypt/pbkdf2) — **not**
literal in source, so it never enters git (decision below).

### Config (env)
`GENOSCOPE_AS_ENABLED` (default off — the built-in AS mounts only when on: on for the
public deploy, off for the local auth-bypassed run), `GENOSCOPE_AS_USERNAME`, `GENOSCOPE_AS_PASSWORD_HASH`,
`GENOSCOPE_AS_SIGNING_KEY` (PEM), `GENOSCOPE_AS_TOKEN_TTL` (default `28800`),
`GENOSCOPE_AS_CLIENT_ID_ALLOWLIST`. Reuses the existing `GENOSCOPE_OAUTH_*` /
`GENOSCOPE_ALLOWED_SUBJECTS` pointed at ourselves.

## Decisions

1. **CIMD-only, no DCR.** The minimal build: no `/register`, no client store. Rationale:
   it's the spec-preferred path and both Claude and ChatGPT support it; a `/register`
   fallback is one more endpoint + accept-and-issue logic for a client that, in practice,
   doesn't exist among the targets. Cost: a client lacking CIMD can't connect — revisit
   only if a needed client (e.g. some Gemini build) turns out to be DCR-only.
2. **Credential = env password hash, never literal.** `GENOSCOPE_AS_PASSWORD_HASH`
   (argon2/bcrypt/pbkdf2), constant-time compare. "Hardcoded" is interpreted as *one
   fixed credential, no user management* — not a secret committed to git. Generate the
   hash once at setup.

## Non-negotiable security (where hand-rolling bites)

The single-user simplification removes user management, **not** protocol correctness —
these are the parts a bug turns into a genome-exposing vuln:
- **PKCE S256** verified on every token exchange; reject missing/`plain`.
- **Exact `redirect_uri` match** against the client's registered set — no prefix/
  substring match (open-redirect → code theft → account takeover).
- **Audience binding** (RFC 8707): `aud` = the canonical `/mcp` URL; the existing
  verifier already rejects mismatched audiences.
- **`iss` in the authorization response** (RFC 9207) + the metadata flag.
- **Code expiry + single-use** (above); codes are signed, never guessable.
- **CIMD SSRF allowlist** — the only outbound fetch is to a client-supplied URL; bound
  it to known hosts.
- **Constant-time credential compare**; no timing/error oracle distinguishing a bad
  username from a bad password.
- **HTTPS only** (TLS terminated at the Fly edge); tokens never in query strings.

## Files in play

- `mcp_server/auth_server.py` (new) — the four AS routes + code mint/verify, JWT
  signing, CIMD fetch/validation.
- `mcp_server/config.py` — the `GENOSCOPE_AS_*` accessors.
- `webapp.py` — mount the AS routes when `GENOSCOPE_AS_ENABLED`; point the
  resource-server verifier at our own endpoints.
- `tests/test_auth_server.py` — the acceptance criteria below.

## Acceptance criteria

Numbered, each independently checkable.

1. **Metadata.** `GET /.well-known/oauth-authorization-server` → 200 JSON with all
   fields in Design §Endpoints item 1, `issuer` == the configured base URL.
2. **JWKS round-trips.** `GET /.well-known/jwks.json` → the RS256 public key; a token
   the AS signs verifies against it.
3. **Login required + constant-time.** `/authorize` POST with a missing/wrong credential
   issues **no** code (re-prompts, no redirect); a correct credential → `302` to the
   `redirect_uri` with `code`, `state`, and `iss`. Wrong-username and wrong-password are
   indistinguishable (same response, constant-time compare).
4. **PKCE enforced.** `/authorize` without a `code_challenge` (or non-`S256`) is
   rejected; `/token` with a `code_verifier` whose `S256` hash ≠ the challenge →
   `400 invalid_grant`.
5. **Redirect strictness.** A `redirect_uri` not in the client's registered set is
   rejected at `/authorize` (exact match only — no open redirect).
6. **CIMD + SSRF guard.** A URL `client_id` on the allowlisted host is fetched and its
   `redirect_uris` enforced; a `client_id` URL on a non-allowlisted host is rejected
   without a fetch. Metadata advertises `client_id_metadata_document_supported:true`.
7. **Token + audience.** `/token` (code + verifier + resource) → an RS256 JWT with
   `iss`=issuer, `sub`=`owner`, `aud`=resource, `exp`≈TTL; a token minted for the wrong
   `aud` is refused access by the resource gate.
8. **Single-use code.** Replaying a code at `/token` a second time → `400 invalid_grant`.
9. **Code expiry.** A code older than its TTL → `400 invalid_grant`.
10. **End-to-end with the existing gate.** A token the AS issues for the allowlisted
    subject is accepted by `RequireAuthMiddleware`/`JwksTokenVerifier`
    ([[public-mcp-auth]]); a token for a different `sub` → `403`.
11. **Survives restart.** A token issued before a process restart still validates after
    (the signing key comes from the secret, not generated per-boot).
12. **Disabled by default.** With `GENOSCOPE_AS_ENABLED` off (e.g. the local
    auth-bypassed run), the AS routes are absent; turning it on is what makes the server
    its own issuer.

## Caveats / non-goals

- **You own a security-critical service.** The criteria above are the floor; real Claude/
  ChatGPT/Gemini clients have undocumented quirks (e.g. ChatGPT registering
  `auth_method=none` yet sending a `client_secret`), so expect a round of debugging
  against the **live** clients — the part no spec can fully pin down.
- **Single user only.** No multi-tenant, no roles, no signup/reset; adding any of that
  defeats the size argument and should use a real IdP instead.
- **No refresh tokens; manual key rotation.** Acceptable for one owner; not for scale.
- This is now [[public-mcp-auth]] §1's chosen authorization server (replacing the
  managed-IdP plan); it does **not** change the resource-server gate (unchanged,
  IdP-agnostic).

## Open decisions

- **Access-token TTL** — 8 h default trades re-login friction against exposure window;
  with no refresh token a longer TTL means fewer logins but a longer-lived bearer.
- **Verifier self-fetch** — the resource verifier fetches JWKS over HTTP from our own
  URL (a self-call). Optionally short-circuit it to read the local signing key directly
  when the AS is self-hosted, avoiding the loopback fetch.

(Settled: CIMD-only and env-hashed credential — see Decisions.)
