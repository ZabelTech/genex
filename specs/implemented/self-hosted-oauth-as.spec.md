# Self-hosted OAuth authorization server

Genoscope mounts the pinned `mcp_oauth` package through
[mcp_server/auth_server.py](../../mcp_server/auth_server.py) and
[mcp_server/auth.py](../../mcp_server/auth.py). The issuer is our public
base URL and the verifier points to our own JWKS endpoint. There is one
fixed account and no registration database.

## Credential policy and upgrades

New RS256 access tokens and the `expires_in` response field default to **3,600
seconds** on both the code and refresh grants. A positive integer
`GENOSCOPE_AS_ACCESS_TTL` overrides this, including `31536000` to retain the
previous year-long lifetime. Empty, invalid and nonpositive values use one
hour. The shorter default reduces the exposure of a bearer that grants
access to the genome and has no individual revocation mechanism.

The application defaults to refresh off. `fly.toml` enables
`GENOSCOPE_AS_REFRESH_ENABLED=1`. A successful authorization code exchange
then also returns a static refresh token valid for 30 days by default
(`GENOSCOPE_AS_REFRESH_TTL=2592000`). Renewing access returns the same
refresh token with its original expiry. The pinned package does not
implement rotation even when `GENOSCOPE_AS_REFRESH_ROTATION` is enabled.
The verifier allows 30 seconds for clock skew. Clients should use the
advertised lifetime and never rely on that allowance.

Every connector and script using a bearer must renew or reauthorize.
Clients lacking a usable refresh token must repeat interactive login on
expiry. Turning refresh off blocks the grant while disabled. Existing
signed tokens retain their original expiry through policy changes and
restarts with the same key. Browser session cookies retain their separate
eight-hour default (`GENOSCOPE_AS_TOKEN_TTL=28800`).

The AS publishes a single RSA key. Emergency replacement of
`GENOSCOPE_AS_SIGNING_KEY` retires all prior access and refresh tokens,
pending codes and browser sessions once all issuers and verifiers use the
new key. See the [client and key rollover procedure](../../DEPLOY.md#upgrading-clients-and-retiring-credentials).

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

## Protections in the adapter

The package is pinned and shared, so `mcp_server/auth_server.py` adds what the
public deployment needs around its handlers. Move these into the package when it
is next released.

- **Who asks.** The sign-in form names the host of the requesting app and the host
  the browser returns to, and tells the owner to continue only with a connection
  they have just started. The form alone would show nothing but our own name.
- **No waiting on the event loop.** Client metadata is fetched and passwords are
  hashed on separate threads. A slow app cannot hold up other requests.
- **Guessing is slow, but nobody is locked out.** One thread tries passwords one
  after another and pauses for a second after each wrong one. At most 16 requests
  wait. Further ones get 429 and can be repeated. Signed-in browsers and connected
  apps are unaffected.
- **Small forms.** `/authorize`, `/token` and `/login` read at most 64 KiB before
  any credential is checked, otherwise 413.
- **Any username.** Characters outside ASCII count as a wrong username (401).
- **Secure cookie.** The session cookie is `Secure` whenever the public address
  (`GENOSCOPE_OAUTH_ISSUER`) is https, although the app itself sees http behind
  the proxy.
- **Tokens only read.** On the web routes a bearer is accepted for GET and HEAD.
  Uploading and clearing need the browser session ([[public-mcp-deploy]] §1).

## Design

### Topology
Same process as the resource server / webapp. **Issuer = the public base URL**; the
resource-server verifier reuses `GENOSCOPE_OAUTH_ISSUER` / `_JWKS_URL` / `_RESOURCE`
([[public-mcp-auth]]) pointed at our own endpoints, and `GENOSCOPE_ALLOWED_SUBJECTS` is
the one owner subject (e.g. `owner`). **Stateless: no database.**

### Endpoints — the irreducible four (PRM already exists)
1. **`GET /.well-known/oauth-authorization-server`** (RFC 8414) — static JSON
   advertising: `issuer`, `authorization_endpoint`, `token_endpoint`, `jwks_uri`,
   `response_types_supported:["code"]`, `grant_types_supported:["authorization_code"]` (plus `refresh_token` when enabled),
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
   public client). When enabled, the same endpoint accepts the
   `refresh_token` grant and issues a new bearer.

(The resource-server PRM at `/.well-known/oauth-protected-resource` is already served by
[[public-mcp-auth]]; AS and RS are the same app.)

### Client registration — CIMD, no `/register`
Advertise `client_id_metadata_document_supported:true` + `"none"` in
`token_endpoint_auth_methods_supported`. When `client_id` is an HTTPS URL, fetch it,
parse the client metadata, and enforce its `redirect_uris`. **SSRF guard:** only fetch
`client_id` URLs whose host is on an allowlist of known connector identities
(`GENOSCOPE_AS_CLIENT_ID_ALLOWLIST`; unset, it is `claude.ai`, `chatgpt.com` and
`accountlinking.google.com`, owner decision 2026-12-27);
reject others. An empty list admits nobody and is logged at startup. The host check was
switched off between 2026-12-13 and 2026-12-22. With a sign-in form that named nobody and
long-lived tokens, a prepared link was then enough to give a foreign app the genome. **CIMD-only — no DCR fallback** (decision below): a client lacking CIMD
is unsupported; a `/register` endpoint is an explicit non-goal here.

### Auth codes & tokens
- **Code:** a short-lived (~60 s) signed blob (HMAC or a JWT with `typ=code`) binding
  `{code_challenge, redirect_uri, resource, sub, exp, jti}`. **Single-use** is enforced
  with an in-memory seen-`jti` set — the deploy is already single-machine
  ([[public-mcp-deploy]] §3), so this needs no store and is consistent with the no-DB
  goal. A replay or an expired code → `400 invalid_grant`.
- The RS256 JWT contains `iss`, `sub`, `aud` (the `/mcp` resource), `iat`,
  `exp` and a minimal scope. A stable PEM signing key comes from the secret
  store. See the credential policy above for renewal and retirement.

### Credential
A single fixed credential, **no change / reset / signup**. Username + password verified
**constant-time** against an env-provided password **hash**
(`GENOSCOPE_AS_USERNAME` + `GENOSCOPE_AS_PASSWORD_HASH`, argon2/bcrypt/pbkdf2) — **not**
literal in source, so it never enters git (decision below).

### Config (env)
`GENOSCOPE_AS_ENABLED` (default off — the built-in AS mounts only when on: on for the
public deploy, off for the local auth-bypassed run), `GENOSCOPE_AS_USERNAME`, `GENOSCOPE_AS_PASSWORD_HASH`,
`GENOSCOPE_AS_SIGNING_KEY` (PEM), the lifetime settings above and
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

- `mcp_server/auth_server.py` binds configuration and adds the protections above to the
  shared AS routes.
- `mcp_server/config.py` — the `GENOSCOPE_AS_*` accessors.
- `webapp.py` — mount the AS routes when `GENOSCOPE_AS_ENABLED`; point the
  resource-server verifier at our own endpoints.
- `tests/test_auth_wiring.py` exercises local authorization, PKCE exchange,
  refresh, expiry and key replacement with ephemeral keys. `tests/test_service_auth.py`
  covers the service gates. The shared package owns protocol internals.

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
   rejected at `/authorize` (exact match only — no open redirect). Only a registered
   loopback address without a port accepts any port (RFC 8252 §7.3), which Codex and
   Claude Code need. The sign-in form
   names the requesting app and the redirect host.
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

13. New access expires after one hour plus verifier leeway in either mode.
    Reauthorization works, renewal respects the current override, and static
    refresh eventually expires. A year-long token survives the policy change
    and fails after signing-key replacement.
14. While the metadata request for one sign-in is pending, other requests are
    answered. Wrong passwords are tried one at a time with a pause, excess requests
    get 429, and the owner can still sign in afterwards.
15. A bearer gets 401 at `/upload` and `/clean` and creates no job. A browser session
    is accepted there.

## Caveats / non-goals

- **You own a security-critical service.** The criteria above are the floor; real Claude/
  ChatGPT/Gemini clients have undocumented quirks (e.g. ChatGPT registering
  `auth_method=none` yet sending a `client_secret`), so expect a round of debugging
  against the **live** clients — the part no spec can fully pin down.
- **Single user only.** No multi-tenant, no roles, no signup/reset; adding any of that
  defeats the size argument and should use a real IdP instead.
- This is now [[public-mcp-auth]] §1's chosen authorization server (replacing the
  managed-IdP plan); it does **not** change the resource-server gate (unchanged,
  IdP-agnostic).

## Open decisions

- **Verifier self-fetch** — the resource verifier fetches JWKS over HTTP from our own
  URL (a self-call). Optionally short-circuit it to read the local signing key directly
  when the AS is self-hosted, avoiding the loopback fetch.

(Settled: CIMD-only and env-hashed credential — see Decisions.)
