# Spec: Public deployment — Fly.io, full app with on-host upload + annotation

Status: **implemented — deployed on Fly.io (`genoscope-rz`; second single-owner box
`genoscope-cz`). External infra. Gated.** Hosts the **whole** genoscope
app on a public HTTPS URL — the annotation webapp (raw-VCF `/upload` + the
`annotate_vcf.sh` pipeline + the literature pipeline) **and** the MCP server
(mcp.spec.md §15) — all behind authentication, so the owner can upload a genome to the
box and query it from the hosted assistant UIs. Authentication is a hard prerequisite
— [[public-mcp-auth]]; **do not expose the URL until that is in place and extended to
cover `/upload` (§1).**

**Decision recorded — annotate on Fly** (vs. pushing a pre-annotated `result.sqlite`).
Rationale: a self-contained hosted instance — upload a VCF, get it annotated and
queryable with no local toolchain. Accepted cost: ~28 GB of annotation reference data,
a bigger always-on machine, and a file-upload + subprocess attack surface (mitigations
in §4). This **reverses** the earlier MCP-only slim-surface plan.

## Motivation

The server speaks Streamable HTTP but has no public URL, and today annotating a genome
needs a local checkout + the reference data. The user wants to do everything remotely:
upload their VCF to Fly, have it annotated there, and query it from Claude/ChatGPT —
without running anything locally.

## Scope

- In: the full `webapp.py` (UI + `/upload` + the annotate/literature pipelines +
  downloads) **and** the mounted `/mcp`, on a public HTTPS URL, **all behind auth**;
  the query corpus + the annotation reference data on a volume.
- Out: multi-user accounts — still a **single owner** (the single-subject gate,
  [[public-mcp-auth]] §2 step 3); the external-API MCP *tools* (still mcp.spec.md
  §17.A). Note this is distinct from the annotation *pipeline*, which **does** make
  outbound NCBI calls (§4) — runtime "local-data-only" holds for MCP queries, not for an
  annotation job.

## 1. Surface — the full webapp, behind auth (reverses the slim plan)

Deploy `uvicorn webapp:app` (not a slim `asgi.py`): the UI, `/upload` (202 + background
job), the download routes, and the `/mcp` mount.

**Auth must cover `/upload` and the result/download routes — not just `/mcp`.** An
unauthenticated `/upload` is arbitrary file upload feeding a shell pipeline on your box;
the single-subject gate must mean only the owner can upload or read results. Two auth
surfaces, because the clients differ:

- **MCP clients** send an OAuth **bearer** token → the existing
  `RequireAuthMiddleware` ([[public-mcp-auth]]) verifies it.
- **The browser upload UI** can't put an `Authorization: Bearer` header on a normal
  navigation, so bearer-only verification doesn't secure it. **Built** (`auth_server.py`
  `WebappSessionMiddleware` + `/login`/`/logout`, wired in `webapp.py`): a first-party
  **session login** against the same fixed credential sets a signed cookie. The gate
  admits **every request with a valid session cookie, and GET/HEAD with a bearer token**.
  Each connected AI app holds a bearer and is promised read access, so uploading and
  clearing take the owner's session.

This gate wraps the whole app: every path except `/health`, the login pages, and the
auth bootstrap (`/.well-known/*`, `/authorize`, `/token`, and `/mcp` which keeps its own
bearer gate) requires auth; an unauthenticated **browser** GET is **redirected to
`/login`**, a programmatic request gets `401`. It self-bypasses when
`GENOSCOPE_REQUIRE_AUTH=0` (local single-user). Any website open on the same computer can
reach such a server, so it then answers `403` to a request with a foreign `Origin` and to a
domain name in `Host`. Localhost and IP addresses work. (`tests/test_auth_wiring.py`.)

## 2. Data + tooling — volume and image both grow

| Class | Examples | Size | On Fly |
|---|---|---|---|
| Query corpus | `pubmed.sqlite`, `snpedia.db` (**built**: tiers + FTS), rsID→PMID maps | ~6 GB | volume (read-only) |
| Annotation reference | dbSNP `GRCh37` VCF + `.tbi`, `GRCh37` FASTA + indexes | **~28 GB** | volume (read-only) |
| Working dir | `uploads/<id>/` — genomes, per-upload `pubmed.sqlite`, full-text bundles | tens of GB | volume (**writable**) |

- **Seed the *built* query DBs** (the `evidence_tier`/`retracted` columns +
  `articles_fts`/`snpedia_fts`) — same point as before; a pre-build copy silently runs
  in degradation mode ([[evidence-tier]], [[relevance-ranking]]).
- **Seed the reference data** rather than letting `annotate_rsids.sh` trigger its
  multi-hour ~25 GB auto-download on first run.
- The **image** must now include the annotation toolchain (bcftools/tabix/samtools, the
  `annotate_*.sh` scripts, the `rsid_to_pmid.py`/`pmid_metadata.py`/`pmc_fulltext.py`
  literature scripts) — a much heavier image than the MCP-only plan.
- Budget a **~64 GB+ volume**: ~34 GB static + headroom for uploads and the full-text
  bundles (the `_make_tgz` path can produce tens of GB).

## 3. Fly topology — one machine per app, with idle stop

- **Dockerfile**: `webapp/` + `mcp_server/` + the annotation/literature tooling; run
  `uvicorn webapp:app --host 0.0.0.0 --port 8080`.
- **Machine size**: annotation is CPU/RAM-heavy and **multi-hour**; size for a real
  `bcftools` pass + the literature fetch — not the "one small machine" of the slim plan.
- **One machine per app.** The checked-in Fly files supersede this spec's
  original always-on guidance. They set `auto_stop_machines = "stop"`,
  `auto_start_machines = true` and `min_machines_running = 0`. During annotation
  or PRS refresh, the app sends best-effort public `/health` requests through
  the Fly proxy every minute by default.
- **Restart recovery.** FastMCP sessions and the webapp's job registry are in
  memory. Status and downloads recover published jobs from the `uploads/`
  volume. A newer incomplete upload can appear in the web status UI with an
  error and no downloads. Automatic MCP selection continues to serve the
  newest published genome. Reprocess interrupted annotations from the original
  VCF and any supplied coverage BED. See the [deployment guide](../../DEPLOY.md).
- Long jobs don't fight Fly request timeouts: `/upload` returns **202** and the pipeline
  runs as a background subprocess (existing webapp design), so the HTTP request is
  short-lived.
- Fly's edge terminates **TLS**; `https://<app>.fly.dev` or a custom domain.
- **Secrets** (`fly secrets`): for the self-hosted AS ([[self-hosted-oauth-as]]) —
  `GENOSCOPE_AS_SIGNING_KEY`, `GENOSCOPE_AS_USERNAME`, `GENOSCOPE_AS_PASSWORD_HASH`,
  `GENOSCOPE_AS_CLIENT_ID_ALLOWLIST`, and `GENOSCOPE_AS_ENABLED=1`; plus the
  resource-server side (`GENOSCOPE_OAUTH_ISSUER`/`_JWKS_URL`/`_RESOURCE` pointed at our
  own URL, `GENOSCOPE_ALLOWED_SUBJECTS`); and `NCBI_EMAIL`/`NCBI_API_KEY` for the
  literature pipeline. **Never** set the `GENOSCOPE_REQUIRE_AUTH` bypass.
- **Credential lifetimes.** Both Fly files enable the refresh grant. Genoscope's
  source default is off. The browser session cookie defaults to eight hours,
  the OAuth access token to one hour in either refresh mode, and the static
  refresh token to 30 days when issued. See the
  [lifetime overrides](../../DEPLOY.md#credential-lifetimes).

## 4. Security hardening (inbound, expanded for upload)

- **Auth covers `/upload`** (§1) — the load-bearing control; unauthenticated upload =
  remote file → shell pipeline on your host.
- **Resource bounds:** keep the 500 MB upload cap (`MAX_UPLOAD_BYTES`) and the job
  timeout (`LIT_TIMEOUT`); add a **disk quota / retention policy** for `uploads/` (the
  full-text bundles are large) so a few uploads can't fill the volume.
- **Subprocess inputs:** the pipeline runs shell scripts over the uploaded file; now
  that the input is remote, re-review `annotate_vcf.sh` and the step runner for path /
  shell-injection on the filename/contents before exposing it.
- **Outbound calls:** the literature pipeline calls **NCBI** (E-utilities, PMC) during a
  job — revises the slim plan's "no runtime external calls" (true for MCP queries, not
  for annotation). The `pmids` phase can resolve locally against the seeded
  litvar/snpedia maps (no NCBI); `metadata`/`fulltext` hit NCBI.
- Run uvicorn **non-root** with reference and corpus mounted **read-only**
  and `uploads/` writable. Keep [[usage-logging]] at its metadata-only default.
  Password guessing is throttled in the app ([[self-hosted-oauth-as]]).
  Apply other rate limits through Fly or Cloudflare. Per-call payload is bounded by
  [[response-size-limit]].
- Re-check that `query_findings` content and `genome://literature/{pmid}` expose only
  what a remote connector should see.

## 5. Build increments (assumes [[public-mcp-auth]] done)

1. **Extend auth to the whole app**: wrap `webapp:app` with the gate, add the browser
   OAuth login (or document the CLI-upload path); prove `/upload` returns **401**
   without auth and **403** for a non-allowlisted subject.
2. **Dockerfile** with the annotation toolchain; **seed the volume** (built query DBs +
   reference data); deploy a **single always-on** machine sized for annotation.
3. **End-to-end on Fly**: upload a VCF → annotate → confirm `result.sqlite` lands in
   `uploads/<id>/` on the volume and the MCP server (newest-upload resolution,
   `config.genome_db_path()`) serves it; query it via `/mcp`.
4. Add the URL as a connector — **Claude Code** first, then claude.ai web, ChatGPT
   (Developer Mode), Gemini CLI.

## 6. Open decisions

- ~~Browser session vs CLI-only upload~~ — *resolved & built* (§1): a session-cookie
  login for everything, a bearer for reading.
- **`uploads/` retention / volume size** — how many genomes + full-text bundles to keep.
- **Seed reference data vs first-run auto-download** (~25 GB either way).
- **Single-genome semantics:** `genome_db_path()` serves the *newest* upload, so a new
  upload silently becomes the served genome — confirm that's wanted vs. pinning one.

## 7. Cost & footprint

A bigger always-on machine (annotation) + a **~64 GB+ volume** → above the MCP-only
estimate; well into low-tens of USD/month depending on machine size. Annotation makes
outbound NCBI calls (free, rate-limited). The auth server is self-hosted in-process
([[self-hosted-oauth-as]]) — no IdP vendor cost.
