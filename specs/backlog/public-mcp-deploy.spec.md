# Spec: Public MCP deployment — Fly.io (deferred)

Status: **proposed (backlog), external infra. Gated.** Hosts the `genoscope-mcp`
streamable-HTTP server (mcp.spec.md §15) on a public HTTPS URL so it can be added as a
**custom connector** in Claude (web + Code/Desktop), ChatGPT, and the Gemini CLI.
**Authentication is a hard prerequisite and lives in its own spec — [[public-mcp-auth]];
do not expose the URL until that is in place.** This spec is the hosting half: a slim
public app, the read-only data, and the Fly topology.

The deployment's single auth responsibility: **leave `GENOSCOPE_REQUIRE_AUTH` at its
default (require) — never set the bypass.** Because auth defaults to on
([[public-mcp-auth]] §2), a deployment that configures nothing is already secure; the
only way to ship an open genome is to *explicitly* set the bypass, which the deploy
config must never do.

## Motivation

The server speaks Streamable HTTP but has no public HTTPS URL. The user wants to reach
the genome from hosted assistant UIs, not just a local stdio client.

## Scope

- In: a slim public surface (MCP only, **not** the annotation webapp); Fly.io hosting
  with read-only data on a volume; inbound hardening.
- Out: exposing the annotation pipeline / `/upload` (500 MB uploads + subprocess) to
  the internet; multi-user accounts; the external-API tools (still mcp.spec.md §17.A);
  the auth implementation itself ([[public-mcp-auth]]).

## 1. Slim public surface — deploy the MCP server alone, over HTTP

Two problems with shipping `webapp.py` as-is:
- It exposes `/upload` (500 MB cap, runs the annotation subprocess) — must **not** be
  public.
- The standalone runner `python -m mcp_server` uses **stdio** (`__main__.py`), not HTTP.

**Build a dedicated ASGI entrypoint** (e.g. `mcp_server/asgi.py`) that serves *only*
`mcp.streamable_http_app()` under uvicorn, chaining the session-manager lifespan
exactly as `webapp.py` does (mcp.spec.md §15, `webapp.py:655-671`) — no upload route, no
pipeline, no job registry. The §2 auth middleware ([[public-mcp-auth]]) wraps this app.
The public app is then: `/.well-known/*` (auth discovery) + `/mcp`. Smaller image, far
smaller attack surface.

## 2. Data on Fly.io — volume, not image

The MCP server reads (config.py):

| Source | Path / env | Size | Needed publicly? |
|---|---|---|---|
| genome | `GENOME_DB` → `result.sqlite` | per-upload | yes (the genome) |
| SNPedia | `SNPEDIA_DB` → `data/snpedia.db` | **1.1 GB** | yes |
| PubMed mirror | `PUBMED_DB` → `data/pubmed.sqlite` | **4.8 GB** | yes |
| rsID→PMID | `data/snpedia_rsid2pmid.sqlite` (+ litvar) | ~5 MB (+890 MB) | yes (snpedia map; litvar if used) |
| fulltext manifest | `FULLTEXT_MANIFEST` → sibling of genome | small | optional |
| liftover chain | `LIFTOVER_CHAIN` → `ref/hg38ToHg19.over.chain.gz` | small | optional |

It does **not** need the 27 GB `ref/` genome FASTA (annotation-only). Net public
payload is ~6 GB of read-only SQLite + a small genome `result.sqlite`.

**Seed the *built* databases.** The `pubmed.sqlite` / `snpedia.db` placed on the volume
must be the post-build artifacts — with the `evidence_tier`/`retracted` columns
([[evidence-tier]]) and the `articles_fts`/`snpedia_fts` indexes ([[relevance-ranking]]).
Seeding a pre-build copy silently leaves the public server in degradation mode (no BM25
ranking, no tiers, no retraction filter). Run `build_pubtypes.py` + `build_search_index.py`
before (or while) seeding.

~6 GB is too large to bake into a container image. Put the SQLite files on a **Fly
Volume** mounted read-only, and set `GENOME_DB`/`SNPEDIA_DB`/`PUBMED_DB`/… to paths
under the mount. Seed the volume once (`fly volumes create` + `fly sftp` / one-off
seeding machine), then the image stays small (just code + deps). Treat the data as
immutable; rebuild + reseed when the PubMed mirror refreshes.

## 3. Fly.io topology

- **Dockerfile**: Python base, install MCP deps (no FASTA/pipeline tooling), copy
  `mcp_server/` + `asgi.py`, run `uvicorn mcp_server.asgi:app --host 0.0.0.0 --port 8080`.
- **fly.toml**: one `[http_service]` on internal port 8080. Fly's edge terminates
  **TLS** and forces HTTPS automatically (no Caddy/nginx needed) — public URL
  `https://<app>.fly.dev` (or a custom domain with auto-cert).
- **Statefulness caveat:** FastMCP's streamable-HTTP **session manager is in-memory**.
  Run a **single machine** and set `min_machines_running = 1` (avoid scale-to-zero and
  multi-machine load-balancing, which would split/drop sessions). Single-user load makes
  one small machine ample; the ~6 GB volume just needs to be in the same region.
- **Secrets** (`fly secrets`): the WorkOS API key / client id, AuthKit issuer, JWKS URL,
  and the allowed-subject allowlist — all consumed by [[public-mcp-auth]]. Do **not**
  set `GENOSCOPE_REQUIRE_AUTH` here (its default already requires auth; setting it is
  only ever to *disable*, which the public deploy must never do).

## 4. Security hardening (mcp.spec.md §16, inbound edition)

Mandatory before the URL is live:
- **Auth is in place and default-on** ([[public-mcp-auth]]) — the load-bearing inbound
  control. This spec just must not disable it.
- **Turn on request logging** (off by default per §16) — an audit trail of who hit the
  genome once it is public: subject + tool + rsIDs queried.
- **Rate-limit / shield** — §16 notes the endpoint is DoS-able; put Fly's built-in
  limits (or Cloudflare in front of a custom domain) on it. (Per-call payload is already
  bounded by [[response-size-limit]].)
- Run uvicorn as a **non-root** user; mount the data volume **read-only**; keep any
  cache dir (§16 query history) off world-readable paths.
- Re-check that `query_findings` (full `content`) and `genome://literature/{pmid}`
  expose only what you want a remote connector to surface.

## 5. Build increments (deploy — assumes [[public-mcp-auth]] done)

1. `mcp_server/asgi.py` slim app (MCP only); confirm `/upload` is absent and `/mcp`
   works locally under uvicorn, with the auth middleware wrapping it.
2. Dockerfile + fly.toml; seed the volume with the **built** DBs; deploy single-machine.
3. Add the `.fly.dev` URL as a custom connector in **Claude Code** first (lowest risk),
   confirming the OAuth flow end-to-end.
4. Add to **claude.ai web**, **ChatGPT** (Developer Mode), **Gemini CLI** — each
   exercises the same OAuth path. Verify DeepSeek-as-model via an MCP host if wanted.

## 6. Open decisions

- Custom domain vs `.fly.dev` — custom domain lets you layer Cloudflare; `.fly.dev` is
  zero-config TLS.
- Whether to ship `litvar_rsid2pmid.sqlite` (890 MB) — include only if the tools
  actually read it; otherwise drop it from the volume to shrink the payload (Rule 2).
- Volume seeding mechanism (sftp vs one-off machine vs object-storage pull on boot).

## 7. Cost & footprint

Fly.io: one small always-on machine + ~6 GB volume — low single-digit USD/month. No
external API calls at runtime (still local-data-only; mcp.spec.md §1), so no per-query
third-party cost. (IdP cost is in [[public-mcp-auth]].)
