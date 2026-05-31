# genoscope-mcp — Implementation Specification

Status: **Draft / as-planned** (no code written yet). This is the build spec for an
MCP server that exposes personal-genome analysis tools, derived from the
`genoscope-mcp` design document and adapted to **this repository** and the
decisions taken in review (below). Where this spec and the design document
disagree, **this spec wins** — it folds in the review fixes.

## 0. Decisions taken (deltas from the design document)

| # | Decision | Consequence |
|---|----------|-------------|
| D1 | **FastMCP** (`mcp.server.fastmcp.FastMCP`), not the low-level `Server`. | Schemas are derived from Pydantic models / type hints, not hand-written JSON (see §6). |
| D2 | **Mounted into the existing FastAPI/uvicorn webapp — same process.** | One uvicorn serves both the VCF webapp and the MCP endpoint; MCP tools share the web app's event loop (see §3, §12, §15). |
| D3 | **Latest stable `mcp` (1.27.x).** | Coexists with the webapp's FastAPI/Starlette **only with a `starlette<0.47` guard** (see §4). |
| D4 | **Degrade gracefully when a data source is absent.** | The `/opt/genoscope/*` DBs are not present in dev; every tool returns a structured `not_found`/empty result instead of crashing. No PRS distribution-drift machinery for v1 — percentile is simply `null` when the distribution is missing. |
| D5 | **New code lives under `mcp/`** (per request) — ⚠ see §5 naming caveat. | |
| D6 | Caching **never stores error payloads**; a per-host **async rate throttle** is added (the design doc had TTL caching only). | §11. |
| D7 | SQLite access moved **off the event loop** for non-trivial queries (`asyncio.to_thread`). | Required because we share the webapp's loop (§12). |

## 1. Overview & scope

`genoscope-mcp` is a **read-only** Model Context Protocol server over a user's
personal genome. The design document defines ten tools spanning local data and
external biomedical databases (ClinVar, gnomAD, GWAS Catalog, PharmGKB, PubMed,
Reactome, STRING, UniProt); **v1 (this spec) ships only the four tools that run
purely on local session data** (§8) — `query_variant`, `query_findings`,
`search_snpedia`, and `search_literature` (over our downloaded PubMed metadata) —
plus their resources. **The seven external-API tools and every feature needing
data we don't have are deferred to §17.**

Scope: **read-only, single-user, localhost.** No writes, no ingestion, no auth,
not a medical device. (Full out-of-scope list: §17.)

## 2. Runtime

- Python **3.12+**, `asyncio`.
- Served **in the same process** as the existing webapp (`webapp.py`): FastMCP's
  Streamable-HTTP ASGI app is mounted onto the FastAPI `app` (§15). The server is
  therefore reachable over HTTP/SSE at a sub-path of the running uvicorn.
- A thin **stdio** entry point (`python -m mcp_server`) is also provided for
  desktop clients that spawn the server directly; it shares all tool code.

## 3. Architecture

```
                       ┌─────────────────────────── uvicorn (one process) ──┐
  browser ── HTTP ───▶ │  FastAPI app (webapp.py)                           │
                       │    /upload /status /download ...  (VCF pipeline)   │
  MCP client ─ HTTP ─▶ │    app.mount("/mcp", FastMCP.streamable_http_app)  │
                       │            │                                        │
                       │            ▼                                        │
                       │   FastMCP("genoscope-mcp")                          │
                       │     tools/  resources  prompts                      │
                       └───────┬───────────────────────┬────────────────────┘
                  local (ro)   │                        │  external (httpx + throttle + cache)
            ┌──────────────────┴───┐         ┌──────────┴───────────────────────────┐
            genome.db  SNPedia.db  prs.db    ClinVar gnomAD GWAS PharmGKB PubMed
            reports/*.md                      Reactome STRING UniProt
```

## 4. Dependencies & compatibility

Added to `requirements.txt` (installed and verified in `.venv`):

```
mcp==1.27.*
diskcache>=5.6
httpx>=0.28          # also pulled transitively by mcp
```

**Compatibility note (verified by dry-run).** A bare `pip install mcp` upgrades
`starlette 0.46 → 1.2`, which violates `fastapi==0.115.*` (`starlette<0.47`) and
would break the webapp. With the `fastapi==0.115.*` pin present in
`requirements.txt`, `pip` keeps `starlette` at 0.46 and installs `mcp 1.27.2` +
`sse-starlette 3.0.3` cleanly — **none of fastapi/starlette/pydantic/uvicorn/anyio
change.** Always install via `pip install -r requirements.txt` (which carries the
fastapi pin), never a bare `pip install mcp`.

## 5. Packaging & layout

**Directory name (resolved): `mcp_server/`.** A top-level `mcp/` package would
shadow the installed `mcp` SDK — uvicorn runs from the repo root, so the repo
root is on `sys.path[0]`, and `from mcp.server.fastmcp import FastMCP` would
import `./mcp/` instead of the SDK. `mcp_server/` is the closest non-colliding
name; the layout below uses it.

```
mcp_server/                     # (requested as mcp/ — see caveat above)
├── __init__.py
├── __main__.py                 # stdio entry: python -m mcp_server
├── server.py                   # FastMCP instance; imports tool modules to register
├── config.py                   # env vars + lazy read-only SQLite accessors
├── errors.py                   # GenoscopeError hierarchy + error_payload()
├── cache.py                    # diskcache `cached` decorator (skips errors)
├── http.py                     # shared httpx client + per-host async throttle
├── schemas.py                  # Pydantic input/output models (→ JSON Schema)
├── resources.py                # genome:// resources
├── prompts.py                  # predefined prompts
└── tools/
    ├── __init__.py
    ├── local_queries.py        # query_variant, query_findings, search_snpedia
    ├── clinvar.py
    ├── pharmgkb.py
    ├── gnomad.py
    ├── pubmed.py
    ├── pathways.py
    ├── polygenic.py
    └── interactions.py
tests/
└── test_*.py                   # fixture-DB based (real /opt/genoscope data is absent)
mcp_webapp.py or webapp.py mount # see §15
```

## 6. Schema strategy (FastMCP)

FastMCP derives a tool's `inputSchema` from the function signature / type hints,
so the design document's hand-written JSON Schemas are **reproduced as Pydantic
models** in `schemas.py`:

- `pattern` (e.g. rsID `^rs\d+$`), `enum`, `minimum`/`maximum`, `default` →
  `Field(...)` constraints / `Literal` / `Enum`.
- `oneOf` "exactly one of rsid | (chrom,pos)" → a `model_validator(mode="after")`
  that enforces the mutual exclusivity and raises a 422-style validation error.
- **Output (confirmed):** `mcp 1.27.2` FastMCP supports structured output — a
  tool's return-type annotation (Pydantic model) yields both `outputSchema` and
  `structuredContent`. Tools annotate their return types accordingly.

The canonical field-level shapes are exactly those in the design document §3
(query_variant … gene_interactions); they are not re-pasted here — `schemas.py`
is the single source of truth in code.

The MCP server reads **this repository's own data** (produced by the VCF +
literature pipeline this session), **not** the design document's `/opt/genoscope/*`
paths. That data is consolidated into a dedicated subdirectory, separate from the
reference data the setup script downloads.

### 7.1 On-disk layout — two dedicated subdirectories

```
data/                      # session data the MCP server reads (gitignored)
├── snpedia.db             # SNPedia wiki, loaded from snpedia_mirror.sql.gz (built)
├── snpedia_mirror.sql.gz  # SNPedia source dump (moved out of ref/)
├── genotype_attrs.db      # magnitude/repute extract for findings, built (§7.2)
├── snpedia_rsid2pmid.sqlite   # curated rsID->PMID index (build_snpedia.py)
├── litvar_rsid2pmid.sqlite    # text-mined rsID->PMID index (build_litvar.py)
├── litvar2_variants.json.gz   # LitVar source dump
├── pubmed.sqlite          # PubMed metadata — search_literature source (§8)
└── pmids.tsv              # rsID->PMID table (rsid_to_pmid.py)

ref/                       # setup-script downloads — reference data (gitignored)
├── GRCh37_chr.fa.gz(+.fai/.gzi)   # reference genome (prepare_reference.sh)
└── dbsnp_GRCh37_chr.vcf.gz(+.tbi) # dbSNP cache (moved in from repo root)
```

The **genome is not copied into `data/`** — `GENOME_DB` points directly at the
webapp's existing per-run output:
`uploads/166a93774a2f47a884c04e449e92bf67/result.sqlite` (465 M; set this to the
chosen run's `result.sqlite`). Full-text papers, if a future tool needs them,
likewise stay where the pipeline wrote them: `uploads/<job_id>/fulltext/` (+
`manifest.sqlite`). `prs_distributions.db` is absent (→ percentile `null`, but
PRS is external/out-of-scope anyway — §17).

### 7.2 Local sources mapped to session files

| genoscope ID | Env var | Backed by (this session) | Notes / gaps |
|---|---|---|---|
| `genome_db` | `GENOME_DB` | the run's `uploads/<job_id>/result.sqlite` (referenced in place, not copied) | variants present; SNPedia `findings` computed live (§7.2) |
| `snpedia_db` | `SNPEDIA_DB` | `data/snpedia.db` (from `snpedia_mirror.sql.gz`) | schema is `snpedia_pages/variants/genotypes/references`, **not** the doc's `snps(content,…)` — `search_snpedia` adapts |
| `pubmed_db` | `PUBMED_DB` | `data/pubmed.sqlite` | metadata + abstracts — backs the local `search_literature` (§8) |
| `prs_distributions` | `PRS_DISTRIBUTIONS_DB` | absent | out of scope (§17) |
| `reports` | `REPORTS_DIR` | absent | out of scope (§17) |

Connections: `?mode=ro` URI, `check_same_thread=False`, `row_factory=sqlite3.Row`,
lazy + cached; a missing file raises `NotFound` at the accessor (D4).

**SNPedia "findings" — feasible live (resolves §18.3).** The design doc's
`genome_db.findings` (rsid, gene, magnitude, repute, genotype, summary) comes from
*allele-matching* the user's genotypes against SNPedia genotype entries. Our
`result.sqlite` holds variants only — no precomputed findings table — but the
match is cheap: `snpedia_genotypes` is **96,993 entries over 74,111 rsIDs**, so an
indexed join against the user's genome is **sub-second** (bounded by SNPedia's
rsID set, not the 4.87 M-variant genome) — **fast enough to compute live.** The
one wrinkle: `magnitude`/`repute`/`summary` are **not columns** — they live in
`snpedia_pages.raw_json` (wiki templates) and must be parsed. **Decision: live
match + a small one-time attribute extract** — `query_findings` joins live, and
reads attributes from a tiny precomputed `genotype_attrs(rsid, genotype,
magnitude, repute, summary)` table built once from `raw_json` (so the fragile
wiki-template parse happens once, not per call). The join is local + live; only
the attribute extract is a build step.

### 7.3 External sources

`httpx`, via the §11 per-host throttle + cache: ClinVar & PubMed
(`eutils.ncbi.nlm.nih.gov`, API key optional, ≤10/s w/ key), PharmGKB, Reactome,
STRING (≤1/s), gnomAD (GraphQL), GWAS Catalog, UniProt.

### 7.4 Migration (moves the existing files into 7.1; touches webapp code)

This reorg is **not** a pure data move — the running webapp/pipeline read several
of these at fixed paths, so the moves must land together with code edits:

| move | code reference to update |
|---|---|
| `*.sqlite`, `*.json.gz`, `pmids_all.tsv` (root) → `data/` | `webapp.py` `LITVAR_DB`/`SNPEDIA_DB` (`SCRIPT_DIR/…` → `data/…`) |
| `ref/snpedia_mirror.sql.gz` → `data/` | `build_snpedia.py` default `--dump` path |
| `dbsnp_GRCh37_chr.vcf.gz(+.tbi)` (root) → `ref/` | `webapp.py` `dbsnp_ready`/`run_job` (`SCRIPT_DIR/dbsnp_…` → `ref/dbsnp_…`); `annotate_vcf.sh`; `.gitignore` |
| (genome not moved) | `GENOME_DB` points at the run's `uploads/<job_id>/result.sqlite` in place |

**Status: executed this session.** Files moved as above (renames within one
filesystem — no extra space). The genome is **not** copied: `GENOME_DB` references
the run's `uploads/<job_id>/result.sqlite` in place. `webapp.py`
(`LITVAR_DB`/`SNPEDIA_DB`, dbSNP path),
`annotate_vcf.sh`, `setup.sh`, `build_snpedia.py`, and `.gitignore` updated; server
restarted and verified (`dbsnp_ready: true`, the recovered job's 5 downloads
intact).

## 8. Tools (in scope — local data only)

v1 ships only the tools answerable from **local session data** (§7). Every tool
that needs an **external API** or **data we don't have** is deferred to §17; the
caching/throttle/`httpx` scaffolding is still built so they drop in later.

| # | Tool | Source | Cache | Status |
|---|------|--------|-------|--------|
| 1 | `query_variant` | `result.sqlite` | none | ready (variants present) |
| 2 | `query_findings` | `result.sqlite` × `snpedia.db` | none | live match + attribute extract (§7.2) |
| 3 | `search_snpedia` | `snpedia.db` | none | adapt to mirror schema |
| 4 | `search_literature` | `data/pubmed.sqlite` | none | local — our downloaded PubMed metadata |

Implementation notes:

- **query_variant** — `(chrom,pos)`/rsID can match several rows at multiallelic
  sites; return the PASS row (or a list). Order FILTER=PASS first.
- **query_findings** — live allele-match (§7.2); `order_by` against a **whitelist**
  (never interpolate); page + `COUNT(*)` queries; runs off the event loop (§12).
- **search_snpedia** — our `snpedia.db` schema is `snpedia_pages(raw_json)/
  variants/genotypes/references`, **not** `snps(content,…)`: content from
  `raw_json`, PMIDs from `snpedia_references`; normalise rsID to `Rs<digits>`;
  `extract_pmids` on the rsid branch only.
- **search_literature** — keyword/filter search over `data/pubmed.sqlite`
  (title, abstract, authors, journal, pub_date, MeSH, keywords) — **fully local,
  no external call**, distinct from the out-of-scope external `pubmed_search`
  (§17). FTS or `LIKE` over the `articles` table; runs off the event loop (§12).
  Full-text *retrieval* (the OA XML under `uploads/<job_id>/fulltext/`) is a later
  add-on; v1 returns metadata + abstract and a `has_fulltext` flag if the
  manifest is reachable.

## 9. Resources (in scope)

`genome://variants/{rsid}`, `genome://findings/{rsid}`,
`genome://region/{chrom}/{start}/{end}` — all local. FastMCP resource functions
return content (str/bytes); `region` runs **off the event loop** (§12).
`genome://report/{rsid}` is **out of scope** — no allele-match `*.md` reports in
our data (§17). (If reports are added later, validate `rsid` against `^rs\d+$`
before building `REPORTS_DIR / f"{rsid}.md"` to close path traversal, and return
`NotFound` for a missing file.)

## 10. Prompts

The design doc's prompts (`cardiovascular_risk_report`, `drug_interaction_check`,
`pathway_deep_dive`) orchestrate external/findings tools → **out of scope** for v1
(§17). A local-only prompt — e.g. "summarise my notable SNPedia findings" over
`query_findings`/`search_snpedia` — can ship instead.

## 11. Caching & rate limiting

**Cache (`cache.py`, `diskcache`).** TTL per tool (§8 table); local-DB tools pass
`ttl=None`. The decorator sits **inside** `@mcp.tool()` so FastMCP registers the
wrapper, and uses `functools.wraps` so signature introspection still works. Key =
`sha256` of the JSON-encoded `(args, kwargs)` (deterministic across processes).
**Correction (D6): error payloads are never cached** — `if not result.get("error")`
— so a transient `ExternalAPIError` can't be served stale for days.

**Rate limiting (`http.py`, NEW — D6).** The design doc had no throttle, only
caching; first/uncached calls would still breach limits (STRING 1/s,
`gene_interactions` fans out heavily). A per-host **async throttle**
(reserve-next-slot under an `asyncio.Lock`, then `await asyncio.sleep` outside the
lock — the async analogue of this repo's `ncbi_eutils._throttle`) enforces a
min-interval per host; bounded retries with backoff on 429/5xx; failures raise
`ExternalAPIError`. NCBI interval tightens to 0.11s when `NCBI_API_KEY` is set.

## 12. Concurrency & event-loop discipline (D2/D7)

Because MCP tools share the **webapp's** event loop, a blocking call stalls VCF
uploads too. Therefore: `sqlite3` calls that aren't trivial point lookups
(`region`, `polygenic_risk` batched `IN`, `query_findings` scans) run via
`asyncio.to_thread`; external I/O is already async (`httpx`). A shared
`sqlite3` connection (`check_same_thread=False`) is safe only for serialized
access — use a connection-per-thread or a small lock if concurrency shows
contention.

## 13. Error handling

Structured payloads, never raised across the MCP boundary (design doc §7):

| Exception | `error_type` |
|-----------|--------------|
| `NotFound` | `not_found` |
| `ExternalAPIError` | `external_api_error` |
| `InsufficientEvidence` | `insufficient_evidence` |

Payload: `{ "error": true, "error_type", "message", "entity"?, "suggestion"? }`.
Tools wrap their body and `return error_payload(exc)`.

## 14. Configuration

Env vars (with dev-friendly handling when unset/absent — D4), defaulting to the
§7.1 subdirs relative to `SCRIPT_DIR`:

| var | default |
|---|---|
| `GENOME_DB` | the run's `uploads/<job_id>/result.sqlite` (no default copy) |
| `SNPEDIA_DB` | `data/snpedia.db` |
| `PUBMED_DB` | `data/pubmed.sqlite` |
| `CACHE_DIR` | under the user's home, **not** `/tmp` (§16) |
| `NCBI_API_KEY` / `NCBI_EMAIL` | from `.env` (shared with the webapp) |

Loaded once in `config.py`.

## 15. Webapp mount integration

`webapp.py` imports the FastMCP instance and mounts its Streamable-HTTP app:

```python
# from mcp_server.server import mcp
# app.mount("/mcp", mcp.streamable_http_app())
```

FastMCP's HTTP app carries its **own lifespan** (session manager). When mounting
into FastAPI, that lifespan must be chained into the parent app's lifespan or the
session manager won't start. **Approach (accepted):** compose FastMCP's lifespan
into the webapp's existing lifespan handler (the one that does job recovery) — e.g.
an `asynccontextmanager` that enters `mcp.session_manager`'s context around the
current startup/shutdown body — so both run under the one uvicorn process. Still
validated first with a one-tool vertical slice (increment 3, §19).

## 16. Security & privacy

- **External calls leak rsIDs/genes/drugs** to third parties (NCBI, Broad, EBI,
  PharmGKB); aggregated, this is identifying. Operators wanting privacy proxy or
  mirror offline.
- **Cache dir holds query history** — default to a path under the user's home (or
  encrypted FS), never world-readable `/tmp`.
- **Path traversal** on `report/{rsid}` is closed by the `^rs\d+$` check (§9).
- **No egress enforcement** at runtime — pin allowed hosts at deployment.
- No request logging by default.

## 17. Out of scope (v1)

Two buckets — **(A) anything that calls an external API**, and **(B) features we
can't serve from the data we have** — plus the design doc's standing exclusions
(C). All deferred; §11's cache+throttle and §7.3's `httpx` are built so these drop
in later without rework. Full schemas + behaviour for the A-tools live in the
design document §3.4–§3.10.

### A. External-API tools (no network tools in v1)

| Tool | Purpose | External source |
|------|---------|-----------------|
| `lookup_clinvar` | clinical-significance classification | ClinVar (NCBI) |
| `lookup_pharmgkb` | drug–gene guidelines, dosing | PharmGKB |
| `get_gnomad_frequency` | population allele frequencies | gnomAD |
| `pubmed_search` | live literature search | PubMed (NCBI) |
| `pathway_lookup` | gene → pathways + user variants | Reactome + UniProt |
| `polygenic_risk` | aggregate PRS for a trait | GWAS Catalog |
| `gene_interactions` | gene–gene functional network | STRING + Reactome |

Each also needs the endpoint **spikes** (§18.4) before implementation; several of
the design doc's endpoint shapes look wrong (ClinVar rsID `[variant_id]` field;
gnomAD `variant(rsid:…)` arg + dataset enum; GWAS `findByEfoTrait` needing an EFO
**ID**; Reactome `/data/` path + participant→gene). Note `pubmed_search` here is
the *live PubMed* search; the **local** `search_literature` over our downloaded
`data/pubmed.sqlite` is **in scope** (§8 #4) and covers offline literature needs.

### B. Features lacking local data

- **SNPedia allele-match reports** (`genome://report/{rsid}`) — no `*.md` reports
  in our data → `not_found`.
- **PRS percentile** — no `prs_distributions` DB (and `polygenic_risk` is external
  anyway); percentile would be `null` regardless.
- **ClinVar submitter-level detail / ClinGen actionability** — external + data we
  don't mirror.
- **Pathway / interaction cross-referencing of user findings** — the findings side
  is now local (§7.2), but the pathway/network side is external (A).

### C. Always out (design doc)

Writes; auth / multi-user; VCF ingestion or re-analysis; clinical decision support
(informational only — not a medical device); PRS distribution generation.

## 18. Open decisions / pre-implementation spikes

1. ~~Directory name~~ — **resolved: `mcp_server/`** (§5).
2. ~~`outputSchema`/structured output~~ — **resolved: supported in `mcp 1.27.2`** (§6).
3. ~~SNPedia `findings` gap~~ — **resolved: live match + one-time attribute
   extract** (§7.2).
4. ~~FastMCP-in-FastAPI lifespan~~ — **resolved: compose into the webapp's
   lifespan** (§15); validated in increment 3.
5. **External-API endpoint shapes** — deferred with the external tools (§17.A);
   spike each before implementing.
6. ~~Run the §7.4 data migration~~ — **done** (§7.4).

All build-gating decisions are now resolved; v1 is ready to implement on request.

## 19. Build increments (proposed) — v1 is local-only

1. **Foundation** — `config`, `errors`, `cache` (error-skipping), `http`
   (throttle, kept ready for §17 even though v1 has no external tool), `schemas`
   (Pydantic), `server.py` (FastMCP instance). Unit-testable, no DBs.
2. **SNPedia attribute extract** — the one-time build that parses
   `snpedia_pages.raw_json` → a `genotype_attrs(rsid, genotype, magnitude, repute,
   summary)` table (§7.2), plus `data/snpedia.db` load. Needed by `query_findings`.
3. **Local tools + resources** — `query_variant`, `query_findings` (live match),
   `search_snpedia`, `search_literature`; resources `variants`/`findings`/`region`;
   the **webapp mount** + lifespan (§15). Verified against the real `data/` files
   and the run's `result.sqlite` (present now) plus a couple of fixtures; confirm
   the webapp is unaffected.
4. **Polish** — local-only prompt, security defaults (cache dir under home), tests,
   docs.

Everything in §17 (external tools, report resource, PRS percentile) is **out of
v1**. Each increment ends at a checkpoint; the only open item gating build is
§18.4 (the mount lifespan), which increment 3 validates.
