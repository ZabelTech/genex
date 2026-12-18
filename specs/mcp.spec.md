# genoscope-mcp — Implementation Specification

Status: **As-built** (v1 implemented; see §18–19). This is the build spec for an
MCP server that exposes personal-genome analysis tools, derived from the
`genoscope-mcp` design document and adapted to **this repository** and the
decisions taken in review (below). Where this spec and the design document
disagree, **this spec wins** — it folds in the review fixes.

## 0. Decisions taken (deltas from the design document)

| # | Decision | Consequence |
|---|----------|-------------|
| D1 | **FastMCP** (`mcp.server.fastmcp.FastMCP`), not the low-level `Server`. | Schemas are derived from Pydantic models / type hints, not hand-written JSON (see §6). |
| D2 | **Mounted into the existing FastAPI/uvicorn webapp — same process.** | One uvicorn serves both the VCF webapp and the MCP endpoint; MCP tools share the web app's event loop (see §3, §12, §15). |
| D3 | **`mcp` 1.30+ on the 1.x line (`<2`).** | Coexists with the webapp's FastAPI/Starlette **only with a `starlette<0.47` guard** (see §4). |
| D4 | **Degrade gracefully when a data source is absent.** | The `/opt/genoscope/*` DBs are not present in dev; every tool returns a structured `not_found`/empty result instead of crashing. No PRS distribution-drift machinery for v1 — percentile is simply `null` when the distribution is missing. |
| D5 | **New code lives under `mcp/`** (per request) — ⚠ see §5 naming caveat. | |
| D6 | Caching **never stores error payloads**; a per-host **async rate throttle** is added (the design doc had TTL caching only). | §11. |
| D7 | SQLite access moved **off the event loop** for non-trivial queries (`asyncio.to_thread`). | Required because we share the webapp's loop (§12). |

## 1. Overview & scope

`genoscope-mcp` is a **read-only** Model Context Protocol server over a user's
personal genome. The design document defines ten tools spanning local data and
external biomedical databases (ClinVar, gnomAD, GWAS Catalog, PharmGKB, PubMed,
Reactome, STRING, UniProt); **v1 (this spec) ships only the three tools that run
purely on local session data** (§8) — `query_variant`, `query_findings`, and
`search_literature` (over our downloaded PubMed metadata) — plus their resources.
**The seven external-API tools and every feature needing data we don't have are
deferred to §17.**

> **Post-v1 change.** A fourth local tool, `search_snpedia`, was implemented and
> then **removed** as redundant with `query_findings`: its by-rsID page lookup
> (full wikitext + cited PMIDs) is exactly what a `query_findings(rsid=…)` finding
> already carries, so that call became the by-id SNPedia retrieval (and the
> cap-exempt escape hatch — §8). The one capability not retained is
> `search_snpedia`'s **whole-encyclopedia keyword search** over SNPedia pages the
> user does *not* carry; `query_findings`' keyword leg is scoped to carried
> variants. Mentions below are kept for historical context and flagged.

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
mcp>=1.30,<2
diskcache>=5.6
httpx>=0.28          # also pulled transitively by mcp
pyliftover>=0.4      # optional: only the query_variant/region build="GRCh38" path
                     # uses it (+ ref/hg38ToHg19.over.chain.gz); see §8, §14
```

**Compatibility note (verified by dry-run).** A bare `pip install mcp` upgrades
`starlette 0.46 → 1.2`, which violates `fastapi==0.115.*` (`starlette<0.47`) and
would break the webapp. With the `fastapi==0.115.*` pin present in
`requirements.txt`, `pip` keeps `starlette` at 0.46 and installs `mcp 1.30.0` +
`sse-starlette 3.0.3` cleanly — **none of fastapi/starlette/pydantic/uvicorn/anyio
change.** Always install via `pip install -r requirements.txt` (which carries the
fastapi pin), never a bare `pip install mcp`.

## 5. Packaging & layout

**Directory name (resolved): `mcp_server/`.** A top-level `mcp/` package would
shadow the installed `mcp` SDK — uvicorn runs from the repo root, so the repo
root is on `sys.path[0]`, and `from mcp.server.fastmcp import FastMCP` would
import `./mcp/` instead of the SDK. `mcp_server/` is the closest non-colliding
name; the layout below uses it.

As-built layout (flat module — v1 has only the three local tools, so no `tools/`
subpackage; `cache.py`/`http.py` are deferred with the external tools, §17):

```
mcp_server/
├── __init__.py
├── __main__.py        # stdio entry: python -m mcp_server
├── app.py             # the FastMCP instance, isolated (avoids an import cycle)
├── server.py          # imports tools/resources/prompts to register; re-exports `mcp`
├── config.py          # env vars + lazy (per-call) read-only SQLite accessors + dbSNP path
├── errors.py          # GenoscopeError hierarchy + error_payload()
├── schemas.py         # Pydantic OUTPUT models (→ outputSchema / structuredContent)
├── tools.py           # query_variant, query_findings, search_literature
├── resources.py       # genome:// variants / findings / region / literature (§9)
└── prompts.py         # menu prompts: genome_overview, surprise_me, fun_traits, … (§10)
build_snpedia_db.py     # builds data/snpedia.db (+ genotype_attrs w/ orientation)
build_gene_lookup.py    # builds gene_lookup(rsid,gene) + snpedia_loci into data/snpedia.db from dbSNP
build_callable_regions.py  # ingests a coverage/callability BED -> genome callable_regions (§7.2)
build_ld_blocks.py      # ingests an LD-block BED -> ld_blocks in data/snpedia.db (§7.2)
tests/test_tools.py     # 45 hermetic unittest tests over fixture DBs
webapp.py               # mounts mcp.streamable_http_app() at /mcp (§15)
```

## 6. Schema strategy (FastMCP)

- **Inputs (implemented):** tools take plain typed parameters; FastMCP derives
  each tool's `inputSchema` from the function signature. There are **no Pydantic
  input models**. Value rules are enforced in the tool body and returned as a
  structured `ErrorOut` (not a Pydantic 422): rsIDs are normalised (`_norm_rsid`),
  and the "exactly one of rsid | (chrom,pos)" rule and the `order_by` whitelist
  raise `GenoscopeError`.
- **Outputs (implemented):** each tool returns a Pydantic success model
  (`mcp_server/schemas.py`) unioned with `ErrorOut`, so FastMCP emits an
  `outputSchema` and populates `structuredContent`. Because the return type is a
  `success | error` union, FastMCP wraps `structuredContent` as `{"result": …}`
  (its standard handling of non-single-object outputs); the clean unwrapped JSON is
  also in the text `content`, and the structured error payload (§7) is preserved
  inside the envelope.

`schemas.py` is the single source of truth for output shapes; they are simplified
from the design document §3 to the fields v1 actually serves (e.g. no `vaf`).

The MCP server reads **this repository's own data** (produced by the VCF +
literature pipeline this session), **not** the design document's `/opt/genoscope/*`
paths. That data is consolidated into a dedicated subdirectory, separate from the
reference data the setup script downloads.

### 7.1 On-disk layout — two dedicated subdirectories

```
data/                      # session data the MCP server reads (gitignored)
├── snpedia.db             # SNPedia wiki + genotype_attrs/gene_lookup/snpedia_loci/
│                          #   ld_blocks tables (built; see §7.2)
├── snpedia_mirror.sql.gz  # SNPedia source dump (moved out of ref/)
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
`manifest.sqlite`). `data/prs.db` (PGS weights + topics + 1000G reference
distributions) backs the local `polygenic_scores` tool ([[prs-scoring]]); a score with
no built distribution returns percentile `null`. `data/prs_performance.db` (PGS Catalog
published evaluations per score, built by `build_prs_performance.py`; a separate file so
prs.db and its `catalog_sig` stay untouched) fills `RiskFactor.validation`; absent, the
field is `null` and a `notes` line says so ([[api-upgrades]]).

### 7.2 Local sources mapped to session files

| genoscope ID | Env var | Backed by (this session) | Notes / gaps |
|---|---|---|---|
| `genome_db` | `GENOME_DB` | the run's `uploads/<job_id>/result.sqlite` (referenced in place, not copied) | variants present; SNPedia `findings` computed live (§7.2) |
| `snpedia_db` | `SNPEDIA_DB` | `data/snpedia.db` (from `snpedia_mirror.sql.gz`) | schema is `snpedia_pages/variants/genotypes/references`, **not** the doc's `snps(content,…)` — `query_findings` adapts |
| `pubmed_db` | `PUBMED_DB` | shared `data/pubmed.sqlite` if present, otherwise the selected job’s `pubmed.sqlite` | metadata + abstracts — backs the local `search_literature` (§8) |
| `prs` | `PRS_DB` | `data/prs.db` (built by `build_prs_models.py` + `build_prs_distributions.py`) | PGS Catalog weights + topics + 1000G reference distributions — backs `polygenic_scores` ([[prs-scoring]]) |
| `prs_performance` | `PRS_PERF_DB` | `data/prs_performance.db` (built by `build_prs_performance.py` from the PGS Catalog bulk metadata CSVs) | one row per published evaluation (ancestry, sample size, headline metric, external-or-not); optional, read-only — backs `RiskFactor.validation` and the validation part of the polygenic grade |
| `gwas` | `GWAS_DB` | `data/gwas.db` (built by `build_gwas.py` from the GWAS Catalog associations + studies + EFO map) | replicated (rsID, EFO) pairs only — rule R2: ≥2 distinct PMIDs at p<5e-8 with ≥1 not UK Biobank; optional, read-only — backs `Evidence.associations` on `discover`'s SNPedia genotype insights ([[claim-evidence]]). **`clinvar.db` is deliberately NOT a `discover` source** (claim-evidence D3): ClinVar-derived content reaches the person only through `clinical_variants` |
| `finer_ancestry` | `FINER_ANCESTRY_DB` | `data/finer_ancestry.db` (built by `build_finer_ancestry.py` from the 1000 Genomes phase 3 VCFs, the strict mask and the sample panel, via `finer_ancestry_study.py`) | reference allele frequencies and measured accuracy only, nothing person-specific; optional, read-only — backs `lineage().finer_ancestry`, which reports `available: false` with its reason when the file is absent (`mcp_server/FINER_ANCESTRY_DATA.md`) |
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
reads attributes from a tiny precomputed `genotype_attrs(rsid, allele1, allele2,
magnitude, repute, summary)` table built once from `raw_json` (so the fragile
wiki-template parse happens once, not per call). The join is local + live; only
the attribute extract is a build step.

**Implemented (`build_snpedia_db.py` + `mcp_server/tools.py`).** The build parses
100,207 genotype attrs (with per-rsID `StabilizedOrientation`) into
`data/snpedia.db`. Gene is **not** taken from SNPedia — it comes from the dbSNP
`gene_lookup` table (below).

**Strand handling — StabilizedOrientation (implemented).** SNPedia genotypes are
often on the opposite (dbSNP) strand from the user's plus-strand VCF. The build
stores each rsID's `StabilizedOrientation` (plus/minus) in `genotype_attrs`;
`query_findings` normalises the SNPedia alleles to the plus strand
(reverse-complement when minus, single-base SNPs) before comparing. Being
deterministic, this is correct for palindromic A/T and C/G SNPs — **no homozygote
false positives** — and recovers genuine strand flips — **no false negatives** —
wherever orientation is known; unknown orientation falls back to a direct compare.
Verified on the real genome (78% of minus-orientation entries are the complement
of the genome's alleles, e.g. rs237025 SNPedia (C;T) minus ↔ genome G/A → finding
(C;T)). NOTE: an earlier reverse-complement-either-way attempt was wrong — it
produced false-positive matches for palindromic homozygotes; the orientation
approach fixes that. Covered by FP/FN unit tests.

**Gene resolution — dbSNP GENEINFO lookup table (implemented).** dbSNP is the
**sole** gene source. `build_gene_lookup.py` scans the dbSNP cache once
(`bcftools -i 'ID=@list'` filtered to the 74,722 `genotype_attrs` rsIDs, ~15-20 min)
and writes `gene_lookup(rsid, gene)` into `data/snpedia.db` from the authoritative
`GENEINFO=SYMBOL:GENEID|…` field — **every symbol of that field, joined with `/`**
(claim-evidence D30; de-duplicated, at most four). Keeping only the first hid a serious
gene listed second: dbSNP writes `LOC100996442:100996442|BRCA1:672` for a variant in an
overlapping locus, so `discover`'s `sensitivity` gene rule, which is what holds a BRCA1
finding out of the default deck, never saw the symbol that mattered. Readers split the
value on non-alphanumerics, so a composite is matched symbol by symbol and displays like
the curated panel's `HERC2/OCA2`. Takes effect on the next
`build_gene_lookup.py` run; the existing `snpedia.db` keeps single symbols until then.
`query_findings` resolves `gene` by a single JOIN
— **the same source for both the gene filter and the displayed gene**, so they
can't diverge. `gene` is null where dbSNP assigns none (e.g. intergenic), and when
the table isn't built a `gene=` filter returns a structured `not_found`. No
external call, no per-query subprocess. (This replaces an earlier live
`bcftools`-region-query approach whose filter used the SNPedia `{{Rsnum|Gene=}}`
while its display used dbSNP — the split this fixes.)

**Position join — `snpedia_loci` (implemented).** The genome's
assigned rsID can differ from SNPedia's at a site: dbSNP can carry **co-located
records** (a famous SNV and a newer INDEL at the same POS/REF/ALT) or genuine
merges, and `bcftools annotate -c ID` keys the genome to whichever record it picks
first. An rsID-keyed join then silently drops the finding (e.g. ACTN3 R577X — the
genome is keyed `rs1857733425`, SNPedia's page is `rs1815739`, same chr11:66328095
site). The robust shared key is the **GRCh37 coordinate**, and **no liftover is
needed** — the dbSNP cache is GRCh37, the genome's build (avoid SNPedia's own
GRCh38 positions). So the same `build_gene_lookup.py` scan also emits
`snpedia_loci(rsid, chrom, pos, ref, alt)` (`ref`/`alt` in the PK so an rsID's
several dbSNP records are all kept), and `query_findings`/`query_variant` join by
position rather than rsID (below). Strictly more general than a merge-alias map —
handles merges **and** co-located records.

`query_variant`'s rsID-miss fallback uses the stored `ref`/`alt` as an **allele
relevance filter**: it resolves the rsID to its GRCh37 locus, then keeps only
genome rows at that position whose `(ref,alt)` is allele-compatible with one of the
rsID's dbSNP records (same REF, overlapping ALT) — dropping co-located variants
with different alleles (e.g. an INDEL sharing the site). dbSNP and genome alleles
are both plus-strand reference coordinates, so this is a direct compare (no
StabilizedOrientation). It is a *relevance* filter, not a *uniqueness* one:
allele-identical co-located records are the same physical variant (one genome
row), and a true multiallelic site legitimately yields more than one row — hence
`query_variant` returns **all** surviving matches (§8). `query_findings` already
allele-matches every genome row at the site (StabilizedOrientation), so it needs
no `ref`/`alt` and is unchanged.

**Coverage track — `callable_regions` (implemented).** When there is no
corresponding variant, `query_variant` reports the evidence at the requested
position. An incompatible record at an rsID's position blocks a reference
inference. Lookup accepts both bare and chr-prefixed contig names, including
mitochondrial aliases. The returned variant retains its stored chromosome label.

| Evidence | Status | Interpretation |
|---|---|---|
| Callable interval in a supplied BED | `homozygous_reference` | Reference inferred from coverage and absence of an ALT call |
| Callable interval estimated from VCF depth | `estimated_coverage` | Unknown genotype |
| Excluded raw call | `filtered` | Unknown genotype even at high depth |
| Shallow or unread interval | `no_coverage` | Unknown genotype |
| No matching interval or no track | `not_found` | Unknown genotype |

`region_mean_dp` describes an interval when depth is available. The pipeline
passes the single-sample raw VCF to either coverage builder. Failed and missing
calls are masked at their original positions, including sites outside a BED.
A DeepVariant RefCall with an explicit reference genotype contributes depth.
Duplicate records use the lowest depth at the site for both adjacent intervals.
New estimated BEDs carry a provenance header. A reimport requires the raw VCF
even if the file was renamed. An empty raw file cannot clear prior exclusions.
`build_callable_regions.py` converts BED coordinates to 1-based inclusive
intervals. A successful replacement updates the track, provenance and revision
in one transaction and invalidates precomputed genome scores. Empty, malformed
and overlapping supplied tracks leave the previous data intact.

**Current upload contract.** The uploader commits the result with a publication
ID and job ID, verifies the database, then atomically advances
`uploads/.active.json`. Every activation gets a fresh generation, including a
rollback to the same job. A missing or damaged selection on a populated volume
leaves genome reads unavailable. Earlier jobs remain accessible by explicit ID.
After verifying a target, run `python -m mcp_server.publication activate JOB_ID`
or `python -m mcp_server.publication rollback JOB_ID`. A compatible marked
pre-registry job needs `activate JOB_ID --adopt-legacy`. A volume copy that
changes file inodes requires explicit reactivation.

An explicit `GENOME_DB` selects a database independently of uploads. Replace it
atomically when switching genomes. In-place score refreshes preserve the
selection. Each direct read verifies one nonempty `meta.build` on the opened
connection. GRCh37, `hg19`, `b37` and `37` are accepted. Missing, unknown or
incompatible builds return a structured genome error with steps to reprocess
the original VCF. Offline builders can still populate a staged database. Both paths require the complete `variants` and
`meta` schema from the uploader, including nullable `dp` and `gq` columns.
The uploader records `total_variants`. Missing or invalid counts cannot
support a whole-genome reference assumption. A coverage track is optional.
When present, it requires `callable_regions_meta` with a source of `provided`
or `estimated` and a nonempty revision. Reprocess incompatible uploads from the
original VCF. These requirements supersede historical upload compatibility
provisions in feature specifications.

**Clinical and PGx placeholder pairs.** At the same allele, a reference
placeholder with a diploid reference genotype and identical known DP, GQ
and FILTER values counts as a split sibling. Otherwise compare it against
the variant using the ordinary quality rule. Exactly one PASS row must reach
both maxima across all complete observations. Incomplete evidence or a tie
leaves the genotype undetermined. This is a heuristic. Independent calls
with identical measurements may be indistinguishable.

**LD blocks — `ld_blocks` (implemented).** Several `query_findings` matches in one LD
block (e.g. the HLA region) are correlated — their odds ratios must **not** be
multiplied. An **optional**, population-specific
`ld_blocks(chrom, start, end, block_id, population)` table (1-based inclusive; e.g.
the Berisa–Pickrell approximately-independent EUR blocks) identifies groups by
chromosome and block ID. `query_findings` uses the requested population or EUR
by default. `discover` also uses an inferred population when available. Neither
tool substitutes a different map for a requested or inferred population.
LD imports replace all spellings of the selected population, storing it in
uppercase. If an older installation has several spellings for one population
(e.g. `EUR` and `eur`), its findings remain ungrouped with a warning until
that population's BED is reimported. A single legacy spelling remains usable.

Only mapped genotypes receive a `clump_id` and `clump_size`. An uncovered site
keeps `clump_id=null` and `clump_size=1`, even when it shares a gene or a nearby
position with another finding. With no matching map, genotype findings stay
ungrouped, `clumped` is false and the tool warns in `suggestion` or `discover.notes`.
An ungrouped finding has no demonstrated independence from other findings.
With a matching map, `clump=True` collapses each block to its highest-magnitude
lead, listing the suppressed `clump_members` and a correlation warning in
`clump_note`. `build_ld_blocks.py` ingests an LD-block BED into `data/snpedia.db`.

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

This table records the historical filesystem layout. For current
installations, use the [upgrade and rollback procedure](../DEPLOY.md#deploying-the-current-upload-format).
Verify a copied volume and explicitly select its intended upload. Keep
the previous installation with its matching image until recovery is proven.

## 8. Tools (in scope — local data only)

v1 ships only the tools answerable from **local session data** (§7). Every tool
that needs an **external API** or **data we don't have** is deferred to §17; the
caching/throttle/`httpx` scaffolding is still built so they drop in later.

### At a glance (the finished surface)

**The 11 tools.** Cost is the measured median on the real deployment (`genoscope-rz`);
"gated" means the tool or an argument needs the person's explicit ask.

| Tool | Module | Sources | Cost | Use it for | Gated |
|---|---|---|---|---|---|
| `genome_summary` | `genome_summary.py` | `result.sqlite` × `snpedia.db` × `pubmed.sqlite` × `prs.db`; stored stats in `meta` | ms from stored stats, **20.7 s** on a live scan | the opening overview, and `next` calls to make | no |
| `discover` | `discovery.py` | `result.sqlite` × `snpedia.db` × `pubmed.sqlite` × `prs.db` × `gwas.db` × `pgx_panel.json` (**never** `clinvar.db`) | **1.2–3.7 s**, by lens | "what is interesting about my genome", through seven lenses | no |
| `query_variant` | `variant_lookup.py` | `result.sqlite` (+ `variant_freq`, `callable_regions`) | **0.00 s** | the raw call at one rsID or position | no |
| `query_findings` | `findings.py` | `result.sqlite` × `snpedia.db` × `pubmed.sqlite` | **6.17 s** | annotated genotypes by rsID, gene, chrom or keyword; one genoset by id; the by-id SNPedia page | no |
| `infer_ancestry` | `ancestry.py` | `result.sqlite` × `snpedia.db` (HapMap frequencies) | **1.13 s** | the superpopulation hint other tools take as `population=` | no |
| `search_literature` | `literature.py` | `data/pubmed.sqlite` (+ full-text manifest) | **0.74 s** | one paper by PMID, or the local full-text search | no |
| `polygenic_scores` | `polygenic_scores.py` | `result.sqlite` × `data/prs.db` (+ `prs_performance.db`) | **0.80 s** | published PGS Catalog scores for a trait, score or topic | no |
| `pharmacogenomics` | `pgx.py` | `result.sqlite` × `mcp_server/pgx_panel.json` | **0.02 s** | CPIC diplotypes, phenotypes and drug pairs for 11 genes | no |
| `lineage` | `lineage.py` | `result.sqlite` × `lineage_mt.json` / `lineage_y.json` / `archaic_panel.json` / `finer_ancestry.db` | **1.77 s** | deep ancestry: haplogroups, archaic alleles, closest reference groups (see "Lineage (deep ancestry)" below) | no |
| `clinical_variants` | `clinical.py` | `result.sqlite` × `data/clinvar.db` × `acmg_sf.json` | not measured | ClinVar pathogenic / likely pathogenic findings, ACMG SF v3.3 status | **yes (both gates)** |
| `list_vocabulary` | `vocabulary.py` | `data/prs.db` / `data/pubmed.sqlite` | **0.02 s** | the PRS-topic and MeSH words, for clients that cannot read resources | no |

The order of work the server's own `INSTRUCTIONS` asks for follows from that column:
`genome_summary` once and early, then `discover`, then the specific tool.

**The 7 `discover` lenses** (`discovery._DISCOVER_LENSES`; default `limit` 8 for
`highlights`, 5 otherwise, max 25, `min_evidence` default `'D'`, the floor — owner
decision 2026-12-13, was `'B'`):

| Lens | What it returns | Default limit | Grade kind | Held back |
|---|---|---|---|---|
| `highlights` (**default**) | a mixed deck, round-robin over `fun`, `surprising`, `pharmacogenomics`, `good_news`, `polygenic_extremes` | 8 | mixed: read each insight's own `basis` prefix | nothing on `sensitivity` (D49 removed D9's `serious` hold-back): items below `min_evidence` only, counted in `withheld_below_evidence`. `next` is always `[]` |
| `actionable` | only items with a source-backed action: pharmacogenes, plus the three `_LIFESTYLE_PANEL_IDS` entries | 5 | `claim-level:` | nothing on `sensitivity` (D16, and since D49 no lens does); items below `min_evidence` are still withheld and counted. `next` offers `clinical_variants()` unconditionally, without asking `clinvar.db` anything (D3) |
| `surprising` | genotypes rare in the person's ancestry | 5 | `paper-type proxy:` | — |
| `good_news` | SNPedia genotypes and genosets rated Good, magnitude ≥ 1 | 5 | `paper-type proxy:` | — |
| `risks` | SNPedia genotypes and genosets rated Bad | 5 | `paper-type proxy:` | — |
| `polygenic_extremes` | scores in the tails, collapsed per trait, with `base_rate` | 5 | `score-level:` (B–D) | below `min_evidence`, counted in `withheld_below_evidence` |
| `fun` | the curated panel: 16 single-SNP traits and 5 multi-site models, each with `outcome`, `self_check`, `category` | 5 | `claim-level:` | — |

**The grade table.** A–D wording first, then what the grade rests on. The three kinds
are keyed by the `evidence.basis` prefix (`discovery._BASIS_PREFIXES`), **not by lens**: a
lens can carry a mix, so the rule is per insight.

| grade | say |
|---|---|
| A | "well established" |
| B | "good evidence" |
| C | "early or mixed evidence" |
| D, or none | "unverified, treat as trivia" |

| `basis` prefix | Source | Where it appears | What the grade rests on |
|---|---|---|---|
| `claim-level:` | the curated traits panel, CPIC pharmacogenomics statements, GWAS Catalog statements; ClinVar in `clinical_variants` (`clinical.py` ~l.933-949) | `fun`, `actionable`, and wherever those statements surface; `clinical_variants`' own `grade`/`basis` | the claim itself was judged: curated replication and mechanism, a CPIC level, a replicated GWAS pair, or ClinVar's review status (A for 3–4 stars, B for 2, C for 1, capped at B on `low_penetrance`) |
| `paper-type proxy:` | SNPedia genotypes and genosets, including the degraded path | `surprising`, `good_news`, `risks`, and such insights inside `highlights` / `actionable` | the **type** of papers the SNPedia page cites. It does NOT judge whether the claim is right, and grade A is common under it; say "judging by the kind of studies cited" |
| `score-level:` | PGS Catalog scores | `polygenic_extremes`, `polygenic_scores` (B–D, never A) | the score's published validation (`_prs_basis`: evaluation count and ancestries, or "no published evaluation" / "no validation metric stored"), its coverage, its caveats and reference-panel ancestry match |

Literature is separate: `evidence_tier` 1–4 and `evidence_label` describe a **paper's
type**, not a grade for any claim. The statement "the curated panel admits A and B only"
was re-checked against `mcp_server/traits_panel.json` and holds (every `traits` and
`models` entry grades A or B).

**Gates, the cap and the standing limits.**

| Gate | What opens it | Who decides | Closed behaviour |
|---|---|---|---|
| the clinical gate | calling `clinical_variants` at all | the person asks for clinically classified variants; no other tool reads `clinvar.db` under any lens or parameter (D3), and there is no `include_clinical` parameter anywhere | ClinVar findings simply never appear |
| the sensitive-genes gate — **withdrawn as a default by [[clinical-variants]] D29**; `include_sensitive` now defaults to `True`, so this row describes a caller's option, not an opt-in the person must give | it is open unless the caller passes `include_sensitive=False` | the caller, on behalf of a person who says they would rather not see those genes; nothing is asked a second time | with `include_sensitive=False`: findings in BRCA1/2 and the adult-onset neurodegeneration genes are hidden; counted in `held_back.sensitive_genes` only on an unfiltered query; a direct `gene=` query for one returns `SENSITIVE_GENE_QUERY_NOTE` and no count; a condition name that names such a gene is withheld (D26), and `show_withheld_condition_names=True` shows that name alone, without opening this gate (D28) |

Response cap: `config.max_response_chars()` = `$GENOSCOPE_MAX_RESPONSE_CHARS`, default
**100,000** characters of serialized JSON, with three outcomes.

| Outcome | When | Tools |
|---|---|---|
| `more_results` naming how many matches were left and the exact next-page call (`specs/original-feel` O13) | the returned list is shorter than `total_matches`, whether by `limit` or by the cap; set at the tool edge, so no paged tool can omit it | every tool with an `offset` parameter: `discover`, `query_findings`, `polygenic_scores`, `search_literature`, `clinical_variants`, `list_vocabulary` |
| `truncated: true` + `truncation` naming the resume `offset` | a `Capped` list response is over budget, so trailing items are shed | `query_variant`, `query_findings`, `search_literature`, `polygenic_scores`, `discover`, `clinical_variants`, `list_vocabulary`; `pharmacogenomics` sheds genes and names the `pharmacogenomics(gene=…)` calls instead of an offset; `lineage` drops archaic items with a note (`LIST_FIELD` is None, so the base shed is a no-op) |
| `error_type="response_too_large"` | even one item will not fit inline | any `Capped` tool; `lineage` when no archaic item is left to drop |
| cap-exempt, returned whole | an exact by-id fetch the caller asked for | `search_literature(pmid=…)`, and `query_findings(rsid=…)` or `query_findings(genoset=…)` with no `keyword` |
| never truncated | not a `Capped` list response | `genome_summary`, `infer_ancestry` |

**Amended 2026-12-14 by owner decision (`specs/original-feel` O10): every disclaimer and
hedge is removed from the steering and from tool output; the rows below are the
quality descriptions that remain.** Standing limits, with the constant each quotation comes from. `tests/test_steering_text.py`
asserts each fragment both in its source and in **both** full statements
(`app.INSTRUCTIONS` and `prompts._GOOD_BASE_PROMPT`), per D6.

| Limit | Quoted fragment | Source |
|---|---|---|
| informational, not medical advice | "not medical advice" and "healthcare provider" (the original Genome Explorer's own disclaimer). **Replaced 2026-12-14 by owner decision** (`specs/original-feel` O7): the former row, "no medical advice, no dosing" quoted from `pgx.NEVER_ADVISE`, is withdrawn with that constant | written in each full statement |
| predicted blood group | "predicted from DNA, not measured" | the four non-`indeterminate` `abo_blood_group` outcome sentences in `mcp_server/traits_panel.json` |
| ancestry is similarity | "genetic similarity to a reference set" | `finer_ancestry.A_PREFIX` |
| what the reference lacks | "no samples from large parts of the world" | `finer_ancestry.B_REGIONS` |
| what a placement means | "closest to the 1000 Genomes reference samples" | `finer_ancestry.CLAUSE_PLACED` |
| an absent call is an assumption | "an assumed reference genotype is a likely answer, not a measured one" | `prompts._GOOD_BASE_PROMPT` ("Honesty rules") |

Also stated in `INSTRUCTIONS` only, because they are mechanics rather than quotations:
`no_coverage` means the site was **not read**; a polygenic percentile is **not a
diagnosis**, read against `base_rate`; do not multiply odds ratios sharing a `clump_id`;
a haplogroup is one line of descent; research-grade results are not clinical tests, and
a missing finding is never reassurance.

Implementation notes:

- **list_vocabulary** (`mcp_server/vocabulary.py`) — `list_vocabulary(kind, contains=None,
  limit=50, offset=0, continuation=None)`; `kind` is `prs_topics` or `mesh` (anything else is a structured
  error naming both). Returns `VocabularyOut` (`Capped`, list field `entries`):
  `kind`, `total_matches` (after `contains`, before paging), `entries` (`name` plus, per
  kind, `score_count`/`traits` or `ui`/`n`/`major_n`; other fields null), `notes`,
  `next`. Same entries and order as the resources; `contains` is a case-insensitive
  substring (topics also match their trait labels); `limit` clamps to 1..200, `offset`
  to >= 0; paging runs on the full filtered list, then the response cap applies.
  `next` holds the paging call (when more remain; `contains`/`limit` only when set /
  non-default) and, for `prs_topics`, `polygenic_scores(topics=['<first topic>'])`. A
  missing database file is the usual `not_found` error; a missing table is an empty
  result with the resources' note.
- **polygenic_scores additions** ([[api-upgrades]]) — `best_per_trait` (default false)
  keeps one score per trait key (the key and tie-break `discover`'s `polygenic_extremes`
  lens uses, one shared helper): the best grade, then highest coverage, then lowest
  `score_id`; collapse happens before `order_by` and paging, `total_matches` counts
  collapsed results, and kept scores carry `other_scores_for_trait` (K). `PrsOut` gains
  `notes`. `RiskFactor.validation` (`PrsValidation`: `evaluations`,
  `external_evaluations`, `ancestries`, `matches_population`, one `headline` evaluation
  with the Catalog's metric label verbatim, `note`) comes from `prs_performance.db`.
  With performance data present and the person's superpopulation known, a score with
  no evaluation in it gets caveat `not_evaluated_in_population`, and a score with no
  evaluation at all `no_published_evaluation`; each caps the grade at C. Metric values
  never set a grade. `discover(lens='polygenic_extremes')` grades the same way and
  repeats the "performance data not built" note when the file is absent.
- **query_findings `call`** — each `snpedia` finding carries `call`
  (`CallQuality`: `dp`, `gq`, `filter`, `low_confidence`) from the matched genome row,
  with the same thresholds as `discover` (`dp` < 10, `gq` < 20, or a non-PASS filter);
  `dp`/`gq` are null when the VCF omits those measurements. `pmid` and `genoset` findings
  have `call` null.
- **query_variant** accepts one lookup form, either an rsID or both
  chromosome and position. Positions and region endpoints are 1-based
  integers from 1 through 2147483647. Check the original interval order
  before lifting coordinates. A valid reverse-strand mapping can reverse
  the two target endpoints. Invalid tool and resource queries produce
  structured errors. The tool returns **`VariantsOut`** (a `total_matches` + `variants`
  list, PASS-first; usually one). `(chrom,pos)`/rsID can match several rows at
  multiallelic sites, so all are returned. On an **rsID miss**, fall back to the
  rsID's GRCh37 locus via `snpedia_loci` and retry by position, keeping only
  **allele-compatible** rows (recovers co-located / merged rsIDs, drops co-located
  decoys — §7.2). A **`build`** parameter (default GRCh37, the genome's build; plus
  GRCh38/hg-style aliases) lets a **GRCh38** `(chrom,pos)` be lifted to GRCh37 via
  `pyliftover` + the UCSC chain before lookup. A missing dependency, missing
  chain or coordinate without a unique target returns a structured `not_found`.
  rsIDs are
  build-independent and never lifted (`query_build`/`lifted_from` record provenance).
  A no-variant lookup is disambiguated against the `callable_regions` track
  (`status`/`region_mean_dp` — §7.2). The `genome://variants/{rsid}` resource follows
  this payload. Every record carries a **`frequency`** object (allele-frequencies spec):
  the 1000 Genomes phase 3 global and AFR/AMR/EAS/EUR/SAS allele frequency from the
  genome's `variant_freq` table (`build_allele_freq.py`), or a `status` of `not_seen`
  (contig covered, variant absent), `no_reference` (contig uncovered or matched
  reference data unusable) or
  `not_built`; "not seen" is never "novel".
- **query_findings** — returns generic **`Finding`** objects with a **`type`**
  discriminator (`schemas.py`):
  - **`type="snpedia"`** — a genotype you carry that SNPedia annotates. Built by the
    live allele-match (§7.2) joined by **GRCh37 position** (`snpedia_loci`,
    allele-matched against **all** genome rows at the site; rsID fallback for rsIDs
    dbSNP didn't place). `id`=rsid, `content`=the page **wikitext** (always
    populated for the returned set), `pmids`=the papers the page **cites**
    (`snpedia_references`), `magnitude`/`repute` from `genotype_attrs`. Annotated with
    an LD **`clump_id`/`clump_size`** (`ld_blocks` — §7.2); **`clump=True`** collapses
    a clump to its lead so correlated odds ratios aren't stacked.
  - **`type="pmid"`** — a paper cited by a carried variant whose **abstract/title**
    matched `keyword`. `id`=PMID, `content`=the **abstract**, `summary`=the paper
    title, `year`/`journal`/`pub_types` carry the evidence signal (no `magnitude` —
    that's a SNPedia effect-size concept). Anchored to the citing variant via
    **`variant_id`** (the highest-magnitude one). `pmids` (this paper's own reference
    list) is **deferred** until reference extraction (a follow-up) — null for now.
  - **`type="genoset"`** — a SNPedia boolean rule (`genoset_attrs.criteria`) over several
    of the person's genotypes that **fires**. `id`=`gs<digits>`, `content`=the genoset
    page as plain text, `pmids`=the page's citations. Because it spans several variants it
    appears in a **whole-genome** query (no `rsid`/`gene`/`chrom`) — or on its own, named
    by **`genoset`** (D47). A whole-genome search evaluates the rule's own
    magnitude, repute and summary even when no individual genotype
    annotation passes the same filters. The public `repute` filter accepts
    `Good` and `Bad` in any letter case for both genotype and genoset findings.

    **`genoset='gs123'`** is a **by-id fetch** of that one rule: the snpedia and pmid legs
    are skipped (they are about carried genotypes at a site, which this query is not
    asking for), and it is **cap-exempt** like a bare `rsid` fetch, because a caller who
    names one rule asked for its source text and it must arrive whole. The public
    `rsid` parameter accepts ASCII digits with an optional case-insensitive `rs`
    prefix. The `genoset` parameter requires `gs` and digits (case-insensitive,
    leading zeros dropped). Neither accepts an ID from the other namespace. `magnitude`/`repute`/`keyword` still filter the named genoset (they describe
    the rule itself); `rsid`/`gene`/`chrom` are **refused beside it** rather than one of
    them silently dropped, because a single-site filter and a multi-variant rule cannot
    both be honoured. Failures, each a structured error (`-> FindingsOut | ErrorOut`): a
    malformed id or a site filter beside it → `error`; an id the catalog does not carry,
    or carries with no criteria → `not_found` naming which; a missing `genoset_attrs`
    table → `not_found` (the treatment `gene` gets when `gene_lookup` is absent). A
    genoset that **is** in the catalog and does not fire is an empty result, not an error:
    the rule may be false or lack sufficient evidence. Missing, ambiguous and
    unread genotypes evaluate to unknown, as do missing or cyclic rule references.
    Negating unknown yields unknown. AND, OR and threshold rules can still
    resolve when their known inputs determine the answer. Only true rules fire.

  Without `keyword`, only snpedia findings are returned. **With `keyword` you get
  both** — snpedia findings whose own annotation (summary or page) matches, **plus**
  pmid findings for cited papers whose abstract/title matches (e.g. `power` →
  rs2070744/NOS3 snpedia + dozens of sports-genomics pmid findings). `id` is generic
  (rsid | PMID); group a variant with its papers by `variant_id`. Candidates are
  filtered by gene/magnitude/repute/rsid (not keyword — pmid findings depend on
  papers cited by **all** carried variants); `order_by` against a **whitelist**
  whose keys end in `id` so the order is **total/stable** — required for
  **`offset` pagination** (`limit` ≤100 + `offset`; `total_matches` is the full
  count, so the previously-unreachable tail beyond the cap is now pageable). Runs
  off the event loop (§12). A **bare `rsid` query** (no keyword) is the **by-id
  SNPedia page retrieval** that replaced `search_snpedia(rsid=…)`: it returns that
  variant's finding with full page `content` (wikitext) + cited `pmids`, and is
  **cap-exempt** (the uncapped escape hatch the over-budget hard-error points at —
  response-size-limit spec). The page-text comes from `snpedia_pages.raw_json`
  (normalised rsID `Rs<digits>`), PMIDs from `snpedia_references` — the adaptation
  to the mirror schema (`snpedia_pages(raw_json)/variants/genotypes/references`,
  **not** the doc's `snps(content,…)`) that `search_snpedia` used to carry.
  *(Removed: `search_snpedia`'s whole-encyclopedia keyword search over non-carried
  SNPedia pages — `query_findings`' keyword leg is scoped to carried variants.)*
- **search_literature** — `LIKE` over `data/pubmed.sqlite` `articles`
  (title/abstract) — **fully local, no external call**, distinct from the
  out-of-scope external `pubmed_search` (§17); runs off the event loop (§12). The
  `query` keyword search is the **full-text layer**: it returns **only papers whose
  full text is cached** (`fulltext` manifest `status='downloaded'`, ATTACHed read-only
  from the genome's sibling `fulltext/manifest.sqlite` or `$FULLTEXT_MANIFEST`, §14).
  No reachable manifest → no paper qualifies (empty), never a silent widen.
  Abstract-only discovery moves to `query_findings`'s keyword (above). A `pmid=`
  argument does an **exact, UNrestricted fetch of one article by PubMed ID** (the
  model-driven counterpart to the addressable `genome://literature/{pmid}` resource,
  §9, both use `literature._fetch_article`). `has_fulltext` reflects only whether a **PMCID**
  exists, not whether full text was cached. The keyword search pages with
  `max_results` (≤50) + `offset`, ordered newest-first with `pmid` as a tiebreaker
  (total/stable).

- **discover** — returns **`DiscoverOut`** (`insights: list[Insight]`, ranked by the
  server; `lens` ∈ `highlights` (**default**) | `actionable` | `surprising` | `good_news`
  | `risks` | `polygenic_extremes` | `fun`; default `limit` 8 for `highlights`, 5
  otherwise, max 25, paged by `limit`/`offset`). One shared **`Insight`** envelope for
  SNPedia genotypes, genosets, PGS scores and pharmacogenes: `title`, `why`, ancestry **`rarity`**
  (HapMap `pop_freq`, population inferred when omitted), **`evidence`** (an A-D grade whose
  kind is named by the `basis` prefix — see the grade table above; a publication-type proxy
  for SNPedia insights only — with an exact `basis` string and the non-retracted
  in-corpus `pmids`), **`call`** quality (`dp`/`gq`/`filter`, `low_confidence`), `caveats`,
  `clump_size` and `next` drill-down calls; three optional fields (`outcome`, `self_check`,
  `category`) are set only by lens `fun` ([[fun-traits]]: a curated panel in
  `mcp_server/traits_panel.json`, claim-level grades, `kind='trait'`,
  `source='curated_panel'`; the panel, schema version 2, holds single-SNP traits and
  multi-site `models` ([[traits-v2]]: lookup, summed-threshold and any-allele rules over
  named allele counts, exact allele matching including indels, an ancestry gate and an
  indel-evidence gate for ABO); a model with no outcome (non-determination) is still
  returned, after the results with a determinate outcome, with the reason; reference
  genotypes assumed only on whole-genome-like uploads and flagged). `min_evidence` (default `D`, the floor, since 2026-12-13) filters; what it
  withholds is counted (`withheld_below_evidence`) and explained in `notes`.
  `polygenic_extremes` collapses scores per trait, reports a **`base_rate`** (extremes are
  expected by chance) and flags percentile 0/100 as `outside_reference_range`. Missing
  sources degrade with a note (null grade / null rarity), except `prs.db` for
  `polygenic_extremes`, which fails loud. Built on `_carried_genotypes` (extracted from
  `_query_findings`); local data only.

  **Claim-evidence ([[claim-evidence]]).** `evidence.basis` now begins with the evidence
  LEVEL instead of carrying a separate field: `claim-level: ` (the grade is the claim's
  own — curated panel, CPIC, a GWAS statement), `paper-type proxy: ` (the A-D proxy built
  from cited publication types — SNPedia genotypes and genosets) or `score-level: ` (PGS
  Catalog score metadata). Every `Insight` also carries two required fields.
  **`actionability`** ∈ `none` | `lifestyle` | `prescribing`: `none` means
  *this server reads no source that defines an action*, not that nothing can be done.
  **`sensitivity`** ∈ `light` | `health` | `serious` says how heavy the item is, as a
  LABEL only (D49) — no lens drops an item on it, so it is what a caller sorts, filters or
  phrases on; it is a KEYWORD GUESS over the title, summary and GWAS traits plus two gene
  lists (ACMG SF v3.3 and a fixed list), so it misclassifies in three ways: false
  positives (a light item whose title happens to contain "cancer"), false negatives (a
  serious item whose wording avoids every keyword — "haemochromatosis" and "coronary
  artery disease" are not in the list), and a *change over time*: building `data/gwas.db`
  can flip a SNPedia insight from `health` to `serious`, because a catalog trait keyword
  counts. Keywords match as case-insensitive SUBSTRINGS with a short exception list, so
  compounds are caught ("lung adenocarcinoma", "glioma", "cystic fibrosis carrier") while
  "tumour necrosis factor levels" is not; whole-word matching let every compound through
  as light.
  An `Insight` from a SNPedia genotype may carry up to three **`evidence.associations`**
  (`GwasStatement`: EFO trait, `efo_id`, distinct `publications`, `best_p`, always grade
  **`B`**, `basis`, catalog `release`) — a SEPARATE statement beside the SNPedia claim
  that never changes its grade, `basis` or `why`, and says nothing about which allele the
  person carries. Two new lenses: **`highlights`** (the default) round-robins at most 25
  items each from `fun`, `surprising`, `pharmacogenomics`, `good_news` and
  `polygenic_extremes` and holds nothing back on `sensitivity`;
  **`actionable`** keeps only items with a source-backed action (pharmacogenes, and the
  three lifestyle panel entries `lactase_persistence`, `alcohol_flush_aldh2`,
  `alcohol_flush_adh1b`) and always offers `clinical_variants()`. The **pharmacogenomics source** (`cpic`, `kind='pharmacogene'`)
  emits one insight per gene with a determined, non-normal, non-`Indeterminate` phenotype
  that has a CPIC level A or B pair, and never advises changing a medicine. **VKORC1 and
  CYP4F2 give no insight**: the shipped `pgx_panel.json` has no CPIC phenotype map for
  either (they are single-variant genes whose CPIC guidance is written against the
  variant, and VKORC1/warfarin is a level A pair), so the phenotype is always null; both
  decks name that gap in a note and point at `pharmacogenomics(gene=...)`. `discover`
  never opens `clinvar.db` under any lens or parameter (D3), and has no
  `include_clinical` parameter. **No lens withholds a source's text for reading as advice
  about a medicine** (D48, owner): `discover` reports published source text as what it is,
  and the same sentence reads the same through `query_findings`, which never filtered it.
  What protects the person is the standing limit on what the assistant may *say* — never
  suggest starting, stopping or changing a medicine without a clinician or pharmacist —
  which is steering text and is pinned by tests in two places. The two
  `clinical_variants` opt-in gates and the `pharmacogenomics` CPIC framing are separate
  and unaffected.
  **The `serious` hold-back on `highlights` is also gone** (D49, owner): the
  default deck shows what its sources find, whatever each item's `sensitivity`, so no
  response carries a held-back count, a held-back note or a `discover(lens='risks')`
  pointer. `sensitivity` stays on every insight as a label. The `min_evidence` grade
  floor, the two clinical gates, `show_withheld_condition_names` and `min_stars` are
  untouched by this; so is every standing limit in the model-facing text, which is now
  the only thing shaping how a heavy finding is told. Only lens `actionable` carries a
  page-level `next` entry; `highlights` and the five single lenses leave it empty (D40).

- **genome_summary** — returns **`GenomeSummaryOut`** (no parameters): stored-row counts and
  kinds (`total` is rows, not carried variants; SNV/indel, het/hom, `hom_ref_rows`, Ti/Tv,
  rows not matched to dbSNP), an *inferred* **`sex_check`** beside the recorded sex (bands
  `X_RATIO_MALE_MAX`/`X_RATIO_FEMALE_MIN`/`Y_CALLS_MALE_MIN`, a heuristic never used
  elsewhere), call-quality means, a `coverage` section, annotation counts (SNPedia,
  polygenic scores, articles, ancestry), degradation `notes` and `next` (in order, capped
  at three: `discover()` when ANY source of the default deck works — SNPedia, the traits
  panel, at least one evaluated polygenic score, or a loadable CPIC bundle
  ([[claim-evidence]] D10: the default lens is a blend, so gating it on SNPedia alone
  would hide a working deck), `discover(lens='fun')` when the traits panel
  loads, `discover(lens='good_news')` with SNPedia data, then
  `discover(lens='polygenic_extremes')` when scores were evaluated). The variant
  statistics are precomputed per genome by `build_genome_summary.py` (run by `webapp.py`
  after the PRS precompute; stored as `meta.genome_summary_stats`, stamped with
  `STATS_VERSION` and the row count) and fall back to the same live scan with a note;
  refresh the summary after rebuilding frequencies. A **`frequency`** section counts the
  rows by 1000 Genomes allele-frequency band (common / low-frequency / rare / very rare /
  not seen / no reference), SNV and indel apart, overall and for the inferred
  superpopulation (`variant_freq`, built by `build_allele_freq.py` before this step;
  `null` plus a note when not built; stored stats are stale when `variant_freq` was
  rebuilt since).
- **pharmacogenomics** — `pharmacogenomics(gene=None)` (module `mcp_server/pgx.py`)
  returns **`PgxOut`** (`genes`, `not_callable`, `bundle`, `genome`,
  `notes`, `next`; no `disclaimer` since `specs/original-feel` O10, and each drug pair
  carries CPIC's `recommendation` and `implication` text beside `classification`
  since O12; capped on `genes`, the truncation note names the omitted genes and
  the `pharmacogenomics(gene=...)` calls that fetch them). Diplotype genes CYP2C19,
  CYP2C9, TPMT, NUDT15, SLCO1B1, CYP3A5, UGT1A1 return every diplotype consistent with
  the unphased calls, scored by PharmCAT's own rule (dense reference row, CYP2C19 `*1`
  densely scored as `fixCyp2c19` makes it, wobble cells not counted against the GRCh38
  reference base, best arrangement per site) and ordered by it. The `phenotype` is the one
  all candidates share, or else the phenotype of the single top-scoring candidate, flagged
  `conventional_call` - the call a standard pharmacogenomic tool reports from unphased data
  - at `moderate` confidence, keeping `phenotype_range`, `phenotype_candidates`, the
  alternatives with their CPIC `frequency_note`, and an `ambiguity` note; `phenotype` is
  null when the top score is tied (drugs then listed per candidate phenotype) or when a
  normal result would rest on a defining site that could not be read;
  DPYD returns an activity score from the two lowest-activity variants (no diplotype);
  SLCO1B1 falls back to rs4149056 when no star call survives; VKORC1, ABCG2, CYP4F2 are
  single-site reports. CYP2D6, G6PD, HLA-A/B and other copy-number/HLA genes are listed
  under `not_callable`. A site with no row is assumed reference only on a WGS-like
  genome (labelled, counted per gene) or where the `callable_regions` track says so; a
  gene with an unread defining site is never called normal. The bundle
  (`mcp_server/pgx_panel.json`, built by `build_pgx_data.py` from the CPIC API and
  PharmCAT's positions VCF, lifted to GRCh37 and reference-checked; see
  `mcp_server/PGX_DATA.md`) stores the GRCh37 base per site, so the inverted sites
  (CYP3A5 rs776746, CYP2C19 rs3758581, DPYD rs1801265) need no special case. Drugs
  carry CPIC level (A, A/B, B), guideline URL and CPIC's one-word classification, which a
  fixed note explains as CPIC's strength of recommendation for that phenotype (often to use
  the standard dose) rather than a direction to change anything;
  guideline prose stays deferred (§17.A `lookup_pharmgkb`). Every response carries the
  disclaimer: research-grade sequencing, not a clinical pharmacogenomic test; never
  start, stop or change a medicine on this basis without a clinician or pharmacist; a
  normal result does not rule out variants the panel does not cover.
- **Result hooks on the other tools** — `next` (at most three follow-up call strings,
  built in the tool's blocking worker; a failing prerequisite check omits the string and
  logs a warning on `genoscope.tools`, never failing the tool), `rarity_phrase` on
  population-annotated SNPedia findings, `evidence_label` beside `evidence_tier`, and
  `Finding.content` for SNPedia/genoset findings as plain text (`_wikitext_to_text`: an
  allow-list keeps data-bearing templates as compact lines; unknown templates are dropped).
- **clinical_variants** — returns **`ClinicalVariantsOut`** (`specs/clinical-variants/`;
  `mcp_server/clinical.py`). Joins the genome to `data/clinvar.db` (built by
  `build_clinvar.py` from the ClinVar GRCh37 VCF and the GenCC export; `$CLINVAR_DB`)
  exactly on chrom, position, ref and alt, never by rsID; 0-star records are never read.
  Each finding carries gene(s), condition(s), significance, stars and review status,
  zygosity as called (hemizygous on non-PAR chrX in a genome inferred male), the `discover`
  call-quality object, inheritance (GenCC, with the ACMG inheritance taking precedence for
  ACMG genes), one `interpretation` token from a closed vocabulary with fixed text
  ("carrier" only for a recessive-only gene), ACMG SF v3.3 status from the bundled
  `mcp_server/acmg_sf.json`, caveats and `next`. Each finding also carries a claim-level
  **`grade`** and **`basis`** ([[claim-evidence]] D4) taken from ClinVar's own review
  status — A for 3-4 stars, B for 2, C for 1, capped at B when the record is
  `low_penetrance` — independent of `discover`'s publication-type proxy grades, and
  quoting the finding's own `review_status` so the two cannot drift apart. `min_stars`
  (default 1 since 2026-12-13, was 2) holds findings back and counts them with the call
  that shows them; at the default nothing is held back by stars.
  `include_sensitive` (**default true since [[clinical-variants]] D29**) does the same for
  BRCA1/2 and the adult-onset neurodegeneration genes when a caller passes `false`; an
  ordinary call returns them. With the gate closed, no sensitive gene is
  ever named, and a direct `gene=` query for one returns a fixed note and no count. A
  condition name that names such a gene is withheld on a shown finding and has its own
  narrow opt-in, `show_withheld_condition_names` (default false), which unredacts that
  name and reveals no gated finding (D28). Every
  response states the ClinVar release, a research-grade statement and a fixed list of what
  the tool cannot see. A missing catalog is a structured `not_found` with the build
  command.

### Lineage (deep ancestry)

- **lineage** — `lineage(population: str | None = None) -> LineageOut | ErrorOut`
  (`mcp_server/lineage.py`, registered by one import in `server.py`). Four independent
  sections, each with `available` and, when false, a plain `reason`; one section failing
  (missing data file, unusable genome data, or an exception) never fails the tool, and an
  exception adds a "<section> section failed: <Class>" line to `notes`:
  `maternal` (mtDNA haplogroup scored against PhyloTree Build 17 on the rCRS with
  HaploGrep's weighted Kulczynski; score, confidence, runner-up, supporting / missing /
  private mutations, heterozygous calls listed and excluded), `paternal` (Y haplogroup on
  the YFull tree, worded "<branch> or one of its sub-branches", with path, conflicting
  markers, confidence; gated on chrY call count and in-mask calls, never wording anything
  about the person's sex; reference calls assumed only with a coverage track or on
  whole-genome-like data, and said so in a caveat), `archaic` (zero, one or two copies of
  each verified archaic-allele item, with frequency in `population`; no aggregate or
  percentage), `finer_ancestry` (the closest of 13 merged 1000 Genomes reference groups:
  `status` is `placed`, `between_or_outside_reference` or `not_placed`; the group is
  withheld whenever the between/outside mixture check fires, except for the Americas group,
  which is reported with the flag; no group at all when the top group posterior is below
  the abstention threshold; every answer carries the mandatory sentences - a similarity
  statement and not a nationality, the regions the reference does not cover, the measured
  accuracy of the rule that ships, and what the between/outside check does and does not
  catch - plus one accuracy line per group; unavailable with a plain reason until the panel
  db is seeded, but never withheld over an accuracy figure: a weak group is reported with its
  own measured accuracy (finer-ancestry D37)). `population` (AFR, AMR,
  EAS, EUR, SAS; case-insensitive) wins over the `infer_ancestry` superpopulation; an
  invalid code is a `GenoscopeError`; no genome is the standard `ErrorOut`. Data files:
  `mcp_server/lineage_mt.json` and `mcp_server/lineage_y.json`, generated by
  `build_lineage_data.py` from pinned public sources (hashes, licences and counts in
  `mcp_server/LINEAGE_DATA.md`), `mcp_server/archaic_panel.json` (curated, verified
  content), and the optional `data/finer_ancestry.db` (`$FINER_ANCESTRY_DB`, the 1000
  Genomes phase 3 reference panel built off-line by `build_finer_ancestry.py` with the
  held-out study `finer_ancestry_study.py`; sources, licence and build in
  `mcp_server/FINER_ANCESTRY_DATA.md`), read by `mcp_server/finer_ancestry.py`, which owns
  the rule, every figure and every sentence of that section. The response is bounded by per-list caps (50), load-time maxima and a last
  guard that drops archaic items with a note. `next`: `infer_ancestry()` when the
  population was not given and frequencies exist, `genome_summary()` when no Y was
  detected, `discover(lens='fun')` when the traits panel loads. Full contract:
  `specs/lineage/spec.md`.

## 9. Resources (in scope)

`genome://variants/{rsid}`, `genome://findings/{rsid}`,
`genome://region/{chrom}/{start}/{end}`, `genome://literature/{pmid}`, and the fixed
`genome://prs/topics` (the PGS trait-category vocabulary the `polygenic_scores` topic
filter is validated against — [[prs-scoring]]) — all local.
FastMCP resource functions return content (str/bytes); `region` runs **off the event
loop** (§12). A second **build-aware** template
`genome://region/{build}/{chrom}/{start}/{end}` lifts a GRCh38 window (both
endpoints) to GRCh37 before the lookup (§8); the 3-segment form defaults to GRCh37,
so neither breaks the other (distinct segment counts). `genome://literature/{pmid}`
is the addressable GET-by-PMID counterpart to the `search_literature` keyword tool
(§8). The resource calls the guarded tool, which delegates exact lookups to
`literature._fetch_article`. (Per MCP, resource reads are host/app-controlled; the `pmid=` tool
branch covers model-driven fetch where a client only exposes tools.)
`genome://report/{rsid}` is **out of scope** — no allele-match `*.md` reports in
our data (§17). (If reports are added later, validate `rsid` against `^rs\d+$`
before building `REPORTS_DIR / f"{rsid}.md"` to close path traversal, and return
`NotFound` for a missing file.)

## 10. Prompts & server instructions

The design doc's prompts (`cardiovascular_risk_report`, `drug_interaction_check`,
`pathway_deep_dive`) orchestrate external/findings tools → **out of scope** for v1
(§17). Local-only prompts ship instead (`prompts.py`), as user-triggered menu entries —
**13**, one per supported use, each naming the tools it runs as real calls:
`genome_overview` (`genome_summary`, then `discover()` / `lens='fun'` /
`lens='good_news'`), `surprise_me` (`lens='surprising'`), `fun_traits` (the fun lens as a
guessing game: `self_check` first, then the reveal, with the predicted-blood-group
sentence read out as returned), `good_news`, `where_i_stand`
(`polygenic_extremes` read against `base_rate`), `ancestry_story` (`infer_ancestry`,
then rarity by ancestry), `deep_ancestry` (`infer_ancestry` then `lineage`: each
section's `available`/`reason`, haplogroups as one line of descent, archaic alleles
never summed, `finer_ancestry.statements` read as given), `clinical_check` (one ask, per
D8 and [[clinical-variants]] D29: ask — carrying what a finding can and cannot mean, that
a finding may name a condition that cannot be prevented or treated, and the
genetic-counsellor pointer — then `clinical_variants()`, then `held_back`;
`include_sensitive=False` only if the person asks for those genes to be left out),
`pharmacy_prep` (`pharmacogenomics`, the assumed and unread
sites, `not_callable`, `classification` as a strength of recommendation and never an
instruction), `trait_to_evidence` (one trait from `discover(lens='fun')` down through
`query_variant`, `query_findings` and `search_literature`), `deep_dive(topic)` (keyword
findings with the clinical-term retry, `list_vocabulary` for the topic words, polygenic
scores, literature), `variant_briefing(rsid)`, and `GoodBasePrompt` (the analyst
persona; web search only when the client has it, sources only when consulted, optional
`[ask: ...]` follow-ups). Between them the prompt set calls all 11 tools, which
`tests/test_steering_text.py` asserts. The tour prompts carry the same storytelling
pattern and evidence wording as the instructions, because some clients drop the
instructions; `GoodBasePrompt` additionally carries the standing limits in full (D6),
because the web chat frontend reaches the model through it and never sees
`instructions`.

**Server `instructions` (implemented).** The FastMCP instance (`app.py`) sets an
`instructions` string with a 5,000-character test
ceiling (raised from 3,000 by `specs/original-feel` O8 and O11). The host receives it at
`initialize` and may inject it into the model's system prompt. It names no subject.
Read the optional name, sex and age from `genome_summary().subject`.
The instructions explain **the order of work** (`genome_summary`, then `discover()`, then the specific tool, following each
result's `next` calls and `notes`), with the seven lenses and all 11 tool names; the
**cost** of each tool, so the order is justified rather than asserted; **when to call
`clinical_variants`** (whenever a question bears on disease risk; the ask-first gate was
withdrawn by `specs/original-feel` O7, 2026-12-14); **paging and the cap**, stated once
here with per-tool pointers in the docstrings (D2); the A-D ladder and the three `basis`
prefixes; the **answer shape** of the original Genome Explorer (`specs/original-feel`
O2-O6: every answer a report with a table per section, concrete advice, web research
with Sources, a "What else this means for you" section, exactly three follow-up
questions; three to five findings only for an open-ended tour); and the **standing
limits** as a closing block, quoted
from the constants that own them (D4) — see the limits table in §8. The correctness
rules inside those: cite the `pmids` results carry and say so when the mirror (a subset
of PubMed) has nothing; **distinguish no_coverage from homozygous_reference** (§7.2)
and treat an assumed reference genotype as likely, not measured; **do not multiply
clumped odds ratios** (§7.2); read a polygenic percentile as a rank against a reference
panel, against `base_rate`; retry lay keywords with the clinical term; prefer
`genome://prs/topics` for PRS topics, with `list_vocabulary` as the fallback for clients
that cannot read resources.
`tests/test_steering_text.py` pins the budgets, the exact tool set, every parameter and
its default, the tool and lens references, the limits in both full statements and their
sources, the prompt-to-tool coverage, the clinical ask ordering and the no-dosing rule.
This is **advisory, not enforceable** — MCP is cooperative, the host
decides whether to honour it. Inline `pmids` (§8) make the citation ask cheap; a hard
"always cite" guarantee belongs in the **client/host system prompt** or a
deterministic post-check in the consuming app, outside this server.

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
| `ReconnectRequired` | `reconnect_required` |
| `ExternalAPIError` | `external_api_error` |
| `InsufficientEvidence` | `insufficient_evidence` |

Payload: `{ "error": true, "error_type", "message", "entity"?, "suggestion"? }`.
Tools wrap their body and `return error_payload(exc)`.

## 14. Configuration

Env vars (with dev-friendly handling when unset/absent — D4), defaulting to the
§7.1 subdirs relative to `SCRIPT_DIR`:

| var | default |
|---|---|
| `GENOME_DB` | the registry-selected `uploads/<job_id>/result.sqlite` |
| `SNPEDIA_DB` | `data/snpedia.db` |
| `PUBMED_DB` | shared `data/pubmed.sqlite` if present, otherwise the selected job’s `pubmed.sqlite` |
| `PRS_PERF_DB` | `data/prs_performance.db` (optional; absent -> `validation` null) |
| `FINER_ANCESTRY_DB` | `data/finer_ancestry.db` (optional; absent -> `lineage().finer_ancestry` is `available: false` with its reason — §8) |
| `FULLTEXT_MANIFEST` | the genome run's sibling `fulltext/manifest.sqlite` (search_literature full-text restriction — §8) |
| `LIFTOVER_CHAIN` | `ref/hg38ToHg19.over.chain.gz` (only read for a `build="GRCh38"` query — §8) |
| `CACHE_DIR` | under the user's home, **not** `/tmp` (§16) |
| `NCBI_API_KEY` / `NCBI_EMAIL` | from `.env` (shared with the webapp) |

### Continuing a list

`query_findings`, `discover`, `polygenic_scores`, `clinical_variants`,
`search_literature` and `list_vocabulary` accept an optional string
`continuation`. Start at offset 0 without it. Replay each next call in
`more_results` exactly. The clinical and vocabulary paging hooks in `next`
give the same call. If the response was capped, `truncation` gives the same
resume arguments. The offset advances by the number of items actually sent.

A positive offset on a genome-dependent query requires the opaque value
issued for that activation, tool, query (including page size) and offset.
An absent, altered or stale value yields `invalid_continuation` with
`entity="continuation"` before fetching results. Discard previous pages and
restart the query from the first page. A rollback is a new activation.
A global catalog accepts bare offsets and rejects genome continuations.
The session checks below run first, so a stale session still needs a reconnect.

### Session lifetime and switching genomes

HTTP and stdio bind the selected generation when the server receives
`initialize`, including when the volume is empty. Each genome-dependent tool
and resource checks that generation before reading. A request already in
progress may finish with its pinned inputs, including nested tools, worker
threads and literature files. If an input disappears, the request fails.
A busy database can be retried on the same session.

After a switch, including the first upload or rollback, clients receive a
structured error with `error_type="reconnect_required"` and `entity="genome"`.
Start a fresh HTTP session without the previous session header, or restart the
stdio connection. Initialize again, read the new summary and repeat the query
from its first page. Discard earlier results before explaining the new genome.
Closing a transport or restarting the server discards its session binding.

PRS topics are global. MeSH and exact PMID reads use only their corpus. A
keyword search also uses its full-text manifest. A shared corpus with a
job-local manifest therefore needs the original generation for keyword
searches. Explicit `PUBMED_DB` and `FULLTEXT_MANIFEST` overrides are resolved
independently at initialization. A path inside another upload is rejected.
A query using only shared catalogs can run without an active genome and after
a switch. A changed or removed file cannot silently redirect an existing
session to a different source.

An explicit path inside an upload still requires that upload's completion
record. A metadata file without proof is unavailable. A failed full-text
archive also withholds the job's manifest. In-flight literature reads
recheck identity and eligibility before returning. Reprocess when a copy
has invalidated an upload's proof.

## 15. Webapp mount integration

`webapp.py` imports the FastMCP instance and mounts its Streamable-HTTP app:

```python
# from mcp_server.server import mcp
# app.mount("/mcp", mcp.streamable_http_app())
```

FastMCP's HTTP app carries its **own lifespan** (session manager). When mounting
into FastAPI, that lifespan must be chained into the parent app's lifespan or the
session manager won't start. **Approach (accepted):** compose FastMCP's lifespan
into the webapp's existing lifespan handler, for example through
an `asynccontextmanager` that enters `mcp.session_manager`'s context around the
current startup/shutdown body — so both run under the one uvicorn process. Still
validated first with a one-tool vertical slice (increment 3, §19).

## 16. Security & privacy

- Tool and resource queries read local data. Upload enrichment is
  local by default. Separate [upload permissions](userbackend.spec.md#41-literature-pipeline)
  control remote rsID lookup, article metadata and full-text requests.
  Operators must also consider keep-awake health checks, standalone
  catalog downloads and any remote client used to access MCP.
- Newly issued access tokens default to one hour. Existing signed tokens
  retain their previous expiry unless invalidated by key rotation.
  [Client upgrade guidance](../DEPLOY.md#upgrading-clients-and-retiring-credentials)
  covers refresh and reauthentication.
- The [usage log](implemented/usage-logging.spec.md) appends metadata to
  `data/usage.jsonl` by default. Set `GENOSCOPE_USAGE_LOG=off` to disable it.
  `GENOSCOPE_USAGE_LOG_ARGS=1` opts into recording sensitive argument values.
  Both modes exclude continuations and response contents.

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
| `polygenic_risk` | derive a PRS from raw associations at query time | GWAS Catalog |
| `gene_interactions` | gene–gene functional network | STRING + Reactome |

Each also needs the endpoint **spikes** (§18.4) before implementation; several of
the design doc's endpoint shapes look wrong (ClinVar rsID `[variant_id]` field;
gnomAD `variant(rsid:…)` arg + dataset enum; GWAS `findByEfoTrait` needing an EFO
**ID**; Reactome `/data/` path + participant→gene). Note `pubmed_search` here is
the *live PubMed* search; the **local** `search_literature` over our downloaded
`data/pubmed.sqlite` is **in scope** (§8 #4) and covers offline literature needs.
Likewise `polygenic_risk` here is the *external, query-time GWAS-Catalog derivation*;
the **local** `polygenic_scores` over prebuilt PGS Catalog weights (`data/prs.db`) is
now **in scope** (§8 #4, [[prs-scoring]]) and covers offline PRS needs.

### B. Features lacking local data

- **SNPedia allele-match reports** (`genome://report/{rsid}`) — no `*.md` reports
  in our data → `not_found`.
- ~~**PRS percentile**~~ — **now in scope** ([[prs-scoring]]): `build_prs_distributions.py`
  builds `prs_distributions` offline from a public 1000G panel, so `polygenic_scores`
  returns a percentile (still `null` for a score with no built distribution).
- **ClinVar submitter-level detail / ClinGen actionability** — external + data we
  don't mirror.
- **Pathway / interaction cross-referencing of user findings** — the findings side
  is now local (§7.2), but the pathway/network side is external (A).

### C. Always out (design doc)

Writes; auth / multi-user; VCF ingestion or re-analysis; clinical decision support
(informational only — not a medical device); **query-time / per-user** PRS distribution
generation (the offline `build_prs_distributions.py` panel build is a static artifact and
is **in scope** — [[prs-scoring]] narrows this exclusion to query-time generation).

## 18. Open decisions / pre-implementation spikes

1. ~~Directory name~~ — **resolved: `mcp_server/`** (§5).
2. ~~`outputSchema`/structured output~~ — **implemented** (Pydantic models +
   `result` envelope) (§6).
3. ~~SNPedia `findings` gap~~ — **resolved: live match + one-time attribute
   extract** (§7.2).
4. ~~FastMCP-in-FastAPI lifespan~~ — **resolved: compose into the webapp's
   lifespan** (§15); validated in increment 3.
5. **External-API endpoint shapes** — deferred with the external tools (§17.A);
   spike each before implementing.
6. ~~Run the §7.4 data migration~~ — **done** (§7.4).

All build-gating decisions are resolved. **v1 is implemented** (`mcp_server/`,
`build_snpedia_db.py`, mounted in `webapp.py`).

## 19. Build increments — status

1. **Foundation** ✅ — `app` (FastMCP instance, isolated in its own module to
   avoid an import cycle), `config` (lazy per-call path resolution), `errors`,
   `schemas` (Pydantic), `server`. `cache`/`http` (throttle) are **deferred with
   the §17 external tools** — v1 has none, so they were not built (no speculative
   code).
2. **SNPedia data build** ✅ — `build_snpedia_db.py` loads `data/snpedia.db` and
   parses `genotype_attrs` (100,207, incl. orientation) from `raw_json`.
   `build_gene_lookup.py` then builds, in one dbSNP scan, `gene_lookup` (70,317
   rsID→gene) and `snpedia_loci` (72,160 rsID→GRCh37 locus rows) — the latter
   keying the position join that fixes the co-located-rsID drop (§7.2).
3. **Local tools + resources + mount** ✅ — `query_variant`, `query_findings`
   (strand-aware live match; also the by-id SNPedia page retrieval after
   `search_snpedia` was removed — see §1, §8), `search_literature`; resources
   `variants`/`findings`/`region`/`literature`; prompts `genome_overview`/`variant_briefing`;
   mounted at `/mcp` with the session-manager lifespan composed into the webapp's.
   Verified end-to-end via the MCP client against real data.
4. **Tests** ✅ — `tests/test_tools.py`: 45 hermetic `unittest` tests over fixture
   DBs (structured errors, gene/magnitude filters, opposite-strand match, lazy
   resolution, the `snpedia_loci` position join — co-located-rsID recovery for
   both `query_variant` and `query_findings`, ACTN3-style, incl. allele-aware
   decoy exclusion and the multiallelic multi-match case — plus the increment-5
   improvements below). Run:
   `python -m unittest tests.test_tools` (or `pytest`).
5. **Post-v1 data/tool improvements** ✅ — three fixes from a genome-analysis
   session (the others — genotype-confidence, literature fallback, PRS, PGx,
   ancestry — remain unimplemented):
   - **Coverage track** — `callable_regions` disambiguates `query_variant`'s
     `not_found` into homozygous_reference / no_coverage (§7.2).
   - **Build-aware lookups** — `query_variant` / `genome://region` accept GRCh38
     coordinates, lifted to GRCh37 (§8, §9).
   - **LD clumping** — `query_findings` annotates / collapses correlated findings so
     odds ratios aren't naively stacked (§7.2).
   Each ships query-side logic + a tested ingester (`build_callable_regions.py`,
   `build_ld_blocks.py`); populating the new tables needs upstream data (coverage
   track; LD-block map) the pipeline doesn't yet emit — absent it, behaviour is
   unchanged.
6. **Steering-text rewrite (v2)** ✅ — the tool surface had grown from 6 tools to 11
   and the model-facing text had not kept up, so some of it was false of the code
   (lens-keyed grade rules, `surprising` named as `discover`'s default, "the server
   does not compute haplogroups", a web-search clause asking for drug-dosing
   guidance). `app.INSTRUCTIONS`, all 13 prompts, all 11 tool and parameter
   docstrings, `skills/genoscope/{SKILL.md,recipes.md}` and this spec's §8/§10 were
   rewritten against the merged code, under `specs/steering-v2/` (brief, spec,
   decisions D1-D8). **Text only** (D1): no field, parameter, rename or behaviour
   changed. `tests/test_steering_text.py` grew to 37 tests, including the trip-wire
   for a tool added or renamed without its docstring, the D6 both-copies limits pin
   tied to each source constant, and the prompt-to-tool coverage check. The measured
   total of the 11 descriptions is **15,210** characters against the pre-stream
   14,200: documenting every parameter's default, range and failure cost more than
   the slack, so the ceiling is the measured figure rounded to 15,300 and the overrun
   is a named follow-up (`specs/steering-v2/spec.md`, "Follow-ups"). **Raised
   2026-12-14 by owner decision (`specs/original-feel` O11):** 18,000 in total, 2,000
   per description, 5,000 each for `instructions` and `GoodBasePrompt`.

Most of §17 (external tools, report resource) stays **out of v1**; the local PRS path
(`polygenic_scores` + percentile from a 1000G-built distribution) shipped post-v1
([[prs-scoring]]). Strand handling (StabilizedOrientation) and gene resolution (dbSNP
GENEINFO) are implemented (§7.2). Remaining non-blocking improvement: optional **full-text
retrieval** in `search_literature` (the OA XML under `uploads/<job>/fulltext/`).
