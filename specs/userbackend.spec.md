# Backend Specification — VCF Annotation Web App

Status: as-implemented. Describes the server-side behavior in `webapp.py` that
backs the user interface (see `userinterface.spec.md` for the front-end). The
annotation pipeline scripts themselves (`annotate_vcf.sh`, `annotate_rsids.sh`,
`prepare_reference.sh`) are treated as black boxes invoked by this app.

## 1. Runtime & process model

- A FastAPI app served by uvicorn, intended for **local, single-user** use. No
  authentication, no per-user separation.
- Annotation runs in the background on a **single worker thread**
  (`ThreadPoolExecutor(max_workers=1)`). At most one job runs at a time; further
  uploads queue. HTTP request handlers are served independently of that worker
  (the sync handlers `/status`, `/download`, `/health`, `/` run in Starlette's
  threadpool; `/upload` is `async`), so they never block on the running pipeline.
- `webapp.py` guards the **in-memory registry** with `_jobs_lock`. The
  submitted, running and terminal records are defined in `upload_jobs.py`.
  Status and download requests recover completed results on demand from
  `uploads/<job_id>/` after restart (§9).
- Paths are resolved relative to the script's own directory (`SCRIPT_DIR`), so
  the app finds `annotate_vcf.sh`, the `ref/` reference data (genome FASTA + dbSNP
  cache) and the `data/` rsID→PMID indexes regardless of the process working
  directory (layout in §10).

### Configuration constants

| Constant | Value | Meaning |
|---|---|---|
| `MAX_UPLOAD_BYTES` | 500 MB | Hard upload size cap |
| `CHUNK` | 1 MB | Upload streaming chunk size |
| `PIPELINE_TIMEOUT` | 2 h | Watchdog kill ceiling for the pipeline subprocess |
| `LIT_TIMEOUT` | 6 h | Backstop per literature step (`_run_step`, §4.1) |
| `LOG_TAIL_LINES` | 50 | Lines returned in `/status` `log_tail` |
| `INSERT_BATCH` | 5000 | SQLite insert batch size |
| `upload_jobs.Phase`, `upload_jobs.DISPLAY` | 11 worker phases, nine display rows | Worker keys (§4) and ordered UI labels (§7) |

## 2. HTTP endpoints

| Method & path | Purpose | Success | Errors |
|---|---|---|---|
| `GET /` | Serve the single-page UI | 200 HTML | — |
| `GET /health` | dbSNP readiness for the default build | 200 `{ok, dbsnp_ready}` | — |
| `POST /upload` | Accept a VCF, start a job | 202 `{job_id}` | 400 empty/no file; 413 over cap |
| `GET /status/{job_id}` | Poll job progress | 200 status JSON (§7) | 404 unknown job |
| `GET /download/{job_id}/{artifact}` | Download an artifact (§8) | 200 file | 404 unknown key / not done / missing |
| `GET /current` | Newest job id, for reattach-on-load (§8.1) | 200 `{job_id}` | — |
| `POST /clean` | Delete all jobs (uploads + registry) (§8.1) | 200 `{ok, removed}` | 409 if a job is running |

`/health` reports readiness for the build the prepared reference targets
(`GRCh37` / `chr`); it does not detect readiness for other builds.

## 3. Upload handling (`POST /upload`)

1. Reject if no file / empty filename → `400`.
2. Generate a server-side `uuid4().hex` **job id**. Create `uploads/<job_id>/`
   and reserve the job as `queued` under the registry lock. The client
   filename is retained only as metadata (`source_filename`). Gzip magic bytes
   determine whether the stored name is `input.vcf.gz` or `input.vcf`. An optional
   coverage file follows the same rule with `callable.bed.gz` or `callable.bed`.
3. Stream the body to disk in 1 MB chunks, counting bytes; abort with `413` and
   remove the job dir if it exceeds `MAX_UPLOAD_BYTES`. The whole file is never
   buffered in memory.
4. Reject a zero-byte upload → `400`. A failed or cancelled upload releases
   its reservation and removes the partial files.
5. Submit `run_job` to the single-worker
   executor. Return `202 {job_id}` immediately — the response does not wait for
   annotation.

## 4. Job lifecycle (`run_job`, on the worker thread)

A job moves from `queued` to `running` and ends in `done` or `error`.
After `preparing`, the worker can record 11 phase outcomes in this order.

`normalize` → `annotate` → `build_db` → `callable` → `catalogs` →
`prs_precompute` → `allele_freq` → `genome_summary` → `pmids` → `metadata` →
`fulltext`.

The coordinator marks the live phase `done` only after publication succeeds.
An uncaught phase error or failed publication ends the job in `error` and
leaves the live phase at the last step reached.

1. Mark `running`, phase `preparing`, record `started`.
2. **Validate + detect:** read the VCF header via `bcftools view -h`
   (`bcftools` failure → `error: not a readable VCF`). Detect build and chr-style
   (§5).
3. **Preflight dbSNP** (§5): if the required cache is not present, end in `error`
   immediately with a clear message. This deliberately prevents a web request
   from triggering the pipeline's multi-hour ~25 GB dbSNP auto-download.
4. **Run the pipeline.** Reject a VCF unless its header contains exactly one
   sample. Then launch `bash annotate_vcf.sh <input>` via `Popen`
   (cwd = job dir; `REF` defaults to `ref/GRCh37_chr.fa.gz`). Stream its merged
   stdout/stderr line-by-line, tee'ing every line to `run.log` while scanning for
   markers:
   - `=== Stage 1` → enter phase `normalize`
   - `=== Stage 2` → enter phase `annotate`
   - `Variants after PASS+norm: N` → record `total_variants = N`, the number
     of records the parse phase reads.
   The pipeline runs in its own process group. A
   `threading.Timer(PIPELINE_TIMEOUT)` watchdog stops the shell and all its
   workers if the pipeline overruns, including workers holding the log pipe
   open. The job reports an explicit timeout error.
5. **Exit-code handling:**
   - `0` → success.
   - `2` → soft success: the pipeline reported zero new rsIDs but still wrote the
     output; the result is built and a warning is appended to the final message.
   - watchdog-killed, or any other non-zero → `error`.
6. **Locate output.** Require the `input.rsid.vcf.gz` that `annotate_vcf.sh`
   writes. Any other filename leaves the job in `error`.
7. **Build database:** enter phase `build_db`, reset `parsed_variants=0`, and
   parse the annotated VCF into `result.sqlite` (§6), publishing the running
   parsed count via a progress callback.
8. **Coverage and enrichment.** Ingest the optional coverage BED or estimate
   coverage from the original VCF. Both paths use the original VCF to mask
   unreliable calls. A failed coverage step prevents publication. Only the
   estimator may skip when there is no usable depth or filtered call. Catalog
   preparation, score precomputation, allele frequencies and stored summary
   statistics are best-effort.
9. **Literature pipeline** (`_run_literature`, §4.1) — best-effort; runs the three
   scripts, recording each phase's outcome.
10. Atomically publish the database (§9), then record `done` with a summary
    and `ended_at`. Literature errors do not prevent publication.

### 4.1 Literature pipeline (best-effort, always-on)

After coverage and optional enrichment, the worker runs the three CLI scripts in order via
`_run_step` — `[sys.executable, SCRIPT_DIR/<script>, …]`, cwd = job dir, output
teed to `run.log`, **inheriting the environment** (so `NCBI_EMAIL`/`NCBI_API_KEY`
set for the server propagate). A generous `LIT_TIMEOUT` (6 h) backstops each step.

1. **pmids** — `rsid_to_pmid.py --from-sqlite result.sqlite -o pmids.tsv`. When the
   prebuilt local indexes exist the app passes `--local-db data/litvar_rsid2pmid.sqlite`
   (text-mined, build_litvar.py) and/or `--snpedia-db data/snpedia_rsid2pmid.sqlite`
   (curated, build_snpedia.py); `rsid_to_pmid.py` unions and **dedupes** them,
   tagging each PMID with the source(s) it came from (e.g. `litvar;snpedia`), so a
   PMID in both is downloaded once. With neither index it falls back to
   `--source dbsnp` (elink, rate-limited). In both modes pass `--loci-db`
   when the positions catalog (`$SNPEDIA_DB`, default `data/snpedia.db`) is
   available. This includes citations for matching alleles indexed under a
   different rsID.
2. **metadata** — `pmid_metadata.py pmids.tsv -o pubmed.sqlite`
3. **fulltext** — `pmc_fulltext.py pmids.tsv --outdir fulltext` (plus
   `--from-sqlite pubmed.sqlite` when metadata produced it); on success the
   `fulltext/` dir is tarred to `fulltext.tgz` for download. The default backend
   (`--source s3`) downloads open-access article XML directly from the PMC Open
   Access bucket on AWS (`s3://pmc-oa-opendata`, public HTTPS, no auth, no rate
   cap), up to `S3_WORKERS` (default **200**) concurrent fetches — it scales to
   whole-genome size (an actual run fetched ~104k OA articles, 0 errors, in tens
   of minutes). (`--source efetch` keeps the older NCBI `efetch db=pmc` path.)
   PMID→PMCID comes
   from `pubmed.sqlite` (authoritative — metadata already captured each article's
   PMC id; a row with none means it isn't in PMC), so the NCBI ID Converter is
   queried only for PMIDs metadata missed. Bucket membership is the open-access
   gate.

Each step's exit code maps to a phase outcome: `0` → `done`; `2` → `skipped`
(nothing to do — no rsIDs/PMIDs); anything else (or an exception/timeout) →
`failed`. If **pmids** isn't `done`, metadata + fulltext are marked `skipped` and
not run (no usable PMID list); metadata and fulltext are otherwise independent
(both read `pmids.tsv`). With zero annotated rsIDs, try position-based recovery
when the loci catalog exists. If no IDs are available, skip all three steps. The
whole pipeline is wrapped so nothing here can raise out and fail the job.
There is **no cap** (per configuration): rsID→PMID resolves locally (LitVar ∪
SNPedia, or dbSNP elink as fallback), full text is bulk from AWS S3, and
PMID→PMCID is reused from `pubmed.sqlite` — so the only remaining NCBI traffic is
metadata efetch in the metadata step (plus ID-Converter resolution for any PMIDs
metadata missed).

## 5. Build / chr-style detection & dbSNP preflight

Mirrors `annotate_rsids.sh` so the app's gate matches the script's:

- **Build:** from the chr1 contig length in the header — `249250621` → `GRCh37`,
  `248956422` → `GRCh38`, otherwise `UNKNOWN_*`.
- **Chr-style:** the first standard contig id (`^(chr)?([0-9]+|X|Y|MT?)$`) →
  `chr` if it starts with `chr`, else `nochr`.
- **`dbsnp_ready(build, style)`:** true iff
  `SCRIPT_DIR/ref/dbsnp_<build>_<style>.vcf.gz` exists **and** has a `.tbi` or
  `.csi` index. An `UNKNOWN` build is never ready. This matches the condition the
  bash script uses to decide whether it would otherwise download dbSNP.

> Note: this detection logic is duplicated between Python and the bash script and
> must be kept in sync if either changes.

## 6. VCF → SQLite parsing (`parse_to_sqlite`)

- Checks for exactly one sample even when called outside the web worker.
  Reads the header to determine which FORMAT tags are present and builds a
  `bcftools query` format string that always emits the core columns + `GT`, and
  conditionally `DP` / `GQ` only if those tags exist (absent → `NULL`).
- Spawns `bcftools query` and consumes stdout line-by-line, inserting in batches
  of `INSERT_BATCH`. **stderr is redirected to a temp file** (not a pipe), read
  only on non-zero exit, so a chatty VCF cannot fill a pipe buffer and deadlock
  the worker.
- Uses `PRAGMA journal_mode=MEMORY` + `synchronous=OFF` inside a temporary
  subdirectory. A successful parse atomically replaces the target after
  `bcftools query` exits successfully and the database is closed. An error
  leaves the previous file intact.
- Calls `progress_cb(parsed_count)` after each batch (and once at the end),
  which updates the job's `parsed_variants`.
- Returns `(total, with_rsid)`.

### SQLite schema

```sql
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);

CREATE TABLE variants (
    id     INTEGER PRIMARY KEY,
    chrom  TEXT    NOT NULL,
    pos    INTEGER NOT NULL,
    rsid   TEXT,            -- NULL when VCF ID == '.'
    ref    TEXT    NOT NULL,
    alt    TEXT    NOT NULL,
    qual   REAL,            -- NULL when '.'
    filter TEXT,
    gt     TEXT,
    dp     INTEGER,         -- NULL if FORMAT/DP absent
    gq     INTEGER,         -- NULL if FORMAT/GQ absent
    info   TEXT             -- entire INFO field, verbatim
);
CREATE INDEX idx_variants_pos  ON variants(chrom, pos);
CREATE INDEX idx_variants_rsid ON variants(rsid);
```

`meta` rows: `source_filename`, `build`, `chr_style`, `created_utc`,
`pipeline_exit_code`, `total_variants`, `variants_with_rsid`, `annotation_rate`,
`published_ns`.

## 7. Status endpoint (`GET /status/{job_id}`)

Resolution:
- If the job id is neither in the registry nor on disk → `404`.
- If on disk but absent from the registry, report `done` only for a published
  result (§9). Otherwise report `error`.

Response JSON:

```json
{
  "job_id": "...",
  "state": "queued|running|done|error",
  "phase": "preparing|normalize|annotate|build_db|callable|catalogs|prs_precompute|allele_freq|genome_summary|pmids|metadata|fulltext|done",
  "message": "string",
  "phases": [
    {"key":"normalize","label":"Normalize","status":"done|active|pending|failed|skipped","elapsed": 1.7},
    {"key":"annotate","label":"Annotate rsIDs","status":"...","elapsed": 2.0},
    {"key":"build_db","label":"Build database","status":"...","elapsed": 4.8,
     "progress": {"parsed": 400000, "total": 400000, "eta": null}},
    {"key":"callable","label":"Callable regions","status":"...","elapsed": 0.8},
    {"key":"catalogs","label":"Prepare catalogs","status":"...","elapsed": 0.3},
    {"key":"prs_precompute","label":"PRS precompute","status":"...","elapsed": 2.4},
    {"key":"pmids","label":"Find PubMed IDs","status":"...","elapsed": 3.2},
    {"key":"metadata","label":"PubMed metadata","status":"...","elapsed": 18.4},
    {"key":"fulltext","label":"Full text","status":"...","elapsed": 570.1}
  ],
  "elapsed_total": 8.6,
  "log_tail": "last ~50 lines of run.log",
  "downloads": ["sqlite","vcf","pmids","pubmed","fulltext"]
}
```

`upload_jobs.phase_view` derives nine display rows from a locked snapshot.
The live `phase` can include `allele_freq` and `genome_summary`, both omitted
from the rows. Queued and recovered jobs have an empty `phase` string and no
timing rows.

- Per-phase **status**: an **explicit recorded outcome** wins — `_finish_phase`
  stores `done`/`failed`/`skipped` per phase (with an end time), which is what
  lets the best-effort literature steps display accurately even though the job
  ends `done`. Phases without a recorded outcome fall back to positional
  inference: `done` once a later phase started (or job complete), `active` for the
  current phase of a running job, `failed` for the current phase of an errored
  job, else `pending`.
- Per-phase **elapsed**: from recorded start/end timestamps (for in-progress
  phases, `now − start`).
- `build_db.progress` is included when that phase is active/done: `parsed` from
  `parsed_variants`, `total` from `total_variants`; `eta` =
  `(total − parsed) / (parsed / phase_elapsed)` while active with `parsed > 0`,
  else `null`.
- `elapsed_total` = `ended_at`(or now) − `started`; `null` (and `phases: []`) for
  jobs with no timing (e.g. recovered from disk).
- **`downloads`** is populated **only when `state == "done"`** — the `_ARTIFACTS`
  keys (§8) whose file exists, in registry order.

## 8. Download endpoints

A single `GET /download/{job_id}/{artifact}` serves any registered artifact from
a small `_ARTIFACTS` registry (key → job-dir file + media type + name suffix):

| key | file | attachment name | media type |
|-----|------|-----------------|------------|
| `sqlite`   | `result.sqlite`      | `<stem>.sqlite`        | `application/x-sqlite3` |
| `vcf`      | `input.rsid.vcf.gz`  | `<stem>.rsid.vcf.gz`   | `application/gzip` |
| `pmids`    | `pmids.tsv`          | `<stem>.pmids.tsv`     | `text/tab-separated-values` |
| `pubmed`   | `pubmed.sqlite`      | `<stem>.pubmed.sqlite` | `application/x-sqlite3` |
| `fulltext` | `fulltext.tgz`       | `<stem>.fulltext.tgz`  | `application/gzip` |

The endpoint **gates on the job being done**
(`_is_done`, mirroring the `/status` rule incl. the recovered-from-disk case) and
returns `404` for an unknown key, a not-done job, or a missing file — so a file
that is still being written incrementally is never served. `/status` lists
exactly the keys whose file currently exists (in `_ARTIFACTS` order).

## 8.1 Reattach (`GET /current`) and clear (`POST /clean`)

- **`GET /current`** returns `{"job_id": <newest job id>}`, or
  `{"job_id": null}` when `uploads/` has none. The front-end calls it on load to
  reattach to the most recent job — running or finished — without having stored
  the id client-side. Choose the most recently published result, then compare
  its input time with those of pending jobs and jobs that have yet to
  produce a database. This keeps a newer queued
  upload on screen when the prior job finishes. When input timestamps are
  unavailable, use publication time for published jobs and the run log for others.
- **`POST /clean`** snapshots directories and registry entries under the upload
  lock. It returns `409` while a job is queued, streaming or running. Otherwise
  it removes the snapshot and returns `{ok, removed}`. Jobs arriving during
  deletion keep their files and registry entries. A filesystem error returns
  `503` so the caller can retry.

## 9. Persistence & recovery

- While the worker is preparing a result, `meta.published_ns` (the `meta` row
  with key `published_ns`) contains `pending`. At publication a single SQLite
  transaction replaces it with the UTC Unix timestamp in nanoseconds.
- MCP automatically selects the latest published genome. Background work can
  update the database or directory mtime without changing this order. An
  explicit `GENOME_DB` path continues to override automatic selection. Each
  tool call keeps its selection from the first lookup until the call ends,
  including reads of that upload's literature and full-text manifest. A new
  publication becomes eligible on the next call.
- Status and downloads recover on demand after a restart. They require a
  positive `published_ns` timestamp and the current genome schema to treat a
  result as complete. Pending jobs recover as `error`. A database with a
  missing or invalid marker is unavailable and excluded from `/current`.
  If the latest published genome has an incompatible schema, `/current`
  retains its job id so the interface can show the error and request a
  fresh upload. It must never switch to a different genome on a schema error.
- During a transient lock that prevents checking publication order, automatic
  selection is unavailable. Web requests that need the locked status receive
  HTTP 503. Recheck on the next request.

## 10. On-disk layout

```
uploads/<job_id>/
├── input.vcf[.gz]            # the uploaded file (server-named)
├── run.log                   # combined pipeline + parse + literature log
├── input.rsid.vcf.gz(+.tbi)  # annotated VCF (downloadable: vcf)
├── result.sqlite             # parsed variants DB (downloadable: sqlite)
├── pmids.tsv                 # rsid_to_pmid output (downloadable: pmids)
├── pubmed.sqlite             # pmid_metadata output (downloadable: pubmed)
├── fulltext/                 # pmc_fulltext: PMC<id>.xml + manifest.sqlite
└── fulltext.tgz              # tarball of fulltext/ (downloadable: fulltext)
```

The literature files are present only when those steps ran and produced output.
`annotate_vcf.sh` keeps its PASS+norm intermediate in its own tmpdir, so no
intermediate is ever left in the job dir to clean up.

Repo-level data the app reads at fixed paths (both gitignored, regenerable):

```
ref/    GRCh37_chr.fa.gz(+.fai/.gzi)        # reference genome (prepare_reference.sh)
        dbsnp_GRCh37_chr.vcf.gz(+.tbi)      # dbSNP cache (setup.sh)
data/   litvar_rsid2pmid.sqlite             # text-mined rsID→PMID index (build_litvar.py)
        snpedia_rsid2pmid.sqlite            # curated rsID→PMID index (build_snpedia.py)
        snpedia_mirror.sql.gz               # SNPedia source dump (build_snpedia.py input)
```


## 11. Safety properties

- **No partial outputs exposed:** downloads are gated on `done` at both the
  `/status` listing and the `/download` endpoints.
- **No path traversal:** job directories are server-generated UUIDs; the client
  filename never touches the filesystem path.
- **Bounded uploads:** 500 MB cap, streamed (not buffered).
- **No dbSNP auto-download from a request:** the preflight fails fast instead.
- **One job at a time:** the single-worker pool serializes annotation (the
  pipeline already uses all cores) and bounds resource use.
- **Fail loud:** every failure path sets `error` with a message and writes to
  `run.log`; the worker never leaves a job in `running`.

## 12. Known limitations / non-goals

- **No automatic retention:** jobs are never auto-evicted; they accumulate until
  cleared with `POST /clean` (the UI's "Clear jobs & start new" button), which
  removes *all* of them at once.
- **Single default build for `/health`** (GRCh37/chr); other builds are detected
  per-job but not surfaced by the banner endpoint.
- **Detection duplicated** between Python and the bash scripts (must be kept in
  sync).
- No queue visibility, cancellation, or job-history API; `/current` surfaces only
  the single newest job (which the UI reattaches to), not a list.
- No streaming transport (progress is delivered via client polling of `/status`).
- **Literature pipeline is always-on and uncapped** (by config). rsID→PMID is a
  local join (LitVar ∪ SNPedia; dbSNP elink only if no index is built) and full
  text is bulk from AWS S3, so the heavy steps no longer hit NCBI per-record — but
  a large VCF can still make a job run long (metadata efetch + PMID→PMCID
  resolution scale with PMID count) and tie up the single worker. For NCBI
  etiquette/speed on those remaining calls, set `NCBI_EMAIL` and `NCBI_API_KEY` in
  the **server's** environment — the literature subprocesses inherit them; without
  a key they're limited to ~3 req/s. (The S3 full-text fetch needs no key.)
