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
- Job state lives in an **in-memory registry** (`_jobs: dict`, guarded by
  `_jobs_lock`). The on-disk `uploads/<job_id>/` tree is the source of truth for
  completed results; the registry is rebuilt from disk on startup (§9).
- Paths are resolved relative to the script's own directory (`SCRIPT_DIR`), so
  the app finds `annotate_vcf.sh`, `ref/`, and the dbSNP cache regardless of the
  process working directory.

### Configuration constants

| Constant | Value | Meaning |
|---|---|---|
| `MAX_UPLOAD_BYTES` | 500 MB | Hard upload size cap |
| `CHUNK` | 1 MB | Upload streaming chunk size |
| `PIPELINE_TIMEOUT` | 2 h | Watchdog kill ceiling for the pipeline subprocess |
| `LOG_TAIL_LINES` | 50 | Lines returned in `/status` `log_tail` |
| `INSERT_BATCH` | 5000 | SQLite insert batch size |
| `WORK_PHASES` | normalize, annotate, build_db | Canonical phase keys/labels |

## 2. HTTP endpoints

| Method & path | Purpose | Success | Errors |
|---|---|---|---|
| `GET /` | Serve the single-page UI | 200 HTML | — |
| `GET /health` | dbSNP readiness for the default build | 200 `{ok, dbsnp_ready}` | — |
| `POST /upload` | Accept a VCF, start a job | 202 `{job_id}` | 400 empty/no file; 413 over cap |
| `GET /status/{job_id}` | Poll job progress | 200 status JSON (§7) | 404 unknown job |
| `GET /download/{job_id}/sqlite` | Download `result.sqlite` | 200 file | 404 if not done / missing |
| `GET /download/{job_id}/vcf` | Download annotated VCF | 200 file | 404 if not done / missing |
| `GET /current` | Newest job id, for reattach-on-load (§8.1) | 200 `{job_id}` | — |
| `POST /clean` | Delete all jobs (uploads + registry) (§8.1) | 200 `{ok, removed}` | 409 if a job is running |

`/health` reports readiness for the build the prepared reference targets
(`GRCh37` / `chr`); it does not detect readiness for other builds.

## 3. Upload handling (`POST /upload`)

1. Reject if no file / empty filename → `400`.
2. Generate a server-side `uuid4().hex` **job id** and create
   `uploads/<job_id>/`. The client filename is **never** used as a path
   component (no traversal); only its `.gz` suffix is inspected to choose the
   on-disk name `input.vcf.gz` vs `input.vcf`. The original name is retained only
   as metadata (`source_filename`).
3. Stream the body to disk in 1 MB chunks, counting bytes; abort with `413` and
   remove the job dir if it exceeds `MAX_UPLOAD_BYTES`. The whole file is never
   buffered in memory.
4. Reject a zero-byte upload → `400` (job dir removed).
5. Register the job as `state=queued` and submit `run_job` to the single-worker
   executor. Return `202 {job_id}` immediately — the response does not wait for
   annotation.

## 4. Job lifecycle (`run_job`, on the worker thread)

States: `queued` → `running` → (`done` | `error`). Phase progresses through
`preparing` → `normalize` → `annotate` → `build_db` → `done`. The worker body is
wrapped so any exception ends the job in `error` (never stuck `running`), logging
the reason to `run.log`.

1. Mark `running`, phase `preparing`, record `started`.
2. **Validate + detect:** read the VCF header via `bcftools view -h`
   (`bcftools` failure → `error: not a readable VCF`). Detect build and chr-style
   (§5).
3. **Preflight dbSNP** (§5): if the required cache is not present, end in `error`
   immediately with a clear message. This deliberately prevents a web request
   from triggering the pipeline's multi-hour ~25 GB dbSNP auto-download.
4. **Run the pipeline:** launch `bash annotate_vcf.sh <input>` via `Popen`
   (cwd = job dir; `REF` defaults to `ref/GRCh37_chr.fa.gz`). Stream its merged
   stdout/stderr line-by-line, tee'ing every line to `run.log` while scanning for
   markers:
   - `=== Stage 1` → enter phase `normalize`
   - `=== Stage 2` → enter phase `annotate`
   - `Variants after PASS+norm: N` → record `total_variants = N` (the regex also
     accepts the older `Variants in input: N`; this post-normalization count
     equals what the parse phase reads)
   A `threading.Timer(PIPELINE_TIMEOUT)` watchdog kills the subprocess if it
   overruns; a watchdog kill is surfaced as an explicit "exceeded the 2 h
   timeout" error.
5. **Exit-code handling:**
   - `0` → success.
   - `2` → soft success: the pipeline reported zero new rsIDs but still wrote the
     output; the result is built and a warning is appended to the final message.
   - watchdog-killed, or any other non-zero → `error`.
6. **Locate output:** the deterministic `input.rsid.vcf.gz` that `annotate_vcf.sh`
   writes (fallback: a single `*.rsid.vcf.gz` glob). Missing → `error`.
7. **Build database:** enter phase `build_db`, reset `parsed_variants=0`, and
   parse the annotated VCF into `result.sqlite` (§6), publishing the running
   parsed count via a progress callback.
8. **(No cleanup needed):** `annotate_vcf.sh` keeps its PASS+norm intermediate in
   its own tmpdir, so the job dir already holds only the input, the annotated
   `input.rsid.vcf.gz(+.tbi)`, `result.sqlite`, and `run.log`.
9. Finish: `done` with a summary message (incl. the exit-2 warning if any),
   recording `ended_at`.

## 5. Build / chr-style detection & dbSNP preflight

Mirrors `annotate_rsids.sh` so the app's gate matches the script's:

- **Build:** from the chr1 contig length in the header — `249250621` → `GRCh37`,
  `248956422` → `GRCh38`, otherwise `UNKNOWN_*`.
- **Chr-style:** the first standard contig id (`^(chr)?([0-9]+|X|Y|MT?)$`) →
  `chr` if it starts with `chr`, else `nochr`.
- **`dbsnp_ready(build, style)`:** true iff
  `SCRIPT_DIR/dbsnp_<build>_<style>.vcf.gz` exists **and** has a `.tbi` or `.csi`
  index. An `UNKNOWN` build is never ready. This is exactly the condition the
  bash script uses to decide whether it would otherwise download dbSNP.

> Note: this detection logic is duplicated between Python and the bash script and
> must be kept in sync if either changes.

## 6. VCF → SQLite parsing (`parse_to_sqlite`)

- Reads the header to determine which FORMAT tags are present and builds a
  `bcftools query` format string that always emits the core columns + `GT`, and
  conditionally `DP` / `GQ` only if those tags exist (absent → `NULL`).
- Spawns `bcftools query` and consumes stdout line-by-line, inserting in batches
  of `INSERT_BATCH`. **stderr is redirected to a temp file** (not a pipe), read
  only on non-zero exit, so a chatty VCF cannot fill a pipe buffer and deadlock
  the worker.
- Uses `PRAGMA journal_mode=MEMORY` + `synchronous=OFF` (the DB is a derived,
  regenerable artifact). A pre-existing `result.sqlite` is deleted first.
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
`pipeline_exit_code`, `total_variants`, `variants_with_rsid`, `annotation_rate`.

## 7. Status endpoint (`GET /status/{job_id}`)

Resolution:
- If the job id is neither in the registry nor on disk → `404`.
- If on disk but not in the registry (post-restart), it is treated as `done` when
  `result.sqlite` exists, else `error`.

Response JSON:

```json
{
  "job_id": "...",
  "state": "queued|running|done|error",
  "phase": "preparing|normalize|annotate|build_db|done",
  "message": "string",
  "phases": [
    {"key":"normalize","label":"Normalize","status":"done|active|pending|failed","elapsed": 1.7},
    {"key":"annotate","label":"Annotate rsIDs","status":"...","elapsed": 2.0},
    {"key":"build_db","label":"Build database","status":"...","elapsed": 4.8,
     "progress": {"parsed": 400000, "total": 400000, "eta": null}}
  ],
  "elapsed_total": 8.6,
  "log_tail": "last ~50 lines of run.log",
  "downloads": ["sqlite","vcf"]
}
```

Derivation (`_phase_view`, from a locked snapshot of the job dict):
- Per-phase **status**: `done` once a later phase has started (or job complete);
  `active` for the current phase of a running job; `failed` for the current phase
  of an errored job; else `pending`.
- Per-phase **elapsed**: from recorded phase-transition timestamps (phase end =
  next phase's start, or `ended_at`/now for the last one).
- `build_db.progress` is included when that phase is active/done: `parsed` from
  `parsed_variants`, `total` from `total_variants`; `eta` =
  `(total − parsed) / (parsed / phase_elapsed)` while active with `parsed > 0`,
  else `null`.
- `elapsed_total` = `ended_at`(or now) − `started`; `null` (and `phases: []`) for
  jobs with no timing (e.g. recovered from disk).
- **`downloads`** is populated **only when `state == "done"`** (`sqlite` if
  `result.sqlite` exists, `vcf` if the annotated VCF exists).

## 8. Download endpoints

`GET /download/{job_id}/{sqlite|vcf}` return the file as an attachment
(`<orig-stem>.sqlite` / `<orig-stem>.rsid.vcf.gz`). Both **gate on the job being
done** (`_is_done`, mirroring the `/status` rule, including the recovered-from-
disk case): a request before completion returns `404`. This prevents serving a
`result.sqlite` or annotated VCF that is still being written incrementally
mid-run.

## 8.1 Reattach (`GET /current`) and clear (`POST /clean`)

- **`GET /current`** returns `{"job_id": <newest job dir by mtime>}`, or
  `{"job_id": null}` when `uploads/` has none. The front-end calls it on load to
  reattach to the most recent job — running or finished — without having stored
  the id client-side. Only the newest job is returned; older jobs aren't
  enumerated.
- **`POST /clean`** deletes every `uploads/<job_id>/` dir and clears the in-memory
  registry, returning `{ok, removed}`. It is **refused with `409`** while any job
  is `queued`/`running`, so it can't delete files out from under the worker. This
  is the manual way to reclaim disk and get a clean slate.

## 9. Persistence & recovery

- The in-memory registry does not survive a restart, but a **lifespan startup
  hook** (`_recover_jobs_from_disk`) scans `uploads/`: a dir with `result.sqlite`
  is registered `done`, a dir with only `run.log` is registered `error`. Old
  download links therefore keep working after a restart.
- A job interrupted by a crash/restart mid-run is recovered as `error` (no
  result), not resumed.

## 10. On-disk layout

```
uploads/<job_id>/
├── input.vcf[.gz]            # the uploaded file (server-named)
├── run.log                   # combined pipeline + parse log
├── input.rsid.vcf.gz(+.tbi)  # annotated VCF (kept, downloadable)
└── result.sqlite             # parsed DB (kept, downloadable)
```

`annotate_vcf.sh` keeps its PASS+norm intermediate in its own tmpdir, so no
intermediate is ever left in the job dir to clean up.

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
