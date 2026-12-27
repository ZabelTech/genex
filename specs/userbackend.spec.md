# Backend Specification — VCF Annotation Web App

[The upload page](userinterface.spec.md) calls the FastAPI application in
[webapp.py](../webapp.py). The
[architecture diagram](../docs/architecture.md) follows uploads through
selection, session reads and export. See the
[operator guide](../DEPLOY.md#deploying-the-current-upload-format) for
upgrading old uploads, verifying backups and rolling back.

## 1. Runtime & process model

- Uvicorn serves a single operator and a shared set of jobs. Enable the
  browser session and MCP authorization gates before exposing the service.
  The service has no per-user genome separation. Local tests explicitly
  disable authentication or supply isolated keys.
- Annotation runs in the background on a **single worker thread**
  (`ThreadPoolExecutor(max_workers=1)`). One reservation covers intake,
  submission and execution. Another upload gets 409 before a body read. HTTP request handlers are served independently of that worker
  (the sync handlers `/status`, `/download`, `/health`, `/` run in Starlette's
  threadpool; `/upload` is `async`), so they never block on the running pipeline.
  `/upload` stores and syncs its files in a worker thread, so a slow volume does not
  hold up the other requests.
- `webapp.py` guards the **in-memory registry** with `_jobs_lock`. The
  submitted, running and terminal records are defined in `upload_jobs.py`.
  Status and download requests recover completed results on demand from
  `uploads/<job_id>/` after restart (§9).
- Paths are resolved relative to the script's own directory (`SCRIPT_DIR`), so
  the app finds `annotate_vcf.sh`, the `ref/` reference data (genome FASTA + dbSNP
  cache) and the `data/` rsID→PMID indexes regardless of the process working
  directory (layout in §10).

### Volume ownership and lock order

Use one service process per stable uploads directory on a local Linux
filesystem supporting `flock`. Directory aliases share a device and inode.
Never replace or remount that directory, delete lock files, or run older
writers or uncoordinated maintenance scripts against a mounted service.
These locks coordinate cooperating processes with filesystem access.
They provide no security boundary against arbitrary filesystem writes.

1. Bootstrap the uploads directory if absent. Take its exclusive nonblocking
   lock before permission repairs, startup recovery, refresh or direct service
   mutations. The image entrypoint passes descriptor 9 through the same PID's
   exec into Uvicorn. Other commands drop it after setup. Uvicorn verifies
   the descriptor against the directory and checks the lock again. Direct
   startup acquires its own descriptor. A direct reservation under
   `publication.writer` also starts process-lifetime ownership, even without
   ASGI startup. A competitor must fail startup.
   Hold through ASGI teardown and executor shutdown until process exit.
2. Serialize recovery, reservation, publication, switches and cleanup on
   `uploads/.publication.lock`. Under it the service can briefly take
   `_jobs_lock` for registry work. Release the memory lock before descent
   into job directories. Never wait for children while holding the
   publication or memory lock. An upload or cleanup refused for contention
   returns 409. Cleanup refuses queued or running work before durable clear.
3. Refresh and export preparation hold a shared lock on the job directory.
   Cleanup must first obtain nonblocking exclusive locks on every job.
   Startup skips export scratch still in use. A prepared export streams
   from an unlinked file. Ordinary status, selection and SQLite readers
   take no service or publication lock.
4. Serialize PRS writes on the resolved genome's `.prs-precompute.lock`
   before opening SQLite for recovery or scoring. Journal recovery probes
   immediately. Registry and PRS lock acquisition retry for at most 30 s.
   SQLite and subprocess timeouts are separate. A failed lock can still
   permit an `--if-stale` read of verified fresh scores.

Writing subprocesses explicitly inherit the service's locked open file
description. For a managed `uploads/<job>/result.sqlite`, coverage and
PRS builders verify the passed descriptor against the resolved uploads
root and the exclusive lock. A descriptor number alone grants no authority.
The job descriptor cannot authorize service startup or cleanup. Ordinary
exec closes the service descriptor and a Python fork drops service
authority. Closing the final descriptor releases ownership even after a
kill. Never issue an explicit unlock on a shared description.

For offline activation, rollback, adoption, or registry repair stop the
service and wait for every child to exit. Use `python -m mcp_server.publication
activate JOB` or `rollback JOB`. Use `--adopt-legacy` only with offline
activation of a verified legacy result. Offline job writers take shared
volume locks, incompatible with service ownership and offline registry
changes. The estimator retains exclusive ownership through the final BED
rename and process exit. Use isolated roots for direct database builds.

For a deliberate live switch, run one of these commands with the same
uploads root and application identity.

```sh
python -m mcp_server.publication activate JOB --live
python -m mcp_server.publication rollback JOB --live
```

The operator takes only the publication lock, requires a verified active
registry and opens the bound, completed target read-only. Only the pointer
changes. Another successful upload can supersede this choice. Drain uploads
first when the target must remain selected. Verify `/current`, reconnect MCP
and restart paging. The procedure cannot adopt or repair damaged results.

| Interruption | Recovery |
|---|---|
| Second startup or directory alias | Refuse before sweeping scratch or touching job files. Other roots remain independent. |
| Owner dies during a writing child | Refuse restart until that child and any inheriting descendants exit. Inspect a stuck worker before terminating it. Retry startup. |
| Child dies during PRS publication | Let SQLite roll back a hot journal under the PRS lock. Recheck freshness before retry. |
| Owner dies before activation | Keep the prior selection. Pending work needs replay. Verify a completed result before deliberate activation. |
| Owner dies after activation or clear | Recheck the durable registry and file identity. Retry partial cleanup after verifying the cleared selection. |

Run `python -m unittest -v tests.test_writer_lifetime tests.test_prs_lock
tests.test_active_publication tests.test_publication_sessions` in the
isolated test environment to exercise these boundaries.

### Configuration constants

| Constant | Value | Meaning |
|---|---|---|
| `MAX_UPLOAD_BYTES` | 1 GiB | Hard upload size cap |
| `CHUNK` | 1 MiB | Upload streaming chunk size |
| `PIPELINE_TIMEOUT` | 2 h | Watchdog kill ceiling for the pipeline subprocess |
| `LIT_TIMEOUT` | 6 h | Backstop for the literature step (`_run_step`, §4.1) |
| `INSERT_BATCH` | 5000 | SQLite insert batch size |
| `upload_jobs.Phase`, `upload_jobs.DISPLAY` | 9 worker phases, 9 display rows | Worker keys (§4) and ordered UI labels (§7) |

## 2. HTTP endpoints

| Method & path | Purpose | Success | Errors |
|---|---|---|---|
| `GET /` | Serve the single-page UI | 200 HTML | — |
| `GET /connect` | Show the MCP address and client steps | 200 HTML | — |
| `GET /health` | Check the GRCh37 reference bundle | 200 `{ok, commit, dbsnp_ready}` | — |
| `POST /upload` | Reserve a job and save the inputs | 202 `{job_id}` | 400 invalid input, 408 timeout, 409 busy, 413 over cap, 422 missing required file, 503 unavailable, 507 capacity |
| `POST /upload/parts` | Reserve an upload that arrives in parts (used by the page) | 201 `{transfer_id}` | as `/upload` |
| `PUT /upload/parts/{transfer_id}?offset=` | Append one part of at most 8 MiB | 200 `{received}` | 404 expired or replaced, 408 timeout, 413 over cap, 507 capacity |
| `POST /upload/parts/{transfer_id}` | Check and queue the received file | 202 `{job_id}`, null while the check runs | 404 expired or replaced, otherwise as `/upload` |
| `GET /status/{job_id}` | Poll progress | 200 job JSON (§7) | 404 unknown job, 503 busy |
| `GET /download/{job_id}/{artifact}` | Retrieve an eligible file | 200 or 206 | 404 unavailable, 409 busy, 416 unsatisfiable range, 503 temporary failure, 507 insufficient space |
| `GET /current` | Distinguish progress from active selection | 200 `{job_id, active_job_id, selection_state}` | 503 busy |
| `POST /clean` | Clear selection and remove uploads | 200 `{ok, removed}` | 409 live job or volume busy, 503 cleanup failure |

## 3. Upload handling (`POST /upload`)

1. Authenticate and acquire the upload reservation before reading multipart
   data. Accept a single-sample VCF in `file`, optional BED in `coverage` and
   optional `name`, `sex` and `age`. Validate demographics and keep-awake
   settings before reserving a job. When enabled the keep-awake interval
   must be finite and positive. Startup checks it too.
2. Under the upload writer lock, check capacity for the measured parts,
   reserve a server-generated UUID, create `uploads/<job_id>/` and register
   a queued job. Cancellation releases the reservation even when the
   request is still waiting for the lock.
3. Stream each file in 1 MiB chunks with a 1 GiB limit. Gzip magic bytes
   select the suffix for `input.vcf[.gz]` and `callable.bed[.gz]`. Use the
   client filename for display and attachment names. Empty input,
   cancellation or failure during admission drops the pending bookmark
   before attempting to remove the partial job. Count any residue against
   retention.
4. Submit `run_job` under the submission lock. The worker proceeds only if
   the queued reservation still exists and the intake bookmark has been
   promoted. Rejected submissions release the reservation. A failed
   promotion also stops queued work before it can touch the result.
   Successful admission returns 202 without waiting for annotation.
   A failed or cancelled worker reaches a terminal state while the process
   survives. Failure during keep-awake teardown cannot undo a publication
   that already succeeded.

### Upload in parts

Some lines drop every long request. The page therefore sends the VCF in parts
of 8 MiB, so a lost connection costs one part. `POST /upload/parts` takes JSON with
`filename`, `size` and the optional subject fields, validates them, reserves the
upload and opens one unnamed spool. Only the part whose offset continues the file is
appended, and only when it arrived complete. Every other part is ignored. Each reply
gives the bytes received, from which the page goes on, so a repeated part is harmless.

The last request hands the spool to the steps above. It answers after at most
20 seconds. While the check runs `job_id` is null and the page asks again. Repeated
requests return the same job or the same refusal.

There is one upload in parts at a time. It keeps the machine awake and ends after
five minutes without data, after two hours, on restart, or when the page starts
another one. `/upload` remains for scripts and for the optional BED.

### Capacity and recovery

The authenticated request handler parses the body directly in blocks of
at most 64 KiB. It accepts each named field once, with up to 4 KiB per
text field, 16 KiB per part header and a 70-byte boundary. Allow 1 MiB
total overhead and 2,049 MiB total wire bytes, counting actual chunks
even without a length. Reject inconsistent framing. Use a 60-second
idle read and two hours for intake. Spools use unnamed files in uploads.
Before acceptance, read each saved input through EOF, including every
gzip or BGZF member. Require valid checksums, at most 16 GiB decoded,
1,048,576 decoder iterations, 1 MiB per line, 8 MiB of headers and
256 declared contigs per file. A file under the wire cap can still fail.

[Admission](../mcp_server/admission.py) installs a promise under a process
mutex, then probes the filesystem outside the mutex. Concurrent probes
count each other's full promises. No admission mutex spans I/O or another
lock acquisition. Group charges by device, include allocation rounding,
and compare unprivileged free bytes and inodes independently. Recheck
before saving, child launches, database commits, publication and backup.
Before creating the job directory, charge one allocation unit for the
directory and the measured file and optional coverage part. Round each
entry up separately to a whole block.
Within the per-job limit, keep the same 16 MiB and 32 inodes used by the
worker for logs, reports, lock files and publication rollback, including a
block of slack per reserved inode. Recount actual allocations before saving
each entry and cap every streamed write by the remaining whole blocks.
Direct streams with no known length receive the same cap. A job that cannot
fit returns 507. Its full promise is charged once against aggregate retention.

A lost reservation, unknown storage, nested mount or unexpected link
blocks work. Keep one slot each for upload, refresh and export. Cleanup
conflicts with all three. Hold shared job locks through artifact streaming.

| Reservation | Bytes | Inodes |
|---|---:|---:|
| Upload including result database up to 2 GiB | 8 GiB | 8,192 |
| Multipart spill | 1 GiB | 8 |
| Transient work per upload or refresh | 4 GiB | 1,024 |
| Managed or direct score refresh | 3 GiB | 128 |
| Export of pinned image up to 2 GiB | Twice the image plus 16 MiB | 32 |
| Control files | 16 MiB | 128 |
| Untouched headroom per device | 1 GiB | 2,048 |

Count all jobs including legacy, failed, interrupted and promised uploads.
Keep at most **32** within **16 GiB and 16,384 inodes**. This raises the
[worksheet](plans/upload-capacity.md) count so that more small uploads can
be retained. The byte and inode ceilings still apply independently. Count
both logical and allocated sizes conservatively. A pending job uses its full
reservation exactly once. Reserve permanent refresh growth as well. Recount
from disk on each admission, including residue after cancellation, death or
partial cleanup. Never evict a job.

The supported service uses the shipped scripts and local Linux filesystems.
The launcher sets a hard inherited file-size limit before each writer
starts. It divides remaining job bytes among the maximum possible files
and reserves inodes first. Keep 16 MiB and 32 entries for control writes,
logs, directories, locks and publication. Use up to eight growing files
per step including the log, database, journal, staging files, reports and
renames. Run annotation on one CPU in single-pass mode to bound its
intermediate files to the normalized data, two data/index pairs including
final output and shell scratch. The refresh ceiling accounts separately for
database, journal or WAL and shared memory. A file limit counts from the
start of the file, and the result of a whole genome with common annotations
already exceeds such a share. Add the present size of the result to the limit
of every step and refresh that extends it, up to the 2 GiB result ceiling. A
new file in such a step could therefore exceed its share. The shipped scripts
write no such file, and the check after each step counts all of them. Python
children keep SQLite temporary tables in memory. All child temp paths point
at the job or refresh directory. An optional write or storage-limit failure
stops activation. A limit reached by the literature child fails only its stage,
because its files are all in a private directory. Remove them and keep the
genome. The recheck before publication still stops an upload when the volume is
short. The worker has a 24-hour overall deadline in addition to individual
step timeouts.

Verify actual quotas, free blocks and inodes, shared backing stores,
temporary mounts, elapsed time, memory and maximum concurrent use on an
approved disposable equivalent before deployment. Bound any buffering
proxy independently. Keep other writers isolated. An additional quota
or outside allocation can cause an earlier failure. Changing scripts,
fan-out, SQLite settings, temp locations or deployment topology requires
reviewing these write counts and limits. A different layout needs equivalent
containment. These defaults provide no production sizing approval.

On 409 wait for the in-flight work. On 507 inspect the indicated limit,
both free counters and quotas. Finish downloads and verify backups and
retention obligations before deliberately clearing anything. On 503
verify ownership, selection and storage. Check current status after a
disconnect. Startup takes the volume lock before journal and snapshot
recovery. Reprocess interrupted jobs from verified originals with fresh
subject details. Never replay a bookmark automatically.

## 4. Job lifecycle (`run_job`, on the worker thread)

A job moves from `queued` to `running` and ends in `done` or `error`.
After `preparing`, the worker can record nine phase outcomes in this order.

`normalize` → `annotate` → `build_db` → `callable` → `catalogs` →
`prs_precompute` → `allele_freq` → `genome_summary` → `pmids`.

The coordinator marks the live phase `done` only after publication succeeds.
An uncaught phase error or failed publication ends the job in `error` and
leaves the live phase at the last step reached.

1. Mark `running`, phase `preparing`, record `started`.
2. Verify gzip integrity when applicable. Read the header with
   `bcftools view -h` and require exactly one sample.
3. Validate contigs and the local reference bundle (§5). A preflight
   failure ends the job before normalization or annotation.
4. Run `bash annotate_vcf.sh INPUT OUTPUT FASTA DBSNP` in the job directory
   with the exact paths validated at preflight. Tee the merged output to
   `run.log` and watch for the following markers.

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
   - `3` → reference allele mismatch. Fail during `normalize` before annotation,
     enrichment or publication. The reason omits the site and alleles.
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
9. List the cited papers (§4.1). This optional stage can fail
   without preventing publication of a valid genome.
10. Store a complete outcome record in the pending result when available (§7).
    A storage failure, including a failed outcome write or exhausted capacity
    during optional work, stops publication. Commit the result and advance the
    selection (§9), then record `done`, a summary and `ended_at`.

### 4.1 Literature pipeline

An upload reads only the catalogs prepared on the server and contacts no
literature service, because rsIDs and PMIDs reveal which variants a person
carries. The upload form has no option to change this.

`rsid_to_pmid.py` combines available LitVar and SNPedia indexes and
deduplicates matches. It can use allele-compatible IDs from the local loci
catalog. A local miss is final. Without an index the worker skips the lookup.
An explicit no-hit remains distinct from a failed lookup.

Titles, abstracts, citation grades and full texts come from the shared article
catalog when a client asks a question. The operator prepares it with
`pmid_metadata.py` and `pmc_fulltext.py`
([deployment guide](../DEPLOY.md#article-catalog-prepare-and-refresh)). A
stored PMCID or DOI comes from the article's own ID list, never from the works
it cites, because the PMCID selects the text that is downloaded.

The worker passes `--skip-sites` to `prepare_catalogs.py` and prevents
SNPedia copy, removal and replacement. Operators prepare frequency sites
and genosets offline. A required derivation fails the optional catalog step. A configured keep-awake health request is
independent of literature processing. Standalone operator scripts have
their own command-line behavior.

The literature child writes a private output and a request report. The
worker checks the exit status, counts and output contents before moving the
verified file into place. A partial batch can exit zero and still fail
verification. The pending genome records stage status, counts and file signatures
in `meta.literature_v1`. This evidence becomes visible with publication.
Status, downloads and MCP require the same proof for job-local files.
Results from earlier releases can also hold their own article metadata and full
texts. Those stay available under their recorded proofs.
Relocation or changes to a file can invalidate its signature. Reprocess the
affected outputs on the target volume. Shared external mirrors remain separate.

## 5. Build / chr-style detection & dbSNP preflight

Only the GRCh37 bundle with `chr` prefixes is supported for uploads.
The VCF must declare `chr1` length 249250621. Every used contig must be
declared, present in the FASTA index and consistent in length when supplied.
Mixed naming, unknown builds and GRCh38 inputs fail preflight. A GRCh38
coordinate query against a stored GRCh37 genome uses a separate liftover path.

`GET /health` checks the same bundle as the worker. The FASTA needs both
`.fai` and `.gzi`. The normalized dbSNP VCF needs `.tbi` or `.csi`.
The FASTA index must have the GRCh37 `chr1` length. The dbSNP header must
declare the same length, or declare none and name GRCh37 in `##reference`, as
the cache from `setup.sh` does. Declared lengths for shared contigs must agree.
Prepare missing files offline.
Anyone may call `/health`, so it reads both headers itself and starts no
process.
Header and index checks cannot establish the provenance of the underlying
sequences. Record the source versions and checksums during installation.

### Identifier provenance in annotated downloads

The caller's PASS filter does not establish reference agreement. Normalization
checks each retained REF against the selected FASTA. Before splitting, the
annotator saves a nonempty incoming ID in `INFO/GENOSCOPE_ID` and clears ID.
The INFO value is a single string with percent, semicolon, comma and equals
percent-escaped. Decode once to recover the submitted string for each split
row. The tag and the `##GenoscopeDbSnpBundle` header are reserved. A collision
rejects the upload.

Both annotation paths match normalized chromosome, position, REF and an
overlapping ALT against the selected dbSNP cache. In the downloadable VCF,
ID contains the selected catalog record's IDs, or `.` for a miss. Multiple
IDs on one catalog record are semicolon-separated. Separate co-located
catalog records can be resolved independently through `snpedia_loci`.

The bundle header identifies a local installation. It contains a digest of
the device, inode, size and high-resolution modification and change times of
the FASTA and dbSNP VCF. An identity change during annotation fails the job.
Operators still need the installation checksums and release versions.

## 6. VCF → SQLite parsing (`parse_to_sqlite`)

- The worker sets `annotated=True` only for its own annotator output.
  Direct parsing defaults to unverified input regardless of VCF headers or
  caller-supplied metadata. A trusted parse requires one bundle version.
- Count each row with at least one matched dbSNP rsID once. Store the first
  canonical rsID in `variants.rsid` and index additional IDs in
  `variant_aliases`. Only matched IDs or independent allele-compatible local
  catalog placements may enter the paper lookup.

- Checks for exactly one sample even when called outside the web worker.
  Reads the header to determine which FORMAT tags are present and builds a
  `bcftools query` format string that always emits the core columns + `GT`, and
  conditionally `DP` / `GQ` only if those tags exist (absent → `NULL`). A
  decimal value is rounded down.
- Spawns `bcftools query` and consumes stdout line-by-line, inserting in batches
  of at most `INSERT_BATCH`. Reject query records above 16 Mi characters.
  Discard query stderr and check the exit code to avoid a diagnostic spool.
- Uses `PRAGMA journal_mode=MEMORY`, `temp_store=MEMORY`,
  `synchronous=FULL` and a database page limit inside a temporary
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
    rsid   TEXT,            -- NULL without a verified dbSNP match
    submitted_id TEXT,      -- original VCF identifier string
    rsid_status TEXT NOT NULL DEFAULT 'unverified',  -- matched, unmatched or unverified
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
CREATE TABLE variant_aliases (
    rsid TEXT NOT NULL, variant_id INTEGER NOT NULL REFERENCES variants(id),
    PRIMARY KEY (rsid, variant_id)
) WITHOUT ROWID;
```

`meta` rows: `source_filename`, `build`, `chr_style`, `created_utc`,
`pipeline_exit_code`, `total_variants`, `variants_with_rsid`, `annotation_rate`,
`published_ns`, and after publication `publication_id` and `publication_job`.
A trusted parse also stores `rsid_source` (dbSNP) and `rsid_bundle` (local
bundle version). Optional fields include subject metadata, summary caches
and `literature_v1`.

**Upgrade.** Older results remain readable by coordinate. Their stored IDs
may mix submitted and annotated identifiers. Serving exposes them as
unverified provenance and omits them from identifier counts. Direct SQLite
downloads retain the original schema and values. Summary cache version 4
discards older counts. Reprocess the original VCF to produce a verified
result. Adding a metadata label to an older file cannot establish a match.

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
  "phase": "preparing|normalize|annotate|build_db|callable|catalogs|prs_precompute|allele_freq|genome_summary|pmids|done",
  "message": "string",
  "phases": [
    {"key":"normalize","label":"Normalize","status":"done|active|pending|failed|skipped|timeout|unknown","elapsed": 1.7},
    {"key":"annotate","label":"Annotate rsIDs","status":"...","elapsed": 2.0},
    {"key":"build_db","label":"Build database","status":"...","elapsed": 4.8,
     "progress": {"parsed": 400000, "total": 400000, "eta": null}},
    {"key":"callable","label":"Callable regions","status":"...","elapsed": 0.8},
    {"key":"catalogs","label":"Prepare catalogs","status":"...","elapsed": 0.3},
    {"key":"prs_precompute","label":"PRS precompute","status":"...","elapsed": 2.4},
    {"key":"allele_freq","label":"Allele frequencies","status":"done","elapsed": 0.6},
    {"key":"genome_summary","label":"Genome summary","status":"timeout","elapsed": 10.1},
    {"key":"pmids","label":"Find PubMed IDs","status":"...","elapsed": 3.2}
  ],
  "elapsed_total": 27.5,
  "log_tail": "",
  "downloads": ["sqlite","vcf","pmids"]
}
```

`upload_jobs.phase_view` displays all nine phases in worker order. Queued
jobs without a start time have no rows. The live projection reads the job
snapshot under the registry lock. Each explicit outcome wins. The two
optional builders `allele_freq` and `genome_summary` distinguish `timeout`
from `failed`, `skipped` and `done`. A successful job with a missing outcome
reports that row as `unknown`. During execution or after an error, a phase
without an outcome is pending until it starts, active while running, done
when a later phase starts or failed when the job errors during it.

Before activation, the worker stores `upload_phases_v1` in the pending SQLite
`meta` table. It contains only the nine outcomes and a digest binding the
job ID to the result file's device and inode. The write uses the same service
capacity and database page limits as publication. Only a published result
with matching publication metadata and a complete, correctly bound record
of at most 2048 bytes can supply restart outcomes. Interrupted, legacy,
invalid and incomplete records yield nine `unknown` rows, as do restored
copies with a changed device or inode. Results from earlier releases also
record `metadata` and `fulltext`. Those two are ignored. This digest identifies a file within
the trusted volume. It does not authenticate data from untrusted storage.

Recovery leaves `phase` empty, every `elapsed` and `elapsed_total` null and
`progress` absent. Outcome history never authorizes a download or a query.
The compatibility field `log_tail` is always empty. Diagnostics, command
lines and worker paths stay out of status responses.

- Per-phase **elapsed**: from recorded start/end timestamps (for in-progress
  phases, `now − start`).
- `build_db.progress` is included when that phase is active/done: `parsed` from
  `parsed_variants`, `total` from `total_variants`; `eta` =
  `(total − parsed) / (parsed / phase_elapsed)` while active with `parsed > 0`,
  else `null`.
- Live `elapsed_total` is the difference between `ended_at` (or now) and `started`.
- **`downloads`** is populated **only when `state == "done"`** — the `_ARTIFACTS`
  keys (§8) eligible for download, in registry order.
- When the job has a readable completion record, `literature` maps each
  recorded stage to `status` and `counts`. The latter reports `requested`,
  `completed`, `unavailable` and `failed` items, or null when no reliable
  count was available. The file signatures stay private to validation.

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

Only results from earlier releases can hold `pubmed` and `fulltext`.
Only completed jobs qualify. Unknown keys, pending jobs and missing or
unverified artifacts return 404. Recheck eligibility on each request.
A publication can remain downloadable by ID after another job becomes active.

For `sqlite` the handler captures the job identity, backs up a read transaction
including committed WAL pages, then reopens the copy without sidecars. It
checks publication metadata, schema, integrity and the original file identity
before sending any bytes. A marked pre-registry result uses its verified
path, file identity, timestamp and schema. Modern jobs also bind the job and
publication IDs. This download never activates the job.

Each request builds a fresh snapshot with a strong SHA-256 ETag. Resume using
one byte range and the exact quoted tag in `If-Range`. A matching unsatisfiable
range returns 416. A missing, weak or stale validator yields a complete 200
response. Replace any partial file when receiving 200. Reserve the export allowance from
the pinned page count and size, including committed WAL pages.
An unlinked copy occupies space until the stream closes. Startup removes
abandoned scratch directories while leaving active builds alone.

## 8.1 Reattach (`GET /current`) and clear (`POST /clean`)

`job_id` identifies the upload to display. The submission bookmark may point
to pending or failed work. `active_job_id` identifies a verified active upload,
or is null when no upload is active. `selection_state` distinguishes active,
direct, empty, cleared, migration-required and unavailable selections.
A transient lock can return 503. A newer submission cannot change the
active selection until publication.

The cleanup endpoint rejects queued or running work with 409. It serializes
with admission and activation, durably clears the selection, then removes job
directories and records. Partial removal returns 503. A retry can complete
cleanup. The clear survives restart.

## 9. Persistence & recovery

`meta.published_ns` begins as `pending`. Publication commits the positive
timestamp, opaque publication ID and job binding in SQLite, validates the
result, then atomically advances `uploads/.active.json`. An interruption
between commit and activation leaves the prior selection in place. The
operator can explicitly activate a verified result. Every switch and
rollback gets a fresh generation.

The registry and `.registry-created` marker distinguish a fresh or cleared
volume from a populated volume needing migration or repair. The
`.last-upload` and temporary `.receiving-upload` bookmarks serve only
progress. Neither selects a genome. A valid pending marker with a job
directory allows reattachment after an intake crash. Save any such
interruption as the previous bookmark before recording another attempt.
A rejected retry leaves the earlier job discoverable. After submission the
single intake lease excludes cleanup and other intakes while the submission
lock keeps the worker waiting for the atomic bookmark rename. No second
registry lock is acquired. Clear removes both markers.

A missing, damaged or inconsistent active selection leaves reads
unavailable. Never rank jobs
by time. After restart the server verifies a completed job on demand.
Pending work recovers as an error. Reprocess the original inputs when needed.

MCP pins the selection at initialization. Reconnect after a switch and
restart any paged query. A direct `GENOME_DB` overrides the upload registry
and requires the uploader schema and valid GRCh37 build metadata. See the
[session contract](mcp.spec.md#session-lifetime-and-switching-genomes).

## 10. On-disk layout

```
uploads/<job_id>/
├── input.vcf[.gz]            # the uploaded file (server-named)
├── callable.bed[.gz]         # supplied coverage, when present
├── .literature-*/            # private request report and staged work
├── .sqlite-export-*/         # private backup under construction
├── run.log                   # combined pipeline + parse + literature log
├── input.rsid.vcf.gz(+.tbi)  # annotated VCF (downloadable: vcf)
├── result.sqlite             # parsed variants DB (downloadable: sqlite)
└── pmids.tsv                 # rsid_to_pmid output (downloadable: pmids)
```

`pmids.tsv` is present only when the lookup ran and produced output. Results from
earlier releases can also hold `enrichment.json`, `pubmed.sqlite`, `fulltext/`
(PMC<id>.xml + manifest.sqlite) and `fulltext.tgz`.
`annotate_vcf.sh` uses private scratch inside the job directory. A killed
worker can leave charged intermediate files there.

Repo-level data the app reads at fixed paths (both gitignored, regenerable):

```
ref/    GRCh37_chr.fa.gz(+.fai/.gzi)        # reference genome (prepare_reference.sh)
        dbsnp_GRCh37_chr.vcf.gz(+.tbi)      # dbSNP cache (setup.sh)
data/   litvar_rsid2pmid.sqlite             # text-mined rsID→PMID index (build_litvar.py)
        snpedia_rsid2pmid.sqlite            # curated rsID→PMID index (build_snpedia.py)
        snpedia_mirror.sql.gz               # SNPedia source dump (build_snpedia.py input)
        pubmed.sqlite, fulltext/            # shared article catalog (pmid_metadata.py, pmc_fulltext.py)
```


## 11. Safety properties

Admission limits disk writes per uploaded file. The worker serializes
annotation. Public optional outputs require verified completion, and core
SQLite responses are self-contained backups. Use authentication and protect
the whole uploads tree, including temporary files, logs and permissions.
See [usage logging and retention](../DEPLOY.md#usage-logs-and-retention).

## 12. Known limitations

There is no automatic eviction, per-job deletion, job-history API or
interactive cancellation. The UI polls for progress. An upload never extends
the shared article catalog.
