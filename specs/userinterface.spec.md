# User Interface Specification — VCF Annotation Web App

Status: as-implemented. Describes the behavior of the single-page frontend
(`templates/index.html`) and the HTTP endpoints it consumes (`webapp.py`).
Scope is the UI; the annotation pipeline itself is out of scope.

## 1. Overview

The single-operator page accepts one GRCh37 VCF with `chr`-prefixed
contigs. The HTTP upload endpoint also accepts a coverage BED. The browser
form takes the VCF and optional demographics. The server filters, normalizes and annotates the calls, builds
the genome database and runs eligible enrichment steps. The UI displays
progress, the selection served by MCP and completed downloads.

The page uses server-rendered HTML and vanilla JavaScript. Public
installations use the browser session gate. See the
[operator guide](../DEPLOY.md) and [backend contract](userbackend.spec.md).

## 2. Page layout (`GET /`)

Top to bottom:

1. **Title + description** — static text.
2. **Reference readiness** (§3) and a separate MCP selection status.
3. **Upload form** with a single VCF picker, optional name, sex and age,
   three remote lookup checkboxes and the submit button.
4. **Result area** (hidden until a job is submitted *or* reattached on load, §4.1)
   containing, in order:
   - **Phase stepper** (§5).
   - **Total-elapsed line** ("Whole run: 0m55s").
   - **Message line** — final/terminal status text (§7, §8).
   - A link to `/connect` only when this job is done and also active.
   - **Download links** (§6).
   - **"Pipeline log"** — the tail of the run log, always shown (a labelled
     `<pre>`).
5. **Upload and cleanup notices**, and a **Clear all upload jobs** button (§4.1).

## 3. dbSNP readiness banner

The page reads `dbsnp_ready` from `GET /health`. The server checks the
GRCh37 FASTA and normalized dbSNP bundle with their required indexes.

- `dbsnp_ready: true` → green: "dbSNP reference is ready (GRCh37/chr)."
- `dbsnp_ready: false` → yellow warning: the dbSNP cache is not ready, uploads
  will fail the preflight until it is completed offline, and the app will not
  download it.

The banner is informational; it does not block uploading. A `/health` fetch
failure leaves the banner hidden (no error shown).

## 4. Upload flow and job lifecycle

The browser leaves all remote permissions unchecked. The form explains
the identifiers sent to each recipient. The server can use local indexes
without permission for any external request.

| Checkbox | Multipart field | Permitted disclosure |
|---|---|---|
| Look up papers if neither index exists | `remote_dbsnp` | rsIDs to NCBI dbSNP |
| Fetch titles and abstracts | `remote_metadata` | PMIDs to NCBI PubMed |
| Fetch open-access full text | `remote_fulltext` | PMIDs to NCBI for conversion when needed, PMCIDs to the PMC archive on Amazon S3 |

Select the file before entering subject details or choosing permissions. A file
change clears all three subject fields and all three permission choices. An
accepted upload consumes those values. If an upload reply is missing or
ambiguous, assume the submitted values may have been used and clear them.
New edits and values entered for a new file while the request was pending are
kept. After a definitive rejection, the unchanged file and its draft can be
corrected and retried.

1. User selects a file and submits using the button or keyboard. Native form
   validation blocks a missing file and invalid age. Once a submission starts,
   the submit button stays disabled until the request is resolved and any job
   being followed reaches a terminal state.
2. The result area is shown; the UI displays a transient "uploading…"/"queued"
   state.
3. The file is POSTed to `POST /upload` (multipart). On success the response is
   `202 { "job_id": "<hex>" }`.
4. The UI follows the job ID from the accepted response. It fetches the job
   status and checks `GET /current` for the MCP selection before rendering. It
   schedules each next poll after **2 seconds** and updates elapsed counters
   every **1 second** between polls (§5.3).
5. Polling and ticking stop at a terminal job state or when the status endpoint
   confirms that the job is unknown. A transient status failure retries. If the
   upload outcome is ambiguous, the page checks `/current` and follows the job
   it reports. The browser does not automatically resubmit an upload.

Upload outcomes appear in the notice below the job status. A `400`, `408`, `409`,
`413`, `422`, `507` or recognized application `503` rejects the upload before
work starts. Preserve the file, subject and independent permission choices
for deliberate retry. On `409` wait for the current operation. On `507`
check storage, inodes and retention limits, let downloads finish and verify
backups before considering removal. Clearing jobs also deletes the selected
upload. Check the selection and resubmit interrupted work from verified
original files with explicit permissions. Other failures can leave the outcome unknown.
The selection and progress are checked after a rejection or an ambiguous reply.

### 4.1 Reattach on load, and clearing jobs

- **Reattach on load.** `GET /current` returns `job_id` for progress and
  `active_job_id` for a verified active upload. A pending upload can be on
  screen while the previous genome remains active. `selection_state` also
  identifies direct selection, an empty or cleared volume, or a selection
  requiring migration or recovery. A failed check displays a warning.
  When `job_id` is present, fetch its status and resume polling if it is
  queued or running. A completed job can have downloads even when inactive.
- **Clear jobs.** The confirmation asks whether to delete every upload job
  and its files and clear the active upload selection. Canceling leaves the
  page alone. Confirmation sends `POST /clean`, retires older polls and hides
  readiness while the server outcome is checked.
- The page reads `/current` and follows the reported job after every cleanup
  attempt. A `409` means an upload, refresh or download is still in progress. A `503` can mean
  the selection was cleared and some files remain. A lost reply can also
  leave cleanup incomplete. The button remains available to retry after
  reload. A failed selection check shows an unverified state with the ready
  link hidden. An HTTP `200` with `ok: true` and a nonnegative integer
  `removed` count confirms cleanup and clears the file and form values unless
  they were edited after confirmation. A missing or malformed receipt keeps
  the draft intact while the page reconciles the selection.

## 5. Progress display

`GET /status/{job_id}` returns:

```json
{
  "job_id": "...",
  "state": "queued|running|done|error",
  "phase": "preparing|normalize|annotate|build_db|callable|catalogs|prs_precompute|allele_freq|genome_summary|pmids|metadata|fulltext|done",
  "message": "string",
  "phases": [ {phase row}, ... ],
  "elapsed_total": 55.4,            // seconds, or null if no timing
  "log_tail": "string",
  // only when done; any subset of the five keys, by which files exist:
  "downloads": ["sqlite","vcf","pmids","pubmed","fulltext"]
}
```

### 5.1 Phase stepper

The worker records up to 11 outcomes. The stepper displays nine rows in this order.

| Key | Label | Group |
|---|---|---|
| `normalize` | Normalize | Annotation |
| `annotate` | Annotate rsIDs | Annotation |
| `build_db` | Build database | Annotation |
| `callable` | Callable regions | Coverage |
| `catalogs` | Prepare catalogs | Enrichment |
| `prs_precompute` | PRS precompute | Enrichment |
| `pmids` | Find PubMed IDs | Literature |
| `metadata` | PubMed metadata | Literature |
| `fulltext` | Full text | Literature |

The live `phase` may advance through `allele_freq` and `genome_summary` between
PRS precompute and PMID lookup. Neither has a row in `phases`. Validation
(`preparing`) and completion (`done`) also have no rows. A queued or
disk-recovered job has an empty `phase` string and an empty `phases` list.

Coverage failure prevents publication. Estimation can skip when there is
neither usable depth nor a filtered call to mask. Enrichment and literature
are best-effort. Their rows can show failures or skips even when the job
finishes successfully.

Each phase row carries a `status` and `elapsed` (seconds) and renders:

- **icon** by status: `done` → green `✓`; `active` → animated spinner;
  `pending` → grey `○`; `failed` → red `✗`; `skipped` → grey `–` (e.g. a
  literature step without permission, a usable input or a completed upstream
  step). `pending`/`skipped` rows show no elapsed time.
- **label**.
- **elapsed**, right-aligned, formatted `<m>m<ss>s` (e.g. `1m05s`) — blank for
  `pending` rows.

The `active` row is bold with a highlighted background. Status is derived
server-side (see backend spec §7): an **explicit recorded outcome wins** —
each literature step stores its own `done`/`failed`/`skipped` when it finishes,
which is how a literature row shows `skipped` or `failed` while the job overall
still ends `done`. A phase with no recorded outcome falls back to positional
inference from phase-transition timestamps: `done` once a later phase has started
(or the job completed), `active` while it is the current phase of a running job,
`failed` if it was the current phase when the job errored, else `pending`.

### 5.2 Build-database progress bar + ETA

The `build_db` row (only phase with precise progress) additionally carries a
`progress` object `{ parsed, total, eta }` when it is `active` or `done`:

- A `<progress>` bar: determinate (`value=parsed`, `max=total`) when `total` is
  known; indeterminate when `total` is null.
- A text line:
  - with total: `"{parsed} / {total} variants"` (thousands-separated);
  - without total: `"{parsed} variants"`.
- While `active` and `eta` is present, append `" · ~<m>m<ss>s left"`
  (e.g. `~0m03s left`). The ETA is a
  server estimate based on parsed-rows/second over the elapsed build time; it is
  shown only for this phase (the bcftools phases display elapsed only — no
  fabricated time-remaining).

### 5.3 Elapsed timers and smoothing

`elapsed_total` is shown as "Whole run: 0m55s" (same `<m>m<ss>s` format).
Between 2-second polls, the
1-second tick adds a client-side delta (time since the last poll) to the active
phase's elapsed, the total elapsed, and counts the ETA down — so timers advance
once per second rather than jumping every poll. Each poll reconciles to the
server's authoritative values.

When `phases` is empty (e.g. a job recovered from disk after a server restart,
or the brief pre-phase moment), the stepper and total-elapsed line are omitted.

## 6. Downloads

After completion the UI uses the server's `downloads` list and renders
one link per eligible key at `GET /download/{job_id}/{key}`.

| key | label | file (named `<stem>.…`) |
|-----|-------|-------------------------|
| `sqlite`   | ⬇ result.sqlite (variants)     | `.sqlite` |
| `vcf`      | ⬇ annotated VCF                | `.rsid.vcf.gz` |
| `pmids`    | ⬇ PMIDs (TSV)                  | `.pmids.tsv` |
| `pubmed`   | ⬇ PubMed metadata (SQLite)     | `.pubmed.sqlite` |
| `fulltext` | ⬇ full-text papers (.tgz)      | `.fulltext.tgz` |

Unverified literature files stay hidden after a restart. A failed archive
also withholds its manifest from MCP. The core SQLite attachment comes
from a verified backup. A client resuming with a stale validator receives
a new complete file. See [download behavior](userbackend.spec.md#8-download-endpoints).

## 7. Messages

The message line shows:

- nothing while running with a visible stepper (the stepper conveys status);
- the transient "uploading…"/"queued" text only in the brief pre-stepper moment;
- on `done`: a summary, e.g. `"Done: 400000 variants, 80000 with rsID."`
  (a low-annotation pipeline warning is appended when applicable);
- on `error`: the error text, styled red.

## 8. Error handling

- **Preflight failure.** An unsupported build, undeclared or mixed contigs,
  or a missing or inconsistent reference bundle ends the job before
  normalization. Show the error without offering downloads.
- **Pipeline / parse failure**: job ends in `error`; the phase that was active
  when it failed shows `failed` (red `✗`); message shows the error; no downloads.
- **Network error fetching `/status`** (the `fetch` throws): the current poll is
  skipped silently and polling continues on the next tick; the last known state
  stays on screen.
- **Non-OK `/status` HTTP response** (e.g. the job id became unknown → `404`):
  the UI shows an `error` state ("status request failed") and stops polling.

## 9. Log tail

The "Pipeline log" is always shown and displays the last ~50 lines of the job's
run log, updated each poll. It is rendered as text (not HTML) — pipeline output
is never interpreted as markup.

## 10. Non-goals (not implemented in the UI)

- No multi-file / batch upload, no drag-and-drop.
- The page follows one job. There is no history view, cancel button or
  per-job deletion. Clearing removes all uploads.
- The browser recovers progress through `/current` without storing the job ID.
- All authorized clients share the same selection.
- No streaming (SSE/WebSocket); progress is delivered by polling.
- No learned/throughput-based ETA for the bcftools phases.
