# User Interface Specification — VCF Annotation Web App

Status: as-implemented. Describes the behavior of the single-page frontend
(`templates/index.html`) and the HTTP endpoints it consumes (`webapp.py`).
Scope is the UI; the annotation pipeline itself is out of scope.

## 1. Overview

A single-page, single-user local web app. The user uploads a VCF file; it is
PASS-filtered, normalized, and annotated with dbSNP rsIDs by a background job,
then parsed into a per-upload SQLite database. The job then continues
automatically into a **literature pipeline** — rsIDs → PubMed IDs → PubMed
metadata → open-access full-text papers (best-effort; see §5.1/§8). The page
shows live progress while the job runs and offers the resulting files for
download when it finishes.

There is no authentication, no client-side routing, and no build step — the page
is server-rendered HTML with vanilla JavaScript (no frameworks/libraries).

## 2. Page layout (`GET /`)

Top to bottom:

1. **Title + description** — static text.
2. **dbSNP readiness banner** (§3).
3. **Upload form** — a file input (`accept=".vcf,.vcf.gz"`) and an
   "Upload & annotate" button.
4. **Result area** (hidden until a job is submitted *or* reattached on load, §4.1)
   containing, in order:
   - **Phase stepper** (§5).
   - **Total-elapsed line** ("Whole run: 0m55s").
   - **Message line** — final/terminal status text (§7, §8).
   - **Download links** (§6).
   - **"Pipeline log"** — the tail of the run log, always shown (a labelled
     `<pre>`).
   - **"Clear jobs & start new" button** — wipes all server-side jobs and resets
     the form (§4.1).

## 3. dbSNP readiness banner

On page load the UI calls `GET /health` → `{ "ok": true, "dbsnp_ready": bool }`
and renders a banner:

- `dbsnp_ready: true` → green: "dbSNP reference is ready (GRCh37/chr)."
- `dbsnp_ready: false` → yellow warning: the dbSNP cache is not ready, uploads
  will fail the preflight until it is completed offline, and the app will not
  download it.

The banner is informational; it does not block uploading. A `/health` fetch
failure leaves the banner hidden (no error shown).

## 4. Upload flow and job lifecycle

1. User selects a file and submits. The submit button is **disabled
   immediately** and stays disabled until the job reaches a terminal state
   (prevents concurrent submissions).
2. The result area is shown; the UI displays a transient "uploading…"/"queued"
   state.
3. The file is POSTed to `POST /upload` (multipart). On success the response is
   `202 { "job_id": "<hex>" }`.
4. The UI begins **polling** `GET /status/{job_id}` every **2 seconds**, and runs
   a separate **1-second tick** that re-renders to smooth the elapsed/ETA
   counters between polls (§5.3).
5. Polling and ticking stop when `state` is `done` or `error`, and the submit
   button is re-enabled.

Upload rejections surface in the message line (no stepper):
- `400` empty file / no file provided.
- `413` upload exceeds the 500 MB limit.
- Network/other non-OK → "upload rejected/ failed: <detail>".

### 4.1 Reattach on load, and clearing jobs

- **Reattach on load:** on page load (alongside the banner fetch) the UI calls
  `GET /current`, which returns the most recent job's id (or `null`). If there is
  one, the result area is shown and the UI polls `GET /status/{job_id}` once to
  render it — a still-running/queued job resumes the 2 s polling + 1 s tick (live
  progress); a finished job shows its terminal state + downloads. So reloading
  the page (or reopening it later) reattaches to the in-flight or last job rather
  than losing it. The job always continues server-side regardless of the browser
  (see the backend spec).
- **Clear jobs:** the "Clear jobs & start new" button `POST`s `/clean`, which
  deletes all jobs server-side. On success the UI hides the result area, clears
  the file input, and re-enables the form for a fresh upload. If a job is still
  queued/running the server returns `409` and the UI shows "cannot clear: …" in
  the (red) message line without resetting.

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
  literature step not run because there were no rsIDs/PMIDs, or an upstream step
  failed). `pending`/`skipped` rows show no elapsed time.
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

When `state == "done"`, `downloads` lists the artifacts that exist on disk and the
UI renders a link per key via `GET /download/{job_id}/{key}`:

| key | label | file (named `<stem>.…`) |
|-----|-------|-------------------------|
| `sqlite`   | ⬇ result.sqlite (variants)     | `.sqlite` |
| `vcf`      | ⬇ annotated VCF                | `.rsid.vcf.gz` |
| `pmids`    | ⬇ PMIDs (TSV)                  | `.pmids.tsv` |
| `pubmed`   | ⬇ PubMed metadata (SQLite)     | `.pubmed.sqlite` |
| `fulltext` | ⬇ full-text papers (.tgz)      | `.fulltext.tgz` |

All are served as file attachments named after the original upload. Which links
appear depends on which steps produced output (e.g. no `pmids`/`pubmed`/`fulltext`
when the literature pipeline was skipped). Download links never appear before the
job is done, and the endpoint rejects pre-completion or unknown-key requests with
`404` — outputs are written incrementally during the run, so partial files are
never exposed.

## 7. Messages

The message line shows:

- nothing while running with a visible stepper (the stepper conveys status);
- the transient "uploading…"/"queued" text only in the brief pre-stepper moment;
- on `done`: a summary, e.g. `"Done: 400000 variants, 80000 with rsID."`
  (a low-annotation pipeline warning is appended when applicable);
- on `error`: the error text, styled red.

## 8. Error handling

- **Preflight failure** (dbSNP cache not ready / build undetectable): job ends in
  `error` within ~1–2 s; the message line shows the reason in red; all stepper
  rows remain `pending` (the failure is before any work phase); no spinner stays
  spinning; no downloads.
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
- No job list/history view; the page tracks a single job — the most recent one,
  which it reattaches to on load (§4.1). Older jobs are not surfaced in the UI.
- No cancel button and no per-job delete; the only reset is "Clear jobs & start
  new", which removes *all* jobs at once (§4.1).
- The job id is not persisted client-side, but reload reattaches via `/current`,
  so the in-progress / last view is not lost (and the job continues server-side).
- No authentication or per-user separation.
- No streaming (SSE/WebSocket); progress is delivered by polling.
- No learned/throughput-based ETA for the bcftools phases.
