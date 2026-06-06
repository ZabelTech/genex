# Spec: Robust gzipped VCF upload

Status: **implemented.** The happy path already worked; this was **hardening and
honesty**, not adding a missing feature. Touched `webapp.py` (`upload`, `run_job`
validation), `templates/index.html`, and a new `tests/test_upload.py`. No pipeline
change (`annotate_vcf.sh` is already gzip-agnostic — see below). All open judgement
calls were resolved as proposed: content-based acceptance, `gzip -t` integrity
check, and a widened picker `accept`.

## Motivation

A user with a multi-GB DeepVariant VCF will gzip it before upload — it's the
natural thing to do, and it cuts transfer ~5–10×. The request was "the user should
be able to upload the VCF gzipped." On investigation, **they already can**; what's
missing is robustness and a clear contract around *what kind* of gzip is accepted
and what happens when the gzip is wrong.

## Current behavior (grounded)

Gzipped upload is wired end-to-end today:

- **Frontend** accepts it: `<input ... accept=".vcf,.vcf.gz">`
  (`templates/index.html:61`).
- **Handler** detects it **by filename suffix only**:
  `is_gz = file.filename.lower().endswith(".gz")`, saving to `input.vcf.gz` vs
  `input.vcf` (`webapp.py:755-756`). The bytes are streamed to disk with a 500 MB
  cap (`webapp.py:760-764`); nothing inspects the content.
- **Validation** is `bcftools view -h input` (`_header_lines`, `webapp.py:72-78`,
  called at `webapp.py:517`). bcftools auto-detects compression from magic bytes,
  so this reads plain-gzip, bgzip, and uncompressed transparently.
- **Pipeline** Stage 1 is a **streaming full-file read**:
  `bcftools view -f PASS -O u "$INPUT" | bcftools norm ... -O z -o "$PREP"`
  (`annotate_vcf.sh:108-110`). The original input is never read by region; every
  region/index operation downstream targets the freshly-written, bgzip-compressed,
  tabix-indexed `$PREP` (`annotate_vcf.sh:111, 126, 139, 153`).

**Consequence — the load-bearing finding:** because Stage 1 streams, it does **not**
matter whether the upload is `bgzip` or plain `gzip`. Both work today. The common
worry ("user ran `gzip` not `bgzip`, so tabix can't index it") does **not** apply —
nothing indexes the upload; bcftools decompresses it as a stream and re-compresses
`$PREP` as bgzip itself. This must be stated so nobody "fixes" a non-bug by forcing
a bgzip re-block on ingest.

So the real gaps are three robustness/UX holes, none of them the feature itself:

1. **Detection is extension-only, content-blind.** A gzipped file uploaded without
   a `.gz` name is saved as `input.vcf`; a plain VCF misnamed `*.vcf.gz` is saved as
   `input.vcf.gz`. bcftools sniffs magic bytes so it *reads* either correctly, but
   the on-disk name then lies about the content, and the download-stem logic
   (`_download_stem`, `webapp.py:174`, strips `\.vcf(\.gz)?$`) keys off that name.
   The frontend `accept=".vcf,.vcf.gz"` (`templates/index.html:61`) compounds this:
   a valid gzipped VCF named `sample.gz` or `sample.txt` is filtered out of the file
   picker, so the user can't even select it. Neither gate looks at the bytes.
2. **No intact-gzip preflight.** A truncated or corrupt `.gz` (interrupted upload,
   bad `gzip`) fails deep in `_header_lines` as a generic `not a readable VCF:
   <bcftools stderr>` (`webapp.py:518-519`) — the user can't tell "this isn't a
   VCF" from "your gzip is truncated."
3. **The accepted-gzip contract is unwritten.** Nothing tells the user plain `gzip`
   is fine (not just bgzip), nor that the size cap is on *compressed* bytes.

## Design

Minimal, surgical (Rule 2/3). No new dependencies, no pipeline edit.

1. **Accept and route by content; the extension is cosmetic.** Buffer the first
   chunk in `upload` (`webapp.py:761`) and set `is_gz` from the gzip magic bytes
   (`b"\x1f\x8b"`) rather than the filename, choosing `input.vcf.gz` / `input.vcf`
   accordingly. **The extension never gates acceptance** — a gzipped VCF named
   `sample.gz`, `sample.txt`, or with no extension at all is accepted and routed as
   gzip on its magic bytes; anything else is treated as plain and handed to bcftools,
   which is the real VCF validator (`_header_lines`, `webapp.py:517`). Keep the
   original filename only for `source_filename` / download stem. Net effect: the two
   gates are *gzip magic bytes* (compression) and *bcftools header parse*
   (VCF-ness) — the filename is never one of them.

   Because acceptance is now content-based, the frontend `accept` filter
   (`templates/index.html:61`) is only a picker convenience and would *hide* a
   correctly-formed but oddly-named file from the dialog. Widen it (e.g. add `.gz`
   and `application/gzip`, or drop the filter) so the picker doesn't pre-reject what
   the server would accept — the server stays the source of truth either way. *(See
   judgement call 4.)*

2. **Preflight gzip integrity with a distinct error.** Before (or as part of)
   validation in `run_job`, when the input is gzip, run a cheap integrity check
   (`gzip -t`, or `python -c` over `gzip` streaming the whole file) and, on failure,
   `finish(state="error", ...)` with a message that names the cause:
   "upload is gzip but corrupt/truncated — re-create it and re-upload" — distinct
   from the existing `not a readable VCF` (which then means "decompresses fine, but
   isn't VCF"). Rule 11: surface *which* thing is wrong.

3. **State the contract in the UI.** One line near the upload control
   (`templates/index.html`, around the existing copy at `:55`): "VCF or gzipped VCF;
   plain `gzip` or `bgzip` both fine; detected by content, so the file extension
   doesn't matter; 500 MB compressed max."

## Schema / API changes

- None. `/upload` still returns `{job_id}`; `/status` unchanged. The only new
  surface is an additional terminal error *message* for corrupt gzip — same
  `state="error"` shape callers already handle.

## Files in play

- `webapp.py` — magic-byte `is_gz` in `upload` (`:755-756`, `:760-765`); gzip
  integrity preflight in `run_job` near `:515-519`.
- `templates/index.html` — one-line contract near `:55`; widen/relax `accept` at
  `:61` so the picker doesn't hide correctly-formed, oddly-named files.
- `tests/` — see Verification. (No VCF-upload test exists yet for this path; add the
  smallest fixtures that prove the three behaviors.)

## Verification

- **Plain `gzip` and `bgzip` both succeed.** Same tiny VCF, compressed once with
  `gzip` and once with `bgzip`; both upload → run → produce identical
  `result.sqlite` variant counts. Locks in the "Current behavior" non-gap so a
  later change can't silently break plain-gzip support.
- **Accepted regardless of extension.** A gzipped VCF named `sample.gz`,
  `sample.txt`, and with no extension at all each upload → run → succeed and route as
  gzip (`input.vcf.gz` on disk). A plain VCF named `sample.vcf.gz` → saved as
  `input.vcf`, validates. (Asserts on the chosen on-disk name, not just success.)
- **Corrupt gzip → distinct error.** Upload truncated gzip bytes → job ends
  `state="error"` with the gzip-integrity message, **not** the generic
  `not a readable VCF`.
- **Regression:** an uncompressed `.vcf` upload is byte-for-byte unaffected (same
  saved name, same path).

## Caveats / non-goals

- **Not adding the feature — it exists.** If the user hit a concrete failure
  uploading a gzipped VCF, that error should drive the fix; this spec assumes the
  reported need was "make gzipped upload work/robust," for which the gaps above are
  the honest delta. *(Open judgement call — see below.)*
- The 500 MB cap is on **compressed** bytes (`webapp.py:763`); a 500 MB `.gz` can
  decompress to several GB and lean on `PIPELINE_TIMEOUT`. Out of scope — that's a
  resource-policy question, not a gzip one. Flag, don't change.
- No bgzip re-blocking / re-indexing of the upload. It's unnecessary (Stage 1
  streams) and would add cost for zero benefit.

## Open judgement calls (proposed resolutions)

1. **Is there a concrete failure, or is this hardening?** The feature already
   works; I can only see robustness gaps. **Proposed:** ship the three hardening
   changes above. *If* the user actually saw an upload fail, get that error first —
   it may point somewhere this spec doesn't (e.g. a proxy body-size limit, or
   `gzip`-multi-member files), which would change scope.
2. **Magic-byte detection vs. trusting the extension.** **Decided (user):** accept
   and route by content — a file whose magic bytes are gzip is accepted even when the
   extension isn't `.vcf.gz`; the extension never gates acceptance. (See Design 1.)
3. **Integrity check tool.** `gzip -t` (shells out, reads the whole file) vs. a
   streaming Python check. **Proposed:** `gzip -t` — a standard system tool,
   simplest, and the cost is one extra full read of the *compressed* bytes,
   negligible beside the pipeline.
4. **Frontend `accept` filter, now that acceptance is content-based.** Options:
   (a) widen to `.vcf,.vcf.gz,.gz,application/gzip`, (b) drop the `accept` filter
   entirely so any file is selectable, (c) leave it and rely on users picking "All
   files." **Proposed:** (a) — keeps the common extensions as helpful defaults in the
   picker while no longer hiding a valid `sample.gz`. It's still only a client hint;
   the server is the real gate. Reject (c): it silently blocks exactly the
   oddly-named files this change is meant to accept.
