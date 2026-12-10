# Plan: per-variant allele frequencies (`variant_freq`)

Implements `spec.md` exactly (section numbers below refer to it); `decisions.md` D1-D11 binding.
Python for all commands: `PY=/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`.

## Approach

Bottom-up, so every step leaves the suite green: (1) the pure helper `mcp_server/frequencies.py`
and `config.allele_freq_sites_path()` (no callers yet); (2) the build script that writes the
table; (3) wiring into `query_variant`; (4) wiring into `genome_summary` + stats version bump;
(5) ingest hook, `setup.sh`, docs; (6) real-data run on chr22. Tests are written alongside each
step in one new file, `tests/test_allele_frequencies.py`.

Strategy choices already fixed by the spec and not revisited: pure-Python streaming join per
contig (D2), rows only for seen variants (D3), stage-then-swap write (2.8), thresholds in one
place in `frequencies.py` (D5). Rejected: a prebuilt SQLite catalog (6.8 GB) and bcftools at
per-genome time (D2); putting the "not seen" computation in SQL-only form inside `tools.py`
(the helper is shared with later streams, so it lives in `frequencies.py`, which must not import
`tools.py` because `tools.py` imports it; it therefore carries its own tiny table-exists check).

## Steps

### 1. Helper module and config path
- `mcp_server/config.py`: add `allele_freq_sites_path()` (returns `$ALLELE_FREQ_SITES` else
  `SCRIPT_DIR / "ref/1000G_phase3_sites_GRCh37_chr.vcf.gz"`). New function only; do not touch
  `_RESOLVE`/`_ENV` (not a `connect_ro` label). Check: import works.
- New `mcp_server/frequencies.py` per 4.1-4.5: constants `COMMON_MIN/LOW_FREQ_MIN/RARE_MIN`,
  `POPULATIONS`, `SOURCE_LABEL`, wording constants, `FreqState`, `band()` (inclusive lower
  edge, `None` -> `very_rare`), `_chrom_key` (drop `chr` case-insensitively, `M` -> `MT`),
  `freq_state(conn)` (None when `variant_freq` table or `meta` rows absent, or
  `variant_freq_contigs` JSON corrupt; `samples` int with fallback 2504), `not_built_result`,
  `lookup_frequency` (4.2 resolution order; 4.3 join with `upper(v.ref)=? AND upper(v.alt)=?`
  and chrom spelling candidates; lowest id wins; always the eight keys; `ac=0` note),
  (`band_counts` is NOT part of step 1: it is implemented and unit-tested in step 4; step 1 ships the module without it). The `lookup_frequency` note for a `not_seen`
  record contains the not-seen sentence (stored sample count formatted with a thousands separator,
  e.g. "2,504") and, when the variant is not a single-base SNV, the indel caveat (7.6). Row
  factory: `freq_state`, `lookup_frequency` and `band_counts` read result columns by position only
  (never by name) and never set `row_factory` on the caller's connection, because `config.connect_ro`
  and `build_genome_summary.py` use `sqlite3.Row` while build scripts and other streams may pass a
  plain tuple-row connection; helper tests run on both. Table-exists helper local to this module
  (`sqlite_master` query). All SQL read-only.
- Verify: module imports without `tools`; the Testing bullets labelled [step 1] pass, then the full suite is green.

### 2. `build_allele_freq.py`
- New file in repo root, modelled on `build_genome_summary.py` (argparse, `config`, `closing`,
  exit codes). Sections:
  - Argument/path resolution and exit codes per 2.2 (explicit = `--sites` or env set; missing
    default -> 2 with message naming `setup.sh`; no `variants` table -> 2; missing genome -> 1).
  - Sites reader: `gzip.open(..., "rt")`; parse header lines `##genoscope_freq_source/samples`
    and `#CHROM` (missing -> exit 1); structural checks (<8 columns, non-numeric POS, contig
    reappearing after another started -> exit 1). Unreadable sites file (2.2): any `OSError`,
    `gzip.BadGzipFile`, `EOFError` or `UnicodeDecodeError` raised while opening or streaming it
    (a non-gzip file, or a truncated bgzip from an interrupted copy to the volume) is caught,
    printed to stderr, the staging file deleted, exit 1, and the genome is never opened for writing.
    Header fallbacks (2.7): `##genoscope_freq_source` absent -> stored `variant_freq_source` is
    exactly `1000 Genomes phase 3` and a warning goes to stderr; `##genoscope_freq_samples` absent
    -> 2504; `variant_freq_sites` stores the basename only. INFO parse by splitting on `;` into a dict;
    required AC/AN/AF, missing/unparseable -> `skipped_bad`; ALT with `,`, `<`, `*` ->
    `skipped_unsplit`.
  - Per-contig join (2.3): genome opened `mode=ro`; `SELECT id,pos,ref,alt FROM variants WHERE
    chrom=?`; the genome contig matching a file contig by dropping a leading `chr` on both sides
    (build one `{key: genome_chrom}` map from `SELECT DISTINCT chrom`); dict `(pos, UPPER ref,
    UPPER alt) -> [ids]`; best-so-far dict with strictly-higher-AC replacement and
    `duplicate_keys` counted only for keys in the genome (2.5); expand to staging rows per id.
  - Staging (2.8): delete stale `<genome>.freq.tmp` and `-journal`; own connection, schema 2.6,
    commit per contig; delete in `finally` (all catchable paths).
  - Swap, in this order: commit and close the staging connection and close the read-only genome
    connection; only then open the read-write connection
    (`sqlite3.connect(path, timeout=30, isolation_level=None)`; the 30 s limit applies to lock
    acquisition, via `timeout=30` or `PRAGMA busy_timeout=30000`, kept in a module constant so a
    test can patch it short); `ATTACH` staging; `BEGIN IMMEDIATE`; `DROP TABLE IF EXISTS
    variant_freq`, create, `INSERT..SELECT`, meta upserts (keys of 2.7; `CREATE TABLE IF NOT
    EXISTS meta`); `COMMIT`. Any exception -> `ROLLBACK`, exit 1 (`OperationalError` locked
    included). `DETACH` only after `COMMIT` or `ROLLBACK` (it fails inside a transaction); close;
    then delete the staging file and any `-journal` beside it.
  - Counts: `rows` = genome count, `seen` = staging rows, `ac_zero`, `not_seen` / `no_reference`
    computed from per-contig genome row counts and covered set so `rows = seen + not_seen +
    no_reference`; covered = contigs with >=1 record after the stream (per file contig, genome
    spelling not used; stored using the file's `chr`-style names).
  - Stdout summary (2.9) including elapsed seconds.
- Verify: the Testing bullets labelled [step 2] pass, then the full suite is green.

### 3. `query_variant`
- `mcp_server/schemas.py`: add `FrequencyOut` (eight keys, all optional but `status`) before
  `VariantOut`; add `frequency: FrequencyOut | None = None` to `VariantOut`.
- `mcp_server/tools.py` `_query_variant`: after `rows` are sorted, still inside a `with
  closing(config.connect_ro("genome"))` block (the existing block ends before sorting; reopen is
  avoided by computing frequencies inside the first block when `rows` is non-empty and storing
  a `{(chrom,pos,ref,alt): dict}` map), call `freq_state` once, then `lookup_frequency(c, ...,
  state=state)` per row; `None` state -> `not_built_result()`; `sqlite3.Error` -> `not_built`
  dict with a note. Build `VariantOut(**_row(v), frequency=FrequencyOut(**d))`. No-variant paths
  untouched (6.4). Add `from . import frequencies` and the `FrequencyOut` import.
- Docstring of `query_variant`: add the 6.5 clause, keep <=1,500 normalised chars, no "novel".
- Verify: `tests/test_steering_text.py` passes unmodified; the Testing bullets labelled [step 3] pass.

### 4. `genome_summary`
- `schemas.py` (genome_summary models only): `BandCounts`, `FrequencyBands`,
  `FrequencyPopulation`, `FrequencySummary` (field `overall`), and
  `frequency: FrequencySummary | None = None` on `GenomeSummaryOut`.
- Verify at the end of this step: Testing bullets labelled [step 4] pass (this is where `band_counts` is first implemented and tested).
- `frequencies.band_counts(conn, state)` (implemented here, first appearance in the module): one `SELECT v.chrom, snv-flag, f.variant_id IS NULL,
  f.ac, f.af, f.afr_af.. FROM variants v LEFT JOIN variant_freq f` grouped in SQL by
  `(chrom, is_snv, band(af) per column, ac=0)`; band thresholds are interpolated from the
  constants so there is a single home. Contig covered check via `_chrom_key` in Python on the
  grouped result. SNV definition is the same `_BASES` case-insensitive rule as `tools._BASES`
  (duplicated as a local constant string in `frequencies.py` with a comment, since `tools`
  cannot be imported). Returns `{"overall","AFR",...}` plain dicts, or None when not built.
- `tools.py`: `STATS_VERSION = 2`; `_variant_stats` adds `"frequency": band_counts(...)` and
  `"freq_built_at"` (None when not built); `_stored_stats` additionally compares
  `stats.get("freq_built_at")` to `SELECT value FROM meta WHERE key='variant_freq_built_at'`
  (guard `_has_table(gn,"meta")`; absent -> None); `_genome_summary`: read `state =
  frequencies.freq_state(gn)` (try/except `sqlite3.Error`) inside the existing `with`, after
  `_annotation` assemble `FrequencySummary` from `stats["frequency"]`, `state`, and
  `annotation.ancestry` (no second `_infer_ancestry`), append the two population notes and the
  5.1 not-built note to top-level `notes`; indel caveat added to `FrequencySummary.notes`
  whenever `FrequencySummary` is non-null (D7, 5.2: it accompanies the reported `indel_other.not_seen`
  field, including when it is 0). `_variant_stats` wraps its `band_counts`/`freq_state` call in
  `try/except sqlite3.Error` so a damaged `variant_freq` (e.g. missing columns) yields `frequency:
  None` and `freq_built_at: None` instead of raising; this protects both `build_genome_summary.py`
  (ingest) and the live `genome_summary` path (spec 10: degrade to `not_built` and a note, never a
  crash). `_fold_stats` is unchanged (it ignores the extra key).
- `genome_summary` docstring: one added clause; <=1,500 chars; no "novel".
- `build_genome_summary.py`: no code change expected (it calls `_variant_stats`); update only its
  docstring mention if needed. Confirm by running its test.
- Existing tests: `tests/test_summary_hooks.py` line ~270/700/725 use `STATS_VERSION` symbolically,
  so likely no edit. Run the suite and edit only pinned field sets (a `GenomeSummaryOut` or
  `VariantOut` key-set assertion, if any); list each edit in the hand-back.

### 5. Ingest hook, `setup.sh`, docs
- `webapp.py`: insert the `_safe_step(job_id, "allele_freq", ...)` line (3.1) immediately before
  the `# 5c.` comment; `WORK_PHASES` untouched (3.3). Verify with `grep` and the e2e ingest test.
- `setup.sh` (1.1-1.7; the script runs under `set -euo pipefail`, so `FREQ_ONLY`, `FREQ_RAW`,
  `FREQ_REF`, `FREQ_OUT` are read as `${VAR:-default}` with the 1.7 defaults, and the temp files
  (rename map, header) are removed by an `EXIT` trap). Edits:
  - In step 2, replace the lines `echo "Setup complete."` / `exit 0` (keep the "Final cache
    exists" message) with `SKIP_DBSNP=1`. Set `SKIP_DBSNP=0` earlier (and `SKIP_DBSNP=1` at the top
    when `FREQ_ONLY=1`).
  - Wrap the remainder of step 2 through step 5 in `if [[ "$SKIP_DBSNP" == 0 ]]; then ... fi`
    without re-indenting the body (the `<<'EOF'` here-doc in step 3 keeps its terminator at column 0).
  - Under `FREQ_ONLY=1` skip the `samtools` check, step 1 and the whole dbSNP block.
  - Place the new frequency step after the block and before the single final `Setup complete.`.
    The existing final listing `ls -lh ... 2>/dev/null | awk ...` does NOT tolerate missing files:
    under `set -euo pipefail` `ls` exits 2 when any listed file is absent and pipefail makes the
    script exit 2 after printing `Setup complete.` (reproduced). Fix: under `FREQ_ONLY=1` list only
    `"$FREQ_OUT" "$FREQ_OUT.tbi"`; otherwise list the existing files plus those two; and in both
    cases append `|| true` to the pipeline so a missing file can never change the exit status.
  - The frequency step runs `mkdir -p "$(dirname "$FREQ_OUT")"` and, when it downloads, 
    `mkdir -p "$(dirname "$FREQ_RAW")"`, since under `FREQ_ONLY` step 1 no longer guarantees `ref/`
    exists (and `FREQ_OUT` may point outside `ref/`).
  - Frequency raw-file acquisition (spelled out because step 6 never exercises the default
    download branch; `PIN=1458224240`, `URL` = the default 1000G URL):
    - (d) `FREQ_RAW` supplied (non-default): never download. If `$FREQ_RAW` is missing, or
      `$FREQ_RAW.tbi` is missing, print a clear message naming the missing file to stderr and
      `exit 1` (no bcftools error leaking through).
    - Default path (`FREQ_RAW` unset), `ref/1000G_phase3_sites.raw.vcf.gz`:
      (a) if the file exists and `stat -c %s` equals `PIN`, do NOT call curl for the `.vcf.gz` at
      all (spec 1.1: a re-prep needs no re-download). A bare `curl --fail -C -` on a complete file
      gets HTTP 416, which under `set -euo pipefail` aborts the script (existing step 2 needs
      `|| true` for this reason, and `--retry-all-errors` may retry it 20 times), so it must not
      be reached.
      (b) otherwise run curl with the step-2 flags (`-L --fail -C - --retry 20 --retry-delay 10
      --retry-all-errors --progress-bar -o`), then re-check `stat -c %s` against `PIN` and, on
      mismatch, print a clear message (actual vs expected bytes) and `exit 1`. Do not add `|| true`
      here: a failed curl must stop the script, and the size check is the success criterion.
      (c) when `$RAW.tbi` is missing, download `$URL.tbi` with the same flags (needed by
      `bcftools index -s` and `view -r`); fail clearly if it is still absent afterwards.
    - Then: contig list from `bcftools index -s` intersected with `1..22,X,Y`; rename map
    to a temp file; header temp file with `date -u +%Y-%m-%d`; pipeline in the exact order of 1.2;
    write to `$FREQ_OUT.partial`, `bcftools index -t` the partial, then move both into place; the
    idempotence check requires both files. No `bgzip`/`tabix`.
  - Verify: `bash -n setup.sh`; step 6 runs, including the required "final cache exists" check and the `FREQ_ONLY=1` exit-0 check.
- `DEPLOY.md`: add the section of spec 9 (a)-(d) under the volume seeding section. Include the
  concrete seeding lines in the style of section 3: `put ref/1000G_phase3_sites_GRCh37_chr.vcf.gz
  /data/ref/` and `put ref/1000G_phase3_sites_GRCh37_chr.vcf.gz.tbi /data/ref/`, then
  `fly machine restart <id>` so the entrypoint re-chowns `/data/ref`. State why: the default
  `config.allele_freq_sites_path()` is `SCRIPT_DIR/ref/...`, which on Fly is a symlink into the
  `/data` volume, and `.dockerignore` excludes `ref/` and `*.vcf.gz`, so the file never ships in
  the image. An ingest on a box without the file logs `allele_freq: exit 2 -> skipped`.
- `specs/mcp.spec.md`: one sentence each in the `query_variant` bullet (~line 331) and the
  `genome_summary` row/bullet (~lines 327, 415), plus the `variant_freq` note.

### 6. Real-data verification (spec 8)
Under `/tmp/claude-1000/s/470482332199/scratchpad/dl/allele-frequencies/`: region fetch of
chr22 from the EBI v5c file, chr22-only reference FASTA (uncompressed, `chr22` named), run
`FREQ_ONLY=1 FREQ_RAW=... FREQ_REF=... FREQ_OUT=... bash setup.sh`; make a synthetic genome with
a script kept outside the repo (random sample of sites, fabricated absent SNVs/indels, one chrM
row); run `build_allele_freq.py`, then `build_genome_summary.py`; call `query_variant` and
`genome_summary`; measure wall time (`/usr/bin/time -v` for max RSS), table size, swap time.
Required `setup.sh` checks (specs 1.3-1.6): (0) the `FREQ_ONLY=1` run, in the worktree where `ref/GRCh37_chr.fa.gz` and the dbSNP cache do not exist, must exit 0 (`echo $?` after the run, with `set -o pipefail` semantics intact, i.e. the real script) and print `Setup complete.`; also run it once with `FREQ_OUT` in a not-yet-existing directory to confirm the `mkdir -p`; (i) run the step twice and confirm the second prints
'already prepared' (1.4); (ii) interrupt a run (kill mid-download or mid-pipeline) and confirm only
`*.partial` remains (1.3); (iii) "final cache exists" branch: copy `setup.sh` to a scratch
directory under `/tmp/claude-1000/s/470482332199/scratchpad/`, create fake `ref/GRCh37_chr.fa.gz`
(+`.fai`,`.gzi`) and `ref/dbsnp_GRCh37_chr.vcf.gz` (+`.tbi`) there, point `FREQ_RAW`/`FREQ_REF`/
`FREQ_OUT` at the chr22 slice, run without `FREQ_ONLY`, and confirm it skips steps 2-5, runs the
frequency step, prints `Setup complete.` exactly once, downloads nothing and leaves the fake dbSNP
files byte-identical (1.5, 1.6).
Default download branch limitation: the full file is 1.46 GB against the 400 MB budget, so every
step 6 run passes `FREQ_RAW` and the default-URL branch (a)-(c) above is NOT run for real. The
hand-back must say so explicitly (CLAUDE.md rule 11) and state the branch was reviewed by reading
only. Cheap no-download checks that are possible: `bash -n`; run with `FREQ_RAW` pointing at a
missing file and at a file lacking its `.tbi` and confirm the clear exit-1 messages of (d).
Check rs-anchors where they fall on chr22 (sampled sites return file AF; fabricated absent ones
`not_seen`). Delete files >5 MB afterwards. Report counts.

## Testing

New `tests/test_allele_frequencies.py` (fixture style of `tests/test_summary_hooks.py`: temp dir,
`make_genome`-style helper, `config` env overrides `GENOME_DB`, discover's `use`/`run` helpers).
Sites fixture written with `gzip` including the `##genoscope_freq_*` and `#CHROM` lines. Each test
docstring states why it matters. Coverage maps to spec 7. Each bullet is labelled with the step that must make it pass; a step
boundary is green when the suite plus all bullets labelled with that step or earlier pass
(tests for later steps are added in the step that implements them, not before).

**[step 1] helper (`frequencies.py`, `config`)**
- 7.6a not_in_genome and not_built; 7.6b lower-case genome alleles; 7.6 not_seen wording + indel
  caveat and no_reference (chrM, chrUn) at helper level; 7.11 chrX `an=3775` untouched (on a
  hand-built `variant_freq` table).
- Spec 10 / 4.2: corrupt or missing `variant_freq_contigs` with the table present gives `not_built`
  from `freq_state`/`lookup_frequency`.
- Spec 4.3: chrom `1` vs stored `chr1` and vice versa returns `seen`; chrM row queried as
  `MT`/`chrMT` returns `no_reference`.
- Row factories: one helper test on a plain `sqlite3` connection and one on `sqlite3.Row`.

**[step 2] build script**
- 7.1-7.3 SNV, indel, split multi-allelic (same pos SNV and indel, distinct AFs).
- 7.4 duplicates (highest AC; tie keeps first; `duplicate_keys` in stdout and meta; keys absent
  from the genome not counted); no staging PK error.
- 7.5 AC=0; 7.7 rerun idempotence, `skipped_bad` path (exit 0), stale `.freq.tmp`, counts identity
  `rows = seen + not_seen + no_reference`.
- Exit codes 0/1/2 incl. env var explicit-path rule.
- Failure cases (all exit 1, previously built `variant_freq` table and meta left intact, staging
  file removed):
  - (a) a sites file with no `#CHROM` header line (spec 2.2);
  - (b) a contig that reappears after another contig has started (e.g. contig order 1, 2, 1);
    previous table intact (2.2/2.4);
  - short line (<8 columns) and non-numeric POS mid-stream;
  - truncated gzip and non-gzip sites files.
- (c) a genome with no `variants` table -> exit 2 (2.2).
- (d) `skipped_unsplit` (2.4): sites records whose ALT contains `,`, is symbolic (`<DEL>`) or is `*`
  are skipped and counted in `skipped_unsplit` (stdout and meta), exit 0, and produce no
  `variant_freq` row even if a genome variant sits at that position.
- (e) `variant_freq_contigs` includes a contig present in the sites file on which the genome has no
  rows (spec 2.7 "still covered"); a genome row on that contig later queried would be `not_seen`,
  not `no_reference`.
- Spec 2.7 fallbacks: sites fixture without the two `##genoscope_freq_*` lines; meta
  `variant_freq_source == '1000 Genomes phase 3'`, samples 2504, the stderr warning, and
  `variant_freq_sites` has no directory separator.
- Spec 2.3: a genome stored without the `chr` prefix matches the chr-prefixed sites file, its own
  contig string untouched, counted as covered (not `no_reference`).
- 7.11 chrX end to end: sites fixture with a non-PAR `chrX` record carrying `AN=3775`; run the
  build, assert `variant_freq.an == 3775` for that row and that `lookup_frequency` returns
  `an=3775` for the matching genome variant (complements the step 1 hand-built-table test, which
  only covers the return path).
- Lock timeout (patched short timeout, second connection holds a write lock): exit 1, old table
  intact. Swap rollback (patch to raise inside the swap): old table intact.

**[step 3] `query_variant`**
- Every record of every response carries `frequency` with all eight keys; not_built across
  `query_variant`; corrupt/missing `variant_freq_contigs` gives `not_built` there.
- DB error in the lookup degrades to `not_built` without failing (mock `lookup_frequency` to raise
  `sqlite3.Error`). `tests/test_steering_text.py` unmodified.

**[step 4] `genome_summary` (includes `band_counts`)**
- `band_counts` unit tests: boundary AFs, SNV vs indel/other split, covered vs uncovered contig,
  ac=0, on both row factories.
- 7.9 summary sums (indel caveat asserted on a genome with `indel_other.not_seen == 0` and on one
  where it is positive), population view with mocked `_infer_ancestry` (call counter == 1, None
  superpopulation, `GenoscopeError`), notes top-level, `overall` field name, no-"novel" assertion
  on exactly the strings listed in the spec.
- 7.10 staleness (v1 stats, missing/changed `freq_built_at`, `STATS_VERSION == 2`).
- 7.8 not_built in `genome_summary`; corrupt `variant_freq_contigs` gives `frequency` null + note.
- Spec 5.4: stats carrying `frequency` while `freq_state` returns None (or raises `sqlite3.Error`,
  patched) gives `frequency` null plus the 5.1 note.
- Spec 5.5: rerunning `build_allele_freq.py` alone makes `genome_summary` fall to the live path;
  rerunning `build_genome_summary.py` restores the stored path.
- Malformed `variant_freq` table (wrong columns): `genome_summary` frequency null + 5.1 note and
  `build_genome_summary.main` exits 0.

**[step 5] wiring**
- Webapp: source assertion that the `allele_freq` `_safe_step` line precedes the `genome_summary`
  one, plus the e2e ingest test. `bash -n setup.sh` and the step 6 `setup.sh` checks.

Commands (both must pass, zero skips; baseline 425 tests, upload 6/6):
```
GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests
GENOSCOPE_REQUIRE_AUTH=0 $PY tests/test_upload.py
$PY -m unittest tests.test_allele_frequencies -v    # during development
bash -n setup.sh
```

## Verification

End to end per step 6: prepared chr22 file via the shipped `setup.sh` step; build run on the
synthetic genome; `genome_summary` shows `frequency` with band counts summing to `variants.total`
and the not-seen sentence plus indel caveat; `query_variant` on a sampled site shows the file's
AF and five population AFs, on a fabricated site `not_seen`, on the chrM row `no_reference`;
rerun is idempotent; the same genome minus the table yields `not_built`. Compare measured
rates against research §7 alarm thresholds (SNVs found, indels found).

## Risks

- **Swap-time DB lock** (rollback journal, 10-30 s): spec accepts it; DEPLOY.md tells operators
  to backfill idle; build exits 1 and leaves the old table if the lock is not acquired in 30 s.
- **Disk**: staging file ~290 MB next to the genome plus the final table; delete in `finally`;
  stale tmp cleaned at start.
- **`setup.sh` restructuring** is the riskiest edit (early `exit 0` becomes fall-through). Keep
  steps 2-5 text byte-identical inside the guarded block; mitigated by `bash -n`, the `FREQ_ONLY`
  run and the required step 6 "final cache exists" check.
- **Normalisation mismatch** (sites file vs `annotate_vcf.sh`): same flags and reference;
  indel hit rate on the chr22 run is the check.
- **`_query_variant` connection scope**: current code closes the connection before building the
  result; frequencies must be computed inside the `with`. Covered by the query tests.
- **Stats version bump** invalidates all stored stats; recomputed live (12 s) until backfilled;
  documented.
- **Ancestry swallow**: `population` reuses `annotation.ancestry`; a second inference call would
  be slow, test asserts exactly one call.
- **Memory**: chr1 dict (~400 K entries) is small; measured in step 6.

## Open questions

None: the spec's two open questions are settled by D10 and D11.

## Deviations

1. `skipped_bad` counts only records whose key is in the genome. The INFO field is parsed
   lazily (only for matched keys) to keep the stream near the measured line rate; an
   unmatched record with missing or unparseable AC/AN/AF is not counted (spec 2.4 reads as
   "every record"). Structural checks and `skipped_unsplit` still apply to every record.
2. A sites file with a valid header but zero data records exits 1 (spec silent).
3. `build_allele_freq.py` swap qualifies `main.variant_freq`: the staging db also holds a
   table named `variant_freq`, and an unqualified `DROP TABLE IF EXISTS` dropped the
   staging copy (found by the first test run).
4. `setup.sh` moves the data file into place before its `.tbi`, so the index is never older
   than the data.
5. Existing test edited: `tests/test_summary_hooks.py`
   `test_full_world_has_no_degradation_notes_beyond_live_and_subject`: `len(out.notes)` 2 -> 3,
   because a world without `variant_freq` now carries the spec 5.1 "not built" note.
6. `FrequencyOut.note` is null for an ordinary `seen` record (only the AC=0 case has one).

### Review round 2 changes
Hot-journal self-heal; refusal of a sites file that matches nothing or has `skipped_bad > seen`;
BGZF EOF-marker check; `.tbi` downloaded to `.partial`; `zlib.error` and genome-side
`sqlite3.Error` handled separately with staging cleanup in `finally`; symbolic/`*` ALTs are
`no_reference` (lookup, `band_counts`, build counts); `flush` streams from a generator and the
lookup dict holds an int per key (peak 359 MB at 403 K rows on one contig); `FREQ_ONLY` with
`FREQ_RAW` needs no `curl`; DEPLOY 600 MB and interrupted-backfill note; stubbed `setup.sh`
behaviour tests. Existing tests in this file adjusted for the new refusal rule: the
`skipped_bad` and `skipped_unsplit` fixtures now include enough matched records.
