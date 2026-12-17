# Spec: per-variant allele frequencies (`variant_freq`), in `query_variant` and `genome_summary`

Status: draft. Stream S1 of insight surface v2 (`specs/plans/insight-surface-v2.plan.md`).
Binding inputs: `brief.md`, `decisions.md` (D1 to D9), `research.md` (verified source facts).
Builds on [[ancestry-frequencies]] and [[summary-hooks]] (`specs/implemented/`).

## Goal

Say how common each of the person's variants is. Today rarity exists only for SNPedia
rsIDs (HapMap genotype frequencies in `pop_freq`); for the other ~98% of the variants the
server cannot say, `genome_summary` cannot count rare variants, and later streams
(ClinVar, insight ranking) have nothing to lean on. This feature adds the 1000 Genomes
phase 3 allele frequency (global and AFR/AMR/EAS/EUR/SAS) per variant: a one-time prepared
reference file, a per-genome build step that writes a `variant_freq` table into the
genome's `result.sqlite`, a `frequency` object on every `query_variant` record, a
`frequency` section in `genome_summary`, and a small helper (`mcp_server/frequencies.py`)
other streams import.

## Non-goals

- Using frequencies in `discover`, `query_findings` or ranking (stream S7).
- dbSNP `FREQ`, gnomAD, ALFA, or any second source (D1). No change to `annotate_vcf.sh`.
- chrM frequencies (D6): reported as `no_reference`.
- A prebuilt per-variant catalog (D2) or bcftools at per-genome time.
- Instructions, prompts, skills, other tools' docstrings (stream S8). Edits to
  `mcp_server/app.py`, `mcp_server/prompts.py`, `skills/`.
- Accessibility-mask weighting of "not seen" (research §2; not needed for v1).
- Per-population allele counts (the source has only rounded per-population AF).

## Current behaviour (grounded)

- `query_variant` (`tools.py` `_query_variant`) returns `VariantsOut` of `VariantOut`
  (chrom, pos, rsid, ref, alt, gt, gq, dp, qual, filter); the `Variant`/`VariantsOut`
  models are in `schemas.py` (`VariantOut`, `VariantsOut(Capped)`).
- `genome_summary` (`_genome_summary`) folds stored stats (`meta.genome_summary_stats`,
  `STATS_VERSION = 1`, written by `build_genome_summary.py`, validated by `_stored_stats`
  on version and `row_count`) and falls back to `_variant_stats` live. Ancestry is
  computed live via `_infer_ancestry()` and is not stored.
- The genome `variants` table has `id INTEGER PRIMARY KEY` and index
  `idx_variants_pos(chrom, pos)` (`webapp.py` DDL); `meta(key, value)` exists.
- `webapp.py` runs `build_genome_summary.py` through `_safe_step` as step 5c (exit 2 is
  "skipped", other non-zero "failed"; the step runs with the job dir as cwd).
- `setup.sh` step 2 exits the whole script early when the final dbSNP cache exists
  ("Final cache exists, skipping all dbSNP steps ... exit 0"). A new step placed after
  step 5 would never run on a machine that already has the cache; see 1.5.
- There is no real genome and no reference data in the dev environment; tests are
  hermetic.

## 1. Reference prep (`setup.sh`, one new step)

1.1 Source (D1): the 1000 Genomes phase 3 whole-genome sites VCF, EBI release `v5c`,
GRCh37: `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz`
(1,458,224,240 B) and its `.tbi`. The NCBI mirror carries only the withdrawn `v5b`; do
not use it. For the default URL download the script checks the downloaded size
against the pinned byte count (no md5 was published); the check does not apply when
`FREQ_RAW` supplies the input (1.7). The raw download is resumable (`curl -C -`, same flags as step 2) and kept
under `ref/` as `ref/1000G_phase3_sites.raw.vcf.gz` (+`.tbi`) so a re-prep needs no
re-download; the final file is `ref/1000G_phase3_sites_GRCh37_chr.vcf.gz` (+`.tbi`).

1.2 Transform, one `bcftools` pipeline, commands in this exact order. `RAW` is the indexed
raw file (`.tbi` alongside), so the contig restriction runs first, on the raw unprefixed
names (`1`..`22`, `X`, `Y`); nothing downstream needs an index.
1. `bcftools view -r <CONTIGS> -v snps,indels,mnps -O u RAW`. `<CONTIGS>` is the comma list
   of `1,2,...,22,X,Y` intersected with the contigs `bcftools index -s RAW` reports (so a
   chr22-only slice yields `22`). `-v` drops SVs and symbolic `<CN..>`/`<INS..>` alleles,
   which overlap SNVs; `-r` drops `MT`, `GL*` and decoys (the sites file has no MT records).
2. `| bcftools annotate -x '^INFO/AC,INFO/AN,INFO/AF,INFO/EAS_AF,INFO/AMR_AF,INFO/AFR_AF,INFO/EUR_AF,INFO/SAS_AF' -O u`
   (keeps only those eight INFO fields; ID is `.` in v5c, QUAL/FILTER are left as is).
3. `| bcftools annotate --rename-chrs <MAP> -O u` with the map `1..22 -> chr1..chr22`,
   `X -> chrX`, `Y -> chrY` (same convention as `setup.sh` step 3).
4. `| bcftools norm -f <REF> -m -any -c w -O u` (same flags as `annotate_vcf.sh` and
   step 4); every contig reaching `norm` is a renamed one in step 1's list, so it must
   exist in `<REF>`'s `.fai` (true for `ref/GRCh37_chr.fa.gz`; for a chr22-only reference
   the list in step 1 is also chr22-only). Records are left-aligned and split.
5. `| bcftools annotate -h <HDR> -O z -o <OUT>.partial`, where `<HDR>` is a temp file with
   `##genoscope_freq_source=1000 Genomes phase 3 (v5c)`, `##genoscope_freq_samples=2504`,
   `##genoscope_freq_prepared=<UTC ISO date>`.
6. `bcftools index -t <OUT>.partial`, then rename (1.3). Only `bcftools` is used (`-O z`
   writes bgzf; `index -t` writes the `.tbi`).

1.3 The output is written to `*.partial` and renamed on success, so an interrupted run never
leaves a file the idempotence check accepts. Expected size about 1 GB; expected CPU about
3 minutes plus the download (research §1; measured on chr22 only).

1.4 Idempotent: if the final file and its `.tbi` exist the step prints "already prepared"
and does nothing. Setup is not invoked at request time; `webapp.py` never downloads it.

1.5 Placement: the step must run on machines whose dbSNP cache already exists. Implement it
as a function-style block that is entered from both paths: turn step 2's early
`exit 0` into "skip steps 2 to 5 and fall through to the frequency step", with the final
"Setup complete" message after the new step. Behaviour for a fresh machine is unchanged
(frequency step runs after step 5). The tool requirement of the existing check
(`curl bcftools samtools awk`) is unchanged; the new step needs only `bcftools` (and
`curl` when it downloads) and adds no `bgzip`/`tabix` check, since the pipeline in 1.2
does not call them (the Dockerfile's separate `tabix` package is irrelevant to it).

1.6 The new step must not read or alter any dbSNP file.

1.7 Running only this step, and overrides (needed so section 8.1 can run the shipped step
on a slice without steps 1 to 5, which would download ~28 GB):
- `FREQ_ONLY=1`: run only the frequency step. Skips reference prep (`prepare_reference.sh`),
  steps 1 to 5 and the `samtools` check; does not create or touch `ref/` unless the
  output path is there.
- `FREQ_RAW=<path>`: use this local bgzip VCF (with `.tbi` beside it) as the raw input;
  no download, no size check. Default: the `ref/` path in 1.1 (download + size check).
- `FREQ_REF=<path>`: reference FASTA for `norm` (default `$REF`, `ref/GRCh37_chr.fa.gz`).
  It must be an uncompressed or bgzip-compressed FASTA: `bcftools norm -f` cannot read a
  plain-gzip FASTA (htslib builds the `.fai` itself if absent). Under `FREQ_ONLY=1` the
  `samtools` check and `prepare_reference.sh` are skipped, so nothing recompresses or
  indexes the file; a plain-gzip `FREQ_REF` fails at `norm`.
- `FREQ_OUT=<path>`: final output file (default `ref/1000G_phase3_sites_GRCh37_chr.vcf.gz`);
  its `.partial` and `.tbi` live beside it; the idempotence check (1.4) uses this path.
- Reference for the chr22 slice (8.1): a chr22-only, `chr22`-named GRCh37 FASTA
  (hg19 `chr22` is sequence-identical to b37 `22`), well under the 400 MB budget.

## 2. `build_allele_freq.py`

CLI: `python build_allele_freq.py --genome result.sqlite [--sites <prepared file>]`.
Pure Python (standard library only; reads the bgzip file with `gzip`, which handles
multi-member bgzf). No bcftools, no tabix, no network.

2.1 Paths. `--genome` defaults to `config.genome_db_path()` (as `build_genome_summary.py`).
`--sites` defaults to a new `config.allele_freq_sites_path()`, which returns
`$ALLELE_FREQ_SITES` if set, else `ref/1000G_phase3_sites_GRCh37_chr.vcf.gz` under
`SCRIPT_DIR`. Add the function and the env override in `mcp_server/config.py` (a new
function only; no other edit).

2.2 Exit codes (as `build_genome_summary.py`, consumed by `_safe_step`):
- 0: table written (including a genome with zero matched variants).
- 1: genome DB not found; or a sites path the caller named explicitly (`--sites`, or
  `$ALLELE_FREQ_SITES` set) that does not exist; or the sites file is unreadable or
  malformed (no `#CHROM` header, fewer than 8 columns, non-numeric POS, or a contig that
  reappears after a different contig has started, i.e. the file is not grouped by
  contig); or a bgzip file without its 28-byte EOF marker block (a copy cut on a block
  boundary, which gzip would read as a clean end); or a corrupt deflate payload; or a file
  that is not the prepared sites file: the genome has rows on covered contigs and none
  matched (`seen == 0`), or more matched records lacked AC/AN/AF than matched
  (`skipped_bad > seen`). In the last case the swap is refused and any existing table and
  meta are untouched, so a wrong VCF (for example the dbSNP cache) can never replace a good
  table with an empty one. Message to stderr.
- Hot journal: a build killed during the swap leaves `<genome>-journal`, which makes every
  read-only open fail. `main()` therefore opens the genome read-write once (a trivial
  SELECT) before its read-only open, so a rerun rolls the journal back and self-heals.
- 2: nothing to do: no `variants` table in the genome, or the default sites path
  (neither `--sites` nor `$ALLELE_FREQ_SITES`) is not present (reference not prepared on
  this machine). The message says which and names `setup.sh`. (Decision: a missing default
  file is "skipped", not "failed", so ingest on a machine without the reference is not
  reported as a failed step; an explicitly configured missing file is a misconfiguration
  and fails loud.)

2.3 Algorithm. Read the sites file once, sequentially. For each contig in the file, in file
order, load that contig's genome rows `SELECT id, pos, ref, alt FROM variants WHERE chrom=?`
into `dict[(pos, ref, alt)] -> id` (a list only for identical duplicate genome rows) (`ref`/`alt` upper-cased; a key can map to several
ids, and all get the same frequency), stream the contig's records, look each up, and write
the matched rows to the staging file (2.8) in batches. Python memory is bounded by one
contig's genome variants (chr1 is about 400 K rows in the dict) plus one batch; matched rows
are never accumulated across contigs (~4.3 M rows in total live only in the staging file). Measured on chr22 with 403,001 genome
rows on that one contig: peak RSS 359 MB (about 0.9 KB per row of the largest contig, not
"tens of MB"); a 4.9 M-row genome whose largest contig has about 400 K rows needs about the
same, since memory is bound by one contig.
Genome contig names are used as stored (`chr`-prefixed); a genome stored without the prefix
is matched by dropping a leading `chr` on both sides but written back with the genome's own
contig string. A genome row is only ever matched on its own contig. Upper-casing `ref`/`alt`
on both sides is the case rule for matching; 4.3 applies the same rule at lookup.

2.4 Parsing per record: columns 1 to 5 and INFO. Required INFO keys: `AC`, `AN`, `AF`.
Missing per-population keys store NULL. A record that is not split (ALT contains `,`)
is skipped and counted as `skipped_unsplit` (the prep guarantees none). Records with
symbolic or `*` ALT are skipped and counted the same way (`skipped_bad` counts only records whose key is in the
genome, because INFO is parsed lazily). Numbers are parsed as in the
file; an unparseable AC/AN/AF skips that record and counts it as `skipped_bad`
(a non-zero count is printed, not an error). A record that lacks a required INFO key
(`AC`, `AN` or `AF` absent, as opposed to present but unparseable) is treated the same way:
skipped and counted as `skipped_bad`; it is not a malformed file. The malformed-file
cases (exit 1, 2.2) are structural only: no `#CHROM` header, a data line with fewer than 8
columns, a non-numeric POS, or a contig that reappears.

Only finite frequencies in [0, 1] are usable. Require 0 ≤ AC ≤ AN, AN > 0
and AF = 0 for AC = 0. Keep IDs with a matching but unusable global record
in the optional `variant_freq_rejected` table unless a valid duplicate wins.
This includes alleles listed in an unsplit record. A lookup or summary reports
`no_reference` for these IDs. Unusable optional rates are omitted on lookup.

2.5 Duplicate reference records (D4). Two records for the same `(chrom, pos, ref, alt)`
(research: about 1 per 1.1 M rows) keep the one with the highest `AC`; ties keep the
first in file order. The number of collisions is counted and printed
(`duplicate_keys`) and stored in meta (2.7). Only keys present in the genome count as
collisions (a duplicate of a key the genome does not hold is not counted).
Mechanism: duplicates are resolved in memory, per contig, before anything is written.
While streaming a contig, matched records go into a best-so-far dict keyed by
`(pos, ref, alt)` (replace only when the new `AC` is strictly higher, which keeps the first
on ties); at the end of the contig the dict is expanded to one staging row per genome id
(2.3) and written in batches. So no `variant_id` is ever written twice to staging and the
staging primary key cannot raise. The dict is bounded by the contig's genome variants, like
the lookup dict. (Duplicates are assumed to be on the same contig, true because the file is
grouped by contig.)

2.6 Table `variant_freq`:

```
variant_freq(
  variant_id INTEGER PRIMARY KEY,   -- variants.id
  ac INTEGER, an INTEGER,           -- allele count / number in the file (AN is 3775 on non-PAR chrX; never assume 5008)
  af REAL,                          -- the file's global AF (6 significant digits), not recomputed
  afr_af REAL, amr_af REAL, eas_af REAL, eur_af REAL, sas_af REAL   -- file values, 4 decimals, NULL when absent
)
```

Rows exist only for variants seen in the reference set (D3), including records with
`AC=0` (stored with `ac=0`, `af=0`). The optional sparse table
`variant_freq_rejected(variant_id INTEGER PRIMARY KEY)` records matched alleles
for which no usable record survived. Only a genuinely absent, comparable allele
on a covered contig is reported as `not_seen`.

2.7 Meta keys written to the genome's `meta` table (created if missing), all TEXT:
- `variant_freq_source`: from the sites header `##genoscope_freq_source`; if the header
  line is absent, the stored value is exactly `1000 Genomes phase 3` and the build prints a
  warning to stderr.
- `variant_freq_samples`: from `##genoscope_freq_samples` (fallback `2504`).
- `variant_freq_contigs`: JSON list of contig names for which the file has at least one
  record after the build finished (the "covered" set, D3/D6). A contig in the file that
  the genome lacks is still covered.
- `variant_freq_counts`: JSON object `{rows, seen, ac_zero, not_seen, no_reference,
  duplicate_keys, skipped_unsplit, skipped_bad}` where `rows` is the genome row count at
  build time, `seen` the `variant_freq` row count (including `ac_zero`), `not_seen` the
  covered rows without a matching reference record. `no_reference` includes
  uncovered contigs, unsupported alleles and rejected matches.
  `rows = seen + not_seen + no_reference`.
- `variant_freq_built_at`: UTC ISO-8601 timestamp.
- `variant_freq_sites`: the sites file's basename (no directory, so no path leaks).

2.8 Write mechanism. A per-genome file lock protects the staging file.
Verify the genome file identity inside the swap transaction before updating
frequencies, rejected IDs and metadata.
1. Read phase: the genome is opened read-only (as `build_genome_summary.py` does) for the
   per-contig `SELECT`s. No write lock on the genome is held during the stream.
2. Staging: matched rows go to a temporary SQLite file next to the genome
   (`<genome>.freq.tmp`, own connection, `variant_freq` schema from 2.6, commit per contig).
   If `<genome>.freq.tmp` already exists at start (left by a killed run: SIGKILL or OOM
   cannot run cleanup), the build deletes it, with any `-journal` file beside it, before
   creating its own. It is deleted on success and on any failure the process can catch
   (including exit 1 paths). Extra disk: about 290 MB for a full genome, plus the swap's rollback journal (about the
size of the old table), so allow about 600 MB free.
3. Swap: only after the whole file has been read without error, open the genome read-write
   (`busy_timeout` 30 s), `ATTACH` the staging file and run, in one transaction opened with
   `BEGIN IMMEDIATE`: `DROP TABLE IF EXISTS variant_freq`, `CREATE TABLE variant_freq ...`,
   `INSERT ... SELECT` from the staging table, and all meta writes (2.7), then commit.
   Expected write-lock duration: the `INSERT..SELECT` of ~4.3 M narrow rows plus commit,
   on the order of 10 to 30 seconds on the prod volume (an estimate; the implementer reports
   the measured swap time on the chr22 genome, section 8.2, and extrapolates). 
   Locking reality: the genome DB is not in WAL mode (`webapp.py` sets
   `PRAGMA journal_mode=MEMORY` only on its own build connection), so `result.sqlite` uses
   a rollback journal. In that mode an `INSERT..SELECT` of about 290 MB spills the page
   cache and takes the EXCLUSIVE lock well before commit, so readers do not see the old
   table "until the commit". `config.connect_ro` uses Python's default 5 s busy timeout, so
   an MCP tool call on that genome that starts during the swap (10 to 30 s) can fail with
   `database is locked`; a reader already open when the lock escalates delays the writer
   instead (up to the writer's 30 s timeout). The spec does not change the journal mode
   (outside this stream's files). A transient `database is locked` error on a genome being
   backfilled is expected; the 2-minute stream holds no lock, so the exposure is the swap
   only. 9(b) tells the operator to backfill a live genome while the server is idle. If the
   swap cannot get the lock within 30 s the build exits 1 and the previous table is
   untouched.
4. Atomic and idempotent: the swap is one transaction, so a failure at any point leaves the
   previous table and meta untouched (rollback), and a failure before step 3 never opens
   the genome for writing. A rerun gives the same table and counts; only `built_at` changes.

2.9 Output: one summary on stdout: rows, seen, ac_zero, not_seen, no_reference,
duplicate_keys, skipped counts, contigs covered, elapsed seconds.

2.10 Runtime and size expectations (measured on chr22 by the research, extrapolated):
about 0.7 M site lines/s, so about 2 minutes for the full file; table about 67 B/row, so
about 290 MB for about 4.3 M matched rows. The implementer reports the measured values on
chr22 (section 8).

## 3. Ingest hook (`webapp.py`)

3.1 One new line, inserted before the `genome_summary` step (step 5c), so the stored
stats can include frequency counts:

```python
_safe_step(job_id, "allele_freq", log_path, job_dir, log,
           "build_allele_freq.py", "--genome", "result.sqlite")
```

3.2 Failure or skip never fails the job (`_safe_step` semantics). When the step is skipped
or failed, `genome_summary` stores `frequency: null` with a note (section 5.6) and the
tools report `not_built`.

3.3 Decision: `allele_freq` is NOT added to `WORK_PHASES` in `webapp.py`. `_phase_view`
iterates only that list (`WORK_PHASES` has normalize, annotate, build_db, callable,
prs_precompute, pmids, metadata, fulltext), and the existing `genome_summary` step is not
in it either, so a phase outside the list is already tolerated and simply not shown. This
matches the precedent and keeps the `webapp.py` edit to the one `_safe_step` line; no UI or
test change.

## 4. `mcp_server/frequencies.py` (importable helper)

4.1 Final API. Imports only `sqlite3`, `json`, `dataclasses`, standard library and `config`;
no import of `tools.py` (avoid cycles; `tools.py` imports it).

```python
COMMON_MIN = 0.05; LOW_FREQ_MIN = 0.01; RARE_MIN = 0.001   # the single home of the thresholds (D5)
POPULATIONS = ("AFR", "AMR", "EAS", "EUR", "SAS")

@dataclass(frozen=True)
class FreqState:
    contigs: frozenset[str]   # covered contigs, normalised with _chrom_key (4.2)
    source: str               # meta variant_freq_source
    samples: int              # meta variant_freq_samples
    built_at: str | None      # meta variant_freq_built_at
    has_rejected: bool = False

def band(af: float | None) -> str            # missing or invalid rate -> "no_reference"
def freq_state(conn) -> FreqState | None     # None when not built (4.2, `not_built`)
def lookup_frequency(conn, chrom, pos, ref, alt,
                     state: FreqState | None = None) -> dict
def not_built_result(note: str | None = None) -> dict   # the `not_built` dict, no db access
def band_counts(conn, state: FreqState | None = None) -> dict | None
```

`lookup_frequency` reads `freq_state(conn)` itself when `state` is None, and returns the
`not_built` dict if that is None; callers that look up many rows call `freq_state` once and
pass it (6.3). `band_counts` returns `None` when not built, else
`{"overall": FrequencyBands, "AFR": ..., "AMR": ..., "EAS": ..., "EUR": ..., "SAS": ...}`
as plain dicts (5.4).

4.2 `lookup_frequency` takes an open genome connection (read only is enough) and returns a
plain dict (JSON-safe; `query_variant` wraps it in a model). Resolution order: (1) no
state -> `not_built`; (2) find the genome row for (chrom, pos, ref, alt) (4.3); none ->
`not_in_genome`; (3) a usable global record yields `seen`. The `populations` map
omits missing and invalid rates and preserves a measured zero. A missing rate
affects only that population's summary. Unusable global records and incomparable
alleles yield `no_reference`. A genuinely absent allele on a covered contig yields
`not_seen`.

| `status` | meaning | other keys |
|---|---|---|
| `seen` | the genome carries this (chrom, pos, ref, alt) and a `variant_freq` row exists | `af`, `ac`, `an`, `band`, `populations` (`{"AFR": x, "AMR": x, "EAS": x, "EUR": x, "SAS": x}`, NULL values omitted), `source`, `note` |
| `not_seen` | the genome carries it, contig is covered, no row | `source`, `note` |
| `no_reference` | the contig lacks coverage, the allele cannot be compared or the matched record is unusable | `source`, `note` |
| `not_in_genome` | the genome has no row for this (chrom, pos, ref, alt): the person does not carry it (or it was not called), so no frequency is stored. Says nothing about how common the variant is | `note` ("this genome has no call for this variant; frequencies are stored only for variants the genome carries") |
| `not_built` | no `variant_freq` table, or no/corrupt `variant_freq_contigs` meta | `note` |

Key set of the returned dict (fixed, since other streams import it): every status returns
all eight keys `status, af, ac, an, band, populations, source, note`, with `None` for keys
the table above does not list for that status (keys are present, never missing). In `seen`,
`populations` is a dict containing only the non-NULL populations (an empty dict if all are
NULL); in every other status it is `None`. `not_built_result()` returns the same eight
keys. `FrequencyOut(**d)` therefore works directly.

`not_seen`'s "not seen among 2,504 people" wording is therefore only ever emitted for a
variant the person carries; callers (ClinVar, S7) passing arbitrary alleles get
`not_in_genome` for alleles the person lacks. `query_variant` only looks up rows it has
just read, so it never yields `not_in_genome` (the status exists in `FrequencyOut` for
other callers).

`band` is computed from the global `af` with `band()`. An `ac=0` row has `status: "seen"`,
`band: "very_rare"`, `ac: 0` and a note: "listed in the 1000 Genomes reference set but
with no carriers among the 2,504 people after related individuals' genotypes were
removed". Chromosome names for the covered-set check use a local `_chrom_key`: drop a
leading `chr` (case-insensitive) and map `M` to `MT`. This is not the same as
`tools._norm_chrom`, which only drops `chr`; the `M`/`MT` equivalence is added deliberately
(the covered set can then never be fooled by `chrM` vs `chrMT` spellings), and the helper
does not import `tools`.

4.3 The match is by position and alleles, never by rsID: the join is
`variants v LEFT JOIN variant_freq f ON f.variant_id = v.id WHERE v.chrom=? AND v.pos=?
AND upper(v.ref)=? AND upper(v.alt)=?` with the caller's `ref`/`alt` upper-cased, using
`idx_variants_pos` for chrom and pos (alleles are filtered on the few rows at a position).
This is the same case rule as the build (2.3), so a lower-case genome row that got a
`variant_freq` row is found by an upper-case caller and vice versa. If several rows match
(identical duplicate genome rows) the one with the lowest id is used. The caller may pass
`chrom` as `chr1` or `1`; the helper tries the genome's stored form (`chrom`, `chr`+key,
or key; for `MT`/`M` also `chrM`, `chrMT`, `M`, `MT`).

4.4 Wording constants live in the helper: `SOURCE_LABEL = "1000 Genomes phase 3"`, the
not-seen sentence "not seen among 2,504 people in the 1000 Genomes reference set", and
the indel caveat "an unseen indel is often a calling artefact rather than a truly new
variant". The sample count is the stored `variant_freq_samples`, formatted with a thousands
separator, not a literal. The word "novel" appears in none of this feature's own strings:
the `frequency` notes (`FrequencyOut`, `FrequencySummary`), the `frequencies.py` string
constants, and the `query_variant` and `genome_summary` docstrings (a test asserts exactly
these, 7.9). The existing `_NO_RSID_NOTE` in `tools.py` (emitted as
`variants.no_rsid_note`) contains the word, is unrelated, and is not edited; the assertion
never scans whole tool responses or the test file.

4.5 `band_counts` (signature in 4.1) is used by `genome_summary` (section 5): one grouped
scan over `variants LEFT JOIN variant_freq`, see 5.3.

## 5. `genome_summary`

5.1 New model `FrequencySummary` and a new optional field `frequency:
FrequencySummary | None = None` on `GenomeSummaryOut` (`schemas.py`, genome_summary
models only). When the table is not built, `frequency` is `null` and `notes` gets
"allele frequencies are not built for this genome (run build_allele_freq.py)".

5.2 Contents of `FrequencySummary`:
- `source`, `samples` (2504), `built_at`, `wording` (the not-seen sentence, 4.4).
- `rows`: total variant rows (equals `variants.total`).
- `overall`: a `FrequencyBands` object (below). (Not `global`, a Python keyword.)
- `population`: `FrequencyPopulation | None` with exactly these fields:
  `superpopulation` (str, one of AFR/AMR/EAS/EUR/SAS), `confidence` (float | None, from
  `AncestrySummary.confidence`), `bands` (`FrequencyBands` computed with that population's
  AF). Ancestry source: `_genome_summary` already gets ancestry from `_annotation(notes)`,
  which calls `_infer_ancestry()` once, turns the result into `annotation.ancestry`
  (`AncestrySummary`) and swallows `GenoscopeError`. The population view reuses
  `annotation.ancestry` and never calls `_infer_ancestry()` a second time (it loads
  `pop_freq` and the genome's genotypes). `annotation.ancestry is None` means inference is
  unavailable (`GenoscopeError`); `annotation.ancestry.superpopulation is None` means it
  could not be inferred. `population` is `null` in those two cases, with these notes
  (respectively): "population view unavailable: ancestry inference is not available on this
  server" and "population view unavailable: ancestry could not be inferred". These two
  strings are appended to the top-level `GenomeSummaryOut.notes` (the same list `_annotation`
  appends its own two ancestry notes to, which are kept unchanged), not to
  `FrequencySummary.notes`; consistent with 5.1, where the "not built" note is also
  top-level. The frequency section is therefore assembled after `_annotation` returns.
- `notes` (`FrequencySummary.notes`): holds only the indel caveat, whenever any not-seen
  indel count is reported.

`FrequencyBands`: `{snv: BandCounts, indel_other: BandCounts}` where `BandCounts` has
`common, low_frequency, rare, very_rare, not_seen, no_reference` (ints) and `ac_zero`
(int; the subset of `very_rare` with `ac=0`, global only; 0 in the population view),
so that for each of `snv` and `indel_other`: `common + low_frequency + rare + very_rare +
not_seen + no_reference` equals that group's row count, and `snv + indel_other` equals
`rows`. SNV/indel split uses the same definition as `VariantCounts.snv`/`indel_other`
(`_BASES` single-base ref and alt; everything else is `indel_other`).

5.3 Band assignment. Global: from `variant_freq.af` with `band()` (D5: common >= 0.05,
low-frequency >= 0.01 and < 0.05, rare >= 0.001 and < 0.01, very rare < 0.001 including
AC=0). Apply the same bands to a valid superpopulation AF. A missing or invalid
rate counts as `no_reference` for that population alone. An observed zero counts
as `very_rare`. The global rate and all other valid population rates retain their
own bands. For a genuinely absent allele, all views use the global distinction
between `not_seen` and `no_reference` in 4.2. Boundaries are inclusive at the
lower edge (`af == 0.05` is common).

5.4 Storage. `build_genome_summary.py` stores the frequency counts alongside the existing
stats in `meta.genome_summary_stats`: a new key `frequency` inside the stats JSON holding
`FrequencyBands` for `overall` and for each of the five superpopulations (so the live
ancestry result selects one without recomputing), plus `freq_built_at` (the
`variant_freq_built_at` value, or null). The stored JSON uses the same key `overall`.
`STATS_VERSION = 3` invalidates older cached summaries, including version 2
which counted missing population rates as very rare. Run `build_genome_summary.py`
to restore the cached path. The computation lives in one function in `frequencies.py`
(`band_counts`) called by both `_variant_stats` (live fallback) and the stored path; the
`_variant_stats` change is only the added `frequency` key.
The stored (and live) stats JSON holds only the bands and `freq_built_at`; `source` and
`samples` for `FrequencySummary` are not stored there. `_genome_summary` reads them with
`frequencies.freq_state(gn)` inside its existing `with closing(config.connect_ro("genome"))`
block (the connection is closed before `_fold_stats`), keeping the returned `FreqState`
(`source`, `samples`, `built_at`) for folding. If that read raises `sqlite3.Error`, or
`freq_state` returns None while the stats carry a `frequency` object, `frequency` is `null`
and the 5.1 note is added; the tool never fails.

5.5 Staleness. `_stored_stats` additionally treats stored stats as stale when
`stats["freq_built_at"]` differs from the genome's current `meta.variant_freq_built_at`
(including null versus present), so a genome that gets `variant_freq` after its stats
were stored (the D8 backfill, or build order) is recomputed live and gets the new section,
with the existing "computed live" note. `_stored_stats` reads that key itself with
`SELECT value FROM meta WHERE key='variant_freq_built_at'` (guarded by the meta table
existing); `_meta_values` and its fixed key list are not edited. Consequence, accepted and
documented in 9(b): rerunning `build_allele_freq.py` alone changes `built_at`, so
`genome_summary` falls to the slow live path until `build_genome_summary.py` is rerun.

5.6 If the table is absent, the stored stats carry `frequency: null` and
`freq_built_at: null`; `genome_summary` reports `frequency: null` plus the note in 5.1.

5.7 Wording in the section follows D7: counts are described as "not seen among 2,504
people in the 1000 Genomes reference set"; the indel caveat accompanies every not-seen
count (`notes`). No "novel".

5.8 `genome_summary`'s docstring gets one added clause naming the frequency section and
stays at most 1,500 characters after whitespace normalisation. `next` is unchanged.

## 6. `query_variant`

6.1 `VariantOut` gains `frequency: FrequencyOut | None = None`.
`FrequencyOut`: `status` (`seen|not_seen|no_reference|not_in_genome|not_built`), `af`, `ac`, `an`,
`band`, `populations` (dict), `source`, `note`. Fields not used by a status are `null`
(the `schemas.py` models serialise unset optionals as `null`; none are omitted), so every
`FrequencyOut` has all eight keys. The field is present on every record of every response. The model lives with `VariantOut`/`VariantsOut`
in `schemas.py`.

6.2 Population is not selected here: the record carries all five. `query_variant` never
infers ancestry.

6.3 Implementation: `_query_variant` calls `frequencies.lookup_frequency` per returned
row on the already-open genome connection (a keyed index lookup per row; no scan), inside
the same `with` block, so each response does one `variant_freq` existence/meta check, not
one per row (`freq_state` is read once and passed as `state=`, 4.1; when it is None every record gets
`not_built_result()`). A failure in the frequency lookup (any `sqlite3.Error`) sets
`frequency.status = "not_built"` with a note and never fails the tool.

6.4 The no-variant paths (`homozygous_reference`, `no_coverage`, not_found) are unchanged:
there is no stored variant, so no frequency object.

6.5 The `query_variant` docstring gains the clause "each record carries `frequency`:
1000 Genomes allele frequency overall and by superpopulation, or `not_seen`, `no_reference`
(contig not covered, e.g. chrM) or `not_built`; unseen is not proof of a new variant"
(shortened to fit). The docstring stays at most 1,500 characters normalised; every
`name(arg=...)` it writes must be a real tool and parameter (`tests/test_steering_text.py`).

6.6 Docs: `specs/mcp.spec.md` §8 `query_variant` bullet and the `genome_summary` row/bullet
gain one sentence each (own sections only).

## 7. Tests (`tests/test_allele_frequencies.py`)

Hermetic. Fixture: a tiny prepared sites file written by the test with `gzip` (header with
the `##genoscope_freq_*` lines and `#CHROM` line; no `.tbi` needed since the build never
uses tabix) plus small genome SQLite files in the style of `tests/test_summary_hooks.py`.
Each test docstring states why the behaviour matters (repo rule 8). No skips.

7.1 SNV: a seen SNV gets the file's AF, AC, AN and all five population AFs.
7.2 Indel: a left-aligned indel matches on its own (ref, alt) and is counted in
`indel_other`.
7.3 Split multi-allelic: two ALT rows from one original record carry distinct AFs; the
SNV and the indel at the same position do not cross-contaminate.
7.4 Duplicate reference records: highest AC wins, `duplicate_keys` counted in output and
meta; tie keeps the first.
7.5 `AC=0` record: row stored with `ac=0`; lookup reports `seen`, band `very_rare` and the
AC=0 note; summary counts it under `very_rare` and `ac_zero`.
7.6 Variant absent from the set on a covered contig: `not_seen`, with the wording and the
indel caveat; and a variant on a contig the file does not carry (chrM, `chrUn`):
`no_reference`, never counted as not seen.
7.6a `not_in_genome`: `lookup_frequency` for an allele the genome lacks at a covered
position (e.g. a common variant the person does not carry) returns `not_in_genome`, never
`not_seen`, and its note does not contain the "not seen among" wording; the same call
with the table absent returns `not_built`.
7.6b Case: a genome row stored lower-case (`a`/`g`) is matched by the build against an
upper-case sites record, and `lookup_frequency` finds it with upper- or lower-case
alleles (`seen`, same AF).
7.7 Rerun idempotence: second run gives identical `variant_freq` contents and counts, one
row per id, only `built_at` may differ; a run that fails mid-stream (malformed sites
line) exits 1 and leaves a previously built table intact. The malformation used is a data line
with fewer than 8 columns (separately, a non-numeric POS); a record with `AC`/`AN`/`AF`
missing or unparseable is the skip path (`skipped_bad`, exit 0), tested separately. A
pre-existing `<genome>.freq.tmp` is deleted and the build succeeds (2.8). Duplicate
reference keys never raise a staging primary-key error (2.5).
7.8 Genome without the table: `lookup_frequency` and `query_variant` return `not_built`;
`genome_summary.frequency` is null with the note; no exception; a missing default sites
file gives exit 2, an explicit `--sites` or `$ALLELE_FREQ_SITES` path that is missing gives
exit 1, a missing genome exit 1.
7.9 `genome_summary`: for a genome with SNVs, indels, a not-seen row and a chrM row, the
band counts of each of `snv` and `indel_other` sum to that group's row count and
`snv + indel_other == rows == variants.total`; the population view uses the inferred
superpopulation's column (mock `_infer_ancestry`) and carries `superpopulation`,
`confidence` and `bands`; `population` is null both when
`superpopulation is None` and when `_infer_ancestry` raises `GenoscopeError` (mocking
`_infer_ancestry` is enough, since `_annotation` calls it once and the view reuses
`annotation.ancestry`; a call counter asserts it is called exactly once per
`genome_summary`), and the matching note ("population view unavailable: ancestry could not
be inferred" / "... ancestry inference is not available on this server") is asserted in
the top-level `GenomeSummaryOut.notes`, not in `FrequencySummary.notes`; the
`FrequencySummary` model defines `overall` (no `global`); boundary AFs 0.05, 0.01, 0.001 land in common, low-frequency, rare.
The word "novel" is absent from exactly these strings: the serialised `frequency` section
(`FrequencySummary`, including its notes), `FrequencyOut` notes for each status, the
string constants in `frequencies.py`, and the `query_variant` and `genome_summary`
docstrings. `variants.no_rsid_note` (`_NO_RSID_NOTE`, which contains the word) is outside
the assertion and is not edited.
7.10 Staleness. Recompute version 1 and 2 summaries live, even when the frequency
build stamp still matches. Reject a missing or stale stamp after a frequency build.
Check a missing EUR rate and a measured AFR zero on the same global record.
7.11 chrX: a non-PAR chrX record with `an=3775` is stored and returned with that AN
unmodified.
7.12 Existing tests: edit only where a pinned field set changes (expected `VariantOut`
fields, `GenomeSummaryOut` fields, stats version); list each edit in the hand-back.
`tests/test_steering_text.py` passes unmodified.

## 8. Real-data verification (implementer runs; reports counts)

8.1 Prep: run the shipped `setup.sh` frequency step (1.7) for real on chr22 of the real
1000 Genomes `v5c` file. Obtain the slice with a region fetch against the remote file and
its index (`bcftools view -r 22 -O z -o slice.vcf.gz <URL>`, then `bcftools index -t`), or
the smallest practical download; total download at most 400 MB. Work under
`/tmp/claude-1000/s/470482332199/scratchpad/dl/allele-frequencies/`, never in the repo;
delete files over 5 MB afterwards. Run
`FREQ_ONLY=1 FREQ_RAW=<slice> FREQ_REF=<chr22 fasta> FREQ_OUT=<scratch>/out.vcf.gz bash setup.sh`:
it skips steps 1 to 5 and the dbSNP download, does no size check, and writes nothing under
the repo `ref/`. The reference is a chr22-only, `chr22`-named GRCh37 FASTA (1.7), e.g.
from UCSC hg19 `chr22.fa.gz`, which is plain gzip, not bgzip, so `gunzip` it first and pass
the uncompressed `chr22.fa` as `FREQ_REF` (1.7); report which one was used (it must be b37/hs37d5-compatible
for chr22). The step itself runs on the slice, not a re-implementation.

8.2 Build: construct a synthetic genome from a random sample of that file's own sites plus
fabricated absent ones (SNVs at positions/alleles not in the file, indels, and a chrM
row), run `build_allele_freq.py` against the prepared chr22 file, and report: records read,
rows seen, ac_zero, not_seen, no_reference, duplicate_keys, skipped counts, wall-clock
seconds, memory high-water mark, table size. Check that the sampled sites come back with
their file AF and that fabricated ones are `not_seen`. Also run `genome_summary` and
`query_variant` against that genome and report the output.
8.3 No genome data goes to any outside service; the only network use is downloading
the public 1000 Genomes data.

## 9. Docs (`DEPLOY.md`)

A short note: (a) seed or build `ref/1000G_phase3_sites_GRCh37_chr.vcf.gz` (+`.tbi`) on the
volume (run the new `setup.sh` step on the box, or `put` the prepared file; about 1 GB);
(b) backfill for existing genomes (D8): for each `uploads/<id>/result.sqlite`, run
`python build_allele_freq.py --genome <path>` then `python build_genome_summary.py
--genome <path>` once (about 2 minutes plus the stats scan); run the backfill of a live genome while the
server is idle, or expect transient `database is locked` errors from MCP tool calls on that
genome during the 10 to 30 s swap (2.8); until then every consumer
reports `not_built`; rerunning `build_allele_freq.py` without then rerunning
`build_genome_summary.py` makes `genome_summary` use the slow live path (5.5); (c) `ALLELE_FREQ_SITES` env override; (d) the `setup.sh` `FREQ_ONLY`, `FREQ_RAW`, `FREQ_REF`, `FREQ_OUT` overrides (1.7).

## 10. Performance and failure behaviour

- `query_variant`: one extra keyed lookup per returned row; no scan.
- `genome_summary` stored path: reads stats from `meta` (unchanged). Live fallback adds
  one grouped scan over `variants LEFT JOIN variant_freq` (about 4.9 M rows; the existing
  live scan is about 12 s, so the fallback note already tells the user it is slower).
- Missing sites file, missing table, unreadable meta: degrade to `not_built` and a note,
  never a crash. A corrupt `variant_freq_contigs` JSON is treated as not built.
- Read-only access to the genome everywhere in `mcp_server/` (`config.connect_ro`).

## Files touched

New: `build_allele_freq.py`, `mcp_server/frequencies.py`, `tests/test_allele_frequencies.py`.
Edited surgically: `setup.sh` (one step, plus the early-exit adjustment in 1.5),
`webapp.py` (one `_safe_step` line only; `WORK_PHASES` unchanged, 3.3),
`DEPLOY.md`, `build_genome_summary.py` (stats are computed through `_variant_stats`; only
the version/stat additions come via `tools.py`), `mcp_server/config.py` (one path
function), `mcp_server/tools.py` (not `_meta_values`, not `_NO_RSID_NOTE`; `_query_variant`, `query_variant` docstring,
`STATS_VERSION`, `_variant_stats`, `_stored_stats`, `_genome_summary`, the `genome_summary`
docstring), `mcp_server/schemas.py` (`VariantOut`/`VariantsOut` neighbours, genome_summary
models), `specs/mcp.spec.md` (own sections), and existing tests only where a pinned field
set changes.

Note: `mcp_server/config.py` is not in the brief's file list; adding the path function
there follows the shared rule (catalog path function in `config.py` with an env override).
The `tools.py` edit list above includes `_stored_stats` and `_variant_stats`, which sit in
the genome_summary section.

## Open questions

OPEN QUESTION: Population view when ancestry is uncertain. Option A (as specified):
use `infer_ancestry` whenever it returns a superpopulation, whatever its confidence, and
report the confidence next to the counts (`population.confidence`, 5.2). Option B: show the population view only above a
confidence threshold. A is simpler and honest with the confidence shown; B avoids
presenting a rare/common split for the wrong population when confidence is low. The
threshold would be a product choice. Spec currently follows A.

OPEN QUESTION: Which view is the headline? The spec gives `overall` and `population`
side by side without ranking them. If the owner wants one headline number for "how many
rare variants", the summary needs to say which. Option: global headline (stable, does not
depend on ancestry inference); option: population headline when known (more meaningful
for people of non-European ancestry, since 1000G global AF is dominated by its sample mix).
Decide before S7 uses it.
