# Spec: Coverage / callability track — disambiguate "not found"

Status: **proposed.** Source: `improvements.spec.md` A-P0 (highest leverage).
Touches `mcp_server/tools.py` (`query_variant`), `mcp_server/schemas.py`, and the
VCF ingestion pipeline.

## Motivation

`query_variant` collapses three biologically distinct situations into one
`NotFound`:

1. **No coverage** — the site was never sequenced / failed QC. We don't know.
2. **Homozygous reference** — sequenced, callable, matches the reference genome.
   In a **variants-only VCF this site is simply absent** (only ALT-carrying sites
   are emitted), so it looks identical to (1) and (3).
3. **Truly absent** — the rsID/position isn't a real variant site.

Cases (1) and (2) are **clinically opposite**: "we couldn't read this position"
vs. "you do *not* carry the risk allele." Today both return the same
`variant … not found` (`tools.py:147-149`). Any negative answer the model gives is
therefore unsafe to state as "you don't have it."

## Current behavior (grounded)

`_query_variant` (`mcp_server/tools.py:128-150`) does a point lookup on the genome
`variants` table; a miss → `NotFound`. The genome (`result.sqlite`) **holds
variants only** (mcp.spec.md §7.2), so hom-reference sites are not rows.

## Data dependency (read this first)

Disambiguation is **impossible from a variants-only VCF** — the information isn't
there. It requires one of:

- **A. gVCF input** — non-variant blocks (`<NON_REF>` with `END=` and per-block
  `DP`/`GQ`) explicitly record callable hom-reference spans. Preferred: it's the
  same file, no extra upload.
- **B. A callable-regions / coverage track** alongside the VCF — e.g. a BED of
  callable intervals with mean depth (mosdepth `--quantize`, GATK
  `CallableLoci`, or DeepVariant's gVCF). Needed when the user only has a
  variants-only VCF and the original BAM.

If neither is available, this feature **degrades to honest ambiguity** (below) —
it must not fabricate a hom-reference call.

## Design

1. **Ingest a callability table.** Extend the pipeline to populate, when a gVCF or
   coverage track is provided:

   ```sql
   CREATE TABLE callable_regions (
     chrom TEXT, start INTEGER, end INTEGER,   -- 0-based half-open
     status TEXT,          -- 'callable' | 'low_coverage' | 'no_coverage'
     mean_dp REAL,
     PRIMARY KEY (chrom, start)
   );
   -- index for interval lookup
   CREATE INDEX ix_callable ON callable_regions(chrom, start, end);
   ```

   From a gVCF, non-variant blocks → `callable` (with their `DP`/`GQ`); gaps →
   `no_coverage`. From a coverage BED, map depth bins to the three statuses
   (e.g. DP≥10 callable, 1–9 low, 0 no-coverage — thresholds configurable).

2. **Resolve status on a `query_variant` miss.** After the existing rsID→position
   fallback (`tools.py:135-141`) still finds no variant row, look the
   position up in `callable_regions`:
   - inside a `callable` interval → return `status="homozygous_reference"` with
     the interval's `mean_dp` (the genome matches the reference here);
   - inside `low_coverage`/`no_coverage` → `status="no_coverage"` (we don't know);
   - no interval / table absent → `status="unknown"` (current behavior, but
     **labelled** so the model never reports it as a negative).

3. **Carry status in the output.** Add a `status` field to `VariantOut` (and a new
   lightweight result for the no-variant cases) so every answer is one of:
   `variant` | `homozygous_reference` | `no_coverage` | `unknown`. The `NotFound`
   path is reserved for genuine "not a known site."

## Schema / API changes

- `VariantOut`: add `status: str` and `region_mean_dp: float | None`.
- `query_variant`: on a variant miss, return a populated `VariantOut`
  (`status` ∈ {homozygous_reference, no_coverage, unknown}) instead of raising
  `NotFound`, except for genuinely unknown sites.
- `query_findings` is unaffected (it only reports ALT-carrying genotypes), but its
  *absence* of a finding inherits the same caveat — see [[genotype-confidence]] for
  surfacing call quality on the positive findings.

## Files in play

- `mcp_server/tools.py` — `_query_variant` status resolution; new interval lookup
  helper (mirrors `_snpedia_locus`).
- `mcp_server/schemas.py` — `VariantOut.status`, `region_mean_dp`.
- VCF pipeline (`annotate_vcf.sh` / `webapp.py` ingestion) — populate
  `callable_regions` from a gVCF or coverage BED; document the variants-only
  fallback.
- `mcp.spec.md` — note the new genome-side table and the gVCF/BED input option.

## Verification

- gVCF with a hom-ref block at a known rsID → `query_variant(rsid)` returns
  `status="homozygous_reference"`, `region_mean_dp ≈ block DP`.
- Position in a no-coverage gap → `status="no_coverage"`.
- Variants-only genome (no `callable_regions`) → `status="unknown"`, never
  `homozygous_reference`.
- Regression: a real ALT variant still returns `status="variant"` with its row.

## Caveats / non-goals

- Thresholds (callable DP/GQ cutoffs) are heuristics — expose them, don't hardcode
  silently (Rule 11).
- Does not infer coverage that wasn't measured. Variants-only input stays
  `unknown` — that's the correct, honest answer.
- Not a clinical callability statement; informational only.
