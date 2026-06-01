# Spec: Polygenic (PRS) scoring

Status: **proposed — v2 design sketch.** Source: `improvements.spec.md` B.
Larger than the A-fixes; relates to the §17 deferral below. New build step + a new
tool; reuses the existing position-join + strand machinery.

## Motivation

Most of the traits the session touched (CAD, T2D, inflammatory tone) are
**polygenic**. Single-SNP `magnitude`/odds-ratio findings are individually weak and
misleading — "1.3× here, 1.7× there" with no principled way to combine them
(precisely why naive stacking is wrong — see mcp.spec.md §7.2 (LD clumping)). A validated PRS
per trait gives one calibrated number (ideally a percentile) instead of a scatter
of single-SNP magnitudes.

## Relationship to existing scope (§17)

mcp.spec.md §17.A defers `polygenic_risk` as an **external** tool (GWAS Catalog),
and §17.B notes the `prs_distributions` DB is absent → percentile `null`. This spec
is the **local-data** version: compute the **raw score** from published PGS Catalog
weight files (downloaded into `data/`, like the other local sources), and return a
percentile **only if** a reference distribution is present — otherwise `null`,
exactly as §17.B already states. It does not call an external API at query time.

## Design

1. **Ingest published score files.** Download PGS Catalog scoring files (per trait:
   rsID or chrom/pos, effect allele, weight) into

   ```sql
   CREATE TABLE prs_models (
     score_id TEXT, trait TEXT, build TEXT,
     rsid TEXT, chrom TEXT, pos INTEGER,      -- GRCh37; liftover at build time if needed
     effect_allele TEXT, other_allele TEXT, weight REAL,
     PRIMARY KEY (score_id, chrom, pos)
   );
   ```

   A new `build_prs_models.py` parses the PGS files and, when a file is GRCh38,
   lifts to GRCh37 at **build** time (reuse mcp.spec.md §8 (build-aware lookups)) so query-time stays
   single-build GRCh37 — consistent with the `snpedia_loci` invariant.

2. **Score at query time, by position.** For a requested `trait`/`score_id`, join
   each model variant to the genome by **GRCh37 position** (same approach as
   `_query_findings`, `tools.py:217-256`), compute the **effect-allele dosage**
   (0/1/2) from `gt` with strand handling (`_alleles_match`/`_gt_alleles`), and sum
   `Σ weightᵢ · dosageᵢ`.

3. **Report coverage honestly.** Track how many model variants were **callable** in
   the genome vs. missing/no-coverage (ties into mcp.spec.md §7.2 (coverage track)). A PRS over a
   genome missing 30% of the model's variants is biased — return
   `variants_used / variants_total` and a `coverage` fraction, and refuse / loudly
   flag below a configurable threshold (Rule 11). Missing variants must not be
   silently treated as dosage 0.

4. **Percentile only with a distribution.** If a matching reference distribution
   (`prs_distributions`, ancestry-specific) is present, map the raw score to a
   percentile; otherwise `percentile=null` with a clear reason. **Ancestry matters
   for the reference** — see [[ancestry-frequencies]] (PRS portability across
   populations is poor).

## Schema / API changes

- New tool `polygenic_score(trait: str | None, score_id: str | None,
  min_coverage: float = 0.9)` → `PrsOut { score_id, trait, raw_score,
  variants_used, variants_total, coverage, percentile|null, reference_population|null,
  caveats }`.
- New tables `prs_models` (+ optional `prs_distributions`).

## Files in play

- `build_prs_models.py` (new) — PGS Catalog ingest (+ build-time liftover).
- `mcp_server/tools.py` — `polygenic_score`; reuse `_alleles_match`/`_gt_alleles`
  and the position-join pattern.
- `mcp_server/schemas.py` — `PrsOut`.
- `mcp.spec.md` §8/§17 — move PRS (local raw score) from out-of-scope-B into a
  scoped v2 tool; keep the external GWAS-Catalog-derivation path deferred.

## Verification

- A small fixture model (3–4 variants, known weights) over a fixture genome →
  `raw_score` equals the hand-computed `Σ weight·dosage`; strand-flipped effect
  alleles still dosed correctly.
- A model variant absent from the genome → counted in `variants_total` but not
  `variants_used`; `coverage` reflects it; below `min_coverage` → flagged/refused,
  never silently zero-imputed.
- No `prs_distributions` → `percentile=null` with reason (matches §17.B).

## Caveats / non-goals

- **Not clinical** (mcp.spec.md §17.C — informational only, not a medical device).
- PRS are **ancestry-specific**; a EUR-derived score on a non-EUR genome is poorly
  calibrated — surface `reference_population` and the mismatch
  ([[ancestry-frequencies]]).
- Raw scores without a distribution are not interpretable as risk — say so rather
  than implying meaning.
- No PRS **distribution generation** (explicitly always-out, §17.C); we only *use*
  a distribution if supplied.
