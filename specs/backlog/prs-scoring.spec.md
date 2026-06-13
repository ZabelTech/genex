# Spec: Polygenic (PRS) scoring

Status: **proposed — v3 design sketch.** Source: `improvements.spec.md` B, superseding
the v2 single-trait sketch. Larger than the A-fixes; relates to the §17 deferral
below. New build step + a new local data source + one tool + one resource; reuses the
existing position-join + strand machinery (`_alleles_match`/`_gt_alleles`, the
`snpedia_loci` position-join in `_query_findings`).

## Motivation

Most of the traits the session touched (CAD, T2D, inflammatory tone) are
**polygenic**. Single-SNP `magnitude`/odds-ratio findings are individually weak and
misleading — "1.3× here, 1.7× there" with no principled way to combine them
(precisely why naive stacking is wrong — see mcp.spec.md §7.2 (LD clumping)). A
**published, validated** PRS per trait gives one number derived under the original
authors' LD model instead of a scatter of single-SNP magnitudes.

The session deals in *many* traits at once, so the useful shape is not "score one
trait" but **"rank the risk factors this genome can be evaluated against, and let the
caller narrow to the topics they care about."**

## Relationship to existing scope (§17)

mcp.spec.md §17.A defers `polygenic_risk` as an **external** tool (GWAS Catalog at
query time), and §17.B notes the `prs_distributions` DB is absent → percentile `null`.
This spec is the **local-data** version: ingest published PGS Catalog weight files into
`data/` at build time (like `snpedia.db` / `pubmed.sqlite`), and at query time compute
the **raw score** by position-join against the genome — **no external API call at query
time.** Percentile is returned **only if** a reference distribution is present;
otherwise `null` with a reason, exactly as §17.B already states.

## Research — what public data can be factored in

| Source | What it gives us | How it's used | Why / caveat |
|---|---|---|---|
| **PGS Catalog** (EBI, open) | ~5,000+ **published, author-validated** scores across ~650 traits; per-score **harmonised scoring files in GRCh37 *and* GRCh38**; metadata (`trait_reported`, `trait_efo`, `variants_number`, `weight_type`, sample **ancestry distribution**, performance metrics) | **Primary source.** Ingest the **GRCh37-harmonised** scoring file per score → per-variant `(chrom,pos,effect_allele,other_allele,weight)`; ingest metadata per score | Curated and validated by the original authors — preferred over rolling our own from raw associations (Rule 6: pick the more-tested). GRCh37-harmonised files mean **no query-time liftover** and no build-time liftover for most scores |
| **GWAS Catalog** parent-trait diagram / EFO | A **closed, controlled** trait-category vocabulary (~17 parents: Cancer, Cardiovascular disease, Cardiovascular measurement, Metabolic disorder, Immune system disorder, Neurological disorder, Digestive system disorder, Body measurement, Lipid or lipoprotein measurement, Haematological measurement, Inflammatory measurement, Liver enzyme measurement, Response to drug, Biological process, Other measurement, Other disease, Other trait). Each EFO trait maps to **exactly one** category | The category becomes the **topic** taxonomy: one category per score, stored at build time. Backs the topics resource + the `topics` filter | Controlled and finite → a good resource-backed enum the client must choose from (see "Topics" below) |
| **1000 Genomes / HGDP** reference panels (public) | Per-population genotypes to **build an ancestry-stratified raw-score distribution** offline | *Optional* build step → `prs_distributions`; the **only** way to get a percentile without access-controlled data | PRS portability across ancestries is poor — a distribution is **per reference-population** ([[ancestry-frequencies]]) |
| **UK Biobank / other biobank** percentile tables | Ready-made percentile reference distributions | Would populate `prs_distributions` if ever licensed | **Access-controlled, not public** → we cannot ship them; another reason percentile defaults to `null` |
| ClinVar / PharmGKB | Clinical-significance / pharmacogenomic calls | **Not used here** | Monogenic / external (§17.A), not polygenic |
| Raw GWAS Catalog associations | SNP→trait betas we could sum ourselves | **Not used here** | Uncurated, LD-confounded, unvalidated — exactly the naive stacking the PGS Catalog scores exist to replace |

**Ingest scope (decided): all scores.** The build ingests every PGS Catalog score, not
a curated subset. Consequence: the catalog has many near-duplicate scores per trait, so
the ranked list is long and *must* be navigated via the `topics` filter + pagination
(this is what makes the topic-first API design load-bearing, not cosmetic). The local
footprint is the dominant cost of this spec — call it out in the build script's README.

**weight_type matters (correctness).** PGS files declare `weight_type` — `beta` (sum
directly) vs `OR`/`HR` (a per-allele *odds/hazard ratio* that must be **log-transformed**
before summing). Mixing them silently is a real bug; the model row carries `weight_type`
and the scorer log-transforms OR/HR weights. Stored, not inferred.

## Design

1. **Ingest published score files (build time).** `build_prs_models.py` downloads PGS
   Catalog **GRCh37-harmonised** scoring files + per-score metadata into a new
   `data/prs.db`:

   ```sql
   CREATE TABLE prs_scores (
     score_id TEXT PRIMARY KEY,          -- PGSxxxxxx
     trait_reported TEXT, trait_efo TEXT,
     topic TEXT,                         -- the single GWAS-Catalog parent category
     weight_type TEXT,                   -- 'beta' | 'OR' | 'HR'
     variants_number INTEGER,            -- as published (the denominator)
     genome_build TEXT,                  -- 'GRCh37' after harmonisation
     ancestry_distribution TEXT          -- JSON: development-sample ancestry mix
   );
   CREATE TABLE prs_models (
     score_id TEXT, chrom TEXT, pos INTEGER,   -- GRCh37 (hm_chr / hm_pos)
     effect_allele TEXT, other_allele TEXT, weight REAL,
     PRIMARY KEY (score_id, chrom, pos)
   );
   -- optional, usually absent (built separately from a public reference panel):
   CREATE TABLE prs_distributions (
     score_id TEXT, reference_population TEXT,
     -- e.g. a quantile lattice or mean/sd for a normal approximation
     stats_json TEXT, PRIMARY KEY (score_id, reference_population)
   );
   ```

   Keep only variants whose harmonisation code confidently places them on GRCh37 (drop
   the unmappable `hm_match_*` failures); the dropped count feeds `variants_number` vs
   what we could actually map. Because we ingest the **already-GRCh37** file, query-time
   stays single-build GRCh37 — consistent with the `snpedia_loci` invariant; **the v2
   sketch's build-time liftover is unnecessary** and dropped.

2. **Score at query time, by position.** For each in-scope score, join each model
   variant to the genome by **GRCh37 position** (same approach as `_query_findings`,
   `tools.py:1107-1129`), compute the **effect-allele dosage** (0/1/2) from `gt` with
   strand handling (`_alleles_match`/`_gt_alleles`), apply `weight_type`
   (`OR`/`HR` → `log(weight)`), and sum `Σ wᵢ · dosageᵢ`. Missing model variants are
   **never** silently dosed 0 — they lower coverage (step 3).

3. **Report coverage honestly** (Rule 11; ties into mcp.spec.md §7.2 coverage track).
   Each evaluated score returns `variants_used / variants_total` and a `coverage`
   fraction. Below `min_coverage` (default 0.9) the score is **flagged** (kept in the
   list with a `low_coverage` caveat) rather than silently returned as if complete; a
   per-call `min_coverage` can drop them entirely.

4. **Percentile only with a distribution.** If `prs_distributions` has a matching
   `(score_id, reference_population)` row, map the raw score to a percentile; otherwise
   `percentile=null` with a clear reason. **Ancestry matters for the reference** — see
   [[ancestry-frequencies]]; pass `population` (from `infer_ancestry`) to pick the
   reference and to flag a EUR-derived score evaluated on a non-EUR genome.

## Topics (resource-backed, the client is steered to use them)

The `topic` column (one GWAS-Catalog parent category per score) is the filter axis. It
is a **closed controlled vocabulary**, so it is exposed as a **resource** and the tool
**validates against it** — three layers of steering, only the last of which is
enforceable (MCP topic enums are advisory; a validation error is not):

1. **Resource `genome://prs/topics`** — the authoritative list. Returns
   `{ total, topics: [{ topic, score_count, example_traits:[…] }] }`, derived live via
   `SELECT topic, count(*) … GROUP BY topic` over `prs_scores` (only topics that
   actually have ingested scores appear — no dead options). Same `_emit_resource` +
   `_cap_list` plumbing as `genome://mesh`.
2. **Tool description** tells the client, in words: *topics must be drawn from the
   `genome://prs/topics` resource; unknown topics are rejected.*
3. **Validation in the tool** (the real enforcement, Rule 5 — code answers): an unknown
   topic raises a structured `ErrorOut` that **names the resource** and **echoes the
   valid set**, so the model self-corrects on the next call rather than getting silent
   empty results. Matching the `order_by` whitelist pattern already in `query_findings`.

A line is also added to the server `instructions` (§10): *to filter polygenic scores by
topic, first read `genome://prs/topics` and pass only those values.*

## Schema / API changes

- **New tool** `polygenic_scores(topics: list[str] | None = None, score_id: str | None
  = None, trait: str | None = None, min_coverage: float = 0.9, population: str | None =
  None, order_by: str = "percentile_then_coverage", limit: int = 25, offset: int = 0)`
  → `PrsOut`. Returns an **ordered list of evaluated risk factors**, one `RiskFactor`
  per in-scope score the genome can be evaluated against:

  ```
  PrsOut { total_matches, factors: [RiskFactor], truncated, truncation }   # Capped
  RiskFactor {
    score_id, trait_reported, trait_efo, topic, weight_type,
    raw_score, variants_used, variants_total, coverage,
    percentile | null, reference_population | null,
    ancestry_flag | null,        # "reference_population_mismatch" when applicable
    caveats: [str]               # e.g. "low_coverage", "no_reference_distribution"
  }
  ```

  - `topics` filters by category (validated against `genome://prs/topics`); `score_id` /
    `trait` narrow to one score / trait (a one-item list — the by-id path).
  - **Default ordering `percentile_then_coverage` (decided):** the interpretable block
    first — scores with a percentile, most-elevated risk first — then the
    `percentile=null` scores ranked by `coverage` desc. `score_id` is the final
    tiebreaker so the order is **total/stable** and `offset` pagination is safe (same
    invariant as `query_findings`). Whitelist also offers `coverage_desc`, `trait`.
  - `Capped` subclass (`LIST_FIELD="factors"`) so the response-size cap applies; `limit`
    ≤100 + `offset`; `total_matches` is the true full count (essential, since "all
    scores" makes the unfiltered list long).
- **New schema** `RiskFactor` + `PrsOut` in `schemas.py`.
- **New resource** `genome://prs/topics` in `resources.py`.
- **New data source** `prs` in `config.py` (`_RESOLVE`/`_ENV`, `PRS_DB`, default
  `data/prs.db`), connected read-only like `snpedia`/`pubmed`; optional → `NotFound`
  with a "run build_prs_models.py" suggestion when absent.
- **New tables** `prs_scores`, `prs_models` (+ optional `prs_distributions`).
- **mcp.spec.md §8/§9/§10/§17** — move PRS (local raw score) from out-of-scope-B into a
  scoped tool + resource; keep the **external GWAS-Catalog-derivation** path deferred
  (§17.A), and keep PRS **distribution generation** out (§17.C — we only *use* a
  supplied distribution).

## Files in play

- `build_prs_models.py` (new) — PGS Catalog GRCh37-harmonised ingest + metadata +
  trait→topic mapping; documents the data footprint of ingesting all scores.
- `mcp_server/tools.py` — `polygenic_scores`; reuse `_alleles_match`/`_gt_alleles` and
  the position-join pattern; topic-validation error like the `order_by` whitelist.
- `mcp_server/resources.py` — `genome://prs/topics`.
- `mcp_server/schemas.py` — `RiskFactor`, `PrsOut`.
- `mcp_server/config.py` — `prs` source + `prs_db_path()`.
- `mcp.spec.md` §8/§9/§10/§17.

## Verification

- A small fixture model (3–4 variants, known weights, `weight_type='beta'`) over a
  fixture genome → `raw_score` equals the hand-computed `Σ weight·dosage`;
  strand-flipped effect alleles still dosed correctly; an `OR` fixture is summed in
  **log** space.
- A model variant absent from the genome → counted in `variants_total` but not
  `variants_used`; `coverage` reflects it; below `min_coverage` → flagged with
  `low_coverage`, never silently zero-imputed.
- No `prs_distributions` → `percentile=null` with `no_reference_distribution`; matches
  §17.B.
- `genome://prs/topics` returns only categories with ingested scores; an unknown
  `topics=["nonsense"]` → structured error naming the resource and listing valid topics
  (not an empty success).
- Two scores, one with a percentile and one without → default ordering puts the
  percentile one first, the null one after, `score_id`-stable across an `offset` page.

## Caveats / non-goals

- **Not clinical** (mcp.spec.md §17.C — informational only, not a medical device).
- PRS are **ancestry-specific**; a EUR-derived score on a non-EUR genome is poorly
  calibrated — surface `reference_population` + `ancestry_flag` ([[ancestry-frequencies]]).
- Raw scores without a distribution are **not interpretable as risk** — say so
  (`no_reference_distribution`) rather than implying meaning; this is why the default
  ordering separates the interpretable (percentile) block from the rest.
- No PRS **distribution generation** at query time (§17.C); we only *use* a distribution
  if one was built offline from a public reference panel and supplied in `prs_distributions`.
- No live PGS Catalog / GWAS Catalog calls at query time — all network access is the
  offline `build_prs_models.py` step (§17.A external path stays deferred).
