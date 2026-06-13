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
query time); §17.B notes the `prs_distributions` DB is absent → percentile `null`; and
§17.C lists PRS distribution generation as always-out. This spec is the **local-data**
version: ingest published PGS Catalog weight files into `data/` at build time (like
`snpedia.db` / `pubmed.sqlite`), and at query time compute the **raw score** by
position-join against the genome — **no external API call at query time.** It also
**builds `prs_distributions` offline** from a public reference panel (1000G), so a
percentile is normally available — this narrows §17.B/§17.C rather than living within
them (see Design step 5 and the scope note there). A score still returns `percentile=null`
when the panel has no distribution for it, never a fabricated number.

## Research — what public data can be factored in

| Source | What it gives us | How it's used | Why / caveat |
|---|---|---|---|
| **PGS Catalog** (EBI, open) | ~5,000+ **published, author-validated** scores across ~650 traits; per-score **harmonised scoring files in GRCh37 *and* GRCh38**; metadata (`trait_reported`, `trait_efo`, `variants_number`, `weight_type`, sample **ancestry distribution**, performance metrics) | **Primary source.** Ingest the **GRCh37-harmonised** scoring file per score → per-variant `(chrom,pos,effect_allele,other_allele,weight)`; ingest metadata per score | Curated and validated by the original authors — preferred over rolling our own from raw associations (Rule 6: pick the more-tested). GRCh37-harmonised files mean **no query-time liftover** and no build-time liftover for most scores |
| **PGS Catalog `trait_category`** (+ underlying GWAS-Catalog/EFO taxonomy) | A **closed, controlled** category vocabulary (~17 parents: Cancer, Cardiovascular disease, Cardiovascular measurement, Metabolic disorder, Immune system disorder, Neurological disorder, Digestive system disorder, Body measurement, Lipid or lipoprotein measurement, Haematological measurement, Inflammatory measurement, Liver enzyme measurement, Response to drug, Biological process, Other measurement, Other disease, Other trait) | **Source of truth = PGS Catalog's own `trait_category`** (same provider we ingest scores from → self-consistent, no second dependency, refreshed atomically with the score dump). A score can map to **>1** category (it can have multiple EFO traits), so categories are **many-to-many**. Backs the topics resource + the `topics` filter | PGS's categories are already aligned with the EBI/GWAS EFO parents, so we get that taxonomy **without** maintaining an EFO→category join ourselves. Controlled and finite → a good resource-backed enum the client must choose from |
| **1000 Genomes / HGDP** reference panels (public, downloadable genotypes) | The genotypes needed to **build an ancestry-stratified raw-score distribution** ourselves | **In-scope** build step (`build_prs_distributions.py`): run each scoring file over the panel → per-`(score_id, superpopulation)` distribution → percentile. The **only** way to get a percentile without access-controlled data | A percentile reference is **not a downloadable artifact** — it must be *computed* by scoring a cohort (what `pgsc_calc` does on the fly). PRS portability across ancestries is poor → distributions are **per reference-population** ([[ancestry-frequencies]]) |
| **UK Biobank / other biobank** percentile tables | Ready-made percentile reference distributions | Would populate `prs_distributions` if ever licensed | **Access-controlled, not public** → we cannot ship them; the public 1000G/HGDP build above is the substitute |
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
     weight_type TEXT,                   -- 'beta' | 'OR' | 'HR'
     variants_number INTEGER,            -- as published (the denominator)
     genome_build TEXT,                  -- 'GRCh37' after harmonisation
     ancestry_distribution TEXT          -- JSON: development-sample ancestry mix
   );
   CREATE TABLE prs_score_topics (        -- many-to-many: PGS trait_category
     score_id TEXT, topic TEXT,           -- a score can sit under >1 category
     PRIMARY KEY (score_id, topic)
   );
   CREATE TABLE prs_models (
     score_id TEXT, chrom TEXT, pos INTEGER,   -- GRCh37 (hm_chr / hm_pos)
     effect_allele TEXT, other_allele TEXT, weight REAL,
     PRIMARY KEY (score_id, chrom, pos)
   );
   -- populated in-scope by build_prs_distributions.py (step 5), per superpopulation:
   CREATE TABLE prs_distributions (
     score_id TEXT, reference_population TEXT,  -- EUR/AFR/EAS/SAS/AMR (1000G superpops)
     -- a quantile lattice (e.g. 1001 sorted percentile breakpoints) computed by
     -- scoring the panel; raw_score -> percentile is a binary search over it
     stats_json TEXT,
     panel TEXT, n INTEGER,                     -- provenance: '1000G', cohort size
     PRIMARY KEY (score_id, reference_population)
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
   fraction. `min_coverage` (default 0.9) is a single **drop** threshold: scores below
   it are excluded from the list (their coverage is too low for the raw score to mean
   anything). A separate **fixed** advisory bar (`LOW_COVERAGE = 0.95`) attaches a
   `low_coverage` caveat to scores that clear `min_coverage` but are still incomplete —
   so "dropped" and "flagged" are two distinct, non-overlapping behaviours, not one
   ambiguous knob. Missing variants are never imputed as dosage 0 (step 2).

4. **Percentile from the reference distribution.** With `prs_distributions` populated
   (step 5, in scope), map the raw score to a percentile by binary search over the
   matching `(score_id, reference_population)` quantile lattice. **Ancestry picks the
   reference**: pass `population` (from `infer_ancestry`) → use that superpopulation's
   distribution and set `ancestry_flag` when the score's development ancestry differs
   (a EUR-derived score read against an AFR genome is poorly calibrated,
   [[ancestry-frequencies]]). When no `population` is given, default to the score's
   majority development ancestry and say so. A score with **no** distribution row (panel
   coverage gap) still returns `percentile=null` with `no_reference_distribution` — never
   a fabricated percentile.

5. **Build the reference distribution from a public panel (in scope).**
   `build_prs_distributions.py` runs each ingested scoring file over the **1000 Genomes**
   panel (public genotypes; HGDP optional), grouped by the 1000G **superpopulation**
   labels, and stores a per-`(score_id, superpopulation)` quantile lattice in
   `prs_distributions`. This is a one-off **build artifact**, not query-time generation,
   and it is what turns the raw score into an interpretable percentile.

   > **Scope note (reverses a standing exclusion).** mcp.spec.md §17.C lists "PRS
   > distribution generation" as *always out*. This step **deliberately reverses that**,
   > on the rationale that an *offline build over a public reference panel* is a static
   > artifact (like `snpedia.db`), categorically different from *per-user, query-time*
   > distribution generation — which stays out. Amend §17.C to scope the exclusion to
   > query-time/per-user generation when this lands. Flagged rather than averaged
   > (Rule 6).

## Topics (resource-backed, the client is steered to use them)

PGS Catalog's `trait_category` (the `prs_score_topics` join — a score may have several)
is the filter axis. It is a **closed controlled vocabulary**, so it is exposed as a
**resource** and the tool **validates against it** — three layers of steering, only the
last of which is enforceable (MCP topic enums are advisory; a validation error is not):

1. **Resource `genome://prs/topics`** — the authoritative list. Returns
   `{ total, topics: [{ topic, score_count, example_traits:[…] }] }`, derived live via
   `SELECT topic, count(DISTINCT score_id) … FROM prs_score_topics GROUP BY topic` (only
   topics that actually have ingested scores appear — no dead options). Same
   `_emit_resource` + `_cap_list` plumbing as `genome://mesh`. The `topics` filter is a
   **membership** match: a score is returned when **any** of its categories is in the
   requested set (`WHERE topic IN (…)` over the join).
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
    score_id, trait_reported, trait_efo, topics: [str], weight_type,
    raw_score, variants_used, variants_total, coverage,
    percentile | null, reference_population | null,
    ancestry_flag | null,        # "reference_population_mismatch" when applicable
    caveats: [str]               # e.g. "low_coverage", "no_reference_distribution"
  }
  ```

  - `topics` filters by category — **membership** match (a score with any matching
    category is kept), validated against `genome://prs/topics`; `score_id` / `trait`
    narrow to one score / trait (a one-item list — the by-id path).
  - `min_coverage` (default 0.9) **drops** scores below it; a fixed `LOW_COVERAGE=0.95`
    bar **flags** (not drops) the rest as `low_coverage` — two distinct behaviours.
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
- **New tables** `prs_scores`, `prs_score_topics`, `prs_models`, `prs_distributions`
  (all in scope).
- **mcp.spec.md §8/§9/§10/§17** — move PRS (local raw score **+ percentile**) from
  out-of-scope-B into a scoped tool + resource; keep the **external
  GWAS-Catalog-derivation** path deferred (§17.A); and **narrow §17.C** so the
  always-out exclusion covers only *query-time/per-user* distribution generation — the
  offline `build_prs_distributions.py` panel build is now in scope (see Design step 5).

## Files in play

- `build_prs_models.py` (new) — PGS Catalog GRCh37-harmonised ingest + metadata +
  trait→topic mapping; documents the data footprint of ingesting all scores.
- `build_prs_distributions.py` (new) — score the 1000G panel per superpopulation →
  `prs_distributions` quantile lattices (the percentile reference).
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
  `variants_used`; `coverage` reflects it; never silently zero-imputed. A score below
  `min_coverage` is **dropped**; one between `min_coverage` and `LOW_COVERAGE` is **kept
  with** `low_coverage` — verify both, distinctly.
- `build_prs_distributions.py` over a fixture panel → a known raw score maps to the
  hand-computed percentile (e.g. the panel median → ~50th); the right superpopulation
  lattice is selected for a given `population`.
- A `score_id` with no `prs_distributions` row → `percentile=null` with
  `no_reference_distribution` (panel gap), never fabricated.
- `genome://prs/topics` returns only categories with ingested scores; an unknown
  `topics=["nonsense"]` → structured error naming the resource and listing valid topics
  (not an empty success).
- Two scores, one with a percentile and one without → default ordering puts the
  percentile one first, the null one after, `score_id`-stable across an `offset` page.

## Potential improvements (not in scope for the first build)

- **Best-per-trait collapse.** "All scores" means a popular trait (CAD, T2D) appears as
  many near-duplicate `RiskFactor`s. The `topics` filter + pagination tame this *across*
  traits but not *within* one. A later opt-in `best_per_trait` flag could collapse a
  trait's scores to one lead `RiskFactor` (proposed rule: **highest coverage** per
  `trait_efo`, with the folded `score_id`s named in a note — modelled on the existing
  LD-clump collapse, `_collapse_clumps`). **Deliberately deferred:** the first build
  returns all scores, ordered and paginated; revisit only if the redundancy proves
  unwieldy in practice.

## Resolved decisions

- **Topic source of truth → PGS Catalog `trait_category`.** Use the catalog's own
  categories (same provider as the scores → self-consistent, no second dependency,
  refreshed with the dump), not a self-maintained EFO→category join off the GWAS
  diagram. Because a score can carry several categories, topics are stored many-to-many
  (`prs_score_topics`) and the filter is a membership match (above).

## Caveats / non-goals

- **Not clinical** (mcp.spec.md §17.C — informational only, not a medical device).
- PRS are **ancestry-specific**; a EUR-derived score on a non-EUR genome is poorly
  calibrated — surface `reference_population` + `ancestry_flag` ([[ancestry-frequencies]]).
- Raw scores for a score whose panel distribution is missing are **not interpretable as
  risk** — say so (`no_reference_distribution`) rather than implying meaning; the default
  ordering keeps those out of the interpretable (percentile) block.
- **Percentile is relative to the reference panel** (1000G), not an absolute or clinical
  risk; a 90th-percentile PRS is "high vs this panel," not a diagnosis. Informational
  only, not a medical device (§17.C).
- No PRS **distribution generation at query time / per user** (§17.C, as narrowed) — the
  panel build is offline and static; query time only *reads* `prs_distributions`.
- No live PGS Catalog / GWAS Catalog / panel calls at query time — all network access is
  the offline `build_prs_models.py` + `build_prs_distributions.py` steps (§17.A external
  path stays deferred).
