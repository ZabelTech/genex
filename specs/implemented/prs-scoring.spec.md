# Spec: Polygenic (PRS) scoring

Status: **implemented.** Source: `improvements.spec.md` B, superseding the v2
single-trait sketch. Ships `build_prs_models.py` + `build_prs_distributions.py`, the
`prs` data source (`mcp_server/config.py`), `RiskFactor`/`PrsOut` (`schemas.py`), the
`polygenic_scores` tool + directional dosage helper (`tools.py`), the
`genome://prs/topics` resource (`resources.py`), a server-instructions line (`app.py`),
and `tests/test_prs.py`. Reuses the existing position-join + strand machinery
(`_gt_alleles` + the `_COMP` complement and the `snpedia_loci` position-join in
`_query_findings`); effect-allele *dosage* uses a new directional helper (Design step 2).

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
and the scorer log-transforms OR/HR weights. Stored, not inferred. Scores whose
`weight_type` is neither `beta`/`OR`/`HR` (e.g. `NR`/missing) are **skipped at build**
and logged — we never guess the scale.

## Design

1. **Ingest published score files (build time).** `build_prs_models.py` ingests PGS
   Catalog **GRCh37-harmonised** scoring files + per-score metadata (downloaded
   out-of-band — see "Production DB build") into a new `data/prs.db`:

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
     effect_allele_freq REAL,                  -- allelefrequency_effect; mean-imputation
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
   the unmappable `hm_match_*` failures). `variants_number` stays the **published** total
   (the coverage denominator, step 3); the rows that actually land in `prs_models` are the
   **mapped** set, so `variants_number − rows` is the harmonisation loss surfaced as
   `variants_total − variants_mapped`. Because we ingest the **already-GRCh37** file,
   query-time stays single-build GRCh37 — consistent with the `snpedia_loci` invariant;
   **the v2 sketch's build-time liftover is unnecessary** and dropped.

2. **Score at query time, by position.** Resolve all in-scope scores' model variants to
   the genome in **one bulk position-join** over the union of their GRCh37 positions (the
   `_query_findings` candidate pattern, `tools.py:1107-1129`), then aggregate per score —
   not 5,000 per-score loops (the no-filter call scores every model, so this is the hot
   path). For each model variant compute the **effect-allele dosage** — the *count* of
   `effect_allele` copies (0/1/2), strand-aware: reuse `_gt_alleles` to read the called
   alleles and the `_COMP` complement to strand-normalise, in a **new directional dosage
   helper**. `_alleles_match` is an unordered-pair *equality* test, not a per-allele
   count, so it is **not** reused here. **Palindromic SNPs (A/T, C/G) can't be
   strand-resolved by complement alone**, so they are aligned by effect-allele frequency
   or flagged (`palindromic`), never silently mis-dosed. Apply `weight_type`
   (`OR`/`HR` → `log(weight)`) and sum `Σ wᵢ · dosageᵢ`.

   **Missing variants are mean-imputed, not dropped (resolves the percentile-bias gap).**
   A mapped model variant the genome doesn't call is dosed at its **population expected
   dosage** `2 · effect_allele_freq` (the scoring file's `allelefrequency_effect`,
   panel-frequency fallback) — *not* 0 — so the user's score spans the **full mapped
   variant set** and is directly comparable to the panel distribution (step 5), which
   imputes identically. Observed-vs-imputed counts feed coverage (step 3); imputation is
   surfaced, never hidden as a real call.

3. **Report coverage honestly** (Rule 11; ties into mcp.spec.md §7.2 coverage track).
   `coverage = variants_used / variants_total`, where **`variants_total` is the published
   `variants_number`** (so coverage reflects *both* harmonisation loss and genome
   no-calls — the honest denominator) and `variants_used` is the count the genome
   actually **observed** (not imputed). `variants_mapped` (rows ingested into
   `prs_models`) is surfaced too, so the loss sources separate cleanly:
   `variants_total − variants_mapped` = harmonisation loss; `variants_mapped −
   variants_used` = mean-imputed no-calls. `min_coverage` (default 0.9) **drops** scores
   whose observed fraction is so low the (imputed) score rests mostly on population
   averages; a fixed `LOW_COVERAGE = 0.95` bar attaches a `low_coverage` caveat to the
   rest — two distinct, non-overlapping behaviours. The raw score still uses the imputed
   full set (step 2); coverage gates how far to trust it.

4. **Percentile from the reference distribution.** With `prs_distributions` populated
   (step 5, in scope), map the raw score to a percentile by binary search over the
   matching `(score_id, reference_population)` quantile lattice. Because the user's score
   and every panel score are computed over the **same mapped variant set with the same
   mean-imputation**, the percentile is **comparable** — no partial-vs-full bias;
   coverage stays a separate reliability signal. **Ancestry picks the reference**: pass
   `population` (from `infer_ancestry`) → use that superpopulation's distribution and set
   `ancestry_flag` when the score's development ancestry differs (a EUR-derived score read
   against an AFR genome is poorly calibrated, [[ancestry-frequencies]]). With no
   `population`, default to the score's majority development ancestry and say so. A score
   with **no** distribution row (panel coverage gap) returns `percentile=null` with
   `no_reference_distribution` — never a fabricated percentile.

5. **Build the reference distribution from a public panel (in scope).**
   `build_prs_distributions.py` runs each ingested scoring file over the **1000 Genomes**
   panel (public GRCh37 genotypes; HGDP optional), grouped by the 1000G **superpopulation**
   labels, and stores a per-`(score_id, superpopulation)` quantile lattice in
   `prs_distributions`. Panel samples missing a model variant are mean-imputed identically
   (same `effect_allele_freq`), so every sample — and the user at query time — is scored
   on the same full variant set; otherwise the percentile would compare unlike scores.
   This is a one-off **build artifact**, not query-time generation, and it is what turns
   the raw score into an interpretable percentile.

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
    raw_score,
    variants_used, variants_mapped, variants_total, coverage,
    # variants_total = published variants_number; variants_used = observed (non-imputed)
    percentile | null, reference_population | null,
    ancestry_flag | null,        # "reference_population_mismatch" when applicable
    caveats: [str]               # e.g. "low_coverage", "no_reference_distribution", "palindromic"
  }
  ```

  - `topics` filters by category — **membership** match (a score with any matching
    category is kept), validated against `genome://prs/topics`. `score_id` narrows to one
    score (the by-id path); `trait` matches `trait_efo` (the stable EFO id —
    `trait_reported` is display-only) and may select **several** scores.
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

## Production DB build (`data/prs.db`)

Both builders follow the repo's existing build-script conventions (cf.
`build_snpedia_db.py`): **stdlib + `sqlite3` only**, a `main(argv)` parsed with
`argparse`, `PRAGMA journal_mode=OFF` / `synchronous=OFF` for bulk load, idempotent via a
`--force` flag (else skip when the output exists), schema applied with `executescript`
(`DROP TABLE IF EXISTS` + `CREATE TABLE`), and indexes built after the inserts. Heavy
source data is **downloaded out-of-band** and the script ingests a **local path** — same
as snpedia's dump (`--dump`) — so the build is reproducible offline and the egress-locked
CI never fetches at build time.

**Single source of truth for the schema (fixture parity — the explicit ask).** The
`CREATE TABLE` DDL for all four tables lives in **one** module-level constant
`SCHEMA` in `build_prs_models.py`; the test-fixture builder **imports and runs that same
constant** instead of hand-rolling its own `CREATE TABLE`s, so a fixture can never drift
from the production shape. (The snpedia tests currently duplicate DDL by hand — exactly
the drift this avoids; centralised here deliberately, flagged not silently forked —
Rule 6.)

### `build_prs_models.py` → `prs_scores`, `prs_score_topics`, `prs_models`

- **Inputs (local):** a directory of PGS Catalog **GRCh37-harmonised** scoring files
  (`PGS*_hmPOS_GRCh37.txt.gz`) + per-score metadata (PGS Catalog bulk metadata / REST
  `trait_category`), fetched out-of-band from the PGS Catalog FTP/REST. A companion fetch
  helper (or a documented `curl`/`wget` recipe) downloads them; the build reads the local
  dir via `--scores-dir`.
- **Per file:** parse the `#`-prefixed header (`genome_build`, `variants_number`,
  `weight_type`, `trait_reported`, `trait_efo`) → one `prs_scores` row; map each
  `trait_efo` to its PGS `trait_category` → `prs_score_topics` rows (many-to-many). Parse
  the body columns (`hm_chr`, `hm_pos`, `effect_allele`, `other_allele`, `effect_weight`,
  `allelefrequency_effect`) → `prs_models` rows. Drop body rows whose harmonisation code
  is an `hm_match_*` failure; **skip whole scores** whose `weight_type ∉ {beta,OR,HR}`
  (logged). `variants_number` is stored as published (the coverage denominator).
- **Indexes:** `prs_models(chrom,pos)` (the query-time join) and `prs_score_topics(topic)`
  (the resource + filter).
- **CLI:** `--scores-dir DIR`, `-o/--output data/prs.db`, `--force`.

### `build_prs_distributions.py` → `prs_distributions`

- **Inputs (local):** the built `data/prs.db` (`--prs-db`), a 1000 Genomes **GRCh37**
  genotype panel (`--panel`, VCF/plink) and its sample→superpopulation map (`--samples`)
  — all downloaded out-of-band.
- **Per `(score_id, superpopulation)`:** score every panel sample with the *same*
  directional dosage + mean-imputation as query time (`2·effect_allele_freq` where the
  panel lacks a variant for that sample), collect the raw scores, and store a quantile
  lattice (e.g. 1001 sorted breakpoints) as `stats_json` with `panel`/`n` provenance.
  Resumable: skip `(score_id, superpopulation)` rows already present unless `--force`.
- **CLI:** `--prs-db data/prs.db`, `--panel`, `--samples`, `--force`.

Run order: `build_prs_models.py`, then `build_prs_distributions.py` (it reads the former's
output). Neither is wired into CI as a step — `data/prs.db` is a prebuilt artifact shipped
like `data/snpedia.db`.

## Files in play

- `build_prs_models.py` (new) — PGS Catalog GRCh37-harmonised ingest + metadata +
  trait→topic mapping; **holds the shared `SCHEMA` constant** (imported by the fixture
  for shape parity); documents the data footprint of ingesting all scores.
- `build_prs_distributions.py` (new) — score the 1000G panel per superpopulation →
  `prs_distributions` quantile lattices (the percentile reference).
- `tests/` — fixture builder imports `build_prs_models.SCHEMA` (no hand-rolled DDL).
- `mcp_server/tools.py` — `polygenic_scores`; reuse `_gt_alleles` + `_COMP` and the
  position-join pattern, plus a **new directional dosage helper** (not `_alleles_match`);
  topic-validation error like the `order_by` whitelist.
- `mcp_server/resources.py` — `genome://prs/topics`.
- `mcp_server/schemas.py` — `RiskFactor`, `PrsOut`.
- `mcp_server/config.py` — `prs` source + `prs_db_path()`.
- `mcp.spec.md` §8/§9/§10/§17.

## Verification

- A small fixture model (3–4 variants, known weights, `weight_type='beta'`) over a
  fixture genome → `raw_score` equals the hand-computed `Σ weight·dosage`;
  strand-flipped effect alleles dosed correctly via the directional helper (not
  `_alleles_match`); a palindromic (A/T) variant is frequency-aligned or `palindromic`-
  flagged, never silently mis-dosed; an `OR` fixture is summed in **log** space.
- A mapped variant absent from the genome → **mean-imputed** at `2·effect_allele_freq`
  (verify the imputed term is in `raw_score`, *not* 0); it is excluded from
  `variants_used` but counted in `variants_mapped`. `coverage` uses the published
  `variants_number`, so a score with harmonisation drops shows
  `variants_mapped < variants_total`. A score below `min_coverage` is **dropped**; one
  between `min_coverage` and `LOW_COVERAGE` is **kept with** `low_coverage` — verify both.
- `build_prs_distributions.py` over a fixture panel (with some samples missing a variant,
  mean-imputed identically) → a known raw score maps to the hand-computed percentile (the
  panel median → ~50th even with imputation); the right superpopulation lattice is
  selected for a given `population`.
- A `score_id` with no `prs_distributions` row → `percentile=null` with
  `no_reference_distribution` (panel gap), never fabricated.
- `genome://prs/topics` returns only categories with ingested scores; an unknown
  `topics=["nonsense"]` → structured error naming the resource and listing valid topics
  (not an empty success).
- Two scores, one with a percentile and one without → default ordering puts the
  percentile one first, the null one after, `score_id`-stable across an `offset` page.
- **Fixture parity:** the test fixture builds its `prs.db` from `build_prs_models.SCHEMA`
  (the same DDL prod uses), and a parity check asserts each table's `PRAGMA table_info`
  matches the build script's output — a fixture can't pass while diverging from prod shape.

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
- **Low coverage leans on imputation.** Missing variants are mean-imputed at the
  population expected dosage, so a low-`coverage` score's percentile rests largely on
  population averages rather than this genome — `low_coverage` flags it, and below
  `min_coverage` the score is dropped entirely. Imputation keeps the percentile
  *comparable*; it does not make a sparsely-covered score *reliable*.
- No PRS **distribution generation at query time / per user** (§17.C, as narrowed) — the
  panel build is offline and static; query time only *reads* `prs_distributions`.
- No live PGS Catalog / GWAS Catalog / panel calls at query time — all network access is
  the offline `build_prs_models.py` + `build_prs_distributions.py` steps (§17.A external
  path stays deferred).
