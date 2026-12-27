# Spec: Polygenic (PRS) scoring

Status: **implemented.** Source: `improvements.spec.md` B, superseding the v2
single-trait sketch. Ships `build_prs_models.py` + `build_prs_distributions.py`, the
`prs` data source (`mcp_server/config.py`), `RiskFactor`/`PrsOut` (`schemas.py`), the
`polygenic_scores` tool (`polygenic_scores.py`, registered in `tools.py`) and directional dosage helper (`scoring.py`), the
`genome://prs/topics` resource (`resources.py`), a server-instructions line (`app.py`),
and `tests/test_prs.py`. Scoring reuses `genotypes.gt_alleles`, `genotypes.COMPLEMENT`
and the position-join pattern that `findings.carried_genotypes` uses through
`genotype_calls.resolved_genotypes`. A directional helper computes effect-allele
*dosage* (Design step 2).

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

**weight_type matters (correctness).** PGS files declare `weight_type`, on two scales:
- **additive (sum directly):** `beta`, and the already-log-transformed ratios
  `log(OR)`/`ln(OR)`/`log(HR)` — their `effect_weight` column is *already* log-space, so
  re-applying `log()` would be a double-log bug. Most odds-/hazard-ratio disease scores
  (CAD, T2D, stroke, cancers) are published as `log(OR)`, so accepting these is what makes
  disease PRS ingestable at all.
- **raw ratio (log-transform first):** bare `OR`/`HR` — a per-allele odds/hazard ratio
  log-transformed before summing.

Mixing the scales silently is a real bug; the model row carries `weight_type` and the
scorer log-transforms **only the bare `OR`/`HR`** tokens — the additive scales fall
through and are summed as-is. Stored, not inferred. Scores whose `weight_type` is none of
`{beta, OR, HR, log(OR), ln(OR), log(HR)}` (e.g. `NR`/missing, or custom scales like
`metaGRS`/`Dosage`) are **skipped at build** and logged — we never guess the scale.

## Design

1. **Ingest published score files (build time).** `build_prs_models.py` ingests PGS
   Catalog **GRCh37-harmonised** scoring files + per-score metadata (downloaded
   out-of-band — see "Production DB build") into a new `data/prs.db`:

   ```sql
   CREATE TABLE prs_scores (
     score_id TEXT PRIMARY KEY,          -- PGSxxxxxx
     trait_reported TEXT, trait_efo TEXT,
     weight_type TEXT,                   -- additive: 'beta'|'log(OR)'|'ln(OR)'|'log(HR)'; raw: 'OR'|'HR'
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
     ref_allele TEXT
   );
   CREATE INDEX idx_prs_models_score ON prs_models(score_id,chrom,pos);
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

2. **Precompute by position.** Resolve each mapped GRCh37 model position against
   the genome. For each model variant compute the **effect-allele dosage** — the *count* of
   `effect_allele` copies (0/1/2), strand-aware: reuse `genotypes.gt_alleles` to read the called
   alleles and the `genotypes.COMPLEMENT` complement to strand-normalise, in a **new directional dosage
   helper**. `_alleles_match` is an unordered-pair *equality* test, not a per-allele
   count, so it is **not** reused here. **Palindromic SNPs (A/T, C/G) can't be
   strand-resolved by complement alone**, so they are aligned by effect-allele frequency
   or flagged (`palindromic`), never silently mis-dosed. Apply `weight_type`
   (`OR`/`HR` → `log(weight)`) and sum `Σ wᵢ · dosageᵢ`.

   **Allele-matching rules (`scoring.effect_dosage`, shared by genome and panel).** PGS Catalog
   `other_allele` is not always one allele: it can be a multi-allelic set (`C/A`, `C,A`),
   equal to `effect_allele`, or NULL. An `other` equal to `effect` is dropped (no
   information), so `A`/`A` is the missing case.
   - **Other set O** (one or more alleles): same strand if every called allele ∈
     {effect} ∪ O → count effect; else opposite strand if every called allele ∈ the
     complements and the site is not palindromic → count complement(effect); else no
     match. *Palindromic* = complement(effect) ∈ O; scored on the reported strand and
     flagged.
   - **Other missing**: never guess across strands. A called allele of a different length
     than effect → no match; call contains effect → count it; call contains
     complement(effect) (could be effect on the other strand) → no match; otherwise 0.
   - **Record kind**: the call's own VCF record (REF/ALT) must be the same kind as the
     model — an indel model (alleles differ in length; with other missing, len(effect) >
     1) only matches an indel record, a SNV/MNV model only a non-indel record. Stops e.g.
     effect `G` / other `GC` counting the `G` of a `C>G` SNV call, or a SNP matching an
     indel record's anchor base.

   **What supports a contribution?** `scoring.score_evidence` assigns each
   mapped model row one category. `scoring.site_evidence` resolves explicit
   diploid calls first. Concordant duplicates count once. An unused split ALT
   can coexist with a different called ALT. A competing call, a no-call, a
   haploid call or an incompatible record cannot be rescued by coverage.

   | Category | Rule for the raw sum | Counts toward coverage |
   |---|---|---|
   | `observed` | Use the resolved genotype, including an explicit `0/0`. | Yes |
   | `supplied_reference` | An absent record lies in a supplied callable interval and the model has a compatible panel reference. Use the dosage of (REF, REF). | Yes |
   | `assumed` | With no track or only estimated callable depth, use that same reference dosage for an absent record with a compatible panel reference. | No |
   | `imputed` | If no dosage resolves, use twice the catalog or panel frequency. A known frequency of zero is valid. | No |
   | `unusable` | Without a usable frequency or with an invalid ratio weight, the term adds zero. After a panel build this includes every row that the panel lacks, whatever the genome reads there. | No |

   When REF is the effect allele, a reference pair contributes two copies.
   An assumed pair preserves this arithmetic even though neither a large
   variant count nor an estimated interval establishes a measured call.
   `estimated` counts absent sites in estimated callable intervals separately.
   `filtered`, `no_coverage` and `unresolved_split` describe subsets of
   imputed or unusable rows. These details never add to the number mapped.
   A track gap, a missing chromosome or low depth counts as `no_coverage`.
   A called deletion from upstream that covers the site outranks its depth.
   No reference pair remains, so the row is imputed like one with an
   incompatible record.

   Uploads retain PASS rows. For a compatible direct database, disregard
   explicitly failed rows. A failed-only site remains filtered even inside a
   callable interval. A retained genotype at the same position must still
   resolve independently. Older direct databases may lack FILTER metadata
   (`NULL`, blank or `.`). A resolved explicit call still counts as observed
   and also increments `unknown_filter`. A caveat and note report the missing
   metadata. Conflicting retained records cannot become reference calls.

   **Supplying coverage.** Include a matching coverage BED with the VCF in
   the upload. For example, `chr3<TAB>4<TAB>5<TAB>callable` covers position 5
   on chromosome 3. Use intervals derived from the same sample and assembly,
   for example from mosdepth on its aligned reads. The importer masks failed
   calls in the raw VCF. `coverage.build_coverage_lookup` snapshots intervals
   with their recorded source. It preserves those masks and distinguishes a
   provided track from depth interpolated between VCF rows.

   **Imputation frequency (calibration fix 2).** `effect_allele_freq` is NULL for ~98% of
   catalog rows, so mean-imputation on both sides was dosage 0 — wrong wherever the
   effect allele is common. `build_prs_distributions.py --fill-eaf` (with `--population
   EUR --force`) imputes such in-panel rows at the **panel's own effect-allele frequency**
   (mean matched dosage / 2 over that population's samples) and persists it into a
   **separate column `prs_models.panel_eaf`** (rows without a catalog frequency; keyed on
   chrom, pos, effect and other allele). Every imputing reader — panel build and genome
   precompute — uses `COALESCE(effect_allele_freq, panel_eaf)` (`prs_store.freq_expr`),
   so the genome is imputed with the **same number** the panel used. The separate column
   is provenance: catalog values are never touched, and a later rebuild (e.g. a new
   panel, backlog `prs-high-coverage-panel`) clears and refreshes every panel value.

   **Rows that the panel lacks.** If the catalog names no frequency and no panel
   sample can be scored, the row stays NULL and adds zero to every panel sample.
   It must add zero to the genome as well, or the genome's own copies shift only
   the genome. Measured on 503 real EUR haplotype pairs with 640 positive weights:
   with 1% such rows 22% of the people landed in a tail instead of 10%, and half
   of these tails were wrong. With 5% such rows it was 84%, and 94% were wrong.
   `score_evidence(compared=True)` counts such a row as `unusable`. It lowers
   coverage since the published model contains it. The panel leaves the row out
   for everyone and stays complete. This holds for scores with a distribution
   from the current `--fill-eaf` build (`prs_store.compared_scores`). A score
   imported later keeps its observed sum and has no percentile yet.

   **Version gate.** A successful `--fill-eaf` run rebuilds every distribution and stamps
   `prs_meta.distributions_version = scoring.SCORING_VERSION` (version 6). A single SQLite transaction publishes
   the distributions, reference alleles, panel frequencies and stamp together. A failed
   rebuild preserves the prior complete artifact. An initial failed fill remains unstamped. The tool serves
   percentiles only from stamped distributions; otherwise it returns `percentile=null`
   with a `reference_distribution_outdated` caveat. Measured on a real genome, new
   scoring code against unrebuilt distributions was far worse calibrated (26.5% of
   random scores extreme vs 9% before), so deploying code before data must fail safe.
   Because a withheld percentile removes a score from every `discover` lens that ranks on
   one, the gate must also be **audible**: `_discover_prs` emits a note counting the
   withheld scores, naming `build_prs_distributions.py --fill-eaf` as the fix and saying
   raw scores and coverage still hold. It is a degradation note, not a `_shortfall` one,
   so `highlights` — which loses its PRS items to the same cause — carries it too;
   `actionable` does not, because `_ACTIONABLE_SOURCES` has no PRS source and so loses
   nothing. When the withheld percentiles are why the lens is empty, the "no candidates"
   reason names that instead of "no trait in a tail" (Rule 11: never a silent
   measured-looking negative).

3. **Check eligibility before ranking.** `scoring.rank_eligibility` uses
   `variants_used = observed + supplied_reference` and divides by the
   published `variants_number`. A catalog row lost during harmonisation
   remains in the denominator. The five category counts must sum to
   `variants_mapped`, which cannot exceed the published count. An invalid or
   missing denominator, inconsistent counts, zero support or **less than 90%
   supported coverage** withholds the percentile. Compare counts before any
   display rounding. Exactly 90% qualifies if the panel is current and usable.

   The caller's `min_coverage` filter defaults to 0.0 so raw results, reasons
   and counts remain inspectable. Raising it can remove results. Lowering it
   never enables a rank. The stricter `low_coverage` caveat still applies below
   95%. Even a ranked mixed model can depend on assumed or imputed terms.
   A threshold on sites says nothing about the share of total weight held by
   those terms.

   **Availability example.** The 22-autosome synthetic control in
   [test_review_prs.py](../../tests/test_review_prs.py) has 2,200 model sites.
   Its variant-only representation retains 440 calls and omits 1,760 reference
   calls. Supported coverage falls from 100% to 20%, so the one eligible
   rank is lost. A supplied callable BED restores 100% support and the 50th
   percentile. The raw sum is 1,980 in all three cases. This fixture measures
   the trade-off for one constructed score. Population-wide availability
   depends on the upload and model.

   **Public interpretation.** `rank_withheld_reason` reports
   `invalid_denominator`, `inconsistent_counts`, `no_support` or
   `insufficient_support`. With zero support, a single cause covering the
   entire mapped model is named more specifically as `estimated_coverage`,
   `filtered`, `no_coverage` or `unresolved_split`. An unsupported score
   carries `unsupported_rank` and stays outside trait selection.
   Coverage is null for an invalid denominator or inconsistent published
   count. With sufficient support, a missing or outdated panel gives
   `no_reference_distribution` or `reference_distribution_outdated`.
   Every withheld score has null percentile and reference population.

4. **Percentile from the reference distribution.** With `prs_distributions` populated
   (step 5, in scope), map the raw score to a percentile by binary search over the
   matching `(score_id, reference_population)` quantile lattice. The percentile
   counts each strictly lower sample plus half of each tie, divided by the number
   of lattice entries and multiplied by 100. Values within eight units in the
   last place at the scale of the summed absolute contributions count as ties
   to allow for summation order and cancellation. There is no fixed absolute
   tolerance for small scores. A constant panel tied with the sample
   gives 50. Only scores strictly below its minimum or above its maximum give
   0 or 100. For in-range ranks, round to one decimal within 0.1–99.9. Empty
   panels provide no percentile. Only apply this calculation to eligible
   scores. Use the requested panel when available. Otherwise select the
   largest available panel and flag a mismatch if the caller specified a
   population. With no valid panel, return `percentile=null` and
   `no_reference_distribution`. Recompute the decision for each panel.
   When the coverage track was estimated from the variant file, mark scores
   with `estimated_coverage` and cap their discovery grade at C. Interpolated
   depth can leave gaps in the evidence for individual sites.
   An extreme percentile (≤1 or ≥99) on a **reference-allele-dominated** score (effect
   allele == REF at ≥95% of in-panel sites, `ref_frac` in `prs_precomputed`) carries a
   `platform_sensitive` caveat, with or without a coverage track; the percentile itself
   is left unchanged. Such a score is effectively an ALT-allele count, and systematic
   calling differences between the user's platform (e.g. 30x DeepVariant) and the
   low-coverage 1000G phase-3 panel shift it: on a real 30x WGS (ancestry confirmed EUR)
   random-orientation scores over the same sites were calibrated, but this class was
   extreme 37% of the time vs 18%, all toward low ALT burden. Catalog `ref_frac` is
   bimodal (368 of 2,697 scores ≥0.95, only 11 in 0.7–0.95), so the threshold sits in
   the gap. The proper fix is a high-coverage panel — backlog spec
   `prs-high-coverage-panel`.

   **Check stability before trait selection.** The
   [provisional policy](../plans/evidence-policy.md#2-prs-rank-and-promotion)
   fixes observed and supplied reference dosages. Supplied evidence remains
   inference. Each assumed, imputed or unusable term can take zero, one or
   two effect copies independently. In scoring units its contribution lies
   between `min(0, 2w)` and `max(0, 2w)`. For a row that the panel lacks the
   copies of the panel samples are unread too, so it lies between `-2|w|` and
   `2|w|`. Missing published terms, unknown units, invalid weights and
   nonfinite bounds prevent selection.

   **Up to five unread weights** (`FEW_TERMS`): check every completion.
   **More than five:** check the likely range. The range of all completions
   grows with the number of unread weights, the error of their sum only with
   its root. At 1% unread weights the full range kept 24% of the tails for 645
   weights, 5% for 26,884 and 1% for 60,488. That favored small scores over
   larger ones. The likely range kept 29, 51 and 43%, and none of these tails
   was wrong. It is

   `mean ± (3 · max(sd, share · panel_sd) + largest)`

   - `mean` is the sum with twice the frequency for each unread weight.
   - `sd` is the deviation of the unread part for independent sites, from
     `2f(1-f)w²` per weight. A weight without a frequency takes the mean value
     per `w²` of the rows that have one.
   - `share` is `sd` over the deviation of the whole model calculated the same
     way. `panel_sd` is half the distance between the 16th and 84th percentile
     of the panel. Neighboring sites are inherited together. Without this
     calibration the range held the true sum in only 60 to 89% of the cases
     when the gaps of a large model were clustered.
   - `largest` is the largest unread `|w|`. A carrier of a rare allele lies far
     outside its small deviation.

   The range always includes the raw sum and never exceeds all completions.
   Without any known frequency only the range of all completions remains.
   `Bounds.near` applies the range per panel, both for the class and for the
   flags of extreme ranks. These figures come from 503 EUR members of 1000
   Genomes on chromosomes 21 and 22 with simulated weights and gaps.

   Add the two extreme contributions in model order and separately add
   bounds on their absolute values. Rounded addition is monotone, so these
   bounds survive cancellation. With a fixed tie tolerance, the two
   endpoint ranks bound the whole range. When tolerance can
   change, replay all completions for models of at most 256 rows with
   at most five unresolved nonzero weights. Otherwise bound each end
   of the tie window independently. For sum bounds `[l,h]` and tolerance
   bounds `[a,b]`, the left search key lies in `[l-b,h-a]` and the right
   key in `[l+a,h+b]`. Both counts and the displayed midrank are monotone
   in these keys. A proof must keep the original class throughout, including
   ties at the inclusive lower and upper cutoffs. An inconclusive large
   case stays excluded as `stability_unproved`.

   Apply the existing extreme-rank reference flags using unrounded
   `ref_frac`. At ≤1 or ≥99, a fraction of at least 0.30 without supplied
   coverage excludes the score as `homref_sensitive`. The 0.95 platform
   flag caps grade at C. Unregistered caveats block selection.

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
  = None, trait: str | None = None, min_coverage: float = 0.0, population: str | None =
  None, order_by: str = "percentile_then_coverage", limit: int = 25, offset: int = 0,
  best_per_trait: bool = False)` → `PrsOut`. Returns ordered `RiskFactor` records,
  including raw results for which a rank has been withheld.

  ```
  PrsOut { total_matches, ranked_excluded, factors: [RiskFactor], notes, next, truncated, truncation }   # Capped
  RiskFactor {
    score_id, trait_reported, trait_efo, topics: [str], weight_type,
    raw_score,
    variants_used, variants_mapped, variants_total | null, coverage | null,
    evidence: { observed, supplied_reference, assumed, imputed, unusable,
                estimated, filtered, no_coverage, unresolved_split, unknown_filter },
    rank_withheld_reason | null, selection_eligible, selection_excluded_reason | null,
    # variants_total = published variants_number
    # variants_used = observed + supplied_reference
    percentile | null, reference_population | null,
    ancestry_flag | null,        # "reference_population_mismatch" when applicable
    caveats: [str]               # e.g. "low_coverage", "no_reference_distribution", "palindromic",
                                 # "homref_sensitive", "platform_sensitive"
  }
  ```

  - `topics` filters by category — **membership** match (a score with any matching
    category is kept), validated against `genome://prs/topics`. `score_id` narrows to one
    score (the by-id path); `trait` matches `trait_efo` (the stable EFO id —
    `trait_reported` is display-only) and may select **several** scores.
  - `min_coverage` (default 0.0) filters by supported fraction. Step 3 sets
    the independent eligibility threshold and the stricter coverage caveat.
  - Uncollapsed results retain supported ranks including excluded scores.
    `ranked_excluded` counts them across the query before paging. See
    `selection_excluded_reason` for `rank_withheld`, `unmapped_weights`,
    `unknown_bounds`, `unstable_class`, `stability_unproved`,
    `homref_sensitive`, `panel_tail_unproved`, `ambiguous_population` or `unknown_caveat`. A missing decision cannot
    authorize selection. Inspect the uncollapsed factors for range warnings,
    counts and withholding details.
  - With `best_per_trait=True`, discovery and the score tool use the same
    eligible group. Keep the highest grade, then the greatest exact fraction
    `variants_used / variants_total`, then the lowest score ID. This comparison
    uses integer counts. The displayed `coverage` stays rounded to four decimal
    places and the uncollapsed ordering stays unchanged. Count only eligible
    siblings in `other_scores_for_trait`. Equal best grade and coverage across
    opposite tails suppress the directional headline. `disputed_traits` counts
    these groups before pagination. Raw details include all contenders. When
    artifact flags can change across completions, compare each contender’s
    possible grade to the best assured grade and coverage before breaking ties.
    A group with no eligible score disappears. The summary preserves raw
    percentile and withholding counts and reports
    `polygenic_scores_ranked_excluded` for the default panel separately.
    This count is null when scores are unavailable.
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
  `allelefrequency_effect`) → `prs_models` rows. Harmonised files require both
  target coordinates, with no row-level fallback to the original build. Native
  files must declare GRCh37 or hg19. Report discarded rows by score and retain
  the published total for coverage, falling back to the input row count.
  Drop rows flagged `is_dominant`, `is_recessive` or `is_interaction` in the
  same way. The sum adds weight times copies. A dominant weight counts once
  for one or two copies, a recessive one only for two, and an interaction
  needs several sites. No column stores this, so such rows used to count
  twice or at the wrong genotype. A catalog imported before this rule needs
  a fresh import. `--incremental` skips scores that are already present.
  **Skip whole scores** whose
  `weight_type ∉ {beta, OR, HR, log(OR), ln(OR), log(HR)}` (logged). `variants_number` is
  stored as published (the coverage denominator).
- **Model identity.** Preserve additive terms at the same coordinate, including contig
  aliases. Each imported score stores a SHA-256 digest of its decompressed UTF-8 input.
  A matching ID can resume only with the same digest. Streaming completion markers
  carry this digest. A legacy position-keyed catalog requires reimport from the
  original sources before a reference fill.
- **Safe resume.** Both importers commit metadata, topic links and weights in
  one transaction per score. They name the model columns so imports also work
  after `--fill-eaf` adds `panel_eaf`. A score with no weights is incomplete even
  if a legacy done marker exists. Reload these scores from their source files.
  Compare any declared row count with the source rows before harmonisation
  losses. Defer short rows and incomplete files. Incremental plain-text
  imports also require a terminating newline since a truncated last number
  can be valid on its own. Gzip files have their own completeness check.
  Missing or invalid effect frequencies use panel fallback. The streaming
  importer returns 3 for download failures and deferred files. Replace any
  corrupt cached download before retrying or remove it to fetch a fresh copy.
  For catalogs built with the former cross-build fallback, rebuild from the
  original harmonised files, then regenerate the panel distributions and genome
  precomputes. Incremental mode cannot identify incorrect coordinates in already
  imported models.
- **Indexes:** `prs_models(chrom,pos)` (the query-time join) and `prs_score_topics(topic)`
  (the resource + filter).
- **CLI:** `--scores-dir DIR`, `-o/--output data/prs.db`, `--force`.

### `build_prs_distributions.py` → `prs_distributions`

- **Panel evidence (since version 5).** A fully observed panel of at most 1,001 members stores
  `{"lattice": [...], "complete": true}`. The sample count must match the full array.
  A bare array may supply a displayed percentile only. It carries no
  evidence for promoting a tail. An older catalog withholds percentiles through
  the scoring-version gate. A sampled panel or one with unresolved calls stores a JSON
  object with the displayed `lattice` and full sorted `lower` and `upper` arrays. Each
  person contributes an interval from their own missing sites, before sorting. With up to
  five missing sites it holds every completion. With more it is the raw sum
  `± 3·√(Σw²/2)` within all completions, where `w²/2` is the largest variance of a
  dosage. Count the missing sites over all regions before choosing. Rows left out for
  everyone (design step 2) are not missing calls.
  Selection requires the displayed direction throughout both the complete panel and
  the sampled panel, across supported target completions. A tied-largest fallback
  population uses lexical population order for display. Disagreement across the tied
  populations blocks directional selection unless the caller requests a valid population.
  Each native fill installs SQLite triggers that mark changed models. A genome refresh
  keeps their raw details visible and withholds the previous reference until a panel rebuild.
  Dropping the native publication guards invalidates the version check.
- **Numerical pilot.** The binary64 scoring and partition merge are still in service.
  The development-only integer accumulator in `tests/bench_rank.py` preserves exact
  products of the imported binary numbers, merges totals in any order, and rounds once.
  Native partition-dependent discrepancies on long sums remain a release blocker pending
  the measured pilot and the ensuing numerical migration.
- **Inputs (local):** the built `data/prs.db` (`--prs-db`), a 1000 Genomes **GRCh37**
  genotype panel (`--panel`, VCF/plink) and its sample→superpopulation map (`--samples`)
  — all downloaded out-of-band.
- **Dosage:** each biallelic panel site's three genotypes are scored once with the shared
  `scoring.effect_dosage` (passing the panel record's REF/ALT) and mapped over the samples, so
  every orientation — incl. multi-allelic/missing `other_allele` — is vectorised and
  identical to the genome path. Only complete diploid genotypes contribute.
  Multi-allelic and indel panel records are scored per sample. For split rows,
  a called allele takes precedence over a reference genotype for another ALT.
  Conflicting or incomplete calls are imputed on both sides. Both builders
  match contig aliases, keep all stored model weights and persist frequencies
  under the stored catalog label. A reference allele is stored per position
  and model allele pair only when that model could score the panel record as
  a diploid reference call. A deletion anchored at a SNP cannot establish
  its reference genotype. Selected symbolic alleles are imputed.
  A fill build checks for distinct sample names and a population meeting
  the minimum sample count before clearing the previous distributions.
  A plain build that writes distributions invalidates an old fill stamp.
  A cached population subset is reusable only while its input VCF and sample
  map are unchanged. Version 3 requires a fresh `--fill-eaf` build and clears
  both reference alleles and frequencies for sites dropped from the new panel.
- **Per `(score_id, superpopulation)`:** score every panel sample with the *same*
  directional dosage + mean-imputation as query time (`2·effect_allele_freq` where the
  panel lacks a variant for that sample), collect the raw scores, and store a quantile
  lattice (e.g. 1001 sorted breakpoints) as `stats_json` with `panel`/`n` provenance.
  Resumable: skip `(score_id, superpopulation)` rows already present unless `--force`.
- **CLI:** `--prs-db data/prs.db`, `--panel`, `--samples`, `--force`; `--fill-eaf`
  (requires `--population` and `--force`) fills `panel_eaf` from the panel and stamps
  `prs_meta` (step 2, "Imputation frequency" / "Version gate").

### `build_prs_precomputed.py` → `prs_precomputed` (in the genome DB)

The original design scored **at query time** by position-join against the genome. That
does not survive dense/genome-wide scores: a topic/trait query materialises every matched
score's `prs_models` rows plus a genome lookup per position, which hangs the tool (it took
a session down in practice). Since a genome is fixed, the raw score per `score_id` is
fixed too. Precompute it once per genome. Queries read the small, complete
set of per-score results without another scan of the model sites.

- **Inputs.** Use the served `prs.db` (`--prs`, default `config.prs_db_path()`)
  and the genome (`--genome`, default `config.genome_db_path()`).
- **Calculation.** Read the genome's calls, coverage source, revision and
  intervals in one snapshot. Stream `prs_models` by score through
  `scoring.score_evidence`. Persist `score_id`, `raw_score`, `variants_used`,
  `variants_mapped`, `palindromic`, `ref_frac`, `abs_sum`, `catalog_sig`,
  `refresh_revision`, the ten `evidence` counts and a `stability` payload
  in `prs_precomputed`. A content checksum detects damage to the bounds
  or score fields. The refresh revision is checked independently against
  the completion record. These checks assume trusted database provenance.
  Percentiles, coverage, grading and ancestry caveats are computed at query time.
- **Publication.** Recheck the genome file identity, catalog signature and
  coverage stamps under the genome write lock. Abort on change. Publish
  all rows and one `prs_precompute_meta` record with `revision`, `catalog_sig`,
  `coverage_source`, `coverage_revision` and `score_count` in the same SQLite
  transaction. Every completed refresh receives a fresh UUID even when the
  catalog stays the same. A fresh `--if-stale` skip preserves the revision.
  Replacing the coverage track drops both tables in the track transaction.
- **Versions.** The signature includes device, inode, size, mtime and ctime,
  the same fields for a nonempty SQLite WAL, and `:v6:coverage6`. Coverage version 6 recomputes scores that read a
  deleted base as reference.
  Rebuild v5 and older reference catalogs from verified models and panel inputs, then
  regenerate genome caches. Stored variant summary statistics remain v4.
  PRS page policy revision 5 invalidates prior score, extremes and highlights
  continuations even when their score IDs and order are identical.
- **Query-time policy.** When catalog scores match, read the completion
  record and every cached row in a single snapshot. Validate the entire
  catalog ID set, signature, revision, track stamps and evidence counts,
  including scores outside the caller's filters. Recheck the catalog
  signature after the read. A missing, old, partial or inconsistent cache
  yields a `prs_precomputed` error and a refresh attempt. No ranks are
  served from that cache. The suggestion reports whether to wait for an
  active rebuild or retry and run the builder manually on repeated failure.
  A query matching no catalog scores stays empty. The private snapshot
  revision supports continuation checks without exposing it in the tool
  payload.
- **Automatic refresh.** Web startup and the stale query case above call
  `mcp_server.prs_refresh.refresh_prs_precompute()`. One background thread
  per genome path runs the builder with `--if-stale` in each process.
  Finishing workers remove their own entries, so a later trigger can retry.
  Both upload and background precompute allow six hours including lock
  wait. On timeout the supervisor kills and reaps the child. After a failed
  run it tries to acquire the writer lock without waiting. If a rollback
  journal remains, SQLite can then restore the last committed result.
  Web startup tries recovery before automatic selection, even without
  a catalog. An explicit `GENOME_DB` limits startup recovery to that file.
  An unreadable publication marker blocks automatic selection until it
  can be checked. The next trigger rechecks freshness, including
  a commit that completed just before timeout. The web worker treats PRS
  enrichment as optional. Keep-awake requests are best effort.
- **Writer contract.** Every writer takes an exclusive `flock` on
  `<genome>.prs-precompute.lock` beside the resolved genome before scoring
  and holds it through publication. The builder encodes literal paths in
  SQLite URIs so filenames containing `#`, `?` or `%` reach the intended
  database. Keep the lock file in place. The app user must be able to create
  or reopen it for writing. After waiting, `--if-stale` checks the complete
  catalog again. If the lock cannot be opened or acquired, only a read-only
  `--if-stale` check with a fresh cache and compatible genome can succeed.
- **CLI.** `--genome`, `--prs` and `--if-stale` select the inputs and skip
  policy. Exit 0 means rebuilt or verified fresh. With an existing genome,
  a missing catalog returns 2. A required write without a lock, an invalid
  upload schema or an input change at publication returns 1. See the
  [recovery procedure](../../DEPLOY.md#automatic-scoring-and-recovery).

Run order: `build_prs_models.py`, then `build_prs_distributions.py` (reads the former's
output), then — **per genome** — `build_prs_precomputed.py` (reads the catalog + that
genome). The first two are a prebuilt catalog artifact shipped like `data/snpedia.db`;
precompute is a per-genome step (run on upload / when the catalog changes), not CI-wired.

## Files in play

- `build_prs_models.py` (new) — PGS Catalog GRCh37-harmonised ingest + metadata +
  trait→topic mapping; **holds the shared `SCHEMA` constant** (imported by the fixture
  for shape parity); documents the data footprint of ingesting all scores.
- `build_prs_distributions.py` (new) — score the 1000G panel per superpopulation →
  `prs_distributions` quantile lattices (the percentile reference).
- `build_prs_precomputed.py` (new) — per-genome raw-score precompute → `prs_precomputed`
  in the genome DB. It uses `scoring.score_evidence` to precompute scores for the reader.
- `tests/` — fixture builder imports `build_prs_models.SCHEMA` (no hand-rolled DDL).
- `mcp_server/tools.py` registers the guarded `polygenic_scores` adapter.
  `mcp_server/polygenic_scores.py` validates topics and reads scores. Summary and
  discovery call its `read_scores` operation without adding navigation hints.
- `mcp_server/scoring.py` owns dosage, raw scores, percentile ranks and the scoring version.
- `mcp_server/genotypes.py` decodes calls and supplies the complement map.
- `mcp_server/coverage.py` provides chromosome keys and the callable interval lookup.
- `mcp_server/prs_store.py` owns the cache signature, projection, frequency SQL and freshness checks.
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
- For a fictional one-site score at chr3 position 5, use effect G,
  reference A, frequency 0.8, weight 1 and a panel of one zero, eight
  ones and sixteen twos. An explicit `0/0` or supplied callable coverage
  at an absent site yields the second percentile. An explicit `0/1` yields
  the 20th. The missing, estimated, filtered, uncovered and conflicting
  controls have no rank. Verify counts, raw sums and both coverage filters
  in [ScoreTests](../../tests/test_decisions.py). Repeat these controls from
  [multipart upload through both MCP transports](../../tests/test_score_evidence.py),
  including discovery and summary counts.
- Compare the [independent exhaustive controls](../../tests/test_score_stability.py)
  with the reader, including signed tie windows, raw 43 versus observed 31,
  threshold neighbors, within-trait competition and both transports.
- Verify support just below, at and above 90%, including missing catalog
  rows and fractions that round to the same displayed value. Check that a
  callable interval cannot resolve an absent or ambiguous panel reference.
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
- **A raw score can contain assumptions.** The evidence counts let a reader
  distinguish measured calls, reference inference and fallback terms. A
  withheld percentile gives no evidence about the person's rank.
- No PRS **distribution generation at query time / per user** (§17.C, as narrowed) — the
  panel build is offline and static; query time only *reads* `prs_distributions`.
- No live PGS Catalog / GWAS Catalog / panel calls at query time — all network access is
  the offline `build_prs_models.py` + `build_prs_distributions.py` steps (§17.A external
  path stays deferred).
