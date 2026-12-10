# Research: api-upgrades (S6)

Date: 2026-12-10. Worktree `/home/robert/genex-wt/api-upgrades`, branch `feat/api-upgrades`. Every PGS Catalog number
below was computed today from files fetched today (URLs and sha256 prefixes in §3). Every code statement cites
`file:line` in this worktree. Items I could not check are listed in §8.

## 1. Summary and recommendation

**Part 1a (best_per_trait).** Reuse the collapse `discover` already has: key `_trait_key` (tools.py:2717-2724), winner
= `min` over (grade order, -coverage, score_id) (tools.py:3032-3035). Add `best_per_trait: bool = False` at the end of
`polygenic_scores` / `_polygenic_scores` (positional callers at tools.py:1920, 2477, 3015). Collapse after the
`min_coverage` filter and before sort and paging (tools.py:1749-1750), so `total_matches` counts traits and offset
paging stays stable. Put the number of other scores for the trait on the kept factor. The catalog needs this: the
5,546 scores with an accepted weight type fall into 680 trait keys; 544 keys have more than one score; type 2 diabetes
(MONDO_0005148) has 215.

**Part 1b (validation).** Take it from the bulk CSV `pgs_all_metadata_performance_metrics.csv` (5,485,201 bytes),
joined to `pgs_all_metadata_evaluation_sample_sets.csv` (1,709,856 bytes) and `pgs_all_metadata_scores.csv` (4,327,946
bytes). The scores file gives each score's development publication (PGP), which tells external evaluations from
same-paper ones. Store **one row per evaluation (PPM)** in a `prs_performance` table: 24,088 rows, **3.1 MB** in a
VACUUMed prototype. Summarise per score at query time, because the person's population is only known then. The
validation block gives evaluation counts (total and external), the superpopulations evaluated, and one headline
evaluation: the person's ancestry first, then external, then the largest sample. The headline carries the metric's
verbatim name, estimate and CI, plus N, ancestry and PMID. Grade: keep B–D and never A. B needs at least one
catalogued evaluation in the person's superpopulation; otherwise the score is C with "evaluated only in <X>". Metric
values never set the grade. **Where the table lives is the main judgement call (J1).** Adding any table to `prs.db`
changes its size and mtime. That changes `catalog_sig` (config.py:63-69), which makes every genome's `prs_precomputed`
stale, so `polygenic_scores` raises (tools.py:1699-1704) until `build_prs_precomputed.py` is rerun for every genome.

**Part 2 (list_vocabulary).** Add a tool that returns what `_prs_topics` (resources.py:125-151) and `_mesh_vocabulary`
(resources.py:154-176) build. Call it `list_vocabulary(kind, contains=None, limit, offset)`, with a `Capped` output
model so `tool_guard` caps it and logs usage. The full MeSH list goes over the 50,000-char cap, so the tool needs
paging and a substring filter. The name is already in `INSTRUCTIONS` (app.py:46-47), so
`test_instructions_name_every_tool` passes as it stands.

**Part 3 (call confidence).** Most of the backlog spec is stale (§5). The data is already read: `_carried_genotypes`
selects `dp,gq` when they exist (tools.py:1153-1154) and returns the matched genome row in each pair
(tools.py:1186-1190). `_query_findings` throws the row away at tools.py:1202. Fix: add `call: CallQuality | None =
None` to `Finding`, reusing discover's model (schemas.py:398-402), and fill it from each pair with `_low_confidence`
(tools.py:2627-2630). Copy discover's column-presence guards (tools.py:2953-2956). Do not add filter parameters: the
`query_findings` description has 62 chars of budget left.

## 2. Part 1 code map (polygenic scores)

**Tool edge.** `polygenic_scores` is at tools.py:1753-1788. It validates `order_by` against `_PRS_ORDER` (1780-1781),
wraps a str topic in a list (1782-1783), clamps `limit` to 1..100 and `offset` to ≥0 (1784-1785), then calls
`_polygenic_scores_hooked` (1918-1928). That adds `next`: `infer_ancestry()` when no population is given and pop_freq
exists, and `discover(lens='polygenic_extremes'...)`.

**Worker `_polygenic_scores`** (tools.py:1646-1750):
- It opens `prs.db` read-only. It checks topics against `SELECT DISTINCT topic FROM prs_score_topics`; an unknown
  topic is a `GenoscopeError` whose suggestion names `genome://prs/topics` (1649-1657).
- Candidates come from `_prs_candidates` (1528-1549), filtered on `score_id`; on `trait`, as an exact ontology-id token
  in `trait_efo` or a case-insensitive substring of `trait_reported`; and on `topics`, through a join.
- Topics per score are read at 1662-1665. Distributions (`prs_distributions`: lattice JSON plus `n` per reference
  population) are read at 1666-1674, 900 ids per query via `_by_score` (1552-1557).
- Raw scores come from the **genome** DB's `prs_precomputed` where `catalog_sig = config.catalog_sig(prs_db_path)`
  (1682-1697); `ref_frac` is optional (1690-1691). If no matched score has a fresh precompute, the worker raises
  (1699-1704). A single score without one is skipped silently (1710-1711).
- Per factor (1706-1747): `total = variants_number or mapped`. Coverage is used/total, and a score below
  `min_coverage` is dropped (1715-1718). The percentile uses the caller's population lattice if present; otherwise the
  most-populated panel, plus `ancestry_flag="reference_population_mismatch"` when a population was given (1722-1729).
  The percentile is `bisect_right/n*100`, rounded to 0.1 (1520-1525).
- Caveats: `no_reference_distribution` (1731); `low_coverage` below 0.95 (1493, 1732-1733); `palindromic`
  (1734-1735); `homref_sensitive`, only with no callable track, a percentile ≥99 or ≤1 and ref_frac ≥0.3 (1499,
  1739-1741).
- Ordering is `_PRS_ORDER` (1485-1492). Every key ends in `score_id`, so offset paging is stable. Sort and slice happen
  at 1749-1750.

**Models.** `RiskFactor` (schemas.py:259-285) has `score_id`, `trait_reported`, `trait_efo`, `topics`, `weight_type`,
`raw_score`, `variants_used`, `variants_mapped`, `variants_total`, `coverage`, `percentile`, `reference_population`,
`ancestry_flag` and `caveats`. `PrsOut(Capped)` has `LIST_FIELD="factors"`, `total_matches`, `factors` and `next`
(schemas.py:288-292).

**Discover's existing collapse** (`_discover_prs`, tools.py:3012-3100). It calls
`_polygenic_scores(None,None,None,0.9,pop,"coverage_desc",10**9,0)` (3015). It keeps factors that have a percentile and
drops `homref_sensitive` ones with a note (3017-3025). It grades each score with `_grade_prs(f.caveats,
f.ancestry_flag)` (3026) and groups by `_trait_key(trait_efo, trait_reported, score_id)` (3027-3030). That key is the
sorted, upper-cased EFO id set, else the lower-cased `trait_reported`, else the score itself (2717-2724). Tie-break:
`min(members, key=(_GRADE_ORDER[grade], -coverage, score_id))` (3032-3035). The kept factor carries K = len-1 as the
caveat `n_other_scores_for_this_trait=K` (3062-3063), and, when K>0, the hook `polygenic_scores(trait=...)`
(3067-3075).
- `_grade_prs` (2694-2700): any caveat outside `_PRS_KNOWN_CAVEATS = ("low_coverage","palindromic")` (2580) gives **D**
  (fail closed); `low_coverage` or any `ancestry_flag` gives **C**; everything else is **B**, never A.
- `_prs_basis` (2703-2714) **hard-codes "no validation metric stored"** (2705).

**prs.db shape.** The DDL is the single `SCHEMA` constant (build_prs_models.py:33-67): `prs_scores(score_id PK,
trait_reported, trait_efo, weight_type, variants_number, genome_build, ancestry_distribution)`,
`prs_score_topics(score_id, topic)`, `prs_models(score_id, chrom, pos, effect_allele, other_allele, weight,
effect_allele_freq, ref_allele)` and `prs_distributions(score_id, reference_population, stats_json, panel, n)`.
Indexes are at 69-72. `create_schema` DROPs and recreates only these four tables (89-93). `build_prs_precomputed.py`
writes `prs_precomputed(score_id, raw_score, variants_used, variants_mapped, palindromic, ref_frac, catalog_sig)`
**into the genome DB**, rebuilding it on every run (build_prs_precomputed.py:33-45, 103-108). The webapp runs it per
upload (webapp.py:659-665).

**PGS Catalog metadata kept or dropped today.**
- `prs_catalog_build.py` reads a hand-placed `META = "/tmp/pgs_meta.csv"` (prs_catalog_build.py:22) and uses only
  `Polygenic Score (PGS) ID`, `Type of Variant Weight` and `Number of Variants` (57-68). Those are columns of
  `pgs_all_metadata_scores.csv`, so the build already depends on that file and drops every other column (PGP id,
  ancestry distributions, licence).
- Score metadata comes from the scoring-file `#key=value` header (build_prs_models.py:113-118). Stored: trait_reported,
  the trait_efo list, the canonical weight type, variants_number, genome_build and `meta.get("ancestry_distribution")`
  (prs_catalog_build.py:170-172; build_prs_models.py:215-218).
- **The two harmonised GRCh37 headers I fetched (PGS000001, PGS020015, format 2.0) have no `ancestry_distribution`
  key.** Their keys are `pgs_id, pgs_name, trait_reported, trait_mapped, trait_efo, genome_build, variants_number,
  weight_type, pgp_id, citation, HmPOS_*`. So `prs_scores.ancestry_distribution` is most likely NULL on every row
  (UNVERIFIED in production). `#pgp_id` is in the header but is discarded.
- No performance or sample-set metadata is downloaded today.

## 3. PGS Catalog metadata (facts fetched today)

**Release.** `GET https://www.pgscatalog.org/rest/info/` reports REST API 1.8.6 and latest release 2026-11-24, with
7,037 scores, 862 publications and 821 traits; `terms_of_use` points to `https://www.ebi.ac.uk/about/terms-of-use`.

**Bulk files.** Directory `https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/`; the downloads page
(`https://www.pgscatalog.org/downloads/`) links each file by these exact URLs. One https connection failed, so I read
the listing over http; https later returned 200. All files are dated 2026-11-24 11:53.

| file | bytes |
|---|---|
| `pgs_all_metadata_performance_metrics.csv` | 5,485,201 (sha256 981099c8…) |
| `pgs_all_metadata_evaluation_sample_sets.csv` | 1,709,856 (sha256 1f24ee58…) |
| `pgs_all_metadata_scores.csv` | 4,327,946 (sha256 ee7e2647…) |
| `pgs_all_metadata.xlsx` | 3,922,725 (not opened) |
| `pgs_all_metadata.tar.gz` | listed "4.7M" (not opened) |
| `_cohorts.csv`, `_efo_traits.csv`, `_publications.csv`, `_score_development_samples.csv` | listed 120K, 199K, 451K, 2.6M |

**Columns, performance metrics CSV.** `PGS Performance Metric (PPM) ID, Evaluated Score, PGS Sample Set (PSS), PGS
Publication (PGP) ID, Reported Trait, Covariates Included in the Model, PGS Performance: Other Relevant Information,
Publication (PMID), Publication (doi), Hazard Ratio (HR), Odds Ratio (OR), Beta, Area Under the Receiver-Operating
Characteristic Curve (AUROC), Concordance Statistic (C-index), Other Metric(s)`.

**Columns, evaluation sample sets CSV.** `PGS Sample Set (PSS), Polygenic Score (PGS) ID, Number of Individuals,
Number of Cases, Number of Controls, Percent of Participants Who are Male, Sample Age, Broad Ancestry Category,
Ancestry (e.g. French, Chinese), Country of Recruitment, Additional Ancestry Description, Phenotype Definitions and
Methods, Followup Time, GWAS Catalog Study ID (GCST...), Source PubMed ID (PMID), Source DOI, Cohort(s), Additional
Sample/Cohort Information`.

**Columns, scores CSV (used for the join).** Among others: `Polygenic Score (PGS) ID`, `PGS Publication (PGP) ID`,
`Type of Variant Weight`, `Ancestry Distribution (%) - PGS Evaluation` (e.g. `European:72.7|Not Reported:18.2|East
Asian:9.1`, a share of evaluation sample sets), `License/Terms of Use` and `Release Date`.

**Counts (performance metrics CSV).**
- 24,088 rows. 6,962 distinct PGS ids have at least one row, out of 7,037 scores (**98.9%**); 75 scores have none.
  Ingestible subset (weight type the build accepts; 5,546 scores): 5,471 have an evaluation (98.6%).
- Non-empty cells per metric column: AUROC 5,894; Beta 5,040; OR 4,881; HR 1,152; C-index 763; Other 17,582. Six rows
  have no metric at all.
- Top `Other Metric(s)` labels: `R²` 8,931; `Partial Correlation (partial-r)` 3,380; `Incremental R2 (full model vs.
  covariates alone)` 1,464; `partial-R2` 756; `partial R²` 456; `Nagelkerke's Pseudo-R²` 300; `Variance explained
  (Nagelkerke's R2*100)` 280; then a long tail (top-vs-bottom quantile ORs/HRs, NRI, Spearman, AUPRC…). 13,015 Other
  cells contain an R²-type pair.
- Best metric class available per score (6,962): discrimination (AUROC or C-index) 3,171; R²-type 2,649; effect size
  only (OR/HR/Beta) 861; other only 281.
- Evaluations per score: median 1, mean 3.46, p90 8, max 540; 3,693 scores have exactly one. Ingestible scores: median
  1, p90 8, max 249.

**Value formats.** The five standard columns hold `est [lo,hi]` or `est (se)`; a regex parsed 100% of them. CI
presence: AUROC 3,557 with a CI and 17 with an SE, of 5,894; OR 3,727 of 4,881; HR 1,106 of 1,152; Beta 1,369 with a
CI and 2,133 with an SE, of 5,040. `Other Metric(s)` is `name = value[, name = value…]`, and names can contain commas
(`Odds Ratio (OR, top 20% vs bottom 20%)`). The REST API returns the same data structured: `effect_sizes`, `class_acc`
and `othermetrics`, each item with `name_long, name_short, estimate, ci_lower, ci_upper` (and `se`, per the OpenAPI
changelog). **OR, HR and Beta carry no unit**: nothing says per SD, per allele or top-vs-bottom, and only 125 rows
mention "per SD" or "standard deviation" in free text. 20,341 of 24,088 rows list covariates, including 5,350 of 5,894
AUROC rows, so an AUROC usually describes PGS plus covariates, not the PGS alone.

**Ancestry and sample size** live in the sample-set file, joined on `PSS`.
- 12,018 rows over 11,607 PSS. 169 PSS span several rows (one per cohort or ancestry group), so sum `Number of
  Individuals` across them. `Number of Cases`/`Controls` are float strings ("2221.0") or empty. The `Polygenic Score
  (PGS) ID` cell can list several scores (`PGS000011, PGS000013, …`).
- `Broad Ancestry Category` has 18 component values. 503 rows list several, joined by ", ", and one value itself
  contains commas ("Greater Middle Eastern (Middle Eastern, North African or Persian)", 343 rows). Components:
  European 5,155; East Asian 2,996; African unspecified 1,411; South Asian 1,397; African American or Afro-Caribbean
  492; Greater Middle Eastern 343; Not reported 183; Hispanic or Latin American 163; Asian unspecified 108; NR 70;
  Other admixed 28; Native American 19; Other 16; Sub-Saharan African 14; South East Asian 12; Oceanian 10; Central
  Asian 2.
- Sample size per evaluation: median 6,605, p10 870, p90 199,274, max 5,328,392.

**Development vs independent evaluation.** No column says this. The catalog website's rule is that an evaluation is
**external** when its publication (PGP) differs from the score's development publication. I checked this on
`https://www.pgscatalog.org/score/PGS000001/`: rows carry the badge `title="External PGS evaluation">Ext.` 20 times,
PPM000001 (PGP000001, the score's own paper) has none, and the CSV rule gives the same 20 of 21. Across the catalog,
3,634 rows are external and 20,454 come from the same paper. 1,264 of 7,037 scores (18.0%) have at least one external
evaluation; among the 5,546 ingestible scores, 757 (13.6%). "Same paper" does not mean "training sample", and
"external" does not guarantee independence: UK Biobank is reused heavily, and the catalog does not flag overlap.

Ingestible scores with at least one evaluation in each superpopulation, by my mapping (EUR=European; EAS=East Asian;
SAS=South Asian; AFR=African unspecified, African American or Afro-Caribbean, Sub-Saharan African; AMR=Hispanic or
Latin American). Across all scores, 2,125 were evaluated only in European samples.

| superpopulation | any evaluation | external evaluation |
|---|---|---|
| EUR | 3,129 | 644 |
| EAS | 2,841 | 65 |
| AFR | 1,384 | 75 |
| SAS | 1,369 | 52 |
| AMR | 260 | 27 |

**Five representative rows (verbatim CSV, then joined facts).**
```
PPM000001,PGS000001,PSS000001,PGP000001,All breast cancer,,,25855707,10.1093/jnci/djv036,,"1.55 [1.52,1.58]",,,"0.622 [0.619,0.627]",
  -> N=67,054 (33,673 cases), European, same paper as score (PGP000001)
PPM000046,PGS000021,PSS000030,PGP000013,Type 1 diabetes,,,30659077,10.2337/dc18-1727,,,,0.798,,
  -> N=3,949, African unspecified, external (score PGP000011); AUROC without CI
PPM000264,PGS000115,PSS000184,PGP000053,Serum low density lipoprotein cholesterol (LDL-C) levels,"age, sex, 4 PCs of genetic ancestry,  genotyping method (array and batch)",,32049305,10.1001/jamacardio.2019.5954,,,28.01 (0.18),,,R² = 0.09
  -> N=439,871, European, UKB, same paper; Beta with SE, R² in Other
PPM000265,PGS000115,PSS000183,PGP000053,Serum low density lipoprotein cholesterol (LDL-C) levels,"age, sex, 4 PCs of genetic ancestry,  genotyping method (array and batch)",,32049305,10.1001/jamacardio.2019.5954,,,21.73 (1.25),,,R² = 0.06
  -> N=10,640, East Asian, UKB, same paper (same score, R² lower outside EUR)
PPM000589,PGS000011,PSS000334,PGP000083,Incident coronary heart disease,"sex, eMERGE site,  first five ancestry-specific principal components",Age-as-time-scale Cox regression,32386537,10.1016/j.ajhg.2020.04.002,"1.2 [1.15,1.25]",,,,0.698,
  -> N=39,758 (2,221 cases), European, eMERGE, external (score PGP000004)
```

**Licence, terms and citation.**
- `License/Terms of Use` has four distinct texts. 6,944 scores: "PGS obtained from the Catalog should be cited
  appropriately, and used in accordance with any licensing restrictions set by the authors. See EBI Terms of Use…";
  50: CC BY 4.0; 31: CC BY-NC-ND 4.0; 7: "Freely available to the academic community for research use…".
- EMBL-EBI Terms of Use (fetched; "Last revised: 14th October 2026"): "EMBL-EBI itself places no additional
  restrictions on the use or redistribution of the data … other than those provided by the original data owners", and
  "EMBL-EBI expects attribution … in accordance with good scientific practice".
- Citation requested on `/about/` and in `/rest/info/`: Lambert, Wingfield et al., *Enhancing the Polygenic Score
  Catalog with tools for score calculation and ancestry normalization*, Nature Genetics 2024,
  doi:10.1038/s41588-024-01937-x, PMID 39327485; also Lambert et al. 2021, Nat Genet 53:420-425,
  doi:10.1038/s41588-021-00783-5. `/about/` adds "Individual PGS … should also be cited appropriately". Each
  evaluation row has its own PMID, so the validation block should carry it.

**REST equivalents.**
- `GET /rest/performance/search?pgs_id=PGS000001` returns `{size,count,next,previous,results}`: 21 results, 52,207
  bytes. Result fields: `id, associated_pgs_id, phenotyping_reported, publication{id,title,doi,PMID,journal,
  firstauthor,date_publication}, sampleset{id,samples[{sample_number,sample_cases,sample_controls,…,ancestry_broad,
  ancestry_free,ancestry_country,…,cohorts[]}]}, performance_metrics{effect_sizes,class_acc,othermetrics}, covariates,
  performance_comments`. `/rest/performance/all` also exists, with a `filter_ids` parameter.
- `/rest/score/{id}` has `ancestry_distribution` as JSON (`{"eval":{"dist":{"EUR":72.7,…},"count":11},"gwas":{…}}`)
  and `license`.
- OpenAPI (`/static/rest_api/openapi/openapi-schema.yml`): "The limit number of queries is set to **100** queries per
  minute"; `limit` defaults to 50, maximum 250, above which the API returns 400. The bulk CSV is the better source: one
  file, no paging, no rate limit.

**Topics resource size (estimate from public data).** `/rest/trait_category/all` gives 17 categories: Biological
process, Body measurement, Cancer, Cardiovascular disease, Cardiovascular measurement, Digestive system disorder,
Hematological measurement, Immune system disorder, Inflammatory measurement, Lipid or lipoprotein measurement, Metabolic
disorder, Neurological disorder, Other disease, Other measurement, Other trait, Response to drug, Sex-specific PGS.
Mapped over the 5,546 ingestible scores, the `genome://prs/topics` payload would be about **43,801 chars** (1,334 trait
labels), close to the 50,000 cap. The real size depends on the deployed `data/pgs_categories.json` and on how many
scores were ingested (UNVERIFIED).

**Recommended per-score summary and table.**
```sql
CREATE TABLE prs_performance (        -- one row per PGS Catalog evaluation (PPM)
  ppm_id TEXT PRIMARY KEY, score_id TEXT NOT NULL, pgp_id TEXT, pmid TEXT,
  external INTEGER NOT NULL,          -- eval PGP != score's development PGP
  ancestry TEXT,                      -- broad categories verbatim, '|'-joined
  superpop TEXT,                      -- EUR/EAS/SAS/AFR/AMR when ALL categories map to one, else NULL
  n_individuals INTEGER, n_cases INTEGER,
  metric TEXT,                        -- verbatim label of the headline metric
  estimate REAL, ci_lower REAL, ci_upper REAL);
CREATE INDEX idx_prs_performance_score ON prs_performance(score_id);
```
- A prototype built from today's CSVs held 24,088 rows in 3,076,096 bytes after VACUUM; 2,618 rows get `superpop` NULL
  (mixed, other or not reported).
- Headline metric per row: AUROC, then C-index, then the first R²-type pair in Other, then OR, HR, Beta (unit unknown),
  else NULL. Keep the R² label verbatim: "R²", "partial R²", "incremental R2" and "Nagelkerke" differ. Prototype yield
  per row: R² 8,841; AUROC 5,894; OR 2,142; Beta 1,657; C-index 709; HR 619; NULL 4,226 (mostly partial-r and other
  labels). A NULL-metric row still counts as an evaluation.
- The `validation` block on `RiskFactor`, built at query time: `evaluations`, `external_evaluations`, `ancestries`
  (sorted superpopulations, the raw value when unmapped), `matches_population` (null when no population is known),
  `headline {metric, estimate, ci_lower, ci_upper, n, ancestry, external, pmid}` (by matching ancestry, then external,
  then largest N, then ppm_id), and `note` (e.g. "evaluated only in EUR samples; none in AFR", or "no published
  evaluation in the PGS Catalog"). It is null when the table is absent, with a note: degrade, do not raise.
- Grade: change `_grade_prs` so that B also needs `matches_population` to be true, or the population to be unknown.
  This mirrors `ancestry_flag`, which is set only when a population is given (tools.py:1727-1728). No matching
  evaluation gives C, with the reason in `_prs_basis`. Never use metric thresholds such as AUROC>0.6: with
  covariate-adjusted, mixed-unit values they would be false precision. Expected effect: on this axis about 56%
  (3,129/5,546) of ingestible scores keep B for an EUR person; about 25% for AFR.

## 4. Part 2 code map (vocabulary)

- **Resources.** `genome://prs/topics` (resources.py:114-122) calls `_prs_topics` (125-151). Payload `{total,
  topics:[{topic, score_count, traits[...]}]}`, most scores first, with one extra query per topic for traits
  (138-143); `{total:0, topics:[], note}` when the table is missing. `genome://mesh` (48-58) calls `_mesh_vocabulary`
  (154-176). Payload `{total_descriptors, descriptors:[{descriptor, ui, n, major_n}], attribution}`, from `GROUP BY
  descriptor` over `pubmed.mesh` (163-166); `{total_descriptors:0,…, note}` without MeSH. Both cap with `_cap_list`
  (179-204), which binary-searches the kept prefix, sets `truncated`/`truncation` and keeps the true total. Both log
  through `_emit_resource` → `usage.record_resource` (17-24; usage.py:100-111, whose result shape looks for
  `total_descriptors`/`total_matches` but not `total`).
- **Tool plumbing.** Register with `@mcp.tool()` over `@tool_guard` (e.g. tools.py:1753-1754). `tool_guard`
  (tools.py:117-132) turns `GenoscopeError` into `ErrorOut`, applies `_cap_response` and calls
  `usage.record(fn.__name__, kwargs, final, ms)`; positional args are not logged. `_cap_response` (135-155) caps only
  `Capped` results not marked `_cap_exempt`, at `config.max_response_chars()` (default 50,000, config.py:260-269), and
  reads the resume offset from `kwargs["offset"]`. `Capped.cap` sheds trailing `LIST_FIELD` items and syncs
  `COUNT_FIELD` (schemas.py:21-81). `usage._model_result` logs total_matches/returned/truncated for any `Capped`
  result (usage.py:79-89). Registration is import-driven (server.py:13-15). Plan decision 1 puts a new tool in its own
  module, imported in server.py (specs/plans/insight-surface-v2.plan.md:27-31).
- **Size.** The production MeSH vocabulary size is UNVERIFIED (per-genome corpus). At about 70 chars per entry, roughly
  700 descriptors fit in 50,000 chars, so the tool needs `limit`/`offset` and a `contains` filter. The topics payload
  is estimated at about 44k chars (§3); if `traits` lists hit the cap, a `kind='prs_topics'` page sheds whole topics.
- **Text that names the resources:** the unknown-topic suggestion (tools.py:1655-1657), `_reformulate_suggestion`
  (tools.py:254-263), the `query_findings` description (tools.py:457-459), the `polygenic_scores` description
  (tools.py:1772), INSTRUCTIONS (app.py:45-47) and prompts.py:159-160. Steering text belongs to stream S8 (plan line
  124); S6 should change only what its tool needs.

## 5. Part 3 code map, and stale statements in the backlog spec

- `_DP_MIN = 10` and `_GQ_MIN = 20` are at tools.py:2567-2568; their comment already says the backlog spec reuses them.
  `_low_confidence(dp, gq, filt)` (tools.py:2627-2630) is true if filter is not None/"PASS", or dp<10, or gq<20; None
  means unknown, not low.
- `CallQuality(dp, gq, filter, low_confidence)` is at schemas.py:398-402, defined **after** `Finding` (119-182), and is
  used as `Insight.call` (schemas.py:419). Discover fills it at tools.py:2953-2964 with `"dp" in row.keys()` guards;
  the fun lens does the same at tools.py:3493.
- Genome rows are read in `_carried_genotypes` (tools.py:1094-1192). Columns are `rsid,chrom,pos,ref,alt,gt,filter`,
  plus `,dp,gq` only if `_has_columns(gn,"variants","dp","gq")` (1153-1154). Rows are fetched by position (1156-1164),
  or by rsID as a fallback (1165-1170), and matched by alleles, first match wins (1173-1191). It returns
  `(Finding, row)` pairs.
- `_query_findings` (1195-1249) keeps only the findings: `carried = [f for f, _ in pairs]` (1202). **That is the one
  line to change**: set `f.call` from each pair before it. Genoset and pmid findings keep `call=None`.

**Stale statements in `specs/backlog/genotype-confidence.spec.md`.**
1. Line 5: "Source: `improvements.spec.md` A-P2". That file does not exist in `specs/`.
2. Lines 19-20 and 27-28: "`_query_findings` … (`tools.py:239`: `cols = "rsid,chrom,pos,ref,alt,gt,filter"`)". The
   query is now in `_carried_genotypes` at tools.py:1153-1154 and already appends `dp,gq`.
3. Lines 21-23: "`dp`, `gq`, `qual` … are **not** selected here". dp and gq are selected when present; only `qual` is
   not.
4. Line 22: "`query_variant` column list, `tools.py:129`". It is now at tools.py:377.
5. Lines 30-31 and 55: "Finding construction (`tools.py:272-275`)". It is now at tools.py:1186-1190, inside
   `_carried_genotypes`, which discover shares.
6. Lines 33-35 and 71: thresholds "configurable" / "expose them in config". They are hard-coded module constants
   (tools.py:2567-2568), with no config accessor.
7. Lines 46-47: flat `dp/gq/filter/low_confidence` on `Finding`. Discover has since shipped a nested `CallQuality`
   (schemas.py:398-402). Flat fields would also break `test_output_models_gain_no_fields`
   (tests/test_discover.py:425-430, which asserts `dp` and `gq` are not in `Finding.model_fields`); a nested `call`
   passes it.
8. Line 47: `low_confidence: bool` is required. It must be optional or nested, because `pmid` and `genoset` findings
   have no genome row.
9. Lines 57-58: "fixtures … extend with `dp`/`gq`". The fixtures already carry dp and gq (tests/test_tools.py:50-60).
10. Lines 48-49: `min_dp/min_gq/pass_only` parameters. Describing them would push the `query_findings` description
    (1,838 chars now) past its 1,900 budget (tests/test_steering_text.py:145-147).
11. Line 77: "mcp.spec.md §7.2 (coverage track)". Not checked against the current mcp.spec.md (UNVERIFIED).

## 6. Tests that will need touching

- `tests/test_discover.py:575-585` (`test_grade_prs_table`) pins `_grade_prs(caveats, ancestry_flag)` → B/C/D.
  `:587-603` (`test_prs_basis_strings`) pins "no validation metric stored" five times, as do `:1227-1233` (grade B and
  basis) and `:1284-1288`. `:425-430` (`test_output_models_gain_no_fields`) passes with a nested `call`, but its intent
  now contradicts Part 3: rename or rewrite it.
- `tests/test_steering_text.py`:
  - `:140`: INSTRUCTIONS ≤ 2,100 chars, **now 2,092**.
  - `:142-147`: descriptions ≤ 1,500 (query_findings ≤ 1,900). Measured from AST docstrings, whitespace-normalised
    like `_norm`: **polygenic_scores 1,460** (40 left), query_findings 1,838 (62 left), search_literature 1,439,
    discover 1,321.
  - `:107-118`: every `name(arg=...)` in any text must be a registered tool and parameter.
  - `:120-124`: every tool must be named in INSTRUCTIONS (`list_vocabulary` already is).
  - `:154-162`: INSTRUCTIONS must keep "genome://prs/topics".
  - `:175-182`: older tools' descriptions start with "Use when"; `polygenic_scores` must mention discover.
- `tests/test_summary_hooks.py:42-45,1015-1030`: `_TOOLS` and `seen == set(_TOOLS) - {...}`. A new `next` hook to
  `list_vocabulary` needs it added to `_TOOLS`; `_exec_hook` fails on unknown tools (54).
- Unaffected if the resources stay and the tool reuses their helpers: `tests/test_prs.py:163-166` (suggestion contains
  "genome://prs/topics") and `:186-192` (topics resource); `tests/test_tools.py:945-962` (mesh resource and cap) and
  `:1148` (suggestion contains "genome://mesh"); `tests/test_usage.py:159-164` (mesh resource logged).
- `tests/test_prs.py:58-60` builds prs.db through `build_prs_models.create_schema`. A table in `SCHEMA` reaches the
  fixtures automatically; a separate DB needs its own fixture and env var.

## 7. Pitfalls

- **catalog_sig invalidation.** `catalog_sig` is `"{size}:{mtime}"` of prs.db (config.py:63-69). Any write to prs.db
  (new table, new rows, even VACUUM) makes every genome's precompute stale, and the tool raises (tools.py:1699-1704).
  Restoring the mtime with `os.utime` does not help, because the size changes too.
- `create_schema` DROPs only its four tables (build_prs_models.py:91-93). Adding `prs_performance` to `SCHEMA` without
  adding it to that tuple breaks a `--force` rebuild ("table already exists"). An in-place builder needs `CREATE TABLE
  IF NOT EXISTS` plus delete-and-insert in one transaction.
- New caveat names must go into `_PRS_KNOWN_CAVEATS` (tools.py:2580), or `_grade_prs` silently grades them D.
- `_polygenic_scores` is called positionally from three places (tools.py:1920, 2477, 3015). New parameters go last,
  with defaults.
- Discover's hook `polygenic_scores(trait=...)` (tools.py:3075) is meant to show *all* scores for the trait. Keep the
  default False, or pass `best_per_trait=False` explicitly in that hook.
- `trait` is a substring match (tools.py:1538-1540). `trait='diabetes'` spans several trait keys, so best_per_trait
  returns one score per key, not one in total.
- `CallQuality` is defined after `Finding` (schemas.py:398 vs 119). Pydantic resolves forward references lazily, but
  moving `CallQuality` above `Finding` is the explicit, safe fix (UNVERIFIED: pydantic is not installed here).
- A genome may lack `dp`/`gq`; the select is conditional (tools.py:1153-1154). Use the guard from tools.py:2953-2956.
- Metadata parsing: `Broad Ancestry Category` splits on ", " but one category contains commas; `Number of Cases` is a
  float string; a PSS can span several rows; the PSS→PGS cell is a list; `Other Metric(s)` names contain commas and
  units ("R2*100"). Parse with a `name = number` regex and keep labels verbatim.
- Most AUROCs are covariate-adjusted, and OR/HR/Beta have no unit. Never compare values across scores or present them
  as the PGS's own discrimination; show the label.
- An evaluation's `Reported Trait` can differ from the score's trait: PGS000001 (breast cancer) is evaluated for
  ER-positive and invasive subtypes. "External" is defined by publication, not by independence from training data.
- The topics payload may already be near the 50,000 cap (estimate 43,801 chars). A tool that returns `traits` should
  page topics, not drop traits silently.
- prs.db is 73 GB in production (per the brief). No request may query `prs_models`; the validation lookup must touch
  only the small table.

## 8. Unverified items

- Production `prs_scores.ancestry_distribution` contents: inferred NULL from two format-2.0 headers, not read.
- How many scores production ingested, and its `data/pgs_categories.json` (not in this worktree). Both affect the
  topics payload size and the per-trait counts.
- Production MeSH vocabulary size, and the cost of the `GROUP BY` in `_mesh_vocabulary`.
- How long `build_prs_precomputed.py` takes per genome against the 73 GB prs.db (the cost of J1-A).
- Pydantic forward-reference behaviour for `Finding.call`. Neither pydantic nor mcp is installed here, so description
  lengths were measured from AST docstrings, not `list_tools()`.
- Contents and sheet names of `pgs_all_metadata.xlsx` and `pgs_all_metadata.tar.gz` (not downloaded).
- The REST `se` field: documented in the OpenAPI changelog, absent from the PGS000001 sample I read.
- Whether AMR ≈ "Hispanic or Latin American" is acceptable. That is my approximation; 1000G AMR is admixed American.
- The backlog spec's reference to mcp.spec.md §7.2.

## 9. Judgement calls

**J1. Where `prs_performance` lives.**
- (A) A table in prs.db, written in place by a new `build_prs_performance.py`: one DB and one env var, but catalog_sig
  changes, so `build_prs_precomputed.py` must rerun on every genome (rz, cz) right afterwards, or the PRS tools error.
- (B) A separate small file `data/prs_performance.db` (about 3 MB), with its own `config` resolver label and env var
  (e.g. `PRS_PERF_DB`): prs.db is never touched, no precompute rerun, and it degrades to `validation: null` when absent.
- (C) Make `catalog_sig` ignore non-model tables: invasive, and it risks missing a real catalog change.
- **Recommend B.** It meets "addable without a rebuild" literally and puts nothing at risk on the 73 GB file. If the
  owner prefers A, the deploy checklist must order "performance build → precompute every genome".

**J2. `best_per_trait` default.** (A) False: backward compatible, and discover's drill-down hook keeps meaning "all
scores". (B) True: fixes the overload on `trait=`/`topics=` queries without the model opting in. **Recommend A**, with
one short description clause ("best_per_trait=True keeps one score per trait"). That needs trimming elsewhere in the
description: only 40 chars are left.

**J3. Tie-break for best_per_trait.** (A) Reuse discover's key (grade, -coverage, score_id). (B) Put the validation
signal before coverage. **Recommend A.** Once validation feeds `_grade_prs`, the grade already ranks matching-ancestry
evaluations first, so one key serves both tools and the two collapses cannot disagree.

**J4. What earns B.** (A) At least one evaluation in the person's superpopulation, from any paper. (B) At least one
*external* evaluation there. (C) Metric thresholds. **Recommend A.** Option B would leave only about 644 of 5,546
scores at B for an EUR person, and far fewer for other ancestries; C is false precision. A score with no evaluation at
all (75 catalog-wide) is C with basis "no published evaluation". D stays fail-closed only. An unknown population means
no downgrade, consistent with `ancestry_flag`.

**J5. Headline evaluation.** (A) One headline: matching ancestry, then external, then largest N, then ppm_id. (B) List
several evaluations per score. **Recommend A**, plus counts and the ancestry list, so "validated only in X" shows
without listing every row.

**J6. Ancestry mapping.** (A) Map only the unambiguous categories (list in §3); leave Greater Middle Eastern, Asian
unspecified, South East Asian, Oceanian, Central Asian, Native American, Other, NR and multi-ancestry sets unmapped and
show them verbatim. (B) Also map South East Asian→EAS and Native American→AMR. **Recommend A.**

**J7. `list_vocabulary` shape and home.** Shape: (A) one tool with `kind ∈ {prs_topics, mesh}`, `contains`, `limit`
and `offset`, returning a `Capped` model; or (B) two tools. Home: a new `mcp_server/vocabulary.py` (plan decision 1),
or `resources.py`. **Recommend A, in `vocabulary.py`.** Reuse `_prs_topics` / `_mesh_vocabulary` only if paging can
run on their full lists before `_cap_list`; otherwise add a small query helper and leave the resources unchanged.

**J8. Part 3 scope.** (A) Nested `call: CallQuality | None` only. (B) Also `pass_only` / `min_dp` / `min_gq` filters.
(C) Flat fields, as the backlog spec says. **Recommend A.** It is the smallest change, matches discover, passes the
existing model test and fits the description budget. Thresholds stay constants; record the backlog's "configurable"
as dropped.
