# Spec: `genome_summary` tool + result hooks on the existing tools

Status: **implemented.** Amended by the text steering pass: `genome_summary`'s `next` list is now `discover()`, `discover(lens='fun')` (when the traits panel loads), `discover(lens='good_news')`, with `discover(lens='polygenic_extremes')` only when fewer than three of those apply; where this document lists the earlier order, the code and `tests/test_summary_hooks.py` are authoritative. One new MCP tool (`genome_summary`), new additive output fields on the
five existing tools (`next`, `rarity_phrase`, `evidence_label`), and one behaviour change
(SNPedia and genoset `Finding.content` becomes plain text; Decisions D1 to D3 below). Local data only: no
external call, no new data file. One new per-genome precompute script
(`build_genome_summary.py`, D4) and a minimal `webapp.py` edit run it after ingest. Touches `mcp_server/tools.py`,
`mcp_server/schemas.py`, `build_genome_summary.py` (new), `webapp.py` (two lines), a new `tests/test_summary_hooks.py`, a one-line edit to the expected
set in `tests/test_discover.py` (D5), and (after implementation) `specs/mcp.spec.md` §8. Follows the pattern of `specs/implemented/insight-discover.spec.md`
(deterministic strings from templates, `next` as call strings, degradations in `notes`).
Builds on [[response-size-limit]], [[usage-logging]], [[evidence-tier]],
[[ancestry-frequencies]], [[prs-scoring]].

## Goal

Make it easier for an agent to turn the genome into interesting, well-grounded answers
("entertaining, interesting, as well as proven in science"). Two things. (1) A new
`genome_summary()` gives a cheap opening overview of the genome (how many variants, what
kinds, how many are not matched to dbSNP, a sex check, call quality and coverage, how much
annotated material exists, and which calls to make next), so a session no longer starts
blind. (2) "Result hooks" on `query_variant`, `query_findings`, `infer_ancestry`,
`search_literature` and `polygenic_scores`: each result says what to call next (`next`), a
finding says how rare the genotype is in plain words, a paper says how strong its study type
is in plain words, and SNPedia page content is readable text instead of raw MediaWiki. Tool
results are the most reliable steering channel (`research/mcp-client-steering.md`; some
clients drop server `instructions`), and until now results steer only on errors.

## Non-goals

- Rewriting `INSTRUCTIONS`, prompts or tool descriptions beyond a minimal docstring mention
  of the new fields and tool (a text pass follows this feature).
- The `fun` lens / traits panel. **Merge constraint**: that feature is built in parallel in
  the `# ─── discover ───` section of `tools.py` and the discover models in `schemas.py`.
  This feature must not edit that section or those models (`Insight`, `DiscoverOut`,
  `Rarity`, `Evidence`, `CallQuality`, `BaseRate`). It may *call* discover's pure helpers
  (`_rarity_phrase`, `_TIER_LABEL`). New code goes in a new `# ─── genome_summary ───`
  section placed immediately before the discover header, and new models go before the
  `# ─── discover` block in `schemas.py`.
- Adding `dp`/`gq`/filters to `Finding` (`specs/backlog/genotype-confidence.spec.md` stays in
  backlog); default ancestry inference inside `query_findings`; SDK 2.x; `requirements.txt`.
- Anything needing allele frequencies ("how many rare variants"), functional consequence,
  ClinVar or haplogroups. The server has no such data.
- An in-process memo of the summary or a background warm-up task (D4 rejects both; the Fly machine stops when idle, so a memo
  is lost). Precomputing anything but the variant statistics (carried-genotype counts, ancestry, polygenic counts and the article count stay live, D4). A new resource or prompt for the summary.
- A `content_format` parameter or a second content field (D1); table flattening (D3); the text steering pass, the fun-traits lens and a Claude skill (D6: separate work).
- Editing `tests/test_tools.py`, or `tests/test_discover.py` beyond the single expected-set
  update in D5.

## Current behaviour (grounded)

- Tools are `@mcp.tool()` over `@tool_guard` (tools.py:112), blocking SQLite work via
  `asyncio.to_thread`, errors via `GenoscopeError` -> `ErrorOut`. List outputs subclass
  `Capped` (schemas.py:21) and are trimmed by `_cap_response` to `max_response_chars`
  (default 50,000). `usage.record` reads `total_matches`/`LIST_FIELD` generically, so a new
  non-`Capped` model is logged with `result=None` (as `AncestryOut` is today); no change to
  `usage.py` is needed.
- No in-process caching exists in `mcp_server/` (only the `_LIFTOVER` chain cache in
  tools.py), and this feature adds none (D4). `config.genome_db_path()` etc. resolve per
  call, so a new upload is served without a restart.
- Per-genome precompute convention: `build_prs_precomputed.py --genome <result.sqlite>` is run
  by `webapp.py` right after ingest (`_safe_step(..., "prs_precompute", ...)`, webapp.py:664-665;
  rc 0 -> done, rc 2 -> skipped, any other rc, exception or timeout -> failed; never raises and
  never fails the job), writes into the genome DB, and stamps rows with a version/signature so
  stale rows are ignored. The genome `meta` table is `(key TEXT PRIMARY KEY, value TEXT)`.
- `mcp_server/tools.py` has no `logging` import or logger today (only `usage.py` has one,
  `genoscope.usage`).
- `Finding.content` for `type='snpedia'` is the raw wikitext of the page `Rs<N>`
  (`_attach_content_and_pmids`, tools.py:749) and for `type='genoset'` of `Gs<N>`
  (`_attach_genoset_content`, tools.py:947), both via `_wikitext` (tools.py:62). The
  FTS/keyword index is built over the wikitext at build time and is unaffected by how
  `content` is rendered at read time.
- `_attach_population_freq` (tools.py:1053) sets `Finding.population` and
  `population_geno_freq` (and `frequency_flag` when < 0.01 / absent) only when the caller
  passes `population`. discover's `_rarity_phrase(freq, pop)` (tools.py:1817) requires
  `freq > 0`.
- `evidence_tier` (1..4) is set on `type='pmid'` findings (`_pmid_findings`, tools.py:745)
  and on `Article` (`_article_from_row`, tools.py:1315, the single construction point for
  every literature path). Discover's `_TIER_LABEL` (tools.py:1791) maps 4/3/2/1 to "a
  meta-analysis, systematic review or guideline" / "a controlled or comparative study" /
  "a review or case report" / "an untyped paper".
- Genome `variants` columns: `chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq,info`.
  **`chrom` may be stored with a `chr` prefix** (see `_norm_chrom`, tools.py:44), so every
  chromosome comparison in the summary goes through `_norm_chrom`. `filter` is `PASS` on
  every stored row (ingest PASS-filters and splits multi-allelic records). Build is GRCh37.
  `meta` holds `subject_name`/`subject_sex`/`subject_age` (`config.genome_demographics`).
  Optional `callable_regions(chrom,start,end,status,mean_dp)`, 1-based inclusive, status
  `callable` vs low/no coverage (`build_callable_regions.py`).
- Reusable internals: `_carried_genotypes(None,...,None)` returns every carried SNPedia
  genotype with `magnitude`/`repute`; `_genoset_findings`; `_polygenic_scores(...)`
  (reads the catalog from `prs.db` via `connect_ro("prs")`, but `prs_precomputed` lives in the
  **genome** DB, written by `build_prs_precomputed.py` and read via `connect_ro("genome")`,
  keyed by `catalog_sig` of `prs.db`; raises `GenoscopeError` (`entity='prs_precomputed'`)
  when no matched score is precomputed for the served catalog, and `NotFound`
  (`entity='prs'`) when `prs.db` is absent);
  `_infer_ancestry()` (NotFound without `pop_freq`); pubmed `articles` table.
- Production genome (measured 2026-12-10): ~4.9 million variant rows in ~500 MB; 1,445
  carried SNPedia genotypes (431 with magnitude >= 1: 93 Good, 267 Bad), no firing
  genosets, 2,051 scores at coverage >= 0.9, 157,908 articles, ancestry EUR at 1.0.

## Decisions taken in this spec

Binding decisions D1 to D9 come from `decisions.md` (user or orchestrator) and are stated
here as settled. No OPEN QUESTION entries remain. The D-b to D-d entries are engineering choices
with an objectively better answer.

- **D1. `Finding.content` is replaced with plain text** for SNPedia and genoset findings. No
  second field, no `content_format` parameter.
- **D2. Data-bearing templates are kept as compact lines** (ClinVar, GWAS, OMIM and the
  others in the 2.2 allow-list); chip lists and infoboxes are dropped.
- **D3. Genoset content uses the same converter, with no table handling** (2.2).
- **D4. `genome_summary` cost: precompute per genome, live-scan fallback** (1.7). No in-process
  memo. A new script `build_genome_summary.py` stores the variant statistics in the genome DB;
  `webapp.py` runs it after ingest; `genome_summary` reads them and falls back to the same
  live scan when missing or stale. Overrides the brief's "no new build steps". Reported counts
  come from the scan/precompute, not from `meta` (1.6).
- **D5. `next` on `FindingsOut`**: one edit to `tests/test_discover.py`, adding `"next"` to
  the expected set in `test_output_models_gain_no_fields`; no other change to that file.
- **D6. Scope is complete as stated.** Text steering pass, fun-traits lens and a Claude
  skill are separate work elsewhere.
- **D7. Ancestry degradation and SNV definition** are pinned (1.3, 1.5). SNV means `ref` and
  `alt` both in {A,C,G,T}, so `*`, `.` and `N` alleles are never transversions.
- **D8. Sex-check bands** `X_RATIO_MALE_MAX = 0.4`, `X_RATIO_FEMALE_MIN = 0.7`,
  `Y_CALLS_MALE_MIN = 1000` (1.4).
- **D9. A failing `next` prerequisite check never fails the tool** (2.1): the string is omitted
  and the failure is logged.
- **D-b. Means, not medians**, for `dp`/`gq`. A median needs a full sort of ~4.9 M rows or a
  second pass; the mean is one more `SUM`/`COUNT` in the same scan. Labelled `mean_`.
- **D-c. `next` is computed in each tool's blocking worker**, from the returned result and
  the call arguments, so the unit tests can call the worker directly and the string is present
  before `_cap_response` runs. The prerequisite checks are blocking SQLite, so they never run
  on the event loop: `query_variant`, `query_findings` and `search_literature` build `next`
  inside their existing workers; `infer_ancestry` and `polygenic_scores` get new thin blocking
  workers in the new section (`_infer_ancestry_hooked`, `_polygenic_scores_hooked`) run via
  `asyncio.to_thread`. The shared internals `_infer_ancestry`, `_score_ancestry` and
  `_polygenic_scores` stay **unchanged**, because discover (`_discover_population`, its PRS
  path) and `genome_summary` (1.6) call them and must not pay for hook checks. At most
  three strings; only calls whose prerequisite data source is present are emitted (the
  per-string prerequisites and checks are in 2.1).
- **D-d. New fields are additive and default to `None`/`[]`**, so existing constructors are
  unaffected. One existing assertion is not: `tests/test_discover.py:425-430`
  (`test_output_models_gain_no_fields`) asserts set-equality of `FindingsOut.model_fields`
  and fails once `next` is added. Resolved per D5 (a one-line edit of that expected set; this supersedes the "Editing `tests/test_discover.py`"
  non-goal for that single assertion).

## Design

### 1. `genome_summary`

#### 1.1 Signature and description

```python
@mcp.tool()
@tool_guard
async def genome_summary() -> GenomeSummaryOut | ErrorOut:
```

No parameters. Docstring (minimal, in the `discover` "Use when" style): use first when
the user asks about their genome in general or you do not know what to look up; gives
counts, kinds, call quality, an inferred sex check, coverage, how much annotated material
exists, and `next` calls; local data only; not medical advice. Runs `_genome_summary()` in
`asyncio.to_thread`. The genome absent -> `NotFound` via `config.connect_ro("genome")`
(the standard error). Every other source is optional (1.5).

#### 1.2 Output model (`schemas.py`, plain `BaseModel`, not `Capped`)

```python
class SummarySubject(BaseModel):
    name: str | None = None; sex: str | None = None; age: str | None = None
    line: str                       # deterministic, see 1.5 (subject)

class VariantCounts(BaseModel):
    total: int                      # stored rows, see the wording rule below
    snv: int                        # ref and alt both a single base in {A,C,G,T}, case-insensitive
    indel_other: int                # every other row (indels, MNPs, symbolic alleles, '*', '.', N)
    heterozygous: int               # gt in 0/1, 1/0, 0|1, 1|0
    homozygous_alt: int             # gt in 1/1, 1|1
    hom_ref_rows: int               # gt in 0/0, 0|0 (stored rows that are neither het nor hom-alt; not carried variants)
    other_gt: int                   # total - heterozygous - homozygous_alt - hom_ref_rows: haploid, no-call, anything else
    haploid: int                    # single-allele gt (subset of other_gt)
    transitions: int
    transversions: int
    ti_tv: float | None             # transitions / transversions over SNVs; null if 0 tv; round(x, 3)
    autosomes: int; chr_x: int; chr_y: int; chr_m: int; other_contigs: int
    no_rsid: int                    # rsid null or '' or '.'
    no_rsid_note: str               # fixed wording, see 1.3

class SexCheck(BaseModel):
    recorded: str | None            # meta subject_sex as stored
    inferred: str | None            # "male" | "female" | "undetermined"; null if no X data
    x_het_ratio: float | None       # see 1.4; round(x, 3)
    y_calls: int                    # non-PAR chrY rows
    x_haploid_calls: int            # non-PAR chrX single-allele rows
    consistent: bool | None         # null when recorded or inferred unavailable/undetermined
    note: str

class CallQualityStats(BaseModel):
    mean_dp: float | None; mean_gq: float | None   # each round(x, 1)
    rows_with_dp: int; rows_with_gq: int

class CoverageSummary(BaseModel):
    available: bool                 # callable_regions present
    callable_bases: int | None = None
    low_or_no_coverage_bases: int | None = None
    fraction_callable: float | None = None   # callable / (callable + low), of listed regions; round(x, 4)
    note: str

class SnpediaCounts(BaseModel):
    genotypes_carried: int
    good: int; bad: int; other_repute: int
    magnitude_ge_1: int
    genosets_firing: int | None     # null when genoset tables absent

class AncestrySummary(BaseModel):
    superpopulation: str | None; confidence: float | None; markers_used: int   # confidence as `_infer_ancestry` returns it (already round(x, 3))

class AnnotationSummary(BaseModel):
    snpedia: SnpediaCounts | None
    polygenic_scores_evaluated: int | None   # coverage >= 0.9 (the polygenic_scores default)
    literature_articles: int | None
    ancestry: AncestrySummary | None

class GenomeSummaryOut(BaseModel):
    subject: SummarySubject | None
    genome_build: str = "GRCh37"
    variants: VariantCounts
    sex_check: SexCheck
    call_quality: CallQualityStats
    coverage: CoverageSummary
    annotation: AnnotationSummary
    notes: list[str] = []           # every degradation (Rule 11)
    next: list[str] = []
```

`total` is the number of stored rows, **not** the number of variants the person carries: it
includes the hom-ref rows (`0/0`, `0|0`) that multi-allelic splitting leaves behind (70,267 on
the production genome, D4). `hom_ref_rows` counts them in their own field. **Wording rule:** no
emitted string, field description or docstring of this feature calls `total` "variants the
person carries" (or "variants called", "your variants"); it is "rows" / "stored variant rows".
Verification 1 asserts this on every string of the payload.

Every field is built by code from templates; the model narrates, it computes nothing.

#### 1.3 Variant statistics (one scan plus four indexed range queries)

One function, `_variant_stats(gn)` (a connection in, a plain dict out), computes every
variant statistic. It is the single implementation: `build_genome_summary.py` (1.7) imports
it, and the live fallback in `_genome_summary` calls the same function (no second copy). It
lives in `mcp_server/tools.py` in the new section (the build scripts already import helpers
from `mcp_server.tools`, as `build_prs_precomputed.py` does).

**Scan statement** (grouped by the raw stored `chrom`; no CTE, no per-row `upper()` on
`chrom`, no PAR flag; plan `SCAN variants USING INDEX idx_variants_pos`, no temp b-tree;
measured 12.5 to 12.6 s on the production genome, D4):

```sql
SELECT chrom,
  COUNT(*) n,
  SUM(ref IN ('A','C','G','T','a','c','g','t') AND alt IN ('A','C','G','T','a','c','g','t')) snv,
  SUM(upper(ref||alt) IN ('AG','GA','CT','TC')
      AND ref IN ('A','C','G','T','a','c','g','t') AND alt IN ('A','C','G','T','a','c','g','t')) ti,
  SUM(gt IN ('0/1','1/0','0|1','1|0')) het,
  SUM(gt IN ('1/1','1|1')) homalt,
  SUM(gt IN ('0/0','0|0')) homref,
  SUM(gt IS NOT NULL AND gt NOT IN ('','.')
      AND instr(gt,'/')=0 AND instr(gt,'|')=0) hap,
  SUM(rsid IS NULL OR rsid IN ('','.')) norsid,
  SUM(dp) dp_sum, COUNT(dp) dp_n, SUM(gq) gq_sum, COUNT(gq) gq_n
FROM variants GROUP BY chrom
```

The `ti` term repeats the SNV test so a multi-character or symbolic allele can never match
the concatenation test. `dp`/`gq` columns absent (`_has_columns`) -> the statement omits the
corresponding terms. The result is about 25 to 50 rows.

**PAR range queries.** For each group whose `_norm_chrom(chrom).upper()` is `X` or `Y`, run
two indexed queries using that group's raw stored `chrom` string (so `chrX` and `X` both
work), one per PAR window (GRCh37; X PAR1 60001-2699520, X PAR2 154931044-155260560, Y PAR1
10001-2649520, Y PAR2 59034050-59363566; four queries in total on a genome with both X and Y,
0.03 s measured):

```sql
SELECT COUNT(*) n,
  SUM(gt IN ('0/1','1/0','0|1','1|0')) het,
  SUM(gt IN ('1/1','1|1')) homalt,
  SUM(gt IS NOT NULL AND gt NOT IN ('','.') AND instr(gt,'/')=0 AND instr(gt,'|')=0) hap
FROM variants WHERE chrom=? AND pos BETWEEN ? AND ?
```

A `NULL` sum (no rows) is read as 0. The two windows of a chromosome are added to give that
chromosome's `par` aggregate `{n, het, homalt, hap}`. Non-PAR counts are derived in Python as
the chromosome totals minus the `par` aggregate; no PAR flag is computed per row.

**Result dict** (this is also the stored form, 1.7): `{"stats_version": STATS_VERSION,
"row_count": <total n>, "chroms": [{"chrom", "n", "snv", "ti", "het", "homalt", "homref", "hap",
"norsid", "dp_sum", "dp_n", "gq_sum", "gq_n", "par": {"n","het","homalt","hap"} | null}, ...],
"has_dp": bool, "has_gq": bool}`. `par` is non-null only for X and Y groups.

**Python fold.** `_norm_chrom(chrom).upper()` maps each group to autosome (`1`..`22`), `X`,
`Y`, `M` (`M` or `MT`), else `other_contigs`; `chr_x`/`chr_y` totals include PAR rows. The sex
check (1.4) reads, for **non-PAR X**, `het`, `homalt`, `hap` and `n` (group minus `par`), for
**non-PAR Y** `n`, and `het`, `homalt` summed over autosome groups. `haploid`
(`VariantCounts`) is the sum of `hap` over all groups and is a subset of `other_gt`; `hom_ref_rows` is the sum of
`homref`. The PAR range queries do not need `homref` (the sex check ignores hom-ref rows).
Transversions = SNVs minus transitions. **SNV means `ref` and `alt` both in {A,C,G,T}**
(case-insensitive; the `IN` test implies length 1); a spanning-deletion `alt='*'` (which
survives `bcftools norm -m -any` on GATK-style uploads), `alt='.'`, `N` and any other
non-nucleotide allele fall into `indel_other` and never into `transversions`.
`ti_tv = transitions / transversions` (null when 0 transversions); reported for the whole
genome and not interpreted in code (a model may mention ~2.0 to 2.1 for whole-genome data and
a higher value for exome data, but the server does not judge). Missing `dp` / `gq` column ->
the corresponding stats are null, `rows_with_dp` / `rows_with_gq` are `0`, and `notes` gets one
fixed entry per missing column: "the genome has no dp column; mean read depth is not available"
and "the genome has no gq column; mean genotype quality is not available". Rounding: `ti_tv` to
3 decimals, `mean_dp` and `mean_gq` to 1 decimal (`round(x, n)` on the Python float; `mean_dp =
dp_sum / dp_n`, null when `dp_n == 0`), so Verification 1 asserts exact rounded values. The
fold from the dict to `VariantCounts`, `SexCheck` and `CallQualityStats` is one pure function
shared by the stored and live paths.

**No-rsID wording (fixed, in `no_rsid_note`)**: "variants not matched to a dbSNP record
by the annotation step; this includes genuinely uncatalogued variants and annotation
misses, so it is not a count of novel or private mutations." Code never uses the words
"novel", "private" or "new" for this count in any string it emits.

Chromosome names: the genome may store `chr1` or `1`; classification uses `_norm_chrom`
only (plus `.upper()`); the classifier never assumes a prefix.

#### 1.4 Sex check

Inputs from the 1.3 groups, GRCh37 coordinates: X PAR1 60001-2699520, X PAR2
154931044-155260560, Y PAR1 10001-2649520, Y PAR2 59034050-59363566 (excluded because
males carry diploid calls there).

- Let `x_called` = non-PAR X `het + homalt + hap` (diploid calls plus **haploid calls**:
  callers that emit haploid genotypes on male chrX/chrY write `gt='1'`, which lands in
  `other_gt`; counting them as non-het called calls keeps a clearly male genome from having a
  zero denominator), and `a_called` = autosome `het + homalt`.
- `x_het_ratio` = (non-PAR X `het / x_called`) divided by (autosome `het / a_called`). The
  sex check ignores `0/0` rows (they are in neither `x_called` nor `a_called`); this is a ratio of het share among ALT
  calls, the quantity available without a reference-confidence track. `None` when
  `x_called == 0` or `a_called == 0` or the autosome het share is 0.
- `y_calls` = rows on non-PAR chrY.
- `inferred`:
  - `None` when there are **no chrX rows at all** (PAR or not);
  - otherwise, with `x_het_ratio = None` (chrX rows exist but no non-PAR X calls, e.g. all in
    PAR, or zero autosome calls) -> `"undetermined"`;
  - otherwise `"male"` if `x_het_ratio < X_RATIO_MALE_MAX` and `y_calls >= Y_CALLS_MALE_MIN`;
    `"female"` if `x_het_ratio >= X_RATIO_FEMALE_MIN` and `y_calls < Y_CALLS_MALE_MIN`;
    else `"undetermined"`. Both comparisons are evaluated only when `x_het_ratio` is not
    `None`, so neither branch compares `None` to a float.
  Constants (D8): `X_RATIO_MALE_MAX = 0.4`, `X_RATIO_FEMALE_MIN = 0.7`,
  `Y_CALLS_MALE_MIN = 1000`. Module-level and named, not inline. The comparisons stay strict
  as above (`< X_RATIO_MALE_MAX`, `>= X_RATIO_FEMALE_MIN`); between the bands, and whenever X
  and Y disagree (low X ratio but `y_calls < Y_CALLS_MALE_MIN`, or high ratio but `y_calls >=
  Y_CALLS_MALE_MIN`), the result is `"undetermined"`.

  **Reasoning (recorded here).** With two X chromosomes the het share among non-reference
  calls on non-PAR X is expected to be close to the autosomal share (ratio near 1). With one X
  every het call is an artefact of diploid calling (paralogous and X-transposed regions),
  measured here at 0.28. The band edges leave a wide gap on both sides of the only measurement
  available, and the chrY count must agree. **The bands rest on one male genome plus this
  reasoning**; they are not calibrated on a population. The value is reported as "inferred",
  never as a hard label, and never alters any other result. chrY het calls are artefacts on a
  haploid chromosome and are never presented as meaningful; `y_calls` counts rows only.

  **Measurement on the production genome (orchestrator, read-only, 2026-12-10).** Autosome het
  share 3,002,550 / (3,002,550 + 1,667,265) = 0.643; non-PAR X het 20,031, hom-alt 92,739, het
  share 20,031 / 112,770 = 0.178; haploid calls 0; `x_het_ratio` = 0.178 / 0.643 = 0.276;
  non-PAR chrY rows 7,673. (Per class, n / snv / het / hom-alt: autosomes 4,738,135 / 3,682,853
  / 3,002,550 / 1,667,265; non-PAR X 114,505 / 80,594 / 20,031 / 92,739; PAR X 10,289 / 7,778 /
  6,686 / 3,515; chrY 7,673 / 5,367 / 4,222 / 3,327, all non-PAR; chrM 12 / 9 / 4 / 8; no other
  contigs.) Under the draft bands (male < 0.25) this clearly male genome would have been
  `undetermined` by a hair; under the D8 constants **the production genome is inferred
  `male`** (0.276 < 0.4 and 7,673 >= 1000). That is the expected result of the orchestrator's
  post-implementation check (Verification 7b). A haploid male genome (all non-PAR X calls
  `gt='1'`) has `het=0`, so the ratio is 0 and the male branch applies.

- `recorded` = `meta.subject_sex` verbatim. Normalised for comparison: `m`/`male` -> male,
  `f`/`female` -> female (case-insensitive); anything else non-empty is "unrecognised"; an
  absent/empty value is "missing". `consistent` is true/false only when both the recorded
  value is male/female and `inferred` is male/female; otherwise null. `SexCheck` also
  carries `x_haploid_calls: int` (non-PAR X `hap`).
- `note` is exactly one of the following, chosen by (recorded R, inferred I); the table is
  exhaustive and has no precedence ambiguity because each cell has one text:

| R \ I | male or female (`{I}`) | `undetermined` | `None` (no chrX rows) |
|---|---|---|---|
| matches `{I}` | "inferred sex ({I}) matches the recorded sex" | n/a | n/a |
| other of male/female (`{R}`) | "inferred sex ({I}) differs from the recorded sex ({R}); the inference is heuristic (X heterozygosity and chrY call count), so treat a mismatch as a prompt to check the sample, not as a finding" | "recorded sex is {R}; the chrX/chrY signal is ambiguous, so it can neither confirm nor contradict it" | "recorded sex is {R}; the genome has no chrX rows to infer from" |
| unrecognised (`{recorded}`) | "recorded sex '{recorded}' is not recognised; inferred sex from chrX/chrY is {I} (heuristic)" | "recorded sex '{recorded}' is not recognised; the chrX/chrY signal is ambiguous" | "recorded sex '{recorded}' is not recognised and the genome has no chrX rows to infer from" |
| missing | "no sex recorded for this genome; inferred sex from chrX/chrY is {I} (heuristic)" | "no sex recorded for this genome; the chrX/chrY signal is ambiguous" | "no sex recorded for this genome and it has no chrX rows to infer from" |

  (When `I` is male/female and R is male/female, "matches" if equal else "differs".) The
  distinction between "no usable non-PAR chrX calls" and "ambiguous ratio" is not surfaced in
  `note`; it is visible as `x_het_ratio=None` versus a number. Never emitted as a hard label and never used to alter
  any other tool's output.

#### 1.5 Optional sources and degradation

Presence is detected the way the rest of the codebase does it: `config.connect_ro(...)`
raising `NotFound` (a `GenoscopeError`) for an absent database file, and `_has_table` /
`_has_columns` for an absent table or column. Each part is computed inside its own guard that
catches **only** `GenoscopeError` (which covers `NotFound` and the `_polygenic_scores`
"not precomputed" error); it sets the part to `None` (or its documented empty form) and
appends a note naming the source and effect. `sqlite3.OperationalError` and every other
exception is **not** caught. Precisely: `tool_guard` (tools.py:119-124) converts only
`GenoscopeError` to `ErrorOut`, so any other exception is **raised out of the tool coroutine
(and the `to_thread` worker)**; it never becomes an `ErrorOut` and skips `usage.record`. Because
the genome DB and its stored statistics are not rewritten by a failed read, a transient failure is not
turned into a permanent "source not available". The notes are fixed strings:

- `subject`: the summary reads `meta` itself on its genome connection (it does **not** reuse
  `config.genome_demographics()`, which swallows every `sqlite3.Error` and returns `{}`, and
  would silently turn a locked or corrupt genome into "not recorded"). `_has_table(gn,'meta')`
  false, or none of `subject_name`/`subject_sex`/`subject_age` with a non-empty value ->
  `subject=None`, note "subject details are not recorded in this genome". Otherwise
  `line` is the present parts joined by `", "` in the order name, sex, age, where the parts are
  the name verbatim, the sex verbatim, and `"age " + age` verbatim (empty/absent fields are
  skipped): all three -> `"Jane, female, age 41"`; no name -> `"female, age 41"`; only age ->
  `"age 41"`; only name -> `"Jane"`. `SummarySubject.sex` is the same `meta` value as
  `SexCheck.recorded`.
- no `callable_regions` (`_has_table`) -> `coverage.available=False`, `coverage.note` = "no
  coverage track for this genome: a site absent from the variant list may be homozygous
  reference or may not have been sequenced, and the two cannot be told apart". When present:
  `callable_bases` / `low_or_no_coverage_bases` = sums of `end-start+1` by status
  (`callable` vs anything else), `fraction_callable = round(callable / (callable + low), 4)`;
  note "coverage is measured over the listed regions only". When the table exists but is empty
  or both sums are 0, `callable_bases` and `low_or_no_coverage_bases` are 0,
  `fraction_callable=None` (no division), `available=True`, and the note is "the coverage
  track is present but lists no regions". The table has one row per BED interval and can be
  large on a whole genome, so this `GROUP BY status` is a full scan of it and is included in
  the budget measurement (1.7, Verification 8).
- snpedia db missing -> `annotation.snpedia=None`, note "SNPedia data is not available";
  `genotype_attrs` missing (`_has_table`) -> same. `genosets_firing=None` with the note
  "genoset rules are not available in this SNPedia build; firing genosets were not
  evaluated" when `_has_table(sn, 'genoset_attrs')` is false (see 1.6; `_genoset_findings`
  alone cannot tell absent from none-firing).
- polygenic scores unavailable -> `polygenic_scores_evaluated=None`, with one of two fixed
  notes told apart by the caught exception: `NotFound` with `entity='prs'` (`prs.db` itself is
  absent) -> "no polygenic score catalog on this server"; `GenoscopeError` with
  `entity='prs_precomputed'` (catalog present, precompute missing or stale) -> "polygenic
  scores are not precomputed for this genome". Any other `GenoscopeError` is also caught but
  gets the second note.
- pubmed corpus missing (`NotFound`, or the file lacks an `articles` table per `_has_table`)
  -> `literature_articles=None`, note "no literature corpus for this genome".
- ancestry, two distinct cases (`AncestrySummary` has no note field, so the explanation lives
  only in `notes`):
  (a) `snpedia.db` absent or `pop_freq` table absent (`_infer_ancestry` raises `NotFound`)
  -> `annotation.ancestry=None`, note "ancestry inference is not available: no ancestry
  frequency table on this server".
  (b) `_infer_ancestry` returns `superpopulation=None` (fewer than `_ANCESTRY_MIN_MARKERS`
  markers) -> `annotation.ancestry=AncestrySummary(superpopulation=None, confidence=0.0,
  markers_used=<n>)` (kept so the marker count is visible), note "ancestry could not be
  inferred: too few ancestry-informative markers in the genome".

The genome being absent is not degraded: `NotFound` propagates as the ordinary error.

#### 1.6 Annotation counts and reuse

- `snpedia`: `pairs, _, _ = _carried_genotypes(None, None, None, None, None, None)`;
  count by `repute` (`Good`/`Bad`/other, case-insensitive via `_direction`), and
  `magnitude >= 1`. `genosets_firing`: first `with closing(config.connect_ro("snpedia")) as
  sn: _has_table(sn, 'genoset_attrs')`; when false, `None` plus the 1.5 note; when true,
  `len(_genoset_findings(None, None, None, None))` (an empty list then means none fire,
  including the case of no genoset with criteria, which is reported as 0).
- `polygenic_scores_evaluated`: `_polygenic_scores(None, None, None, 0.9, None,
  "coverage_desc", 1, 0).total_matches` (the same filter `polygenic_scores` applies by
  default).
- `literature_articles`: `SELECT count(*) FROM articles` on the pubmed corpus.
- `ancestry`: `_infer_ancestry()` -> `superpopulation`, `confidence`, `markers_used`.

Totals and the `meta` table (the 1.3 statistics already contain `COUNT(*)` and `norsid`, so
nothing is saved by trusting `meta`; **reported counts come from the scan/precompute, not from
`meta`**, which is only a cross-check):

- `VariantCounts.total` = the sum of `n` over all 1.3 groups; `VariantCounts.no_rsid` = the sum
  of `norsid`. Both are **always the scan/precompute values**, so `total == autosomes + chr_x + chr_y +
  chr_m + other_contigs` and `total == snv + indel_other` hold by construction.
- `other_gt = total - heterozygous - homozygous_alt - hom_ref_rows` (the scan `total`, never the
  `meta` one). `haploid` stays a subset of `other_gt`; `hom_ref_rows` is a separate field, not
  part of `other_gt`, so `total == heterozygous + homozygous_alt + hom_ref_rows + other_gt`.
- When the `meta` table is absent (`_has_table(gn,'meta')` false) there is no cross-check and no
  note. When `meta` has numeric `total_variants` and `variants_with_rsid` (both parse as `int`),
  the expected values are `meta_total = total_variants` and `meta_no_rsid = total_variants -
  variants_with_rsid` (on the production genome `total_variants`=4,870,614 and `variants_with_rsid`=4,859,556 give 11,058, equal to the stats).
  If `meta_total != total` or `meta_no_rsid != no_rsid`, `notes` gets exactly one entry: "meta
  totals (total_variants=<a>, variants_with_rsid=<b>) differ from the scanned counts
  (total=<c>, no_rsid=<d>); the scanned counts are reported". When a key is absent or
  non-numeric there is no check and no note. `annotation_rate` is not read.
- (`meta` on the production genome has no `subject_*` keys and `pipeline_exit_code` = `2`;
  neither is used for any statistic. `annotation_rate` is 99.8 there.)
- The row count is also used as a staleness check on stored statistics (1.7).

The payload stays internally consistent because the scan/precompute value wins; a
disagreement with `meta` is only a note.

The reused internals are not free (`_polygenic_scores` evaluates every score,
`_infer_ancestry` loads `pop_freq`); together with `_carried_genotypes` and the article count
they cost about 4 s (1.5 / 1.2 / 1.0 / 0.2 s measured on the production genome) and stay live
(1.7).

#### 1.7 Precomputed variant statistics and the performance budget

(D4. No in-process memo, no warm-up task. The Fly machine runs with `auto_stop_machines =
"stop"` and `min_machines_running = 0`, so the process is gone after every idle period and
the first `genome_summary` of almost every session would pay the full scan.)

**Script.** New `build_genome_summary.py --genome <result.sqlite>` at the repo root, modelled
on `build_prs_precomputed.py`: imports `_variant_stats` (1.3) from `mcp_server.tools`; opens
the genome read-only to compute it; then writes the result as one JSON value in the genome
`meta` table, key `genome_summary_stats`, with `INSERT OR REPLACE INTO meta(key, value)` in a
short write transaction, preceded by `CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT)` in the same transaction (a genome without a `meta` table, as every existing test fixture is, then still gets the row; no new exit code). `--genome` defaults to `config.genome_db_path()`. Exit codes follow
the PRS script: 0 written; 1 genome not found (message on stderr); 2 nothing to do (genome has
no `variants` table). The JSON carries `stats_version`: a module constant `STATS_VERSION` (an
integer, initially 1) in `tools.py`, to be bumped whenever the set or meaning of the statistics
changes, so a later change invalidates old rows. No new table.

**Pipeline.** `webapp.py` runs it right after the PRS precompute step (after the
`_safe_step(..., "prs_precompute", ...)` call at about line 664), as another `_safe_step`
with phase name `"genome_summary"`, script `build_genome_summary.py`, args `"--genome",
"result.sqlite"`. Failure semantics are exactly those of that step (read from `_safe_step`,
webapp.py:382): rc 0 -> done, rc 2 -> skipped, any other rc, exception or timeout -> failed;
it never raises and never fails the job, because the annotation result already stands, and
the tool then uses the live fallback below. The change is the minimum number of lines (the
one call, two physical lines, plus its comment; no other edit in `webapp.py`; another session
has uncommitted edits to `webapp.py` on `main` that will be merged later). It does **not** add an entry to `WORK_PHASES` (decided, no tuple). `_phase_view`
(webapp.py:763-800) iterates `WORK_PHASES` only, so `starts`/`outcomes` entries for the
unknown key `genome_summary` are never read; the only other consumer of the phase is the raw
`"phase": j.get("phase")` string in the status JSON (webapp.py:937), which simply carries the
new name. The one visible effect: the stepper shows no running step for the roughly 13 s the
script takes (`prs_precompute` already shows its outcome and `pmids` is still pending). The
`webapp.py` diff is therefore exactly the one `_safe_step` call and its comment.

**Read path.** `genome_summary` reads `meta.genome_summary_stats` with a keyed read on the
genome connection (milliseconds), guarded by `_has_table(gn,'meta')`: an absent `meta` table is
treated as "key absent" (live fallback plus the computed-live note below). The stored statistics are used only when the value parses as
JSON, `stats_version == STATS_VERSION`, and `row_count` equals `SELECT count(*) FROM variants`
(0.07 s measured; guards against a genome file rewritten without re-running the script).
Otherwise (key absent, unparsable, other version, or row count differs) `_genome_summary`
calls `_variant_stats` live on the same connection (shared code) and adds exactly one `notes`
entry: "variant statistics were computed live because they are not precomputed for this
genome (or are out of date); run `python build_genome_summary.py --genome <path>` to
precompute them". A live-path failure (`sqlite3.OperationalError`) propagates as in 1.5. The
tool never writes to the genome DB.

**What stays live (about 4 s together).** `_carried_genotypes(None x 6)`, `_genoset_findings`,
`_infer_ancestry()`, `_polygenic_scores(None, None, None, 0.9, None, "coverage_desc", 1, 0)`,
the `articles` count and the `callable_regions` `GROUP BY status` depend on catalogs and
files that change independently of the genome, so they are not precomputed.

**Budget (measured on the production genome, 4,870,614 rows, 464 MB, 4 CPUs, warm page
cache, read-only, D4).**

| Statement | Time |
|---|---|
| Earlier draft statement (CTE with per-row `upper()`/`CASE` PAR flag, `GROUP BY chrom, par`; index scan plus temp b-tree) | 22.5 to 23.7 s |
| 1.3 scan statement (`GROUP BY chrom`) | 12.5 to 12.6 s |
| Four PAR range queries | 0.03 s total |
| `_carried_genotypes` / `_infer_ancestry` / `_polygenic_scores` / `count(*) FROM articles` | 1.5 / 1.2 / 1.0 / 0.2 s |
| `count(*) FROM variants`; `SELECT DISTINCT chrom` | 0.07 s; 0.38 s |

The 1.3 form matched the 23 s form exactly (total 4,870,614; snv 3,776,601; ti 2,531,005;
Ti/Tv 2.032; no-rsID 11,058). Targets: **about 5 s with stored statistics; under 20 s on the
fallback path** (12.5 s scan plus about 4 s live parts plus the row count). If Verification 8
measures the fallback over 20 s, that is reported as a finding to the user rather than
accepted silently.

**Rollout.** The orchestrator runs `build_genome_summary.py` once per existing genome at
deploy time (webapp.py only covers new uploads); until then, an existing genome takes the
live fallback and shows the "computed live" note.

**Whole-table reads.** A cold fallback call issues exactly one whole-table `variants`
statement (the 1.3 scan; the PAR queries and `count(*)` are not counted, see Verification 6);
a call with valid stored statistics issues none. The other `variants` statements a call makes
(through `_carried_genotypes`, `_user_plus_genotypes`, `_genoset_findings`) are indexed lookups
with a `WHERE`.

#### 1.8 `next`

Built by code, in this order, each only if its source section is present:
`discover()` and `discover(lens='good_news')` when `annotation.snpedia` is present;
`discover(lens='polygenic_extremes')` when `polygenic_scores_evaluated` is a positive
integer. `infer_ancestry()` is not suggested because the summary already contains it.
Maximum three; empty when nothing annotated is available. Every emitted string resolves
against the fixtures (test, section Verification). These conditions are read from the summary
already built (no extra database check), so D9 does not apply here.

### 2. Result hooks

#### 2.1 `next` on the five output models

Add `next: list[str] = []` to `VariantsOut`, `FindingsOut`, `AncestryOut`, `LiteratureOut`,
`PrsOut` (declared last so the field order of existing fields is unchanged). It is a plain
field, not part of any cap logic; `Capped.cap` measures it as part of the payload. At most
three strings; the style is `name(arg='value')` with Python-repr quoting, as in discover.
Candidates are produced in the order listed for each tool; a candidate whose prerequisite
(table below) is not met is **omitted, never raised**, and the next candidate takes its place;
stop at three.

`query_variant` (`_query_variant`):
1. `query_findings(rsid='<rsid>')`, where `<rsid>` is the normalised **queried** rsID
   (`_norm_rsid`, the value `_carried_genotypes` filters on) for a by-rsID call, even when the
   hit came through the position-recovery path (tools.py:1121-1124: ACTN3 queried rs1815739,
   stored rs1857733425; `genotype_attrs` is keyed on the queried one), and the **first returned
   row's stored rsID** for a by-position call. By-position with an empty stored rsID: omitted.
   Emitted only when `genotype_attrs` has a row for that rsID (prerequisite table). An empty
   `query_findings` follow-up is otherwise accepted: the row exists but the user's genotype
   may not be one SNPedia lists.
2. `status` `homozygous_reference` / `no_coverage` (no rows): no string.

`query_findings` (`_query_findings`), computed from the first returned finding and the
arguments (first-item-only, so the strings are stable when the cap sheds trailing items):
1. if no `population` argument was passed and the first finding is `type='snpedia'`:
   `infer_ancestry()` (the `population=` annotation needs it);
2. `search_literature(pmid='<p>')` where `<p>` is the **first of the first finding's `pmids`
   that exists in the per-genome `articles` table**. The lookup is
   `SELECT pmid FROM articles WHERE pmid IN (...)` **chunked by 900** like every other `IN`
   list in tools.py (a heavily cited Rs page can exceed SQLite's variable limit on older
   builds); the present set is collected over all chunks, then `<p>` is chosen by the finding's
   own `pmids` order. `articles.pmid` is TEXT and `pmids` are strings: bind and compare
   `str(pmid)`. A pubmed file with no `articles` table (`_has_table`) is treated as "no
   corpus": the string is omitted, not raised. If none is present, or there is no corpus, the
   string is omitted. SNPedia-cited PMIDs are
   not guaranteed to be in the corpus, and `search_literature(pmid=...)` returns `ErrorOut`
   for one that is not (`_fetch_article`, tools.py:1343); discover likewise drills only to
   PMIDs it found in the pubmed tier map;
3. if the call was a whole-genome browse (no `rsid`, `gene`, `chrom`, `keyword`):
   `discover()`.
**Empty returned list**: all three rules are defined on the returned `findings` list, not on
`total_matches`. If `findings == []` (zero matches, or a non-zero `total_matches` with an
offset past the end) then `next == []`; rule 3 does not fire on an empty page (the existing
`suggestion` field already steers).

`infer_ancestry`: when `superpopulation` is not null: `query_findings(population='<pop>')`,
`discover(population='<pop>')`, `polygenic_scores(population='<pop>')`. Null: none.

`search_literature`: for a keyword/list search with `total_matches > 0`:
1. `search_literature(pmid='<first article pmid>')`, emitted only when the call used
   `include_abstract=False` (otherwise the abstract is already present; the pmid is in the
   corpus by construction);
2. `query_findings(keyword=<the original query argument, repr>)`, to reach the user's
   carried variants for the same terms.
For an exact `pmid=` fetch: none (no reliable derivation of a follow-up). **Empty returned
list**: both strings are defined on the returned `articles` list; if `articles == []` (zero
matches, or `total_matches > 0` with an offset past the end) then `next == []` and rule 2 is
not emitted either, so `<first article pmid>` is always defined when a string is emitted.

`polygenic_scores`: when `factors` is non-empty: `infer_ancestry()` if no `population` was
passed; `discover(lens='polygenic_extremes'[, population='<POP>'])` always. `polygenic_scores`
does not validate `population` (any string is accepted and merely yields
`reference_population_mismatch`), but `discover` returns `ErrorOut` for anything outside
`_SUPERPOPS` after `.strip().upper()` (tools.py:2362-2366). Rule: `population=` is included
**only when** `population.strip().upper()` is in `_SUPERPOPS`, and the emitted value is that
normalised upper-case value; otherwise `discover(lens='polygenic_extremes')` is emitted
without it. Empty `factors`: none.

**Prerequisites per string** (D-c: only calls whose prerequisite data source is present are
emitted; the callee's own requirement is what is checked, not the calling tool's):

| String | Callee needs | Check made when building `next` |
|---|---|---|
| `query_findings(rsid=...)` (from `query_variant`) | `snpedia.db` with `genotype_attrs` | `connect_ro("snpedia")`; `_has_table(sn,'genotype_attrs')`; `SELECT 1 FROM genotype_attrs WHERE rsid=? LIMIT 1` |
| `query_findings(population=...)` (from `infer_ancestry`), `query_findings(keyword=...)` (from `search_literature`) | `snpedia.db` with `genotype_attrs` | `_has_table(sn,'genotype_attrs')` |
| `infer_ancestry()` (from `query_findings`, `polygenic_scores`) | `snpedia.db` with `pop_freq` | `connect_ro("snpedia")`; `_has_table(sn,'pop_freq')`. A missing `snpedia.db` (`NotFound` from `config.connect_ro`) omits the string, mirroring `_discover_population` (tools.py:1950-1954); the other four tools do not otherwise require `snpedia.db`, so this connection is opened solely for the check |
| `search_literature(pmid=...)` (from `query_findings`) | the PMID in the pubmed `articles` table | the `articles` lookup above (`NotFound` -> omit) |
| `search_literature(pmid=...)` (from `search_literature`) | pubmed corpus | none beyond the call having returned articles |
| `discover()`, `discover(population=...)` | `snpedia.db` with `genotype_attrs` | as the `query_findings` rows (the 1.8 rule) |
| `discover(lens='polygenic_extremes'...)` | precomputed scores | none from `polygenic_scores` (factors non-empty proves it); from `genome_summary`, `polygenic_scores_evaluated` positive |
| `polygenic_scores(population=...)` (from `infer_ancestry`) | `prs.db` present, and `prs_precomputed` rows for the served catalog in the **genome** DB (otherwise `ErrorOut`, tools.py:1687) | In this order: (1) `config.connect_ro("prs")` succeeds (`NotFound` -> omit; first, because `config.catalog_sig` does a bare `os.stat` and would raise `FileNotFoundError` on an absent file); (2) on `closing(config.connect_ro("genome"))`: `_has_table(gn,'prs_precomputed')`, then `SELECT 1 FROM prs_precomputed WHERE catalog_sig=? LIMIT 1` with `config.catalog_sig(config.prs_db_path())` |

Every check is a single `sqlite_master` lookup and at most one indexed `LIMIT 1` row read on a
connection opened with `closing(config.connect_ro(...))`; none scans a table.

**A failing prerequisite check never fails the tool (D9).** The hint is optional; the tool's
own data was read successfully. Each check is wrapped so that on **any** exception (`NotFound`
or other `GenoscopeError` from `config.connect_ro` meaning "source absent", and also
`sqlite3.OperationalError` such as "database is locked" while `pubmed.sqlite` is being written
during an upload, I/O errors, anything) the affected `next` string is omitted and the result is
returned intact. Only the genuinely-absent case (`NotFound`/`GenoscopeError`) is silent; every
other exception is logged server-side with `logging.Logger.warning(..., exc_info=True)` naming
the string it suppressed. `mcp_server/tools.py` has no logger today (`usage.py`
has `genoscope.usage`), so the new section adds `import logging` at the top of `tools.py` and
one module-level `_log = logging.getLogger("genoscope.tools")`, the same stdlib pattern as
`usage.py`. The wrapper is one helper in the new section used by every prerequisite check;
it does not raise. The 1.5 degradation guards for the summary's own data sources are unchanged (they
decide notes, not hints). Each presence check is computed once per call and shared between
candidates. This replaces the earlier "locked database raises out of the tool" behaviour for
hook checks, so the five existing tools cannot newly fail because of an unreadable
`snpedia.db`.

Resolution requirement (mirrors the discover test): each `next` string produced on the test
fixtures parses to a registered tool name plus keyword literals and runs without returning
`ErrorOut`.

#### 2.2 Plain-text SNPedia content (D1, D2, D3)

`Finding.content` is replaced by cleaned plain text for `type='snpedia'` and
`type='genoset'` findings; there is no second field and no format parameter.

New pure function `_wikitext_to_text(wikitext: str | None) -> str | None` in the new
section. `_attach_content_and_pmids` and `_attach_genoset_content` call it on the result of
`_wikitext(...)`. Deterministic and **total by construction**: a single left-to-right scanner
with explicit depth counters for `{{ }}` and `[[ ]]`; an opener with no matching closer is
emitted as literal text, so no input can raise and there is no catch-all `except`. It is
idempotent on text without markup.

**Which page feeds `content`.** For `type='snpedia'` findings `_attach_content_and_pmids`
reads the SNP page titled `Rs<n>` (the rsID page), not the genotype pages `Rs<n>(A;G)`.
So the SNP-page templates below (ClinVar, GWAS, OMIM and so on) do reach `content`. For
`type='genoset'` findings `_attach_genoset_content` reads the `Gs<n>` page.

Template inventory (measured read-only on the production `snpedia.db`, 261,074 `Rs` pages,
34 distinct template names, only 19 pages contain a wiki table) drives the allow-list.
Rules, applied in this order:

0. If the stripped text starts with `#REDIRECT` (case-insensitive) followed by `[[target]]`,
   the result is `Redirect: <target>` and no further rule runs (otherwise rule 5 would turn
   `#` into a list marker).
1. `<!-- ... -->` comments, `<ref ...>...</ref>`, `<ref ... />`, `<nowiki>`/`<gallery>`
   blocks, and `__MAGIC__` words are removed.
2. Templates `{{Name|...}}` (balanced, nesting-aware; the template is consumed whole, so any
   `[[link]]` or nested template inside a dropped template is dropped with it, before rule 4
   runs). Names match case-insensitively with surrounding whitespace trimmed. **The kept set
   is an explicit allow-list in code; an unrecognised template is dropped, never rendered
   raw.** Empty and `None` argument values are omitted from every kept line. Handling:

| Template | Handling |
|---|---|
| `Rsnum`, `Genotype`, `on chip`, `population diversity` | dropped (data is in structured `Finding` fields or `population=`) |
| `ClinVar` | one line (below) |
| `PMID Auto` | `PMID <n>: <Title>` (`<n>` from `PMID=`, else first positional; `: <Title>` only when a non-empty `Title=` is present; other arguments such as `OA=` ignored; no digits -> dropped) |
| `PMID Auto GWAS` | one line: `PMID <n>`, `Trait`, `Pval`, `OR` (omitted when `None`/empty), `RiskAllele` |
| `omim` | `OMIM <id>` plus `: <desc>` when `desc` present |
| `PMID` | `PMID <n>` inline |
| `GWAS Summary` | one line: `PubMedID`, `Condition`, `Risk Allele`, `pValue`, `OR`, `95CI` |
| `Report GE` | one line: `PubMed`, `Disease`, `RiskAllele`, `OddsRatioAll`, `RiskPopulation` |
| `doi` | `doi:<value>` inline |
| `hgsnp` | one line: `derived_haplogroup`, `ancestral_allele`, `derived_allele`; `haplogroup|X` -> `haplogroup X`; `haplogroup snp` and the bare marker dropped |
| `Include|ClinGen Actionability X`, `:ClinGen Actionability X` (transclusions) | `ClinGen actionability list: X` |
| `Genoset` (genoset pages) | dropped (magnitude/repute/summary are structured fields) |
| `{{#show: ...}}` parser function (genoset criteria sub-pages) | rendered as nothing |
| everything else (`snp near feature`, `cpmc snp`, `interesting`, `bug`, `needs`, `watson alignment`, `:Methylmalonic aciduria carrier`, unknown names) | dropped |

   **Literal formats of the kept families** (every one fixed here; Verification 11 asserts them
   exactly). In each, a segment whose argument is empty or `None` is omitted together with its
   label and its `; ` separator; `<n>` is the digits of the PMID argument; a line with no
   segments at all and no `<n>` is dropped.

   | Family | Output (`\n` = emitted on its own line, see "Placement") |
   |---|---|
   | `PMID Auto GWAS` (`PMID`, `Trait`, `Pval`, `OR`, `RiskAllele`) | `GWAS (PMID <n>): <Trait>; p=<Pval>; OR <OR>; risk allele <RiskAllele>` verbatim as the example `GWAS (PMID 123): Trait; p=1e-8; OR 1.4; risk allele A`; with no segments `GWAS (PMID <n>)`; with no `<n>` `GWAS: <segments>` |
   | `GWAS Summary` (`PubMedID`, `Condition`, `pValue`, `OR`, `95CI`, `Risk Allele`) | `GWAS summary (PMID <n>): <Condition>; p=<pValue>; OR <OR>; 95% CI <95CI>; risk allele <Risk Allele>`; same no-segment and no-`<n>` rules |
   | `Report GE` (`PubMed`, `Disease`, `OddsRatioAll`, `RiskAllele`, `RiskPopulation`) | `Association report (PMID <n>): <Disease>; OR <OddsRatioAll>; risk allele <RiskAllele>; population <RiskPopulation>`; same rules |
   | `hgsnp` (`derived_haplogroup`, `ancestral_allele`, `derived_allele`) | `Haplogroup SNP: derived haplogroup <derived_haplogroup>; ancestral allele <ancestral_allele>; derived allele <derived_allele>`; all three empty -> dropped |
   | `haplogroup\|X` | `haplogroup X` (inline) |
   | `omim` | `OMIM <id>` or `OMIM <id>: <desc>` |
   | `PMID Auto`, `PMID`, `doi`, ClinGen, `ClinVar` | as in the table above and the ClinVar paragraph below |

   `ClinVar` full format: `ClinVar (SNPedia snapshot, allele <A>): <sig words> for <condition>;
   review: <CLNREVSTAT>; <CLNACC>`, where `<A>` is `FwdALT` when `Reversed` (trimmed,
   lower-case) is `true`, `yes` or `1`, else `ALT` (no allele known -> `ClinVar (SNPedia
   snapshot)`); ` for <condition>` is omitted without `CLNDBN`/`Disease`; the `review:` and
   accession segments are omitted when empty; no `CLNSIG` and no condition -> the line is
   dropped.

   **Placement.** The families `ClinVar`, `PMID Auto`, `PMID Auto GWAS`, `omim`, `GWAS
   Summary`, `Report GE`, `hgsnp` and ClinGen transclusions are *block* lines: each is emitted
   with a newline before and after, wherever it appears (in prose, or inside a list item,
   where it ends the item's line and the block line follows without a `- ` marker). `PMID`,
   `doi` and `haplogroup|X` are *inline*: replaced in place with no added newline. Text emitted
   by a kept template is opaque to rule 5: its leading characters are never read as heading or
   list markers.

   **Arguments of kept templates.** An argument value is converted before it is placed in a
   line: nested `{{...}}` templates inside the value are dropped (not rendered, even if the
   nested name is itself allow-listed), `[[target|label]]` / `[[target]]` follow rule 4,
   `'''`/`''` are removed. So `Title=A [[gene]] study {{PMID|9}}` gives `A gene study`, and
   no `{{` or `[[` survives for balanced input. Positional arguments contain no `=`; the first
   `=` in an argument splits name from value, names compared case-insensitively, trimmed.
   **Exception, `ClinVar` only:** the template splitter splits on every `|`, but `ClinVar`
   values such as `CLNSIG=4|5` are `|`-joined. Inside `ClinVar`, a positional argument (no `=`)
   that follows a named argument is a continuation of that argument's value: it is re-joined to
   it with `|` (so `CLNSIG=4|5` arrives as `CLNSIG` = `4|5`). A positional argument before any
   named argument is ignored.

   **ClinVar line.** From `CLNSIG`, `CLNDBN` (or `Disease`), `CLNREVSTAT`, `CLNACC` and the
   allele it applies to (`ALT`, or `FwdALT` when `Reversed` selects the forward fields).
   `REF` and `FwdREF` are **not** rendered: the line names only the allele, as in the literal
   format above; every other argument (`VP`, `SSR`, `SAO`, `WGT`, `GENEINFO`, `CLNDSDB...`,
   `CAF`, ...) is dropped. `CLNSIG` on these pages is the old numeric ClinVar VCF code
   (values seen 5, 4, 255, 7, 1, 2, 3, 6, 0 and `|`-joined multiples). Each code maps to
   words: 0 uncertain significance, 1 not provided, 2 benign, 3 likely benign, 4 likely
   pathogenic, 5 pathogenic, 6 drug response, 7 histocompatibility, 255 other; a `|`-joined
   value maps each part and joins them with `/`; an unmapped code is shown as the raw code.
   **Multi-valued fields.** `CLNDBN`/`Disease`, `CLNREVSTAT` and `CLNACC` may also be
   `|`-joined (old ClinVar VCF encoding). They are listed, not paired with the corresponding
   significance: each field's parts (empty and `not_provided`/`not provided` parts dropped,
   duplicates removed, order kept) are joined with `, ` for conditions and review statuses and
   with `, ` for accessions, e.g. `ClinVar (SNPedia snapshot, allele A): pathogenic/likely
   pathogenic for Cond1, Cond2; review: criteria provided, single submitter; RCV1, RCV2`.
   **Undefined cases.** `CLNSIG` absent or empty but a condition present: the sig words and
   ` for ` are replaced, giving `ClinVar (SNPedia snapshot, allele A): condition: <condition>;
   review: <status>; <accession>` (the same omission rules for review and accession). Neither
   `CLNSIG` nor a condition: the line is dropped (as above).
   The line describes the SNP's alternate allele, not the user's genotype, and is SNPedia's
   stored snapshot, not current ClinVar, and must say both, for example `ClinVar (SNPedia
   snapshot, allele A): pathogenic for <condition>; review: <status>; RCV...`.
3. Tables `{| ... |}` are dropped (only 19 `Rs` pages and no `Gs` page contain one; no
   flattening, D3).
4. `[[File:...]]`, `[[Image:...]]`, `[[Category:...]]` are dropped; `[[target|label]]` ->
   `label`; `[[target]]` -> `target`; external links `[http://x label]` -> `label`, bare
   `[http://x]` -> `http://x`. Text produced by kept templates goes through rules 4 to 6.
5. Line-start constructs, recognised **only at the start of a line** (a `*`, `#`, `=` or `:`
   mid-line is literal text): headings of any level `=` to `=====` (`^(={1,5})\s*(.*?)\s*\1\s*$`)
   -> `Title:` on its own line, the level is not preserved; a leading run of `*` and `#`
   characters, nested or mixed (`**`, `#*`, `*#`), -> a single `- ` (nesting is flattened, no
   indentation); a leading `:` run (indent) is removed and the text kept; a `;` definition
   line `; term : definition` -> `term: definition` (split at the first ` : `), `;term` alone
   -> `term:`; a leading run mixing `;`/`:` with `*`/`#` is treated as a list item if it
   contains `*` or `#`, else by its first character. Then `'''` and `''` removed;
   `<br>`/`<br/>` -> newline; remaining HTML tags removed (inner text kept).
6. Whitespace: runs of spaces collapse, lines trimmed, three or more newlines collapse to
   two, leading/trailing whitespace stripped.

**Genoset pages (D3).** Measured: 570 `Gs` pages, none with a wiki table, 290 with a
template (`Genoset` infobox on 283, plus `PMID`, `pagename`, `#show:`). Criteria live on
separate `Gs.../criteria` pages, either as a logic expression such as
`and(rs7538876(A;A),rs801114(G;G))` (plain text, survives conversion) or as a `#`-list using
`{{#show: ...}}`. The same converter runs; the `Genoset` infobox is dropped (magnitude/repute/summary are
structured fields), and `{{#show: page | ...}}` renders as nothing (the link text before it
already names the genotype). `_attach_genoset_content` reads only the `Gs<n>` page, never
`Gs<n>/criteria` (verified at tools.py:952), so the criteria-page forms described above (the
logic expression and the `#`-list with `{{#show: ...}}`) do not reach `Finding.content`; the
`#show:` rule matters only when such text appears on a `Gs<n>` page itself.

If the result is empty the content is `None`. This is **not** distinguishable from "no page":
`_attach_content_and_pmids` also leaves `content=None` when there is no page, and the spec
does not add a flag for it. Template-only pages are common and may give `content=None`; such
a finding still carries its structured fields and `pmids`. Unrecognised constructs outside
templates are left as text. The output never contains `{{`, `}}`, `[[` or `]]` for balanced
input.

Side effect (accepted): the keyword index is built over the raw wikitext, so a `keyword`
may match text inside a dropped template; the returned finding's `content` then may not
contain the keyword, and the match explanation lives in the structured fields.

The `Finding.content` docstring and the `query_findings` description say "plain-text SNPedia
page prose" instead of "wikitext". The implementation reports the before/after size on the
fixture page in the test as a regression guard (plain <= raw), not a size promise.

#### 2.3 `rarity_phrase` on `Finding`

Add `rarity_phrase: str | None = None` to `Finding`. In `_attach_population_freq`, where
`f.population_geno_freq = af` is set, also set `f.rarity_phrase = _rarity_phrase(af,
pop)` **iff** `af > 0` (the helper rejects 0). When `af == 0` the existing
`frequency_flag="absent_in_population"` already carries the meaning and `rarity_phrase`
stays `None`. Example: "about 1 in 40 people of EUR ancestry". Only for `type='snpedia'`
findings and only when `population` was supplied, exactly where `population_geno_freq` is.

#### 2.4 `evidence_label` on `Finding` (pmid) and `Article`

Add `evidence_label: str | None = None` to `Finding` and `Article`. Set it from
`_TIER_LABEL[evidence_tier]` when `evidence_tier` is in 1..4, else `None` (tier column
absent -> `None`, no fabricated label). Set at the `Finding(type='pmid', ...)` construction
(tools.py:745) and in `_article_from_row` (so the keyword, LIKE-fallback and by-PMID paths
all carry it). A shared helper `_tier_label(tier)` (new section) wraps the lookup. The
numeric `evidence_tier` is unchanged and stays the contract (evidence-tier spec).

#### 2.5 Docstring and schema comment touch-ups (minimal)

Only: `Finding` docstring/field comments (`content` plain text; the two new
fields), a one-line mention of `next` and `genome_summary` in each affected tool
docstring. No other description text changes.

#### 2.6 Resources

`mcp_server/resources.py` wraps three tools: `genome://variants/{rsid}` (`query_variant`),
`genome://findings/{rsid}` (`query_findings`) and `genome://literature/{pmid}`
(`search_literature`), each returning the tool's `model_dump_json()`. Plain-text `content`,
`next`, `rarity_phrase` and `evidence_label` therefore appear in resource payloads. This is
intended: the resources are the same data addressed by URI, and `next` strings are valid
tool calls in either channel. No resource code changes. Checked: the only test touching these
three resources is `tests/test_tools.py:813` (`test_article_resource`), which asserts
`articles[0]["pmid"]` and the `not_found` error payload, both unaffected by additive fields;
the `_cap_list`/`_cap_region` logic in `resources.py` applies only to the non-tool resources
(mesh vocabulary, region, prs topics) and never sees the new fields. A resource-level
`next` for `genome://` URIs is not added.

### 3. Payload effect

`next` adds at most three short strings per response (about 150 chars); `rarity_phrase` and
`evidence_label` add 40-60 chars to the findings that carry them. Plain-text content
shrinks `query_findings` responses. The `Capped` machinery measures all of it; no cap
logic changes. `genome_summary` is bounded (a fixed set of scalars, <~3 KB serialised) and
is not `Capped`.

### 4. Errors and degradation summary

| Condition | Behaviour |
|---|---|
| genome absent | `ErrorOut` `not_found` (standard `connect_ro`) |
| any optional source/section absent | that section `null`/empty plus a `notes` entry; never an error |
| `callable_regions` absent | `coverage.available=false` with the "cannot distinguish homozygous reference from not sequenced" note |
| sex data ambiguous or recorded sex missing | `inferred="undetermined"`/`consistent=null` plus note; never raises |
| wikitext conversion hits an unknown construct | left as text; converter never raises |
| a `next` prerequisite check raises (D9) | string omitted, result intact, warning logged on `genoscope.tools`; never raises |
| stored statistics missing or stale (D4) | live scan through the same function plus the "computed live" note |
| `rarity_phrase` with `freq == 0` | field left `None` (absent flag already set) |

## Files in play

- `mcp_server/schemas.py`: new summary models (before the discover block); `next` on five
  outputs; `rarity_phrase`, `evidence_label` on `Finding`; `evidence_label` on `Article`.
- `mcp_server/tools.py`: new `# ─── genome_summary ───` section before the discover header
  (tool, `_genome_summary`, `_variant_stats`, `STATS_VERSION`, `_wikitext_to_text`, `_tier_label`, `next` builders and
  source-presence helpers); surgical edits in `_query_variant`, `_query_findings`,
  `_attach_content_and_pmids`, `_attach_genoset_content` ,
  `_attach_population_freq`, `_pmid_findings`, `_article_from_row`,
  `_search_literature*`/`_fetch_article` return sites, and the `infer_ancestry` /
  `polygenic_scores` tool bodies (which call the new `_infer_ancestry_hooked` /
  `_polygenic_scores_hooked` workers in the new section). `_infer_ancestry`,
  `_score_ancestry` and `_polygenic_scores` are **not** edited. Nothing inside the discover
  section.
- `build_genome_summary.py` (new, repo root; imports `_variant_stats` from `mcp_server.tools`).
  `webapp.py`: one `_safe_step` call after the PRS precompute (1.7), nothing else.
- `tests/test_summary_hooks.py` (new). `tests/test_discover.py`: one-line edit adding `"next"` to
  the expected set in `test_output_models_gain_no_fields` (:425-430, D5); nothing else in that
  file. `specs/mcp.spec.md` §8 updated after implementation.
- Not edited, but output changes flow through: `mcp_server/resources.py` (see 2.6).
- Not touched: `app.py` INSTRUCTIONS, `prompts.py`, `requirements.txt`, `usage.py`,
  `tests/test_tools.py`, ingest scripts, `build_prs_precomputed.py`, any other part of `webapp.py`, and every part of `tests/test_discover.py` other than the
  D5 line.

## Verification

Tests in `tests/test_summary_hooks.py` (hermetic fixtures, built in-file; reuse fixture
builders by import only where they are importable without editing the source files):

1. **Variant stats**: a fixture genome with known SNV/indel/het/hom/Ti/Tv/no-rsID/chrom
   mix (including a row with `alt='*'`, one with `alt='.'` and one with `alt='N'`, which
   count in `indel_other` and in neither `transitions` nor `transversions`; including `chr`-prefixed, bare and lower-case `chrx` names, chrX non-PAR + PAR rows,
   chrY non-PAR + PAR rows with rows inside and just outside each PAR window edge, chrM `MT`, haploid `gt='1'` rows, a `0/0` row and a `0|0` row (asserting `hom_ref_rows == 2` exactly, that they are in neither `heterozygous` nor `other_gt`, and that no string of the payload contains "variants the person carries"); both `chrX`-style and bare `X` storage) -> exact counts, including the non-PAR counts derived by subtraction, `ti_tv`,
   chromosome-class sums, `haploid`, and the rounded `ti_tv` value (3 decimals), `mean_dp`/`mean_gq`
   (1 decimal). Meta-total cases: (i) a genome with `meta.total_variants` and
   `variants_with_rsid` equal to the scan (so `no_rsid = total_variants - variants_with_rsid`
   matches) -> no `notes` entry; (ii) `meta` totals deliberately different -> the scan/precompute values are
   reported, `total == autosomes + chr_x + chr_y + chr_m + other_contigs == snv + indel_other`,
   `other_gt == total - heterozygous - homozygous_alt - hom_ref_rows`, and `notes` contains exactly the one
   fixed mismatch entry; (iii) `meta` keys absent or non-numeric -> no note. A genome without
   `dp` and/or `gq` columns -> null means, `rows_with_dp`/`rows_with_gq` `0`, and the fixed
   notes of 1.3; an empty or zero-width `callable_regions` -> `fraction_callable=None`, no
   exception, and the fixed note of 1.5. Why: the chromosome-prefix bug class would silently zero
   the sex check. The same fixture run through the stored path (after `build_genome_summary.py`) and the live path gives identical `VariantCounts`/`SexCheck`/`CallQualityStats`.
2. **No-rsID wording**: `no_rsid_note` contains "not matched to a dbSNP record" and no
   emitted string in the whole `GenomeSummaryOut` contains "novel" or "private mutation".
3. **Sex check**: male-like fixture with diploid-only calls (low X het, many Y) -> `male`;
   male-like fixture with haploid `gt='1'` non-PAR X calls and no diploid X calls -> `male`
   (not `undetermined`); female-like -> `female`; ambiguous -> `undetermined`; chrX rows
   present but all in PAR (or all no-call) -> `inferred == 'undetermined'`,
   `x_het_ratio is None`, and `note` equal to the table's "ambiguous" text for the given
   recorded value (1.4 deliberately does not surface the no-usable-calls distinction in
   `note`); no chrX rows -> `inferred=None`; female branch with `x_het_ratio=None`
   does not raise; every (recorded, inferred) cell of the 1.4 note table yields its exact
   note; recorded `female` vs inferred `male` -> `consistent=False`.
4. **Degradation**: for each optional source removed in turn (meta, callable_regions,
   snpedia, `genotype_attrs`, `genoset_attrs`, prs precompute, `prs.db` itself, pubmed (file absent, and file without
   `articles`), pop_freq table absent, and a `pop_freq` with fewer than
   `_ANCESTRY_MIN_MARKERS` informative markers) -> tool
   returns a `GenomeSummaryOut` (not `ErrorOut`), that section is null/empty, and `notes`
   names it with the fixed text. Genome absent -> `ErrorOut`. `coverage.available=False` note
   states hom-ref vs not sequenced. `prs.db` removed -> note "no polygenic score catalog on this server"; precompute rows
   missing for the catalog -> note "polygenic scores are not precomputed for this genome".
   Ancestry: `pop_freq` absent -> `ancestry is None` and the exact (a) note of 1.5; too few
   markers -> `ancestry == AncestrySummary(superpopulation=None, confidence=0.0,
   markers_used=n)` and the exact (b) note; the two notes differ.
   Meta table absent and meta rows absent -> `subject=None` with the fixed note; subject
   `line` for all/no-name/only-age/only-name. A simulated `sqlite3.OperationalError`
   ("database is locked") raised from a source read is **raised from the tool coroutine**
   (`assertRaises(sqlite3.OperationalError)`, not an `ErrorOut`). The 2.1 hook checks are the
   opposite (D9): a prerequisite check that raises (including a locked `snpedia.db` or pubmed
   file during `query_variant` / `search_literature`) leaves the result intact, omits the
   affected `next` string, does not raise, and emits one warning on the `genoscope.tools`
   logger (asserted with `assertLogs`).
5. **Stored statistics and fallback** (1.7): (i) after `build_genome_summary.py --genome`
   on the fixture genome (run via its `main([...])`), `meta.genome_summary_stats` exists with
   `stats_version == STATS_VERSION` and `genome_summary` returns the stored values with no
   "computed live" note; (ii) key absent -> the live scan runs and `notes` has the exact
   "computed live" entry, and the numbers equal case (i); (iii) `stats_version` changed in the
   stored value -> live fallback and the note; (iv) `row_count` differing from `count(*)` (a row
   inserted after the script ran) -> live fallback and the note; (v) unparsable JSON -> live
   fallback and the note; (vi) re-running the script replaces the value (one `meta` row);
   script exit codes 0, 1 (missing genome), 2 (no `variants` table); (vii) on a fixture genome with **no `meta` table**: `build_genome_summary.py` exits 0 and creates `meta` with one `genome_summary_stats` row; and `genome_summary` on such a genome without the script run returns the live values with the computed-live note, no `OperationalError`, no meta cross-check and no meta-mismatch note; (vii-b) `genome_summary` never writes to the genome DB (the file's bytes are unchanged); (viii) no module-level memo
   exists: a new `GENOME_DB` path or a changed file is reflected on the next call without a
   restart.
6. **Scan count**: `sqlite3.Connection.execute` cannot be patched on an instance, so the test
   patches `config.connect_ro` with a function that opens the real connection and calls
   `conn.set_trace_callback(record)` when the role is `"genome"`. The whole-table scan is the
   recorded statement matching `GROUP\s+BY\s+chrom\s*$` over `variants` (the PAR queries have a
   `WHERE`; the row-count check is `count(*)` with no `GROUP BY` and is excluded). A fallback
   call records exactly one; a call with valid stored statistics records none. (The other
   `variants` statements a call issues, through `_carried_genotypes`, `_user_plus_genotypes` and
   `_genoset_findings`, all carry a `WHERE`; `_polygenic_scores` reads `prs_precomputed`, not
   `variants`.) The PAR range queries are asserted to run only for X and Y groups and to
   carry the group's raw stored `chrom` value.
7. **Sex-check constants.** (a) Fixture boundary tests (deterministic, in
   `test_summary_hooks.py`): `x_het_ratio` just below `X_RATIO_MALE_MAX` with
   `y_calls == Y_CALLS_MALE_MIN` -> `male`; the same ratio with `y_calls == Y_CALLS_MALE_MIN - 1`
   -> `undetermined`; `x_het_ratio == X_RATIO_MALE_MAX` exactly -> `undetermined` (strict `<`);
   `x_het_ratio == X_RATIO_FEMALE_MIN` with `y_calls` below the minimum -> `female`; same ratio
   with `y_calls == Y_CALLS_MALE_MIN` -> `undetermined`; a ratio strictly between the bands ->
   `undetermined` whatever `y_calls` is. (b) Production genome (orchestrator, read-only, not a
   unit test): run `_genome_summary()` and assert `sex_check.inferred == 'male'` with
   `x_het_ratio` about 0.276 and `y_calls == 7,673` (the expected result recorded in 1.4 under the
   D8 constants); record the three values in the plan. Any other outcome is reported as a
   calibration finding, not accepted silently. The fixture boundary tests use the D8 constants
   (0.4, 0.7, 1000) through the named module constants, not literals.
8. **Timing** (orchestrator; read-only on the production genome, not a unit test): record
   (a) the wall time of `build_genome_summary.py` on the production genome (expected about 12.5
   s plus the PAR queries); (b) the wall time of the whole `_genome_summary()` with stored
   statistics against the about-5 s target; (c) the same with the stored value removed (live
   fallback) against the under-20 s target; (d) the `callable_regions` row count (absent on the
   production genome). Recorded in the plan. Also (e): run the script once on a copy of each
   existing genome before the deploy step and confirm the stored statistics reproduce the
   measured totals (4,870,614 rows; snv 3,776,601; ti 2,531,005; no-rsID 11,058).
9. **`next` resolves**: for `genome_summary` and each of the five tools, every emitted
   string is parsed (no `eval`), dispatched through the registered tool, and returns a
   non-error result on the fixtures; at most three per output; first-item-only rules are
   stable when the cap sheds trailing findings (`budget()` forces a trim). Plus the 2.1
   prerequisite cases: with `snpedia.db` removed, no string referencing `query_findings`,
   `infer_ancestry` or `discover()` is emitted and nothing raises; a `query_variant` hit for
   an rsID with no `genotype_attrs` row emits no `query_findings` string, and one with a row
   emits it; a `query_variant` by-rsID hit recovered by position emits the *queried* rsID; a
   `query_findings` result whose cited PMID is absent from the fixture `articles` emits no
   `search_literature(pmid=...)` (and a later cited PMID that is present is chosen over an
   absent first one); `polygenic_scores(population=...)` after `infer_ancestry` is omitted
   when `prs.db` is absent, when the genome has no `prs_precomputed` table, or when it has no
   rows for the served `catalog_sig` (the check reads the genome DB, not `prs.db`), and
   emitted when rows exist; `polygenic_scores(population='European')` emits
   `discover(lens='polygenic_extremes')` without `population=`, and `population=' eur '`
   emits `discover(lens='polygenic_extremes', population='EUR')`; `query_findings` with
   `offset` past the end (non-zero `total_matches`, `findings == []`) and `search_literature`
   likewise (`articles == []`) emit `next == []` and do not raise; a finding citing more than
   900 PMIDs (chunking) and a pubmed file without `articles` are handled.
10. **Hook content**: `query_findings` with `population='EUR'` carries `rarity_phrase`
    equal to discover's `_rarity_phrase(freq, 'EUR')`, and `None` when freq is 0;
    `evidence_label` equals `_TIER_LABEL[tier]` for tiers 1..4 and `None` when the tier
    column is absent; by-PMID fetch and keyword search both carry it on `Article`.
11. **`_wikitext_to_text`** (table-driven): `{{PMID|123|OA=1}}` -> `PMID 123`;
    `{{PMID Auto|PMID=123|Title=A study|OA=1}}` -> `PMID 123: A study`;
    `{{PMID Auto|PMID=123}}` -> `PMID 123`; `{{PMID|123}}` positional -> `PMID 123`;
    one fixture page per kept template family (`ClinVar`, `PMID Auto GWAS`, `omim`,
    `GWAS Summary`, `Report GE`, `doi`, `hgsnp`/`haplogroup`, ClinGen transclusions)
    asserting the exact output line; `ClinVar` with `CLNSIG=5`, `4|5`, `255` and an unmapped
    code asserts the word mapping and the raw fallback, and that the line says "SNPedia
    snapshot" and names the allele; a multi-valued case (`CLNSIG=4|5`, `CLNDBN=Cond1|Cond2`,
    `CLNREVSTAT=a|b`, `CLNACC=RCV1|RCV2`) asserts the exact joined line; condition present with
    `CLNSIG` absent asserts the exact `condition: ...` form; `REF`/`FwdREF` never appear in the
    output; `OR=None` is omitted; `[[a|b]]` -> `b`; `[[a]]` -> `a`;
    `{{Rsnum|...}}`, `{{Genotype|...}}`, `{{on chip|...}}` and a nested template dropped; a
    `[[link]]` inside a dropped template is dropped with it; `{{ population diversity | ... }}`
    dropped; an **unknown template** leaves no `{{` or `}}` in the output; `{{Genoset|...}}`
    dropped and `{{#show: ...}}` rendered as nothing; `[http://x label]` -> `label`; headings,
    bold/italic, `<ref>` stripped; `#REDIRECT [[Rs53576]]` -> `Redirect: Rs53576` (not a list
    item); a template-only page (`Rsnum` + population diversity) -> `None`; plain text
    unchanged (idempotent); unbalanced `{{`/`[[`/`<!--` left as literal text, never raise.
    One test asserts that no output across the existing fixture pages (SNPedia and genoset)
    contains `{{`, `}}`, `[[` or `]]`.
12. **Regression**: `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v`
    passes (baseline 255 OK plus the new tests); `GENOSCOPE_REQUIRE_AUTH=0 python
    tests/test_upload.py` 6/6.
13. **Real-page spot check** (orchestrator, read-only on the production `snpedia.db`): the
    template inventory above was measured on 2026-12-10; before merge, confirm on a handful
    of real `Rs` and `Gs` pages that the `ClinVar`, `PMID Auto GWAS` and `omim` argument
    names match rule 2, and that on at least one real page the multi-valued `CLNSIG`/`CLNDBN`/`CLNREVSTAT`/`CLNACC` form is parsed as the continuation rule of 2.2 expects, and record the result in the plan. Rules are corrected before
    implementation if the forms differ.

### Existing assertions affected

**`tests/test_discover.py:425-430`**
(`test_output_models_gain_no_fields`) asserts `set(FindingsOut.model_fields) ==
{"truncated","truncation","total_matches","findings","clumped","retracted_excluded",
"suggestion"}`. Adding `next` (2.1) makes it fail. Under D5 that
expected set gains `"next"` (the only edit to `tests/test_discover.py`). Its
`assertNotIn("dp"/"gq", Finding.model_fields)` lines are unaffected by `rarity_phrase` and
`evidence_label`.

**Content plain text (D1).** Checked against the fixtures:
- `tests/test_tools.py:586-590` (`test_findings_content_is_wikitext`) and `:600`: fixture
  page `{{Rsnum|rsid=53576|Gene=OXTR}}\nThe oxytocin receptor gene. prosematch53576
  marker.` converts to "The oxytocin receptor gene. prosematch53576 marker."; both
  `assertIn("oxytocin", ...)` assertions still pass **unmodified** (only the test name is
  stale; renaming it needs a `test_tools.py` edit, which this feature forbids, so the name
  stays).
- `tests/test_e2e_ingest.py:358`, `:401` (`assertTrue(content)`): fixture bodies are plain
  prose and still non-empty; pass unmodified.
- `tests/test_discover.py`: discover does not read `content`; unaffected.
- `tests/test_tools.py:1059`, `:1087`: construct `Finding(content=...)` directly; unaffected.
- `tests/test_tools.py:813` (`test_article_resource`): additive fields only; unaffected.
Apart from the `FindingsOut` field-set assertion above, no existing assertion must change. If the implementation finds otherwise, the spec and the
list above are corrected rather than the assertion silently edited (Rule 11).

## Caveats

- `_wikitext_to_text` is a deterministic converter, not a full MediaWiki parser; unknown
  templates are dropped wholesale (D2), so prose and argument data carried inside
  them is lost; the allow-list in 2.2 keeps the data-bearing ones. A kept ClinVar line is a
  snapshot of the SNP's alternate allele, not the user's genotype.
- Sex inference is a heuristic from variant-only data and cannot see hom-ref sites; it is a
  hint beside the recorded value, never a label.
- Stored statistics are guarded by `stats_version` and the row count only. A genome edited in
  place with an unchanged row count would keep stale statistics; not reachable in practice
  (uploads write a new `result.sqlite` and re-run the script).
- A genome without stored statistics (an existing genome before the deploy-time run, or a
  failed pipeline step) pays the live scan, about 12.5 s plus about 4 s on the production
  genome, on every call, with a note saying how to precompute (D4).

## Open questions

None. D1 to D9 close all earlier questions (sex-check bands: D8; `meta` totals versus the
scan: D4, the scan/precompute wins; timing: D4, precompute with live fallback).
