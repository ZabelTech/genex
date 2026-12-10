# Spec: Finer ancestry (`lineage().finer_ancestry`, stream S4b)

Status: **draft (revision 3).** Inputs: `brief.md`, `decisions.md` (D1-D13, binding),
`research.md`, `results.json`, `prototype_panel.py`, `study.py`, `literature-addendum.md` in
this directory. Plan: `specs/plans/insight-surface-v2.plan.md` (S4b). Conventions:
`CLAUDE.md` (Rules 2, 3, 7, 8, 10, 11 drive most choices below).

`results.json` in this directory is the research evidence from the five-chromosome study.
It is a fixture-shaped reference, not an input to the shipped build: the shipped db is
written from the `results.json` that stage 3 of the builder produces on the genome-wide
data (section 5).

## 1. Goal

`lineage()` has a `finer_ancestry` section that says `available: false`. Make it say
something finer than the continent, honestly: the genome's closest of 13 groups of
1000 Genomes reference samples, with a tempered confidence, the top three nearest
reference populations, a refusal when the evidence does not single out a group, a flag
when the genome looks between or outside the reference groups, and in-text sentences that
state what the reference set does not contain. The measured basis is the study in
`results.json`: 13 groups, 97.6% top-1 on 2,504 held-out samples (summed group posterior
rule, no flag, no abstention), every group at least 93.0%, from 20,000 markers, 0.81 s
end-to-end, 3.92 MB file. The accuracy the tool quotes to the user is not that figure but
the one measured under the rules that ship (flag and abstention applied, section 5 stage 3
and 7.1(c)). The same study measured the limit that decides the wording: a population absent
from the reference is named its nearest neighbour, confidently, and never flagged (held-out
Japanese called Han Chinese in Beijing 101 times of 104, flagged 0 times).

## 2. Non-goals

- Local ancestry, chromosome painting, admixture proportions, any percentage by region or
  country. The output has no such field and a test walks it for forbidden content
  (section 7.4, test 11).
- Any 26-population headline or per-population accuracy statement (D6). Not a finer split
  of the American group (D1/D5).
- A new dependency. numpy is already in `requirements.txt` but is imported only by the
  offline builder and study, never by the runtime scorer (the study measured pure-Python
  total 0.17 s at 20,000 markers, so numpy does not matter at query time).
- Server `INSTRUCTIONS`, `mcp_server/prompts.py`, `skills/` (stream S8).
- Running the genome-wide build in this batch (D7), or committing a data file built from
  the study's five chromosomes.
- Re-pointing `infer_ancestry` (section 8: decided against, named follow-up).

## 3. Contract with S4 (`mcp_server/lineage.py`)

S4 is implemented in the sibling worktree `/home/robert/genex-wt/lineage` (spec
`specs/lineage/spec.md` lines 120-214 and 758-767, code `mcp_server/lineage.py`, tests
`tests/test_lineage.py`). `mcp_server/lineage.py` does not exist in this worktree. This
stream builds against S4's contract, not an assumed one.

**What S4 fixed.**

- Model: `FinerAncestrySection(_Section)` with `_Section` = `available: bool = False`,
  `reason: str | None`, `caveats: list[str]`, and detail fields `method: str | None`,
  `resolution: str | None`, `nearest_populations: list[NearestPopulation]` where
  `NearestPopulation = {population: str, label: str, score: float}`, and
  `accuracy_note: str | None`. S4 states "field names are fixed here so the finer-ancestry
  section can be filled later without a schema change" and "`reason` is set iff `available`
  is false".
- Hook: `_section_finer_ancestry(gn, ctx) -> FinerAncestrySection` (lineage.py:1308),
  where `gn` is the open read-only genome connection and `ctx` is `_Ctx` with `.population`,
  `.fun_ctx`, `.has_track: bool` (the genome has a `callable_regions` table) and
  `.looks_wgs(gn) -> bool`. S4 states a later stream "replaces its body only". The hook is
  run through `_isolated`, so an exception becomes `reason="this section could not be
  computed (<Class>)"` plus a `notes` line; a section never fails the tool.
- S4's schema rule: every detail field is null/empty when `available` is false, except an
  exhaustive list of fields that explain the reason.

**What this stream does.** It keeps S4's existing field names and meanings, and adds fields
**additively** (new optional fields with null/empty defaults; nothing renamed, removed, or
retyped). No schema change in the breaking sense. Mapping:

| S4 field | filled with |
|---|---|
| `available`, `reason` | `available` true for every outcome in section 6.2 rules 2-4 (a flagged or not-placed genome is a successful, honest answer); false with a `reason` only for rule 1. `reason` stays "set iff available is false". The refusal text for flagged / not-placed goes in the new `status_reason`. |
| `caveats` | D11 caveats (section 7.3); empty when unavailable |
| `method` | one sentence, generated: "Naive Bayes on {n_markers} markers chosen to separate 1000 Genomes reference populations, with the evidence tempered; the group is the one with the highest summed population posterior." `{n_markers}` from the db |
| `resolution` | one sentence, generated: "{n_groups} groups of reference populations; not individual populations, countries or regions." |
| `nearest_populations[].label` | the population's verbatim 1000 Genomes description (`populations.description`) |
| `nearest_populations[].score` | tempered population posterior, 3 places |
| `accuracy_note` | the figure sentence of 7.1(c) (placed only) |

**New fields on `FinerAncestrySection`** (all default null / empty / None; models
`FinerAccuracy` and `FinerProvenance` are defined in `mcp_server/finer_ancestry.py`, which
never imports `lineage.py`, so there is no import cycle):

```
status: "placed" | "between_or_outside_reference" | "not_placed" | None
status_reason: str | None            # flagged / not_placed sentence (7.2), else None
group: str | None                    # group_id, e.g. "CEU+GBR"
group_label: str | None              # the "from-phrase" label of section 4
confidence: float | None             # tempered group posterior, 3 places; placed only
between_or_outside_reference_groups: bool | None   # None only when unavailable
closest_mixture: list[str] | None    # two population codes, flagged only
markers_in_panel: int | None
markers_used: int | None
markers_missed: int | None
accuracy: FinerAccuracy | None       # placed only, section 6.3
statements: list[str]                # mandatory sentences, in order, user-visible
provenance: FinerProvenance | None
```

**Wiring (the only edits to S4's files; they require S4 merged first).** `finer_ancestry.py`
exposes `compute(gn, *, looks_wgs: bool, has_track: bool) -> dict` returning exactly the
field names of `FinerAncestrySection` (and never raising for the expected failure causes of
rule 1). The hook body becomes

```
def _section_finer_ancestry(gn, ctx) -> FinerAncestrySection:
    return FinerAncestrySection(**finer_ancestry.compute(
        gn, looks_wgs=ctx.looks_wgs(gn), has_track=ctx.has_track))
```

plus the new fields on the model, the import, and:

- `FINER_ANCESTRY_REASON` (lineage.py:78) is deleted: its text ("Not built yet ...") becomes
  false once this ships. The no-panel reason is `finer_ancestry.REASON_NOT_INSTALLED`
  ("the finer-ancestry reference panel is not installed on this server").
- The tool docstring line "`finer_ancestry`: reserved, not built yet." (lineage.py:1460) is
  reworded (one line: group of 1000 Genomes reference samples closest to the genome, a
  similarity statement not a nationality; can refuse). It must still satisfy the
  1,500-character docstring bound and `tests/test_steering_text.py`.
- S4 spec updates: line 40 and section 4 ("Finer ancestry (reserved)", lines 758-767), line
  123, line 212, line 1026 become "filled by S4b, see `specs/finer-ancestry/spec.md`"; the
  "exhaustive list" of fields populated when a section is unavailable gains one entry:
  `finer_ancestry`: `markers_in_panel`, `markers_used`, `markers_missed` when the reason is
  the usable-marker floor (6.2 rule 1).

**S4 tests that must change** (`tests/test_lineage.py`):

- `test_finer_ancestry_is_reserved_with_the_d7_sentence` (line 1586): rewritten as "no panel
  installed -> unavailable with `REASON_NOT_INSTALLED`; `set(f.model_dump())` equals the S4
  set plus the new field names above; every new field is at its default". It no longer
  references `L.FINER_ANCESTRY_REASON`.
- `_Base.setUp`: sets `FINER_ANCESTRY_DB` to a path that does not exist (hermetic: a
  developer's real `data/finer_ancestry.db` must not change any S4 result). This keeps
  `test_..._whole_tool` (line 1854, `assertFalse(out.finer_ancestry.available)`) valid.
- The worst-case size test (line 1797 area, `finer_ancestry=real.finer_ancestry`): replaced
  by a maximal `FinerAncestrySection` built by `finer_ancestry.worst_case_fields()` (longest
  label, three longest descriptions, every caveat, every statement); see OPEN QUESTION 3.
- `test_one_section_raising_never_fails_the_tool` (line 1599) needs no change.

**If S4 is not yet merged when this stream is implemented.** Implement and test everything
except the wiring bullets above; `compute()` is tested directly (section 11) and its
returned field names are asserted against a constant list in the test. Do not create a
stand-in `lineage.py`. The wiring is a blocking follow-up, recorded in the commit message
(Rule 11); the final test pass requires S4 on the branch.

## 4. Data file: `data/finer_ancestry.db`

Path via `config.finer_ancestry_db_path()` in `mcp_server/config.py`: `$FINER_ANCESTRY_DB`,
else `data/finer_ancestry.db`, same shape and docstring style as `clinvar_db_path()`.
Optional like the other catalogs. Opened read-only via sqlite URI `mode=ro`.

Tables (all written in one transaction; strings are plain text, no blobs):

| table | columns | notes |
|---|---|---|
| `meta` | `key TEXT PRIMARY KEY, value TEXT` | see below |
| `populations` | `ord INTEGER PRIMARY KEY, pop TEXT, superpop TEXT, n_samples INTEGER, description TEXT` | `description` is the 1000 Genomes project's own sampling description, verbatim (research 8.1.2, 9.3) |
| `groups` | `group_id TEXT PRIMARY KEY, label TEXT, members TEXT` | `group_id` is `"+".join(sorted(members))`; `members` is JSON; `label` is the "from-phrase" below |
| `group_accuracy` | `group_id TEXT PRIMARY KEY, n INTEGER, top1_all REAL, ci_all_lo REAL, ci_all_hi REAL, n_placed INTEGER, n_flagged INTEGER, n_not_placed INTEGER, n_correct_placed INTEGER, top1_placed REAL, ci_placed_lo REAL, ci_placed_hi REAL` | `n`, `top1_all`, `ci_all_*` from `results.json` `confusion_groups_posterior.per_group[group_id]` (`n`, `top1`, `ci`); the `*_placed` / `n_flagged` / `n_not_placed` columns from `results.json` `shipped_rule.per_group[group_id]` (stage 3 below) |
| `reference_gap_test` | `population TEXT, n INTEGER, nearest_called TEXT, nearest_called_n INTEGER, flagged_n INTEGER, median_posterior REAL` | one row, the population named by the builder constant `GAP_POPULATION = "JPT"` (D2), from `results.json` `leave_one_pop_out["JPT"]`: `n`; `nearest_called` = the population with the largest count in `nearest_calls` (ties broken by population code), `nearest_called_n` = that **single population's** count (101 for CHB, not the group's 104); `flagged_n = round(flagged_by_rule * n)`; `median_posterior` (**a single-population posterior**: study.py `leave_one_pop_out[p].median_posterior` is the median over held-out samples of the maximum tempered posterior over the 25 remaining *populations*, not a group posterior; and `flagged_by_rule` is from the study's full all-pairs mixture-margin search, not the top-six search that ships, so `flagged_n` is an upper bound on what the shipped rule would flag; the study is deliberately left unchanged for this) |
| `markers` | `id INTEGER PRIMARY KEY, chrom INTEGER, pos INTEGER, ref TEXT, alt TEXT, freqs TEXT` | `freqs` is a JSON list of ALT frequencies in `populations.ord` order, rounded to 4 places and Laplace-smoothed so none is 0 or 1; index `idx_markers_pos ON markers(chrom, pos)` |

**Accuracy provenance, stated once.** The quoted per-group and overall accuracy are the
`shipped_rule` figures (accuracy among genomes that receive a group answer under the exact
6.2 order). The `top1_all` / `overall_accuracy` figures come from
`confusion_groups_posterior` (the summed-group-posterior rule, which is what the tool
calls by, with no flag and no abstention) and are stored and shown in provenance as "if every genome
were given an answer". They are **never** taken from `candidate_partitions[...].per_group`
or `confusion_groups`, which are the mapped rule (26-population argmax mapped to a group) and
differ (for the five-chromosome run: FIN 0.9798 vs 0.970, Americas 0.9424 vs 0.934, overall
0.97644 vs 0.97564).

**`groups.label`: the "from-phrase".** The text that follows "the 1000 Genomes reference
samples from" in sentence 7.1(a); it contains no bare demonym outside a parenthetical that
reproduces the project's own sampling description (research 8.2, 8.3). Derived from research
8.3 / `prototype_panel.py` `DEFAULT_CONFIG.group_labels` (the partition and its labelling are
a decision, D1, and are carried over; their wording is adapted to the new frame). Builder
constants:

| `group_id` | label |
|---|---|
| `CEU+GBR` | England and Scotland, and Utah residents of northern and western European ancestry |
| `IBS+TSI` | Spain and Tuscany, Italy |
| `FIN` | Finland |
| `CHB+CHS` | Beijing and southern China (Han Chinese) |
| `CDX+KHV` | Xishuangbanna, China (Dai people) and Ho Chi Minh City, Vietnam (Kinh people) |
| `JPT` | Tokyo |
| `CDX` | Xishuangbanna, China (Dai people) |
| `KHV` | Ho Chi Minh City, Vietnam (Kinh people) |
| `BEB+GIH+PJL` | Bangladesh (Bengali people), Lahore, Pakistan (Punjabi people) and Houston, Texas (Gujarati Indians) |
| `ITU+STU` | the UK (Indian Telugu people and Sri Lankan Tamil people sampled there) |
| `ACB+ASW+ESN+YRI` | Nigeria (Yoruba and Esan people), Barbados and the southwestern United States (people of African ancestry) |
| `GWD` | the Western Division of The Gambia (Gambian people) |
| `MSL` | Sierra Leone (Mende people) |
| `LWK` | Webuye, Kenya (Luhya people) |
| `CLM+MXL+PEL+PUR` | Medellin (Colombia), Lima (Peru), Puerto Rico, and Los Angeles (people of Mexican ancestry) |

The table is the union of the groups of the two partitions the builder accepts:
`refined13` (uses `CDX+KHV`, not the two singletons) and `refined14_ea` (the `refined13`
groups with `CDX+KHV` replaced by the singletons `CDX` and `KHV`; the `CANDIDATES` key in
`study.py`, D13). The `groups` table is written from the final partition read out of
`results.json` (`confusion_groups_posterior.groups`), never from a list typed in the
builder; the builder refuses to write a group that has no entry in this table. The
`results.json` currently in this directory has `ship_partition = refined13` and no
`refined14_ea` entry (its `candidate_partitions` hold `refined14`, a different South-Asia
split): the 14-group measurement under the shipped rule does not exist yet, so D13's
condition is decided by the rule in section 5 (partition choice), not by this spec.

`meta` keys, all required (reader returns `available: false` naming the first missing
key): `schema_version`, `release` (`1000 Genomes phase 3, 20130502`), `assembly`
(`GRCh37`), `source_urls` (JSON: genotype VCF directory, strict mask, sample panel file),
`build_date` (UTC date), `n_markers`, `n_reference_samples`, `chroms` (comma list of
autosomes used), `partition` (name: `refined13` or `refined14_ea`, per the section 5 partition-choice rule),
`temper`, `group_threshold`, `admix_margin_threshold`, `mix_topn`, `min_usable_fraction`,
`maf_min`, `r2_max`, `ld_regions_excluded` (`price2008` or `none`; when `none`, a second key
`ld_regions_reason` and the literal `ld_effect: unmeasured` unless OPEN QUESTION 4 is
answered), `overall_accuracy`, `overall_ci_lo`, `overall_ci_hi` (from
`confusion_groups_posterior.overall`, `.overall_ci`), `overall_n_placed`, `overall_n_flagged`,
`overall_n_not_placed`, `overall_n_correct_placed`, `overall_top1_placed`,
`overall_ci_placed_lo`, `overall_ci_placed_hi` (from `shipped_rule.overall`),
`results_sha256`, `study_n_folds`, `main_n`.

Markers are keyed `(chrom, pos, ref, alt)` on GRCh37, bare chrom numbers 1-22, never rsID
(research 7.1). Autosomal SNVs only; no sex chromosomes or chrM (research 6.9).

## 5. Builder: `build_finer_ancestry.py` (repo root)

Style of `build_pop_freq.py`: argparse, idempotent, prints what it did, non-zero exit on
any failure, no silent skips (Rule 11). Stages, promoted from `prototype_panel.py`
(`extract`, `build`; same MAF 0.05, LD window 100/step 50, r2 < 0.1, spacing thinning,
informativeness ranking, Laplace smoothing 1.0; no second method is invented). The `build`
stage imports `allele_freqs`, `ld_prune` and `select_markers` from `finer_ancestry_study`
rather than keeping a copy.

**Memory strategy (research 7.3 option b, chosen).** Holding every pool marker for all 2,504
samples genome-wide is about 1.75 M markers x 2,504 x 2 haplotypes, roughly 8.8 GB, which
`study.py` `load()` (it concatenates every chromosome's `h0`/`h1` in RAM) cannot do. So
`extract` LD-prunes **per chromosome, on all 2,504 samples**, before saving, and only the
pruned set (about 173,000 markers, [estimated], research 7.3) is ever kept: `h0`, `h1`
`uint8` matrices of 173,000 x 2,504 are about 0.43 GB each. This pre-pruning uses all samples
(not per fold), the same pool-on-all-samples step research 4.1 already records as a leakage
caveat; the study's per-fold MAF filter, LD prune and informativeness ranking still run on
training folds, now on the reduced pool.

Stages:

1. `extract`, per autosome (bcftools + tabix on PATH; an external tool, not a Python
   dependency), in this order: (a) biallelic SNVs inside the strict mask with the
   allele-frequency prefilter `AF >= AF_PREFILTER and AF <= 1 - AF_PREFILTER`
   (`AF_PREFILTER = 0.02`, the prototype's `--afmin` default, applied in the bcftools
   expression on the VCF's own `AF` INFO field, before every later step); (b) drop
   duplicated positions; (c) spacing thinning (`SPACING_BP`), so the 1 kb thinning runs
   over the prefiltered pool and not over rare variants, as in the prototype; (d) drop
   long-range-LD regions if `--ld-regions` is given (below); (e) MAF filter over all
   samples; (f) LD prune (window 100, step 50, r2 < 0.1) over all samples; save `h0`, `h1`,
   `pos`, `alleles` for the survivors and delete the VCF before the next chromosome.
   **File contract between `extract` and the study (fixed here).** In the work directory,
   per chromosome `c`: `h0.<c>.npy`, `h1.<c>.npy` (`uint8`, markers x samples), `pos.<c>.npy`
   (`int64`) and `alleles.<c>.tsv` with exactly **four** tab-separated columns `chrom, pos,
   ref, alt` (no AF column; the prototype's `extract` writes four); once per run
   `samples.txt` (VCF sample order). The sample panel (the 1000 Genomes `.panel` file:
   header line, then `sample, pop, super, ...`) is not written by `extract`: the builder
   takes it as `--sample-panel` (as the prototype's `build` does) and passes the path to the
   study, which reads it directly (study edit 5). The study no longer looks for
   `{WORK}/panel.tsv`.
2. `build`: pool the pruned chromosomes and select `--markers` (default 20000, D3) on all
   samples with `finer_ancestry_study.select_markers` (called with the study's signature).
   **The pool is already MAF-filtered and LD-pruned by `extract` (1e, 1f), so `build` does
   not re-run `maf` or `ld_prune`**: it passes an all-true "pruned" mask. Greedy window
   pruning is not idempotent, so a second pass would change the pool; there is exactly one
   pruning of the all-sample pool, in `extract`. `build` is the **only** code path that
   selects the shipped markers and computes the shipped frequencies; the `markers` table is
   written from its output. It writes `{WORK}/shipped_panel.json` (markers, frequencies and
   the pooled marker count `n_pool_all_samples`), which `write` reads; `results.json` is
   produced later by `measure` and is not touched by `build`.
3. `measure`: run `finer_ancestry_study.py` (promoted from
   `specs/finer-ancestry/study.py`) on the same extracted data and write `results.json`.
   The study's own logic is unchanged **except** these six edits, all required:
   1. Parameterised: chromosomes (`CHROMS`), work directory, `SHIP_PARTITION` (the builder
      passes `--partition`), and `MAIN_N`. **`--markers` drives `MAIN_N`** (the study's
      default is 5000, not 20000) and the builder sets `MARKER_COUNTS` to the same single
      value (`preds[MAIN_N]` requires `MAIN_N` in `MARKER_COUNTS`). So the genome-wide study
      has no marker-count curve; the research's curve stays in `research.md`.
   2. Records `meta.main_n` (int) and `meta.marker_counts` in `results.json`. The writer's
      "the study measured the same marker count" check compares `meta.main_n` with
      `--markers`; a `results.json` with no `meta.main_n` (including the research copy in
      this directory) is refused.
   3. New top-level block `shipped_rule`: for the shipped partition, using the held-out
      per-fold results the study already holds, apply **exactly the 6.2 order**: flagged if
      the **top-six** per-marker mixture margin (`marg_top6 / nmk`: what the shipped `score`
      computes, D5; not `marg_pure`, the full 325-pair search) > `admix_threshold_per_marker`
      (the threshold the study calibrates on `marg_pure / nmk`; it is applied unchanged, so
      the flag rate the quoted figures reflect is the top-six one), with `nmk` the mean
      number of selected markers across folds, the same divisor the threshold uses; else not placed if the
      highest tempered group posterior < `GROUP_THRESHOLD` (passed in by the builder from
      its constant, 0.60); else placed with the group of highest summed tempered posterior
      (the `confusion_groups_posterior` rule). Emits, per group (by true group) and
      `overall`: `n`, `n_placed`, `n_flagged`, `n_not_placed`, `n_correct_placed`,
      `top1_placed` (`n_correct_placed / n_placed`, null when `n_placed` is 0), `ci_placed`
      (Wilson, as the study's `wilson`). Tempering uses `calibration_tempered.T_mean`, as
      the study's admixture simulation already does. The computation is a **pure function**
      `shipped_rule(group_posteriors, margins_per_marker, true_groups, admix_threshold,
      group_threshold)` in `finer_ancestry_study.py` (inputs: the tempered group posteriors
      per held-out sample, already-divided per-marker top-six margins, the true group per
      sample, the two thresholds; output: the per-group and `overall` dicts above), called
      by the study's main flow; test 18 exercises it.
   4. The input matrices are the pre-pruned pool, so `meta.n_pool_markers` /
      `n_maf_pass` / `n_after_prune` describe the reduced pool. The per-fold LD prune is
      re-run on the reduced set (cheap, no logic change). The study's "panel that would
      ship" block (study.py lines 565-594: all-sample MAF, `ld_prune`, `select_markers`,
      `panel_<n>.json`, `gzip` shell-out) is **removed**: it would re-prune the already
      pruned pool (not idempotent) and select a second marker set, and `build` (stage 2) is
      the single selector. `results.json` therefore has no `ship_panel` key. The phased **admixture simulation** needs no
      change and runs on all 22 autosomes: it recombines only the selected markers' `hapA` /
      `hapB` columns (`recombine(... mp, mc)`), which are present for every chromosome in the
      pruned pool. `pool_depth` (chromosome subsets 22 / 21,22 / 20,21,22) is unchanged and
      still runs, because those chromosomes are in the pool.

   5. Input files per the stage 1 file contract: the `alleles.<c>.tsv` reader takes the first
      four columns (`line.rstrip("\n").split("\t")[:4]`; the study's
      `ch, p, ref, alt, af = line.split("\t")` raised ValueError on four-column files and is
      deleted along with the ship-panel block), and the sample panel is read from a
      `--sample-panel` path passed by the builder, via module-level `read_sample_panel(path)`
      and `read_alleles(work, chroms)` functions that test 18 calls on files written in the
      `extract` format.
   6. `CANDIDATES` is hoisted to module level and `--partition` selects among its keys; the
      builder accepts exactly `refined13` and `refined14_ea` (section 4 label table);
      `refined14` (a different, South-Asia three-way split) and the rest have no labels and
      are refused.

   Values taken from the output: `temper` = `calibration_tempered.T_mean` (the mean over
   folds of the temperature each fold fitted on the 26-population posterior; the scorer
   applies it to the 26-population log-likelihood before summing to groups, as the study
   did, and it is stored as `meta.temper`); `admix_margin_threshold` =
   `admix_threshold_per_marker`; accuracy per 4; the gap row per 4.
4. `write`: the db of section 4. `group_threshold` is the constant 0.60 (D4), not measured
   by the study but recorded and passed to stage 3 so the quoted accuracy is for that
   threshold.

**Resources.** Peak RAM [estimated from the shapes, to be checked on the first genome-wide
run]: loading puts `h0`, `h1` (0.87 GB) and the transposed `dos`, `hapA`, `hapB` copies
(1.3 GB) in memory together before `h0`/`h1` are deleted, so about 2.2 GB at load; per-fold
training slices and float windows add under 1 GB; plan for 4 GB. Peak disk: one VCF at a
time (1.3 GB, research 7.3) plus the pruned matrices (about 0.9 GB) plus the strict mask and
the panel file, under 5 GB; the 20 GB free (D7) is the owner-facing safety margin and
covers the 14.4 GiB being fetched across the run. Time: 2-3 h extraction plus 1-2 h
cross-validation (research 7.3), so the 4-6 h figure stands. The builder logs measured peak
RSS and elapsed time per stage and stores them in `results.json` `meta` as `peak_rss_mb` and
`stage_seconds`, so the next run replaces these estimates with measurements.

Rules:

- **No hand-typed calibration or accuracy numbers.** `DEFAULT_CONFIG`'s literal `temper`,
  `admix_margin_threshold` and any accuracy figure are not carried over; the group
  partition and labels are (they are a decision, D1). Static check (test 10), exact rule:
  parse `build_finer_ancestry.py` and `mcp_server/finer_ancestry.py` with `ast`; (i) any
  float literal other than `0.0`, `0.5` and `1.0` must be the right-hand side of a
  module-level assignment to an UPPER_CASE name, and that (name, value) pair must be in
  the allow-list `GROUP_THRESHOLD = 0.60`, `MIN_USABLE_FRACTION = 0.80`, `MAF_MIN = 0.05`,
  `AF_PREFILTER = 0.02`, `GROUP_FLOOR = 0.93` (section 5 rules),
  `R2_MAX = 0.1`, `SMOOTH = 1.0`, `EPS = 1e-9`; (ii) integer constants allowed likewise:
  `MIX_TOPN = 6`, `LD_WIN = 100`, `LD_STEP = 50`, `SPACING_BP = 1000`, `SEED = 20130502`,
  `DEFAULT_MARKERS = 20000`, `MAX_AUTOSOME = 22`, `MAX_BIND_VARS = 900`,
  `FINER_SECTION_MAX_CHARS` (section 9); (iii) independently, no assignment, keyword
  argument or dict key whose name matches
  `(?i)temper|admix|margin|accuracy|top1|(^|_)ci($|_)|calib|placed|flagged` may have a
  numeric literal (other than 0 or 1) anywhere in its value. Numbers in the research
  comments and docstrings are not literals and are ignored. `finer_ancestry_study.py` is
  exempt (it is the measurement).
- **Partition choice (D13) and the per-group floor.** `--partition` is `refined13` or
  `refined14_ea`; default `refined13`. `GROUP_FLOOR = 0.93` (D1, D13) is a builder
  constant. The **writer** is the single place that checks it: it refuses (non-zero exit,
  naming the group) unless every group of the partition being written has
  `shipped_rule.per_group[g].top1_placed >= GROUP_FLOOR`, for either partition. D13's
  condition is thus enforced mechanically: `refined14_ea` can be written only from a
  `results.json` whose `shipped_rule` (the rule that ships, stage 3 above) puts every one of
  its 14 groups, including the singletons `CDX` and `KHV`, at or above 0.93; otherwise the
  build proceeds with `--partition refined13` (itself held to the same floor). Running the
  study for `refined14_ea` is a separate `measure` run (`--partition refined14_ea`, about
  1-2 h of cross-validation on the same extracted data): see OPEN QUESTION 5 for whether the
  genome-wide build does it. The partition and the numbers are read from the `results.json`
  of the run that is written; nothing about either variant is hard-coded in prose.
- **No group without a quotable accuracy.** The writer also refuses (non-zero exit, naming
  the group) a db in which any group has `n_placed == 0` (`top1_placed` is null there, and
  7.1(c) has no figure to quote for a placed response in that group). The floor check
  already implies this for a real build; the explicit refusal covers the small hermetic
  panel and a null `top1_placed`.
- **Refuse a mismatched `results.json`.** The writer exits non-zero unless
  `results.meta.chroms` equals the chromosomes in the db, `ship_partition` equals
  `--partition` and the group list in `confusion_groups_posterior.groups` equals the configured
  groups, `meta.main_n` equals the marker count being written, `shipped_rule` is present,
  and the reference-gap row passes the check below. The db records `results_sha256`.
- **Reference-gap sentence guard (7.1(b)).** Sentence (b) is templated from the db, but its
  claim is "called as the nearest group that exists, confidently". The writer therefore
  refuses unless the `GAP_POPULATION` row exists, `n` equals that population's
  `n_samples`, and `median_posterior >= group_threshold` (otherwise "confident-looking" is
  false). `median_posterior` is a population posterior and `group_threshold` a group-posterior
  threshold; because a group posterior is at least its best member population's posterior,
  the check is a sufficient, conservative condition. `flagged_n` comes from the full-pair
  search, so the quoted count is an upper bound on the shipped top-six flag count, and "never
  flagged" (`flagged_n == 0`) remains true for the shipped rule. Whatever `nearest_called` and `flagged_n` the genome-wide rebuild measures are
  written and quoted as measured, including a non-zero `flagged_n`.
- **Genome-wide gate (D7).** Without `--allow-partial`, the CLI refuses to write unless all
  22 autosomes are present. With `--allow-partial` it writes, and the reader emits the
  five-chromosome caveat (section 7.3, caveat 1). The library function `write_panel_db()`
  used by tests has no gate.
- **Deterministic.** Fixed seed (the study's 20130502), sorted marker order, no wall-clock
  except `build_date`. Two builds of the same inputs give identical `markers`, `groups` and
  `meta` (except `build_date`).
- **Atomic replace.** Write `data/finer_ancestry.db.tmp`, fsync, `os.replace`; on any
  failure the old file is untouched and the temp file removed.
- **Long-range LD (D10).** `--ld-regions FILE` is the transcription of Table 1 of Price et
  al. 2008 (AJHG, PMID 18606306) from the paper itself, not the Genome Analysis Wiki copy.
  The paper predates GRCh37 and the literature addendum records that it does not state a
  build, so the file carries a mandatory header: `# assembly: GRCh37` (the coordinates the
  builder will use) and `# source_assembly: <the paper's, or unstated>`. Coordinates are
  brought to GRCh37 once, offline, by the implementer with `pyliftover` (already a
  dependency, `requirements.txt`) and the matching UCSC chain, and the file records the
  chain used; the builder itself never converts and never guesses. If the paper's source
  assembly cannot be established from the paper, the file is not produced (no padding
  heuristic) and the fallback applies. The builder exits non-zero if the file lacks
  `# assembly:` or it is not exactly `GRCh37`, or a region has a chromosome outside 1-22 or
  start >= end. Markers inside a region are dropped in `extract` before LD pruning
  (`drop_ld_regions(markers, regions)`, a pure function). Fallback (no file, or the primary
  table could not be obtained): the build runs without exclusion, stores
  `ld_regions_excluded=none` with `ld_regions_reason`, and `FINER_ANCESTRY_DATA.md` and
  caveat 5 say so. D10 also asks that the fallback ship "with the measured effect of not
  excluding them". That measurement needs a second full study run with the regions
  excluded (about 1-2 h of cross-validation plus re-extraction) and is **not** part of this
  spec's build; this is a recorded deviation from D10, OPEN QUESTION 4. Until answered the
  effect is stored and shown as `unmeasured`, never guessed.
- **Provenance** shown to users: release, assembly, marker count, reference sample count,
  chromosomes, build date, overall accuracy (both "if every genome were given an answer"
  and "among genomes given an answer"), `ld_regions_excluded`, source URLs.

## 6. Query side: `mcp_server/finer_ancestry.py`

Pure Python and sqlite3; no numpy. The panel is read once per `catalog_sig(path)` and
cached in process (rebuilt file invalidates, as `catalog_sig` is documented to do).
`compute(gn, *, looks_wgs, has_track) -> dict` is the single entry point (section 3).

### 6.1 Scoring

`score(dos, panel)` is moved from `prototype_panel.py` into this module with its output
shape unchanged: it returns the group alongside the flag (`group`, `group_confidence`,
`group_posteriors`, `nearest_populations`, `between_or_outside_reference_groups`,
`mixture_margin_per_marker`, `closest_two_population_mixture`). Withholding the group is not
`score`'s job: the outcome layer `decide(scored, meta)` applies the 6.2 order on top of it.
One extension: an entry of `dos` may be `None` (a missed marker); it contributes nothing to
the likelihoods or the margin, and the margin is divided by the number of markers scored.
Per-population binomial log-likelihood over ALT copies (frequencies clamped to
`[EPS, 1-EPS]`), tempered softmax with `temper` from `meta` (D4: always applied, no switch,
the raw posterior is never returned or logged), group posterior as the sum of population
posteriors in the group, best equal two-population mixture among the `mix_topn` best single
populations, `margin = (best_mix - best_single) / n_markers_scored`. Thresholds are compared
on unrounded values; rounding to 3 places is for display only.

Marker reading follows `read_genome`: for each panel marker look up `variants` by
`chrom IN (bare, 'chr'+bare) AND pos = ?` through `idx_variants_pos`, in chunks that keep
bound variables at or below 900. Per marker:

- no row: with no `callable_regions` track (`has_track` false), 0 ALT copies (genoscope
  stores only non-reference rows). **With a track (`has_track` true), 0 ALT copies only if
  the position lies inside a `status='callable'` interval; otherwise the marker is
  missed** (the genome was not reliably read there: research 11.5; the same
  "homozygous reference versus not covered" distinction `tools._callable_status` and
  `tools._build_callable_lookup` already make for pharmacogenomics, traits and PRS). The
  track is read with `tools._build_callable_lookup(gn)` (one ordered scan of the callable
  intervals, then an O(log n) bisect per marker). Its cost against the 2 s budget is not
  measured; test 12 builds a 200,000-interval track and asserts the whole call stays under
  2 s, and if that fails the implementation falls back to per-marker indexed queries in the
  style of `_callable_status`. The track is therefore **not** ignored;
- a row with the panel's `(ref, alt)` and a complete genotype: its ALT copy count;
- a no-call genotype, or rows at the position none of which is the panel's pair: the
  marker is **missed** (excluded from the likelihood and from `n_markers_scored`), never
  read as 0 (research 6.6).

### 6.2 Outcome rules (evaluated in this order)

1. **Unavailable** (`available: false`, `reason` set, no other claim, research 8.2 last
   bullet). Causes, each with its own reason text: the db is missing or unreadable;
   a `meta` key is missing; `schema_version` unknown; the genome's `variants` table is
   missing or unreadable (`sqlite3.Error` on the first lookup; note `compute` always
   receives an open genome connection, so "genome not available" cannot arise here: that
   case is S4's tool-level `ErrorOut` before any section runs); the genome is not
   whole-genome-like (`looks_wgs` false, because "no row means reference" is only true for
   whole-genome data); or `markers_used / n_markers < min_usable_fraction` (0.80, see OPEN
   QUESTION 2). A failure here changes nothing else in `lineage()` (brief 1). Field values
   for every cause: see 6.3.
2. **Between or outside** (`status = "between_or_outside_reference"`): `margin >
   admix_margin_threshold`. No group, no confidence and no population list is returned
   (research 8.1.5: the single-population answer for an admixed genome is actively
   misleading, e.g. a CEU x YRI F1 is called ASW 99 of 99); `closest_mixture` names the two
   populations, and the flag field is true.
3. **Not placed** (`status = "not_placed"`): highest group posterior below `group_threshold`
   (0.60, D4). `status_reason`: "Not reported: the evidence does not single out one
   reference group." No group, no population list. A genome that trips rule 2 never reaches
   this rule: a genome sitting between two groups is caught by the flag first.
4. **Placed** (`status = "placed"`): group, tempered group posterior (3 places), the top
   three populations by tempered posterior with 3-place scores, each with its verbatim
   1000 Genomes description as `label`, and `accuracy` (6.3).

Decision recorded here, not left open: when the flag fires the group is withheld even
though the flag false-alarms on 5.0% of unadmixed reference samples by construction and
13.1% of all 2,504 (`admix_false_alarm`, five-chromosome study). Reporting a group beside
the flag was rejected because the study shows the confident single answer is the harm for
admixed genomes. The cost is visible in the quoted figures: in the five-chromosome study
39.8% of the Americas group, 65.6% of ASW and 25.2% of GIH were flagged, so the placed
fraction for those groups is far below 100% and 7.1(c) states it.

### 6.3 Output model

The section is `FinerAncestrySection` (section 3). `FinerAccuracy` and `FinerProvenance`:

```
FinerAccuracy:   group_top1_placed, group_ci (lo, hi), n_group,
                 group_placed_fraction, group_flagged_fraction, group_not_placed_fraction,
                 overall_top1_placed, overall_ci (lo, hi), n_reference_samples,
                 overall_placed_fraction, overall_flagged_fraction,
                 overall_not_placed_fraction, n_groups
                 # fractions as floats in [0,1], 4 places; from group_accuracy / meta
FinerProvenance: release, assembly, build_date, n_markers, n_reference_samples, chroms,
                 ld_regions_excluded, overall_accuracy_all, overall_ci_all (lo, hi),
                 overall_top1_placed, source_urls
```

No field for a country, ethnicity, nationality, region percentage, or origin date/place.
No raw (untempered) posterior and no per-population accuracy anywhere.

**Field values by outcome** (a test asserts the table):

| field | placed | between_or_outside | not_placed | unavailable (any cause) |
|---|---|---|---|---|
| `available` / `reason` | true / None | true / None | true / None | false / set |
| `status` | placed | between_or_outside_reference | not_placed | None |
| `status_reason` | None | the 7.2 mixture sentence | the 6.2 rule-3 sentence | None |
| `group`, `group_label`, `confidence` | set | None | None | None |
| `nearest_populations` | 3 entries | [] | [] | [] |
| `between_or_outside_reference_groups` | false | true | false | None |
| `closest_mixture` | None | two codes | None | None |
| `markers_in_panel`, `markers_used`, `markers_missed` | ints | ints | ints | None, except the usable-floor cause: ints |
| `accuracy`, `accuracy_note` | set | None | None | None |
| `method`, `resolution` | set | set | set | None |
| `statements` | 7.1 and 7.2 | 7.1 and 7.2 | 7.1 | `[]` |
| `caveats` | 7.3 | 7.3 | 7.3 | `[]` |
| `provenance` | set | set | set | None |

Unavailable means "no other claim" (rule 1), so `statements`, `caveats` and `provenance` are
empty/None, including when the db opened but the genome failed a check.

## 7. Wording (D2, D6, D11)

All sentences are template constants in `finer_ancestry.py` with placeholders; every number
in them is filled from the db (`group_accuracy`, `meta`, `reference_gap_test`), never typed
in. Group labels are the "from-phrases" of section 4, never a bare demonym or nationality
outside the project's own descriptions in parentheses (research 8.2, 8.3).

**Accuracy rendering (defined once).** A fraction `x` in a sentence is rendered
`f"{100 * x:.1f}%"`; a confidence interval as `f"{100*lo:.1f}%-{100*hi:.1f}%"`; counts as
plain integers. Structured fields (`accuracy`, `provenance`, `confidence`, `score`) hold
unrendered floats and contain no `%`. The `%` character is allowed only inside the one
rendered sentence 7.1(c-figure) (section 7.4).

### 7.1 Mandatory in `statements` on every response with `available: true`

- **(a) Similarity, not identity.** Prefix `A_PREFIX` = "This is genetic similarity to a
  reference set, not a statement of identity: ", an outcome clause, and suffix `A_SUFFIX` =
  " It is not a statement about nationality, ethnicity, or where anyone's family is from."
  Outcome clauses:
  - placed: "this genome is closest to the 1000 Genomes reference samples from {label}."
  - between or outside: "this genome does not sit closest to any single group of the 1000
    Genomes reference samples."
  - not placed: "the evidence does not single out any one group of the 1000 Genomes
    reference samples as closest."
  `{label}` is `groups.label` (the from-phrase), so the placed sentence reads, for example,
  "...closest to the 1000 Genomes reference samples from Finland."
- **(b) What the reference set lacks.** `B_REGIONS`, a template constant (the region list is
  a decision, D2, and is not in the db): "The 1000 Genomes reference set has no samples from
  large parts of the world, among them the Middle East, Central Asia, Oceania, North and
  East Africa, eastern Europe, and Scandinavia outside Finland. A genome whose ancestry lies
  there is reported as the nearest group that does exist, with a confident-looking score."
  followed by the measured case, templated from `reference_gap_test` and `populations`: "In a
  test, a held-out genome from the reference sample set described as '{gap_description}' was
  called '{called_description}' {nearest_called_n} times out of {n}, and {flag_clause}."
  where `{gap_description}` and `{called_description}` are the verbatim
  `populations.description` of `population` and `nearest_called`, and `{flag_clause}` is "was
  never flagged as between or outside the reference groups" when `flagged_n == 0`, else
  "was flagged as between or outside the reference groups {flagged_n} times". If the table
  has no row the reader returns `available: false` (the sentence is a condition of shipping,
  D2). The writer's guard (section 5) keeps the sentence true for any rebuild.
- **(c) Where the accuracy applies.** General part, always: "The accuracy figures apply to
  people the reference set represents; they say nothing about people it does not."
  **Figure part (placed only, also in `accuracy_note`):** "In a held-out test on all
  {n_reference_samples} reference samples, applying the same rules as this result, {group
  placed fraction} of the {n_group} samples from this group were given a group answer and
  {group_top1_placed} of those answers were correct (95% CI {lo}-{hi}); {group flagged
  fraction} were set aside as between or outside the reference groups and {group not-placed
  fraction} were not placed. Across all {n_groups} groups, {overall placed fraction} were
  given an answer and {overall_top1_placed} of those were correct." The figures are
  `shipped_rule` values, not the unfiltered ones, so the sentence describes what was
  measured, including the placed fraction. The fractions are computed in the reader from the
  stored counts (`n_placed / n` and so on). A placed response in a group whose `n_placed`
  is 0 cannot occur: the writer refuses such a db (section 5, "No group without a
  quotable accuracy"), so `group_top1_placed` is never null in a shipped db; the reader
  treats a null `top1_placed` or zero `n_placed` for the placed group as a corrupt db and
  returns `available: false` with a reason, rather than rendering a figure.

### 7.2 Additional mandatory sentences

- **Cannot separate** (placed responses, groups with more than one member): generated from
  the group's `members` and their descriptions: "In the reference data these cannot be
  told apart at any marker count: {members}." Singleton groups omit it.
- **Americas** (placed, group `CLM+MXL+PEL+PUR`): "The 1000 Genomes reference samples from
  the Americas are themselves recently admixed, so a match to them means the genome
  resembles that mixture, not a single source population." This group is reported, never
  suppressed or split (D5).
- **Between or outside** (flagged; also the `status_reason`): "This genome fits a mixture of
  two reference groups better than any single one (closest: {X} and {Y}). A single closest
  group is not reported." `{X}`, `{Y}` are the two populations' verbatim descriptions.

### 7.3 Caveats (D11), in `caveats`

Conditional where stated; the others are present on every `available: true` response.

1. Conditional: only while `chroms` has fewer than 22 autosomes (absent after a genome-wide
   rebuild). "The marker pool came from {n_chroms} chromosomes."
2. Always. "The grouping was partly derived from the same reference data it is scored on, and
   the flag and abstention thresholds were set on the same reference samples they are
   evaluated on, so the accuracy is somewhat optimistic."
3. Always. "Confidence intervals ignore variance from fold assignment and marker selection,
   so they are narrower than the true uncertainty."
4. Always. "Relatedness among reference samples was not checked."
5. Conditional: only when `ld_regions_excluded = none`. "The long-range LD regions were not
   excluded from marker selection."
6. Always. "A genome is scored only if at least {min_usable_fraction} of the panel's markers
   could be read. That floor was set without measuring clustered missing data, so a genome
   with a poorly covered region may be scored on less evidence than the accuracy figures
   assume." (This describes the query-time refusal threshold, not marker selection; see
   OPEN QUESTION 2.) `{min_usable_fraction}` is **not** rendered with the accuracy rule
   (which would give "80.0%", and `%` is forbidden outside the figure sentence): it is
   rendered as a plain decimal fraction, `f"{x:.2f}"` ("0.80"), so the sentence reads "at
   least 0.80 of the panel's markers".
7. Conditional: only when the genome has no `callable_regions` track. "This genome has no
   coverage information, so a marker with no stored variant was read as matching the
   reference; a poorly covered region would be misread."

### 7.4 Forbidden content

Test 11 serialises each outcome (`model_dump_json()`) and applies, in this order:

1. **Strip exempt text** (exact-string removal): the literal `1000 Genomes` (it appears
   in every outcome clause, `B_REGIONS`, the Americas sentence and `method`, and its digits
   are not a measured value); every `populations.description` from the
   db (these are the project's own sampling descriptions and legitimately contain
   "Finnish", "British", "Japanese", "Toscani" and so on); every `groups.label`; `A_SUFFIX`;
   and the rendered 7.1(c-figure) sentence. Nothing else is exempt: not the (b) region list,
   not any other template. (So "Japanese", "Han Chinese" and the like may appear only inside
   those exact strings.)
2. **Forbidden words** (case-insensitive, whole word, applied to what remains): the
   demonym and nationality terms Finnish, Finn, British, English, Scottish, Scots, Irish,
   Welsh, Spanish, Iberian, Italian, Tuscan, Toscani, Japanese, Chinese, Han, Dai, Kinh,
   Vietnamese, Thai, Bengali, Bangladeshi, Punjabi, Pakistani, Gujarati, Indian, Telugu,
   Tamil, Sri Lankan, Yoruba, Esan, Nigerian, Gambian, Mende, Sierra Leonean, Luhya,
   Kenyan, Colombian, Peruvian, Puerto Rican, Mexican, American, African, European, Asian,
   Latino, Hispanic; and the words ancestors, ancestral, origin, origins, tribe, tribal,
   caste, clan, race, racial; and the phrases "you are", "your ancestry is", "percent",
   "per cent"; and the character `%`. `ethnicity` and `nationality` are not forbidden words
   (they appear in `A_SUFFIX` only as negations, and that suffix is stripped).
3. **Numbers**, checkable in two parts. (i) Structured: walk `model_dump()`; a float may
   appear only at keys `score`, `confidence` and inside `accuracy` / `provenance`; an int
   only at keys named `markers_*`, `n_*`, `*_n` or inside `provenance`; any other numeric
   value fails. `build_date` and URLs (which contain `20130502`) are strings in
   `provenance` and are not scanned for digits. (ii) Text: in `statements`, `caveats`,
   `status_reason`, `accuracy_note`, `method` and `resolution` (after step 1's stripping),
   every digit run (what remains after step 1, so `1000 Genomes` is not scanned) must equal
   one of the digit runs of the formatted values the test itself substituted into the
   templates (counts, rendered accuracy strings, the rendered `min_usable_fraction`,
   `n_chroms`).

## 8. `infer_ancestry` is not re-pointed (D9)

Decision: leave it, name the follow-up. The brief allows re-pointing only if schema and
callers are unchanged. The schema could be preserved (sum the 26 population posteriors into
five superpopulations; `AncestryOut` fields are unchanged), but it fails the other tests:

- The calibration is of the 13-group posterior (`calibration_groups_tempered`). A
  five-superpopulation sum has no measured calibration in `results.json`, so a `confidence`
  there would be an unvalidated number presented as measured (D4, Rule 11).
- The new panel exists only after a genome-wide build (D7); until then `infer_ancestry`
  would need both code paths, and `query_findings`, `discover`, `polygenic_scores` and
  `genome_summary` consume its output and have tests pinned to its current values and
  `markers_used` scale.
- The tempered posterior has no counterpart for the five-group `note` text it carries.

Follow-up (named, not built here): measure a five-superpopulation calibration with the
same study, then swap `_infer_ancestry`'s frequency source, in its own stream. Measured
motivation: the panel's five-group accuracy is 99.1% against the SNPedia path's HapMap
single-cohort frequencies.

## 9. Performance, size, deployment, observability

- End-to-end `compute` on a whole-genome DB under 2 s; measured basis 0.81 s in the study,
  0.17 s of it scoring. A test with a 20,000-marker synthetic panel asserts under 2 s on
  the CI box, including a 200,000-interval `callable_regions` track (6.1).
- Size: `FINER_SECTION_MAX_CHARS = 6000`, set from a hand-assembled worst case of about 5,200
  characters compact (longest label, three longest descriptions, all 7 caveats, all 6
  statements including a 4-member cannot-separate sentence and the Americas sentence,
  `accuracy_note` duplicating the figure sentence, `accuracy`, `provenance` with three source
  URLs) plus headroom; a realistic Americas placed response is about 4,900. The build-time
  test (12) computes the real worst case from the model and fails if it exceeds the constant,
  in which case the constant is raised or a stated duplication cut, not the wording; the serialised `FinerAncestrySection` is at most
  that in every outcome (`len(section.model_dump_json()) <= FINER_SECTION_MAX_CHARS`),
  asserted on the worst-case fixture (longest label, three longest descriptions, all
  statements and caveats). The section is not list-shaped, so `cap()` does not shed. How it
  fits inside `lineage()`'s own response bound is OPEN QUESTION 3.
- Logging: at most one `genoscope.finer_ancestry` info line per call: outcome, markers
  used/missed, elapsed ms. Never genotype values or the genome path.
- File size: 20,000 markers is about 3.9 MB (research 5.10).
- **Deployment.** The Dockerfile does **not** copy this file: `.dockerignore` excludes
  `data/`, and catalogs reach the Fly volume by seeding, as `clinvar.db` does (`DEPLOY.md`).
  Real step: build locally on a machine with about 20 GB free (not on Fly), then
  `gzip -k data/finer_ancestry.db`; `fly ssh sftp shell` and `put data/finer_ancestry.db.gz
  /data/data/`; `fly ssh console -C 'sh -lc "cd /data/data && gunzip -f
  finer_ancestry.db.gz"'`; `fly machine restart <id>` (the entrypoint re-chowns
  `/data/data`). `data/` in the app is a symlink into the volume, so
  `config.finer_ancestry_db_path()` resolves with no env var. The file is public reference
  data and contains nothing about any person. Refresh by rebuilding and re-seeding; there
  are no automatic updates. Until it is seeded the section reports unavailable.

## 10. Documentation deliverables

- `mcp_server/FINER_ANCESTRY_DATA.md` (style of `PGX_DATA.md`): sources and URLs, release,
  licence and attribution text from research section 9 (1000 Genomes phase 3 genotypes,
  strict mask, population descriptions), what the db holds, how it is built and where it
  must run (not on Fly; about 20 GB free, 14.4 GiB download, 4-6 hours), the long-range-LD
  status (and `unmeasured` effect if applicable), and the per-group accuracy table
  **generated** from the db by a small script (both the "among genomes given an answer" and
  the "if every genome were given an answer" columns, and the placed fraction), not typed.
  Until the genome-wide build exists the file states that no data file ships and the
  section reports unavailable.
- `DEPLOY.md`: a "Finer-ancestry reference panel" paragraph after the ClinVar one, with the
  build command, `gzip -k`, the sftp `put`, the `gunzip` and restart of section 9.
- `specs/mcp.spec.md`: **merge-order dependency.** The `lineage` entry in section 8 exists
  only on the S4 branch (`specs/mcp.spec.md:437` in `/home/robert/genex-wt/lineage`); this
  worktree has none. If S4 is merged first: the `lineage` entry replaces "`finer_ancestry`
  (reserved, always unavailable)" with the section contract (section 3 and 6.3 here).
  If S4 is not yet merged: do not invent a `lineage` entry; add a subsection "Finer ancestry
  data (S4b)" under section 8 describing the db, builder and section contract and noting
  that the `lineage` embedding lands with S4, and flag the follow-up edit in the commit.
  Either way: section 5 layout lists `finer_ancestry.py`, `build_finer_ancestry.py`,
  `finer_ancestry_study.py`, `FINER_ANCESTRY_DATA.md`; section 14 (Configuration) lists
  `FINER_ANCESTRY_DB`. No change to section 10 (S8).

## 11. Tests (hermetic: `tests/test_finer_ancestry.py`)

No network, no bcftools, no 1000 Genomes data. A small panel (4 populations in 3 groups,
plus a pair of near-identical groups for test 5, a few hundred synthetic markers, a
synthetic `results.json` with sentinel values such as accuracy 0.8765) is written by
`write_panel_db()`; genomes are built with the same in-test sqlite construction as
`tests/test_pharmacogenomics.py`. Each test names the behaviour it protects (Rule 8).

1. Missing, unreadable, wrong-schema db, a missing `meta` key, a genome with no `variants`
   table: `available: false` with a reason naming the cause; the 6.3 table's unavailable
   column holds field by field; `lineage`-side fields untouched.
2. Non-whole-genome DB: unavailable (an array-style genome must not be scored as reference
   homozygous everywhere).
3. Placed: a genome sampled from one synthetic group returns that group, confidence equal to
   the tempered group posterior, three populations in score order.
4. Tempering is always applied: with a panel whose raw posterior would exceed 0.99, the
   returned confidence equals the tempered value; no raw posterior appears in the output.
5. Abstention: the fixture panel has two groups whose per-marker frequencies differ by at
   most 0.02, and the genome is sampled from the average of the two. The test first asserts
   the preconditions (margin below `admix_margin_threshold`, so the flag does not fire; top
   group posterior below the threshold), then that the outcome is `not_placed` with the
   reason sentence and no group or populations; the threshold is read from `meta` (change
   it in a rebuilt db and the outcome flips to placed).
6. Between/outside: an exactly 50/50 synthetic mixture of two well-separated groups returns
   the flag, `closest_mixture` of the two, no group.
7. Missing-marker rule: a no-call or wrong-allele row marks the marker missed and not 0;
   no row scores 0 on a genome without a track; usable fraction below 0.80 returns
   unavailable with the three marker counts populated; counts add up (`used + missed ==
   in_panel`); `None` entries in `score` equal scoring the sub-panel.
8. Mandatory wording: for placed, flagged and not-placed outcomes, `A_PREFIX`, the outcome
   clause for that outcome, `A_SUFFIX`, `B_REGIONS` (all six region names asserted
   verbatim), the (b) measured sentence and the general (c) sentence are in `statements`
   (not only `caveats`). The (b) measured sentence is built from the db: with sentinel
   `nearest_called`, `nearest_called_n`, `n`, and a non-zero `flagged_n`, those sentinels
   (and the "was flagged ... times" clause) appear, and with `flagged_n = 0` the "never
   flagged" clause appears; the region list is a constant and is not read from the db. A db
   without `reference_gap_test` returns unavailable.
9. Cannot-separate sentence: present with the right members for a multi-member group,
   absent for a singleton. Americas sentence present for `CLM+MXL+PEL+PUR` only.
10. Numbers come from the db: change the sentinel accuracy in a rebuilt db and the output
    changes with it; and the static check of section 5 rule 1 (AST rule, allow-list)
    passes on the two files, with a negative case (a temp file containing
    `temper = 0.0253` fails).
11. Forbidden content walk (section 7.4, steps 1-3) over every outcome, with positive
    controls: the walk fails on an injected "Finnish" outside the exempt strings and on an
    injected "97.0%" outside the figure sentence.
12. Size and speed: section JSON at most `FINER_SECTION_MAX_CHARS` (6,000) in every outcome and on
    the worst-case fixture, which must be built from the longest label, three longest
    descriptions, all caveats and all statements (so the 5,200 estimate is checked against
    the real model); a 20,000-marker synthetic panel plus a 200,000-interval
    callable track under 2 s.
13. Builder: `write_panel_db` is deterministic (two builds, equal tables); atomic replace
    leaves the old file intact when a write fails midway; the CLI refuses fewer than 22
    autosomes without `--allow-partial`; refuses a `results.json` whose chromosomes,
    `meta.main_n` (including a missing one), partition or group list differ, or that has
    no `shipped_rule`; refuses a gap row whose `n` differs from the population's samples or
    whose `median_posterior` is below the threshold, and (assertion on the spec's stated semantics) the builder's gap-row docs/comment and sentence tests treat `median_posterior` as a population posterior and `flagged_n` as the full-pair upper bound, never as a shipped-rule group measurement; stores `results_sha256`; the
    five-chromosome caveat appears exactly when `chroms` has fewer than 22; refuses a
    `results.json` in which any group has `n_placed == 0` (and one whose `top1_placed` for
    any group is below `GROUP_FLOOR`), naming the group; `--partition refined14_ea` with a
    synthetic `results.json` for it writes 14 groups with the `CDX` and `KHV` labels and
    `meta.partition = refined14_ea`, `--partition refined14` is refused (no labels).
14. Scorer parity: `finer_ancestry.score` returns the same group, group confidence, group
    posteriors, nearest populations, flag, margin and closest mixture as the prototype
    `score`. The test does not import from `specs/`: it loads
    `tests/data/finer_ancestry_parity.json`, a frozen fixture holding the panel, several
    dosage vectors (pure, admixed, abstaining) and the prototype's outputs for them,
    recorded once from `prototype_panel.py` with its sha256 noted in the fixture. The
    group is compared on `score` (which, like the prototype, returns it even when flagged);
    the 6.2 outcome layer is tested separately by tests 3-6.
15. Accuracy sources (issues of rule): a synthetic `results.json` carries different sentinel
    values under `candidate_partitions.refined13.per_group`, `confusion_groups`,
    `confusion_groups_posterior` and `shipped_rule`. After the build, `group_accuracy.
    top1_all` and `meta.overall_accuracy` / `overall_ci_*` equal the
    `confusion_groups_posterior` sentinels, the `*_placed` columns equal the `shipped_rule`
    sentinels, the 7.1(c) sentence contains the `shipped_rule` ones, and none of the mapped
    sentinels appears anywhere in the db or in any output.
16. Callable track: a genome with a `callable_regions` table: a marker with no row inside a
    `callable` interval is scored 0 copies; one inside a low/no-coverage interval or in no
    interval is missed; caveat 7 is absent. Without the table: no-row markers score 0 and
    caveat 7 is present.
17. Long-range LD: `drop_ld_regions` drops markers inside a region and keeps markers just
    outside (inclusive-boundary cases); a regions file with no `# assembly:` header, or one
    that is not `GRCh37`, makes the CLI exit non-zero; with a valid file the db has
    `ld_regions_excluded=price2008` and caveat 5 is absent; without the flag it is `none`
    with `ld_regions_reason` and caveat 5 is present.

18. `shipped_rule` and the study file contract (hermetic, imports
    `finer_ancestry_study` as a module, no data). (a) `shipped_rule` on hand-built inputs
    covers the 6.2 precedence: a sample over the margin threshold is `flagged` even when
    its top group posterior is below `group_threshold` (flag before abstention); a sample
    under the margin threshold and below `group_threshold` is `not_placed`; otherwise
    `placed`, correct iff the highest-posterior group equals the true group; per group and
    overall `n_placed + n_flagged + n_not_placed == n`; `top1_placed` is `None` for a group
    with `n_placed == 0`; thresholds are compared on unrounded values (a margin exactly at
    the threshold is not flagged). (b) `read_alleles` and `read_sample_panel` read files
    written in the `extract` format (four-column `alleles.<c>.tsv`, a `.panel` file passed
    by path) without error, and `read_alleles` fed a five-column file also works (extra
    columns ignored).

## 12. Open questions

- **OPEN QUESTION 1: where may the genome-wide build run?** (D7.) It needs a machine with
  about 20 GB free, a 14.4 GiB download, 4-6 hours, and bcftools/tabix; it cannot run on
  Fly. Options: (a) a developer machine or CI box the owner names, build once and seed
  `data/finer_ancestry.db` to the volume as in section 9; (b) a scheduled CI job that
  rebuilds on each 1000 Genomes or spec change (reproducible, but costs a 14 GiB download
  per run). Until answered the section ships `available: false`.
- **OPEN QUESTION 2: the 0.80 usable-marker floor.** Research 6.6 calls it a guess; the
  only evidence is the random-dropout curve (97.4% at 10% missing). Clustered dropout, the
  realistic case for a low-coverage region, was not measured. Options: (a) ship 0.80 and
  disclose it (caveat 6, as drafted); (b) add a clustered-dropout experiment to the study
  before the genome-wide build and set the floor from it (costs extra study work in the
  4-6 hour build); (c) a stricter floor such as 0.90, which refuses more real genomes with
  no measurement behind it either.
- **OPEN QUESTION 3: the section does not fit S4's response bound as accounted.** S4
  budgets a worst case of 49,411 characters of the 50,000 default, with 3,000 for the tool
  level including the fixed finer-ancestry text. This section is bounded at 6,000
  characters (mandatory sentences, caveats, provenance, three population descriptions; the
  hand-built worst case is about 5,200), so
  S4's worst case would be about 55,400 on paper (49,411 + 6,000). Options: (a) lower S4's
  `ARCHAIC_SECTION_MAX_CHARS` (20,000, S4 decision D12) by about 6,000; the archaic section
  then drops its last items sooner in the worst case, with the existing note; (b) raise
  `config.max_response_chars` default, which changes the cap of every tool (a breaking
  change for all of them); (c) shrink this section toward 3,000 (or cut duplication such as `accuracy_note` repeating the figure sentence) by moving provenance and
  the long caveats out of the response (for example into `FINER_ANCESTRY_DATA.md`), which
  weakens D2/D11, which require the sentences in the user-visible text. This stream cannot
  decide it because it edits S4's accounting; until answered the S4 worst-case test cannot
  be made to pass with the maximal section.
- **OPEN QUESTION 4: D10's "measured effect of not excluding long-range-LD regions".** If
  the primary Price et al. table or its assembly cannot be established, D10 says ship
  without the exclusion and state the measured effect. Measuring it needs a second study
  run (re-extraction plus cross-validation, about 3-5 further hours) with and without the
  regions, which is outside the single build this spec defines. Options: (a) accept the
  deviation: ship `unmeasured` and say so (as drafted); (b) require the builder to run both
  variants whenever `--ld-regions` is supplied and record the accuracy difference (doubles
  build time; only possible when the table is available, so it does not help the fallback
  case); (c) withhold shipping until the measurement exists.
- **OPEN QUESTION 5: is the 14-group partition measured in the genome-wide build?** (D13.)
  The rule in section 5 lets the writer enforce the 93% floor under the shipped rule, but
  the study run that supplies `shipped_rule` is for one partition. Options: (a) the
  genome-wide `measure` runs once, for `refined13` (default); `refined14_ea` ships only if
  the owner supplies a `results.json` for it from a separate run (no extra default build
  time, 14 groups stay opt-in); (b) `measure` always runs both partitions (about 1-2 h more
  cross-validation) and the builder picks `refined14_ea` automatically when it clears the
  floor (D13 followed mechanically, longer build); (c) decide from the five-chromosome
  measurement that is running now and fix the partition in the builder's default before the
  genome-wide build (cheapest, but a decision from a 13.1% pool).
