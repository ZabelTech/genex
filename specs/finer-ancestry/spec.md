# Spec: Finer ancestry (`lineage().finer_ancestry`, stream S4b)

Status: **draft (revision 8), with the D37 amendment below.** Inputs: `brief.md`,
`decisions.md` (D1-D28, binding; D23 closes
D13 and supersedes D18 and the 14-group half of D22; D24 replaces the 93% kill switch; D26 and
D27 are applied in section 5 stage 3 and section 12; D28 is applied in sections 3, 9 and 12),
`research.md`, `results.json`, `prototype_panel.py`, `study.py`, `literature-addendum.md` in
this directory. Plan: `specs/plans/insight-surface-v2.plan.md` (S4b). Conventions:
`CLAUDE.md` (Rules 2, 3, 7, 8, 10, 11 drive most choices below).

`results.json` in this directory is the research evidence from the five-chromosome study.
It is a fixture-shaped reference, not an input to the shipped build: the shipped db is
written from the `results.json` that stage 3 of the builder produces on the genome-wide
data (section 5).

**D37 amendment (owner, post-merge; made in the commit that applies it, as D33 allows).**
D24's hard 90% runtime floor is **withdrawn**. The reader must not withhold the section on
accuracy grounds at all: there is no `HARD_GROUP_FLOOR` and no `HARD_FLOOR_REASON`, and the
lowest `group_accuracy.top1_placed` is published rather than acted on — the 3-chromosome
trial build, whose weakest group measured 87.5% and was withheld, now ships that figure.
Unchanged by this amendment: the accuracy sentence quotes the measured figure, the interval
and the placed fraction of **the group the person was placed in**, never the overall figure
(D24's other half, 7.1(c)); the D30/D32/D36 mixed-ancestry qualifier on an unflagged placed
response; the build-time 93.0% bar a partition with *more* groups must clear to be adopted
(D22, a question about which partition to ship) — which the builder now prints as a notice
for the operator, worded "published, not withheld", never as a refusal (section 5, test 13);
and every other cause of unavailability
(no panel installed, an unreadable or incomplete panel, a group with no quotable accuracy,
not whole-genome data, too few usable markers). Affected below: section 5 "Rules",
6.2 rule 1, 6.3, 7, 10 and test 1a of section 11.

## 1. Goal

`lineage()` has a `finer_ancestry` section that says `available: false`. Make it say
something finer than the continent, honestly: the genome's closest of 13 groups of
1000 Genomes reference samples, with a tempered confidence, the top three nearest
reference populations, a refusal when the evidence does not single out a group, a flag
when the genome looks between or outside the reference groups, and in-text sentences that
state what the reference set does not contain. The measured basis is the study in
`results.json`: 13 groups, 97.6% top-1 on 2,504 held-out samples (summed group posterior
rule, no flag, no abstention), every group at least 93.0% on that main run, from 20,000 markers, 0.81 s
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
`specs/lineage/spec.md`, code `mcp_server/lineage.py`, tests
`tests/test_lineage.py`). `mcp_server/lineage.py` does not exist in this worktree. This
stream builds against S4's contract, not an assumed one.

**What S4 fixed.** (Edits to S4's files below are identified by symbol or test name only; line
numbers drift on that branch and must not be used to locate an edit.)

- Model: `FinerAncestrySection(_Section)` with `_Section` = `available: bool = False`,
  `reason: str | None`, `caveats: list[str]`, and detail fields `method: str | None`,
  `resolution: str | None`, `nearest_populations: list[NearestPopulation]` where
  `NearestPopulation = {population: str, label: str, score: float}`, and
  `accuracy_note: str | None`. S4 states "field names are fixed here so the finer-ancestry
  section can be filled later without a schema change" and "`reason` is set iff `available`
  is false".
- Hook: `_section_finer_ancestry(gn, ctx) -> FinerAncestrySection`,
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
| `caveats` | D11 caveats (section 7.3) including the all-groups accuracy lines (caveat 8, D24); empty when unavailable |
| `method` | one sentence, generated: "Naive Bayes on {n_markers} markers chosen to separate 1000 Genomes reference populations, with the evidence tempered; the group is the one with the highest summed population posterior." `{n_markers}` from the db |
| `resolution` | one sentence, generated: "{n_groups} groups of reference populations; not individual populations, countries or regions." |
| `nearest_populations[].label` | the population's verbatim 1000 Genomes description (`populations.description`) |
| `nearest_populations[].score` | tempered population posterior, 3 places |
| `accuracy_note` | the figure sentence of 7.1(c) (placed, and flagged with the Americas exception) |

**New fields on `FinerAncestrySection`** (all default null / empty / None; models
`FinerAccuracy` and `FinerProvenance` are defined in `mcp_server/finer_ancestry.py`, which
never imports `lineage.py`, so there is no import cycle):

```
status: "placed" | "between_or_outside_reference" | "not_placed" | None
status_reason: str | None            # flagged / not_placed sentence (7.2), else None
group: str | None                    # group_id, e.g. "CEU+GBR"
group_label: str | None              # the "from-phrase" label of section 4
confidence: float | None             # tempered group posterior, 3 places; placed, and flagged-Americas
between_or_outside_reference_groups: bool | None   # None only when unavailable
closest_mixture: list[str] | None    # two population codes, flagged only
markers_in_panel: int | None
markers_used: int | None
markers_missed: int | None
accuracy: FinerAccuracy | None       # placed and flagged-Americas, section 6.3
statements: list[str]                # mandatory sentences, elements and order fixed by 7.2a, user-visible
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

- `FINER_ANCESTRY_REASON` is deleted: its text ("Not built yet ...") becomes
  false once this ships. The no-panel reason is `finer_ancestry.REASON_NOT_INSTALLED`
  ("the finer-ancestry reference panel is not installed on this server").
- The tool docstring line "`finer_ancestry`: reserved, not built yet." is
  reworded (one line: group of 1000 Genomes reference samples closest to the genome, a
  similarity statement not a nationality; can refuse). It must still satisfy the
  1,500-character docstring bound and `tests/test_steering_text.py`.
- S4 spec updates: the "Finer ancestry (reserved)" passages of `specs/lineage/spec.md` (found by
  searching for "reserved" and "finer") become "filled by S4b, see `specs/finer-ancestry/spec.md`"; the
  "exhaustive list" of fields populated when a section is unavailable gains one entry:
  `finer_ancestry`: `markers_in_panel`, `markers_used`, `markers_missed` when the reason is
  the usable-marker floor (6.2 rule 1).

**S4 tests that must change** (`tests/test_lineage.py`):

- `test_finer_ancestry_is_reserved_with_the_d7_sentence`: rewritten as "no panel
  installed -> unavailable with `REASON_NOT_INSTALLED`; `set(f.model_dump())` equals the S4
  set plus the new field names above; every new field is at its default". The test
  class's literal `D7_REASON` attribute (the "Not built yet: ..." sentence the test compares
  `f.reason` against today; the test never referenced `L.FINER_ANCESTRY_REASON`) is deleted, and
  the assertion compares against `finer_ancestry.REASON_NOT_INSTALLED` instead.
- `test_no_aggregate_or_forbidden_word_in_the_shipped_panel_or_refusals`: its `refusals`
  list also contains `L.FINER_ANCESTRY_REASON`, so deleting the constant breaks it. That entry
  is replaced by `finer_ancestry.REASON_NOT_INSTALLED` and every other fixed finer-ancestry
  reason text that must pass the same scan (`REASON_NO_GAP_TEST` and the other fixed
  unavailable reasons of 6.2 rule 1), each scanned with `FORBIDDEN.search(r)` is None and
  `"%"` not in `r`. (The D37 amendment removed `HARD_FLOOR_REASON`, the one reason template
  that rendered a `%` and was therefore excluded from that list; every fixed reason left
  passes the scan.) This test also asserts `len(out.archaic.items) == 13`, which D15/D28 do not
  break (the archaic bound is unchanged; shedding happens only when the real response exceeds
  the budget, which this test's response does not).
- `_Base.setUp` / `tearDown`: `setUp` adds `FINER_ANCESTRY_DB` to the keys it saves in
  `self._prev_env` (alongside `GENOME_DB`, `SNPEDIA_DB`, `GENOSCOPE_MAX_RESPONSE_CHARS`) and
  sets it to a path that does not exist (hermetic: a developer's real
  `data/finer_ancestry.db` must not change any S4 result); `tearDown` restores it by the
  same loop. This keeps `test_..._whole_tool` (`assertFalse(out.finer_ancestry.available)`)
  valid.
- The worst-case size test (the one passing `finer_ancestry=real.finer_ancestry`): replaced
  by a maximal `FinerAncestrySection` built by `finer_ancestry.worst_case_fields()` (longest
  label, three longest descriptions, every caveat including the 13 all-groups accuracy lines, every statement); see D15 (section 12).
- **D28 (section 12): no S4 test that expects 13 archaic items changes.** Lineage D27 has
  landed in the lineage worktree (`/home/robert/genex-wt/lineage`): `_read_archaic` admits every
  valid item, `ARCHAIC_SECTION_MAX_CHARS` no longer exists, and `L._enforce_budget(out, notes)`
  sheds archaic items at response time. This stream changes no lineage constant.
  `test_worst_case_response_fits_the_budget` is modified as the D15 test of section 12
  specifies (its `finer_ancestry=real.finer_ancestry` argument and its class constant
  `FUTURE_SECTION_CHARS = 8_000` are the two edits); the over-budget tests keep passing.
- `test_one_section_raising_never_fails_the_tool` needs no change.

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
| `populations` | `ord INTEGER PRIMARY KEY, pop TEXT, superpop TEXT, n_samples INTEGER, description TEXT` | `description` is the 1000 Genomes project's own sampling description, verbatim (research 8.1.2, 9.3), written from the reviewed constant table `POPULATION_DESCRIPTIONS` of `mcp_server/finer_ancestry.py` (below); the sample `.panel` file that `fetch` downloads has no descriptions column, so nothing is parsed from it for this |
| `groups` | `group_id TEXT PRIMARY KEY, label TEXT, members TEXT` | `group_id` is `"+".join(sorted(members))`; `members` is JSON; `label` is the "from-phrase" below |
| `group_accuracy` | `group_id TEXT PRIMARY KEY, n INTEGER, top1_all REAL, ci_all_lo REAL, ci_all_hi REAL, n_placed INTEGER, n_flagged INTEGER, n_flagged_reported INTEGER, n_not_placed INTEGER, n_correct_placed INTEGER, top1_placed REAL, ci_placed_lo REAL, ci_placed_hi REAL` | `n`, `top1_all`, `ci_all_*` from `results.json` `confusion_groups_posterior.per_group[group_id]` (`n`, `top1`, `ci`); the `*_placed` / `n_flagged` / `n_flagged_reported` / `n_not_placed` columns from `results.json` `shipped_rule.per_group[group_id]` (stage 3 below). `n_flagged_reported` (D19: flagged genomes of the Americas group that were answered) is a subset of `n_placed`, can be nonzero for any true group (it counts flagged samples that were answered *as* the Americas group, whatever their true group; D19 keys on the predicted group), and is not part of `n_placed + n_flagged + n_not_placed == n` (it is already inside `n_placed`). |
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

**`write_panel_db()` contract (decided).** `write_panel_db(path, *, populations, groups,
markers, meta, group_accuracy, reference_gap_test)` in `build_finer_ancestry.py` writes the
tables above in one transaction. `populations` is a list of `(pop, superpop, n_samples)` in
`ord` order and `groups` a list of `group_id`s; **`populations.description` and `groups.label`
are not parameters: they are always written from the constants `POPULATION_DESCRIPTIONS` and
`GROUP_LABELS`**, looked up by population code and `group_id`, and the function raises
`ValueError` naming the code or id when either is absent from its constant table. Fixtures
therefore use real population codes and real group ids, and every db a test builds carries the
real labels and verbatim descriptions. A test that needs a missing, empty or odd description
or label (for example test 1's population with no description) builds the db and then edits
that row with `sqlite3`.

**Where the label table and the descriptions live (decided).** `GROUP_LABELS` (the 13-row table
below, `group_id -> label`) and `POPULATION_DESCRIPTIONS` (the 26 population codes -> verbatim
1000 Genomes sampling description) are plain-string module constants in
`mcp_server/finer_ancestry.py`, which is pure Python and imports neither numpy nor the builder.
`build_finer_ancestry.py` imports them from there to write `groups` and `populations`; the
runtime reads the db for output but uses the constants for `worst_case_fields()` (section 9),
which therefore needs no db and no builder import. The **source of the descriptions is a
reviewed constant table, not a download**: the implementer transcribes the 26 descriptions
once from the project's `README_populations.md` (and `phase3/20131219.populations.tsv`,
research 9.3) into `POPULATION_DESCRIPTIONS`, with those two URLs cited in a comment above the
table and in `FINER_ANCESTRY_DATA.md`. `fetch` therefore downloads only the VCFs, strict
mask and sample panel file, and `meta.source_urls` stays those three URLs (the descriptions
source is cited in the doc, not fetched). A constant table keeps the build deterministic and
offline-checkable, and keeps the descriptions available to the runtime without a db. Guards:
the writer refuses (non-zero, naming the code) a panel whose sample-panel file has a
population code missing from `POPULATION_DESCRIPTIONS`, and a test (14b) pins that the table
has exactly the 26 phase 3 codes, every value non-empty, and that every `GROUP_LABELS` key
and member is in the table.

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
| `BEB+GIH+PJL` | Bangladesh (Bengali people), Lahore, Pakistan (Punjabi people) and Houston, Texas (Gujarati Indians) |
| `ITU+STU` | the UK (Indian Telugu people and Sri Lankan Tamil people sampled there) |
| `ACB+ASW+ESN+YRI` | Nigeria (Yoruba and Esan people), Barbados and the southwestern United States (people of African ancestry) |
| `GWD` | the Western Division of The Gambia (Gambian people) |
| `MSL` | Sierra Leone (Mende people) |
| `LWK` | Webuye, Kenya (Luhya people) |
| `CLM+MXL+PEL+PUR` | Medellin (Colombia), Lima (Peru), Puerto Rico, and Los Angeles (people of Mexican ancestry) |

The `groups` table is written from the final partition read out of `results.json`
(`confusion_groups_posterior.groups`), never from a list typed in the builder; the builder
refuses to write a group that has no entry in this table.

**The partition is frozen at `refined13` (D23, which closes D13).** The `results.json` in this
directory has `ship_partition = refined13`, and its `cdx_khv_split_followup` block records the
alternative that D13 left conditional: `refined13` with `CDX+KHV` split into the singletons
`CDX` and `KHV` (14 groups; study.py `CANDIDATES` also holds it), measured under the shipped
group-posterior rule. The outcome, recorded in D23: KHV measures 92.9% (86.1-96.5), overall
accuracy falls from 97.4% to 97.1%, group ECE is 0.059 against 0.047, and 1.5 points of coverage
are lost at the shipped abstention threshold, for no gain in any other group. Provenance note
(D25, section 10): those figures are from the follow-up arm on a re-extracted marker pool that
differs slightly from the main run (about 0.2 points); the genome-wide build supersedes them and
they are not reconciled with it. The builder therefore measures and ships `refined13` only;
there is no 14-group label, no second candidate and no partition choice. A `results.json` whose
`ship_partition` is anything but `refined13` is refused (section 5, rule "Partition").

`meta` keys, all required (reader returns `available: false` naming the first missing
key): `schema_version`, `release` (`1000 Genomes phase 3, 20130502`), `assembly`
(`GRCh37`), `source_urls` (JSON: genotype VCF directory, strict mask, sample panel file),
`build_date` (UTC date), `n_markers`, `n_reference_samples`, `chroms` (comma list of
autosomes used), `partition` (always `refined13`, D23),
`temper`, `group_threshold`, `admix_margin_threshold`, `mix_topn`, `min_usable_fraction`,
`maf_min`, `r2_max`, `ld_regions_excluded` (`price2008` or `none`), `ld_effect` (always
present: `unmeasured` when `ld_regions_excluded` is `none`, D17; `not_applicable` when the
regions were excluded) and `ld_regions_reason` (empty string when excluded; otherwise why the
file was not used), `overall_accuracy`, `overall_ci_lo`, `overall_ci_hi` (from
`confusion_groups_posterior.overall`, `.overall_ci`), `overall_n_placed`, `overall_n_flagged`,
`overall_n_flagged_reported`, `overall_n_not_placed`, `overall_n_correct_placed`,
`overall_top1_placed`, `overall_ci_placed_lo`, `overall_ci_placed_hi` (from
`shipped_rule.overall`), `clustered_dropout` (JSON, the study's sixth edit, section 5 stage 3: `{"rule_floor": number|null,
"schemes": {"contiguous_blocks": [...], "whole_chromosomes": [...], "random": [...]}}` with the
per-fraction cells; `{}` or an empty `schemes` is refused by the writer, the key is required), `results_sha256`, `study_n_folds`, `main_n`.
**D30/D32/D36 amendment, made in the implementing commit (D33):** `meta` also holds the five
figures the admixture qualifier (7.2a element Q) is rendered from, all required keys, all read
from `results.json` `admix_sim`'s `:backcross` cells' `flagged_by_shipped_rule`:
`admix_xcont_backcross_min`, `admix_xcont_backcross_max` (over the cross-continental cells) and
`admix_within_backcross_median`, `admix_within_backcross_min`, `admix_within_backcross_max`
(over the same-continent cells), plus `admix_backcross_cells` (JSON, per cell its scope and
flag rate, for the data doc and the builder's log). A panel missing any of the five is refused
by the reader, like any other missing `meta` key, because the sentence is mandatory (D2).
`clustered_dropout` is copied from `results.json`; `FinerProvenance` does not show it (6.3), the
full value stays in `meta` and `FINER_ANCESTRY_DATA.md`.

Markers are keyed `(chrom, pos, ref, alt)` on GRCh37, bare chrom numbers 1-22, never rsID
(research 7.1). Autosomal SNVs only; no sex chromosomes or chrM (research 6.9).

## 5. Builder: `build_finer_ancestry.py` (repo root)

Style of `build_pop_freq.py`: argparse, idempotent, prints what it did, non-zero exit on
any failure, no silent skips (Rule 11). Stages, promoted from `prototype_panel.py`
(`extract`, `build`; same MAF 0.05, LD window 100/step 50, r2 < 0.1, spacing thinning,
informativeness ranking, Laplace smoothing 1.0; no second method is invented). The `build`
stage imports `allele_freqs`, `ld_prune` and `select_markers` from `finer_ancestry_study`
rather than keeping a copy. **"Promoted" means the method, not the code:** the study's
functions have different signatures from the prototype's (prototype `select_markers(pops_list,
sup_of_pop, n_want, cand, f)`; study `select_markers(dos_tr, pop_idx_tr, pops_list,
sup_of_pop, chrom, n_want, ...)`), and the builder calls the study's versions with the
study's signatures; the prototype's versions are not carried over. Only `extract`'s bcftools
pipeline and `score`/`read_genome` (section 6.1) move out of the prototype.

**Files after promotion.** `finer_ancestry_study.py` lives at the repo root next to
`build_finer_ancestry.py` (the builder imports it as a sibling module, as the root-level
`build_*.py` scripts do; section 10 layout lists it). It is `specs/finer-ancestry/study.py`
promoted with the edits of stage 3. `specs/finer-ancestry/study.py`, `prototype_panel.py`
and `results.json` stay where they are, unmodified, as frozen research evidence (the parity
fixture of test 14 records the prototype's sha256, so the prototype must not change); nothing
imports from `specs/`.

**CLI.** One command with subcommands, all sharing `--work DIR` (required; holds every
intermediate, the downloads and the results):

| subcommand | flags | does |
|---|---|---|
| `fetch` | `--work`, `--chroms` (default 1-22) | downloads into `{work}/dl/`: per-chromosome phase 3 VCF + `.tbi` from the 1000 Genomes `release/20130502` FTP directory, the strict mask BED (+ `.tbi`) and the sample panel file; URLs are builder constants and are what `meta.source_urls` records |
| `extract` | `--work`, `--chroms`, `--ld-regions FILE\|none` (default: `DEFAULT_LD_REGIONS`, see "Long-range LD"), `--keep-vcf` | stage 1 per chromosome; downloads a chromosome's VCF itself if absent (the same code as `fetch`), deletes it after success unless `--keep-vcf` |
| `build` | `--work`, `--markers N` (default `DEFAULT_MARKERS`), `--sample-panel PATH` (default `{work}/dl/<panel>`) | stage 2 |
| `measure` | `--work`, `--markers`, `--sample-panel` | stage 3 for `refined13` (the only partition, D23); writes `{work}/results.json` directly |
| `write` | `--work`, `--markers`, `--sample-panel`, `--allow-partial`, `--out` (default `config.finer_ancestry_db_path()`) | stage 4; reads `{work}/results.json` and every `done.<c>.json`. It has **no** `--ld-regions` flag: exclusion is applied only in `extract`, so `write` derives `ld_regions_excluded` from what `extract` recorded (see "Long-range LD") |
| `all` | all of the above; takes `--ld-regions` and passes it to `extract` | `fetch`, `extract`, `build`, `measure`, `write`, in order, stopping at the first failure |
| `table` | `--db PATH` (default `config.finer_ancestry_db_path()`), `--doc PATH` (default `mcp_server/FINER_ANCESTRY_DATA.md`) | the data-doc generator (section 10); not part of `all`; rewrites the generated region of the doc from the db |

There is no `--partition` flag and no `select` subcommand (D23). The writer asserts
`results.json`'s `ship_partition == "refined13"` and exits non-zero otherwise.

**D36 amendment, made in the implementing commit (D33): which `admix_sim` cells the two
scopes select.** One rule for both scopes, applied by the builder to the keys of
`results.json`'s `admix_sim`: a cell counts when its key ends in `:backcross` (the
one-grandparent case the sentence describes) and its two parent populations are different
codes; the **cross-continental** scope takes the cells whose parents have different
`super_pop`, the **same-continent** scope the cells whose parents share a `super_pop`. Nothing
further is excluded: a pair inside one shipped group (for example `CEUxGBR`) is a
same-continent cell like any other, because the sentence is about the check, not about the
grouping. The builder refuses only for **data completeness** - an unknown parent code, a cell
with no `flagged_by_shipped_rule`, a value that is not a fraction, or either scope having no
cell at all - and **never gates on the value**: a low same-continent flag rate is reported,
not treated as a build failure (D36). The figures are logged per cell at `write` so the owner
sees both scopes.

**Downloads (builder fetches; `build_clinvar.py --download` is the precedent).** `fetch` and
`extract` use `urllib` (no new dependency), write to `name.part` and rename on success, and
verify each file against the md5 published beside it in the 1000 Genomes directory
(`*.md5` for the VCFs; the strict mask and the panel file have none, so they are verified by
a fixed size-or-line-count sanity check recorded as a builder constant and by `tabix`/header
parsing succeeding). A failed download, md5 mismatch or unreadable index exits non-zero
naming the file, and removes the `.part`; there is no silent retry beyond one retry of the
same file. A local copy already in `{work}/dl/` that passes the same check is used and not
re-fetched, so a machine with the files pre-staged needs no network.

**Resume.** `extract` is resumable per chromosome. On success it writes, last, a marker file
`done.<c>.json` holding the sha256 and byte size of that chromosome's `h0.<c>.npy`,
`h1.<c>.npy`, `pos.<c>.npy`, `alleles.<c>.tsv`, the marker count, and the extract
parameters (`AF_PREFILTER`, `SPACING_BP`, `MAF_MIN`, LD window/step/`R2_MAX`, and the sha256
of the `--ld-regions` file or `none`). On a rerun, a chromosome is skipped only if `done.<c>.json`
exists, every listed file exists with the recorded size and sha256 and the parameters equal the
current run's; otherwise the chromosome's outputs are deleted and it is redone from its VCF. A
failure at chromosome 17 therefore leaves 1-16 reusable and 17 redone from scratch (a half-written
`h0.17.npy` has no `done.17.json`, so it is never trusted). Changing `--ld-regions` or any
constant invalidates every chromosome. `measure` re-runs from scratch (no partial results).
`build` and `write` are cheap and always recompute.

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
   written from its output. It writes `{WORK}/shipped_panel.json` (markers and frequencies),
   which `write` reads; `results.json` is
   produced later by `measure` and is not touched by `build`.
3. `measure`: run `finer_ancestry_study.py` (promoted from
   `specs/finer-ancestry/study.py`) on the same extracted data and write `results.json`.
   The study's own logic is unchanged **except** these seven edits, all required:
   1. Parameterised: chromosomes (`CHROMS`), work directory, `SHIP_PARTITION` (fixed at
      `refined13`), and `MAIN_N`. **`--markers` drives `MAIN_N`** (the study's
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
      (Wilson, as the study's `wilson`). **Americas exception (D19):** a flagged genome whose
      highest-posterior group is the Americas group `CLM+MXL+PEL+PUR` and whose tempered group
      posterior is at least `GROUP_THRESHOLD` is counted as answered, not flagged: it joins
      `n_placed` (and `n_correct_placed` when the group is right) for that group and for
      `overall`, and is also counted in a new per-group and overall field
      `n_flagged_reported` (stored in `group_accuracy.n_flagged_reported` and
      `meta.overall_n_flagged_reported`, section 4, and shown in the
      `FINER_ANCESTRY_DATA.md` accuracy table) so the flagged-but-answered share is visible.
      `n_flagged_reported` is a subset of `n_placed`, so `n_placed + n_flagged +
      n_not_placed == n` still holds. `shipped_rule` aggregates by TRUE group: a flagged held-out
      sample whose top group is `AMERICAS_GROUP` at or above `group_threshold` is counted in the
      TRUE group's row as placed (`n_placed`, and `n_flagged_reported`), and as **incorrect**
      (not in `n_correct_placed`) when the true group is not the Americas group; so e.g. an
      IBS+TSI sample answered as the Americas group raises IBS+TSI's `n_placed` and
      `n_flagged_reported` and lowers its `top1_placed`. **One classifier, dependency direction fixed:** the
      per-sample classification is a pure, numpy-free function
      `classify(group_posteriors: dict[str, float], margin_per_marker: float,
      admix_threshold: float, group_threshold: float) -> tuple[outcome, group | None,
      flagged_reported: bool]` defined in `mcp_server/finer_ancestry.py`, together with the module
      constant `AMERICAS_GROUP = "CLM+MXL+PEL+PUR"`. Runtime `decide(scored, meta)` calls
      `classify` for the one genome; the study **imports** `classify` and `AMERICAS_GROUP`
      from `mcp_server.finer_ancestry` (the study runs from the repo root, as the builder
      does) and `shipped_rule` aggregates it per held-out sample. The runtime never imports the study. The
      Americas group is thus identified by the shared constant, not by a parameter; if the
      shipped partition has no group with that id the exception never fires (and the
      builder, which knows `refined13` contains it, asserts it is present). Tempering uses
      `calibration_tempered.T_mean`, as the study's admixture simulation already does. The
      aggregation is a **pure function** `shipped_rule(group_posteriors, margins_per_marker,
      true_groups, admix_threshold, group_threshold)` in `finer_ancestry_study.py` (inputs:
      the tempered group posteriors per held-out sample, already-divided per-marker top-six
      margins, the true group per sample, the two thresholds; output: the per-group and
      `overall` dicts above), called by the study's main flow (and by the clustered-dropout cells with their recomputed margins); test 18 exercises it and a
      parity case (test 18(c)) feeds the same hand-built samples to `classify` through both
      paths and asserts identical outcomes.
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
   6. **Clustered-dropout experiment (D16).** New top-level `results.json` block
      `clustered_dropout`, run on the shipped partition's held-out folds with the same
      shipped rule. **How a dropout cell is classified (matches the runtime, which divides by markers actually
      scored, 6.1).** For each repetition the removed markers are dropped from every held-out
      sample's data and the cell **recomputes**, on the remaining markers only, the 26-population
      likelihoods, the tempered posteriors (tempering unchanged: `calibration_tempered.T_mean`),
      the group posteriors and the top-six mixture margin (`topn = MIX_TOPN`), and divides that
      margin by **the number of markers remaining** (`n_markers_scored` at runtime), not by
      the no-dropout mean `nmk` that stage 3 edit 3 uses for the full panel. The recomputed
      `(group_posteriors, margin_per_marker)` are then fed to `shipped_rule` with the unchanged
      `admix_threshold_per_marker` and `GROUP_THRESHOLD`. Dividing by `nmk` instead would
      understate the per-marker margin by the dropped share (30% at f = 0.30) and change the flag
      rate, `top1_placed` and therefore `rule_floor`; test 18(d) pins the divisor.
      For each dropout fraction `f` in `DROPOUT_FRACTIONS = (0.05, 0.10, 0.15,
      0.20, 0.25, 0.30)` (D26: the measured grid of usable fractions is 1.00, 0.95, 0.90, 0.85, 0.80,
      0.75, 0.70, where 1.00 is the no-dropout baseline) of the selected markers (study-local constant), two schemes with `SEED`-derived
      draws, 20 repetitions per cell: `contiguous_blocks` (the fold's selected markers sorted by
      `(chrom, pos)` and a random contiguous run of `round(f * n_fold)` markers is removed, so
      the loss is regional) and `whole_chromosomes` (random whole chromosomes are removed
      until at least `f` of the fold's markers are gone). **Interaction with folds (fixed, not
      left to the implementer).** The selected marker set differs per fold (`store[f][MAIN_N]`),
      so within each repetition the draw is made **independently per fold, on that fold's own
      selected markers**: each fold gets its own start index (`contiguous_blocks`, with
      `n_fold` that fold's marker count) or its own chromosome draw (`whole_chromosomes`,
      chromosomes drawn without replacement from those present in that fold's selected set,
      until at least `f` of that fold's markers are gone), and the removal is applied only to
      that fold's held-out samples. The draws come from one `SEED`-derived generator seeded by
      `(scheme, f, repetition, fold)`, so a run is reproducible and the folds do not share a
      region. One repetition therefore scores every held-out sample exactly once (each under
      its own fold's removal) and yields a pooled `top1_placed` and `n_placed / n` over all
      held-out samples of all five folds, with `n` the same held-out total as the no-dropout
      baseline. The repetition's realised fraction is total markers removed over total selected
      markers summed across the five folds. The cell then aggregates the 20 repetitions as
      stated below (mean of the pooled per-repetition values). A single region or chromosome
      set shared by all five folds is **not** used: it would be undefined where the folds'
      marker sets differ, and it would make the 20 repetitions correlate across folds. Test
      18(d) additionally asserts that two folds with different selected sets are given
      different removed subsets drawn from their own markers. Per scheme and fraction it records the
      realised fraction removed, `top1_placed` overall, `n_placed / n` and the change in
      `top1_placed` against the no-dropout figure of `shipped_rule.overall`, and a third scheme `random` (markers removed uniformly at random) computed
      under the shipped rule at the same `DROPOUT_FRACTIONS` and 20 repetitions, with the same
      recorded fields, for comparison. It is separate from the existing `missingness` block, which
      is **kept unchanged** (it is the random-dropout curve the caveat refers to and does not
      compute `top1_placed` under the shipped rule). Only `contiguous_blocks` and
      `whole_chromosomes` feed the floor rule; `random` does not. The per-cell `top1_placed` is
      the mean over the 20 repetitions (null repetitions with `n_placed == 0` are excluded from
      the mean), and the realised fraction is the mean realised fraction over the repetitions.
      **What consumes it:** `write` copies `clustered_dropout` into `meta.clustered_dropout`
      (required key; it is not copied into `FinerProvenance`, section 4 and 6.3); the builder still writes the constant
      `MIN_USABLE_FRACTION = 0.80` in this build, and caveat 6 (7.3) states that the floor
      is provisional. D16 says the floor is then set from the measurement: that
      setting is a one-line constant change in a follow-up commit after the genome-wide
      build, and the rule for it is fixed by D21 (section 12): the lowest usable fraction at
      which clustered-dropout `top1_placed` stays within one percentage point of the
      no-dropout figure, taken from the worse of the two schemes. The **builder** computes
      `meta.clustered_dropout.rule_floor` (informational; the study only emits the curve) with a
      pure function `rule_floor(clustered_dropout, baseline_top1_placed)` in the builder, defined
      as follows. (a) The compared statistic is the per-cell mean `top1_placed` over the 20
      repetitions; a cell qualifies when `baseline - mean <= FLOOR_TOLERANCE + EPS` (`FLOOR_TOLERANCE = 0.01`, a module-level
      constant of the builder: one percentage point, compared on unrounded values; the `EPS = 1e-9`
      guard makes a drop of exactly 0.01 qualify despite binary floating point, e.g. 0.97 - 0.96). (b) The candidates are `1 - f` for
      each nominal `f` in `DROPOUT_FRACTIONS` (0.95, 0.90, 0.85, 0.80, 0.75, 0.70; no interpolation between them, D26), for both schemes
      including `whole_chromosomes` (nominal, not realised, fraction, so the candidate set is
      the same for both; the realised fraction is recorded but not used); a candidate qualifies
      only if it qualifies in **both** schemes (the worse scheme decides). (c) If no candidate
      qualifies, `rule_floor` is `null`, `MIN_USABLE_FRACTION` stays at its provisional 0.80, the data doc says the experiment did
      not support a value (D26), and caveat 6 says so (7.3, text (i)); if all
      qualify, `rule_floor` is 0.70 (the lowest measured; the data doc states "at or below
      0.70"). (d) `rule_floor` is the lowest measured candidate that qualifies, whatever the
      curve does at other points (D26 says lowest measured point, not a scan from above).
      Both dropout schemes are reported under the shipped calling rule, and the existing
      random-dropout `missingness` block is kept as it is (D26). A hermetic test on a hand-built curve covers (a)-(d) (test 13, builder).
      The builder still records the curve itself; it does not change `MIN_USABLE_FRACTION` itself, which stays a reviewed
      one-line change.

   7. **Single partition (D23, D27).** The promoted study is run by `measure`, so it is in the
      shipped path and carries no second candidate. (a) `CANDIDATES` is reduced to the one entry
      `refined13` (the thirteen groups of section 4); `snp2pop10`, `refined12`, `refined14_ea`,
      `refined14`, `superpop5` and `derived` are deleted, and `res["candidate_partitions"]` therefore
      holds `refined13` only (test 15 keeps reading `candidate_partitions.refined13`).
      (b) `SHIP_PARTITION` is the module constant `"refined13"`; the `SHIP_PARTITION` environment
      variable, its `derived` default and the `CANDIDATES[SHIP]` lookup by name are removed, and
      `res["ship_partition"]` is written as that constant. (c) The data-derived partition block
      (`derive()`, `merge_log`, `cuts`, `chosen_cut`, `GROUP_BAR`, and the `chosen_groups` it
      produced) is **removed**: the shipped partition is fixed, so nothing is derived, and
      `results.json` has no `merge_log`, `cuts`, `group_bar` or `chosen_cut` key; `chosen_groups`
      is assigned directly from `CANDIDATES["refined13"]`, and `confusion_groups` /
      `confusion_groups_posterior` are computed on it as before. (d) `partition_marker_curve` is
      **removed** (it exists to compare candidates and has one left); `results.json` has no such
      key. (e) The **leave-one-fold-out stability block** depends on everything (c) removes and is
      **removed with it**: the `derived_groups = [...]` assignment, the loop that calls
      `derive(sub=np.flatnonzero(fold != f))` and reads `c2[chosen_ng]`, the
      `res["group_stability_leave_one_fold_out"]` assignment and its two `log(...)` lines
      (including the `chosen group cut: {chosen_ng} groups` line, since `chosen_ng` is also
      produced by the removed derivation). `results.json` has no
      `group_stability_leave_one_fold_out` key. No remaining line of `measure` reads
      `derive`, `merge_log`, `cuts`, `chosen_cut`, `chosen_ng`, `GROUP_BAR` or `derived_groups`
      (test 13 checks the static absence by `ast`; `measure` itself needs the extracted
      data and is not run hermetically, so the implementer also runs it once to completion on a
      small `--chroms` subset before the genome-wide build, to catch any leftover `NameError`). Nothing else in the study changes. No
      `refined14` or `refined14_ea` string remains in `finer_ancestry_study.py` (test 13).

   8. **D32 amendment, made in the implementing commit (D33): the top-six `admix_sim` flag
      rate.** In the admixture-simulation loop the study already computes the all-pairs margin
      (`margins(G, f)`), whose flag rate it records as `flagged_by_rule`. The promoted study
      also computes `margins(G, f, topn=MIX_TOPN)` on the same simulated genomes, keeps the
      per-row top-six margin divided by that fold's marker count, and records per cell
      `flagged_by_shipped_rule`: the share of the cell's rows whose top-six per-marker margin
      exceeds `admix_threshold_per_marker` (the study's single threshold, calibrated on
      `marg_pure / nmk` and applied unchanged; there is no second threshold). `flagged_by_rule`
      is left as it is; the builder reads only the new field, so the qualifier the user is shown
      describes the rule that ships (D5) and not the full 325-pair search. `MIX_TOPN` is
      imported from `mcp_server.finer_ancestry` and used at the existing `marg_top6` call too,
      so there is one definition of 6.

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
cross-validation (research 7.3) plus the clustered-dropout experiment (an estimated 1 h or
less, not yet measured), so about 3-6 h [estimated]. There is no second partition run (D23), so
no extra 1-2 h. The builder logs measured peak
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
  `AF_PREFILTER = 0.02`,
  `FLOOR_TOLERANCE = 0.01` (stage 3 edit 6; the name does not match rule (iii)'s regex),
  `R2_MAX = 0.1`, `SMOOTH = 1.0`, `EPS = 1e-9`; (ii) integer literals are **not** restricted
  by (i): an integer literal anywhere is allowed unless rule (iii) applies to it, and the
  integer constants (`MIX_TOPN = 6`, `LD_WIN = 100`, `LD_STEP = 50`, `SPACING_BP = 1000`,
  `SEED = 20130502`, `DEFAULT_MARKERS = 20000`, `MAX_AUTOSOME = 22`, `MAX_BIND_VARS = 900`,
  `UPGRADE_BAR_PERCENT = 93` and `UPGRADE_BAR_PLACES = 1` (the build-time notice of the bullet
  below; whole integers deliberately, so no accuracy float joins the allow-list),
  `FINER_SECTION_MAX_CHARS`, `FETCH_RETRIES = 1`, the `*_MIN_BYTES` download sanity sizes of
  section 5 "Downloads") are named for readability, not enforced. The display constants
  `DISPLAY_PLACES = 3`, `MIXTURE_PLACES = 5`, `FIGURE_SCALE = 10`, `FRACTION_PLACES = 4`, `TOP_N_POPULATIONS = 3`
  and `PERCENT = 100` are module-level UPPER_CASE constants used wherever a rounding
  precision, slice length or percent factor is needed (`round(x, DISPLAY_PLACES)`,
  `f"{PERCENT * x:.1f}%"`); format-spec strings such as `.1f` are strings, not literals;
  (iii) independently, no assignment, keyword
  argument or dict key whose name matches
  `(?i)temper|admix|margin|accuracy|top1|(^|_)ci($|_)|calib|placed|flagged` may have a
  numeric literal (other than 0 or 1) anywhere in its value, including as the second argument
  of `round()`; this is why those precisions are named constants (so
  `group_placed_fraction=round(n_placed / n, FRACTION_PLACES)` passes and `round(x, 4)` there
  fails). Numbers in the research
  comments and docstrings are not literals and are ignored. `finer_ancestry_study.py` is
  exempt (it is the measurement). The precision constant is `MIXTURE_PLACES`, not
  `MARGIN_PLACES`, because the name must not match rule (iii)'s regex (`margin`); every named
  constant of this spec was re-checked against that regex and test 10 re-checks them.
- **Partition (D23) and group accuracy (D24).** The partition is `refined13`, a builder
  constant `SHIP_PARTITION = "refined13"`; there is no partition candidate, no `select` step and
  no `partition_choice` (D23 closes D13 by measurement). The builder has **no per-group accuracy
  gate**: D24 makes the 93% per-group figure a publication requirement, not a kill switch. The
  weakest `refined13` group measures 92.6% (89.0-95.1) on the follow-up arm's re-extracted
  marker pool (about 0.2 points off the main run; D25: the genome-wide build supersedes this
  figure, it is not reconciled with it), inside measurement noise of 93.0%, so an unrounded
  gate would refuse the partition the evidence supports. `build` and `write` therefore never
  refuse on a group's accuracy, `validate_results()` has no such check, and `GROUP_FLOOR` does
  not exist. What the builder does with accuracy is record it: every group's `top1_placed`,
  `ci_placed`, `n_placed` and `n` go into `group_accuracy`, and the reader publishes all of
  them (7.3 caveat 8; `FINER_ANCESTRY_DATA.md`). **D37 amendment: there is no gate on accuracy
  anywhere, at build time or at read time.** `HARD_GROUP_FLOOR` does not exist and is not on the
  allow-list of the rule above: a group's measured figure, however low, is written and
  published, and 7.1(c) tells the person placed in that group their own group's number. What
  the builder does say is a **notice, not a gate**: `validate_results()` returns one warning
  line per group whose `top1_placed`, rounded to one decimal place (D22's rounding), is below
  `UPGRADE_BAR_PERCENT = 93` — the surviving bar of D22/D24, the one every group of a candidate
  partition with **more** groups must clear to be adopted — and the CLI prints it. The line
  states the figure, the bar, and in so many words that the panel is written, the section ships
  and the figure is what the people placed in that group are told, so it cannot be read as a
  withholding; the only action it invites is a choice of partition. Nothing is refused over it
  and the exit code stays zero. `UPGRADE_BAR_PERCENT` and its `UPGRADE_BAR_PLACES` are
  builder-only constants, whole integers (so rule (i) above does not apply and no accuracy
  float is blessed), and **no reader path can consult them**: the reader imports nothing from
  the builder (test 14b) and its own threshold list has no accuracy bar at all. The
  figure written and published is `shipped_rule.top1_placed` (`group_accuracy.top1_placed`),
  consistent with D22 and with the figure quoted to users, never `top1_all`.
  (In the five-chromosome `results.json`, BEB+GIH+PJL has `confusion_groups_posterior.per_group.top1`
  0.92982, a different quantity: the unfiltered figure is not the one published or quoted.)
  Because the partition is frozen (D23/D27) there is no candidate for the bar to be applied
  **to**; it survives as the written rule for any future candidate, and as the build-time
  notice above. The partition and the numbers are read from
  `results.json`; nothing about them is hard-coded in prose.
- **No group without a quotable accuracy.** The writer refuses (non-zero exit, naming the
  group) a db in which any group has `n_placed == 0` (`top1_placed` is null there, and the
  all-groups publication (7.3 caveat 8) and 7.1(c) have no figure to quote). This is not an
  accuracy gate: it covers the small hermetic panel and a null `top1_placed`.
- **Refuse a mismatched `results.json`.** The writer exits non-zero unless
  `results.meta.chroms` equals the chromosomes in the db, `ship_partition` equals
  `refined13` and the group list in `confusion_groups_posterior.groups` equals the configured
  groups, `meta.main_n` equals the marker count being written, `shipped_rule` and `clustered_dropout` are present,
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
  written and quoted as measured, including a non-zero `flagged_n`, which 7.1(b) renders as
  "at most {flagged_n} times" because it is an upper bound on the shipped rule's count.
- **Genome-wide gate (D7).** Without `--allow-partial`, the CLI refuses to write unless all
  22 autosomes are present. With `--allow-partial` it writes, and the reader emits the
  five-chromosome caveat (section 7.3, caveat 1). The library function `write_panel_db()`
  used by tests has no gate.
- **Deterministic.** Fixed seed (the study's 20130502), sorted marker order, no wall-clock
  except `build_date`. Two builds of the same inputs give identical `markers`, `groups` and
  `meta` (except `build_date`).
- **Atomic replace.** Write `data/finer_ancestry.db.tmp`, fsync, `os.replace`; on any
  failure the old file is untouched and the temp file removed.
- **Long-range LD (D10). Outcome, recorded in the implementing commit (D33): the file was
  NOT produced.** Table 1 of Price et al. 2008 could not be obtained from the paper itself on
  2026-12-10: the PMC article page serves a CAPTCHA to an automated client, the publisher's
  full-text page answers 403, and Europe PMC reports the article as not open access and serves
  no full text (`isOpenAccess: N` for PMC2443852). Nothing was taken from a secondary copy,
  because the region list is only usable with the source assembly stated in the paper, so
  neither the table nor its assembly could be established and the no-padding rule below
  applies. `ld_regions_price2008_grch37.txt` therefore does not exist in this repository,
  `extract` without `--ld-regions` stops before any work (as specified), the genome-wide build
  is run with `--ld-regions none`, and the panel records `ld_regions_excluded=none`,
  `ld_effect=unmeasured` with `LD_REGIONS_REASON_NONE`; caveat 5 and
  `FINER_ANCESTRY_DATA.md` say so. The rest of this paragraph is the unchanged contract for
  the day the table is obtained. The committed file is `ld_regions_price2008_grch37.txt` at the
  repo root beside the builder (builder constant `DEFAULT_LD_REGIONS`). **Default (decided):
  `extract` and `all` use it when `--ld-regions` is not given and the file exists**; the
  no-exclusion build is therefore always an explicit choice, `--ld-regions none`, never an
  accident of an omitted flag. If `--ld-regions` is omitted and the file does not exist,
  `extract` (and so `all`) exits non-zero before any work, saying to supply the file or pass
  `--ld-regions none`. `--ld-regions none` runs without exclusion and records `none`
  (below). `--ld-regions FILE` is the transcription of Table 1 of Price et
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
  (`drop_ld_regions(markers, regions)`, a pure function). **`write` takes no
  `--ld-regions` flag and derives the setting from `extract`:** every `done.<c>.json` records
  the sha256 of the regions file used (or `none`). `write` reads them for all chromosomes it
  writes: if all record the same sha256 (not `none`) it stores `ld_regions_excluded=price2008`,
  `ld_effect=not_applicable`, `ld_regions_reason=""`; if all record `none` it stores
  `ld_regions_excluded=none`, `ld_effect=unmeasured` and `ld_regions_reason` =
  the builder constant `LD_REGIONS_REASON_NONE` ("no long-range-LD region list from the
  primary table (Price et al. 2008) was supplied to the build"), never an argument and never
  empty; if the chromosomes disagree (some `none`, some a hash, or two different hashes) `write`
  exits non-zero naming the chromosomes, so a panel can never be labelled differently from how
  it was built. Fallback (`--ld-regions none`, which is what the
  owner passes when the primary table could not be obtained): the build runs without exclusion, stores
  `ld_regions_excluded=none` with `ld_regions_reason`, and `FINER_ANCESTRY_DATA.md` and
  caveat 5 say so. **If the implementer cannot obtain the primary table, or cannot establish its
  source assembly, in this batch** (D10 requires the spec to say so): the file is not committed;
  the implementer edits this paragraph to state that the file was not produced and why, records
  the same in the commit message (Rule 11) and in `FINER_ANCESTRY_DATA.md` prose outside the
  generated region, and the genome-wide build is run with `--ld-regions none` (the owner's
  explicit choice at build time), giving `ld_regions_excluded=none`, `ld_effect=unmeasured`. D10 also asks that the fallback ship "with the measured effect of not
  excluding them". That measurement needs a second full study run with the regions
  excluded (about 1-2 h of cross-validation plus re-extraction) and is **not** part of this
  spec's build; this is a recorded deviation from D10, settled by D17. The
  effect is stored and shown as `unmeasured`, never guessed.
- **Provenance** shown to users: release, assembly, marker count, reference sample count,
  chromosomes, build date, overall accuracy (both "if every genome were given an answer" and
  "among genomes given an answer"; study-wide figures that appear only in `provenance`, never
  in a sentence or in the `accuracy` block, D24), `partition` (always `refined13`),
  `ld_regions_excluded`, `ld_effect`, `ld_regions_reason`, source URLs. The clustered-dropout
  measurement (D16) is kept in `meta` and `FINER_ANCESTRY_DATA.md`, not in `FinerProvenance`.

## 6. Query side: `mcp_server/finer_ancestry.py`

Pure Python and sqlite3; no numpy. The panel is read once per `catalog_sig(path)` and
cached in process (rebuilt file invalidates, as `catalog_sig` is documented to do). `clear_panel_cache()` empties that cache (used by test 12's cold call).
`config.catalog_sig(path)` does a bare `os.stat` and raises `FileNotFoundError` on an absent
file (see the comment above `_has_precomputed_prs` in `mcp_server/tools.py`: "catalog_sig does
a bare os.stat and would raise on an absent file"). `compute` therefore checks
`os.path.exists(path)` (and returns `available: false` with `REASON_NOT_INSTALLED`) **before**
it calls `catalog_sig`; otherwise a missing db would fall into S4's `_isolated` handler and
read "this section could not be computed" instead of "not installed". Test 1 covers the
absent-file case through `compute` and through the S4 hook.
`compute(gn, *, looks_wgs, has_track) -> dict` is the single entry point (section 3).

### 6.1 Scoring

`score(dos, panel)` is moved from `prototype_panel.py` into this module with the same output
keys, **except that it returns unrounded values**: it returns the group alongside the flag (`group`, `group_confidence`,
`group_posteriors`, `nearest_populations`, `between_or_outside_reference_groups`,
`mixture_margin_per_marker`, `closest_two_population_mixture`; `nearest_populations` entries
are `{population, score}`). The prototype's `group_label`, `confident` and `markers` keys are
**dropped** from `score`: the label is read from `groups.label` by the output layer, `confident`
is the `classify` outcome (`group_posteriors` against `group_threshold`), and the marker counts
come from `read_genome`. Withholding the group is not
`score`'s job: the outcome layer `decide(scored, meta)` applies the 6.2 order on top of it.
One extension: an entry of `dos` may be `None` (a missed marker); it contributes nothing to
the likelihoods or the margin, and the margin is divided by the number of markers scored.
Per-population binomial log-likelihood over ALT copies (frequencies clamped to
`[EPS, 1-EPS]`), tempered softmax with `temper` from `meta` (D4: always applied, no switch,
the raw posterior is never returned or logged), group posterior as the sum of population
posteriors in the group, best equal two-population mixture among the `mix_topn` best single
populations, `margin = (best_mix - best_single) / n_markers_scored`. Thresholds are compared
on unrounded values, and `score` and `decide` work on unrounded values throughout:
`group_confidence`, `group_posteriors`, population scores and `mixture_margin_per_marker` are
returned unrounded (the prototype rounds them to 3, 3, 3 and 5 places inside `score`; that
rounding is dropped from the moved function). Rounding (`DISPLAY_PLACES = 3`,
`MIXTURE_PLACES = 5`) is applied only when the output model is filled. `nearest_populations`
is sorted on the unrounded posterior, ties by `populations.ord`. The study classifies
unrounded values, so a group posterior of 0.5996 is not placed at runtime or in the study.
Test 14 compares `score` to the prototype's recorded (rounded) outputs after applying the
same rounding to `score`'s output, with the tie rule stated in test 14 (the prototype sorts
`nearest_populations` on the rounded score, `score` on the unrounded one).

Marker reading: `read_genome` exists only in `specs/finer-ancestry/prototype_panel.py` (line
332), not in `mcp_server/`; it is **moved from the prototype into `finer_ancestry.py`
alongside `score`** (together with its helper `gt_alt_copies`), and extended by the rules
below. For each panel marker look up `variants` by
`chrom IN (bare, 'chr'+bare) AND pos = ?` through `idx_variants_pos`, in chunks that keep
bound variables at or below 900. Per marker:

- no row: with no `callable_regions` track (`has_track` false), 0 ALT copies (genoscope
  stores only non-reference rows). **With a track (`has_track` true), 0 ALT copies only if
  the position lies inside a `status='callable'` interval; otherwise the marker is
  missed** (the genome was not reliably read there: research 11.5; the same
  "homozygous reference versus not covered" distinction `tools._callable_status` and
  `tools._build_callable_lookup` already make for pharmacogenomics, traits and PRS). The
  track is read with `tools._build_callable_lookup(gn)`, which returns a
  `callable_at(norm_chrom, pos)` closure keyed by `tools._norm_chrom` (one ordered scan of the
  callable intervals, then an O(log n) bisect per marker). The panel's bare chrom numbers are
  passed through `tools._norm_chrom` before each call. **One approach, decided: this
  lookup, with no per-marker-query fallback.** During implementation the scan cost is
  measured once on a real callable track (a real genome's `callable_regions` table) and
  the number recorded in `FINER_ANCESTRY_DATA.md`, in the hand-written prose **outside** the
  generated region (section 10), because the generator never sees it; test 12 uses it only as a
  regression guard (below). **If no real genome with a `callable_regions` track is available in
  the implementing batch, the implementer records the scan time as "not measured" there and in
  the commit message (Rule 11) and does not substitute a synthetic-track number**; the
  200,000-interval synthetic timing of test 12 is a regression guard, not that measurement. If the measured scan alone exceeds 1 s on a real track, that is reported
  to the owner as a finding (Rule 11) and the 2 s budget is revisited; the implementation
  does not switch to a second code path. `finer_ancestry.py` importing `mcp_server.tools`
  (which imports `.app`/FastMCP) is intended: `lineage.py` already imports from `.tools`
  and imports `finer_ancestry`, and `tools.py` imports neither, so there is no cycle; the
  implementer confirms with `python -c "import mcp_server.lineage, mcp_server.finer_ancestry"`
  and a test that imports `finer_ancestry` first in a fresh interpreter. The track is
  therefore **not** ignored;
- a row with the panel's `(ref, alt)` and a complete genotype: its ALT copy count;
- a no-call genotype, or rows at the position none of which is the panel's pair: the
  marker is **missed** (excluded from the likelihood and from `n_markers_scored`), never
  read as 0 (research 6.6).

### 6.2 Outcome rules (evaluated in this order)

1. **Unavailable** (`available: false`, `reason` set, no other claim, research 8.2 last
   bullet). Causes, each with its own reason text: the db is missing or unreadable;
   a `meta` key is missing; `schema_version` unknown; **no `reference_gap_test` row, or a row
   whose `population` or `nearest_called` has no `populations.description`** (7.1(b) cannot be
   rendered; reason `REASON_NO_GAP_TEST` = "the finer-ancestry reference panel is incomplete: its
   reference-gap test is missing or names a population with no description."); any group has a null `top1_placed` or
   `n_placed == 0` in `group_accuracy` (corrupt db — such a group has no figure to quote).
   **A low measured accuracy is not a cause (D37 amendment):** the former hard floor, its
   constant `HARD_GROUP_FLOOR` and its reason `HARD_FLOOR_REASON` are removed, the lowest
   `group_accuracy.top1_placed` is published (7.1(c), 7.3 caveat 8) instead of refused, and no
   unavailable reason carries an accuracy figure any more. Further
   causes: the genome's `variants` table is
   missing or unreadable (`sqlite3.Error` on the first lookup; note `compute` always
   receives an open genome connection, so "genome not available" cannot arise here: that
   case is S4's tool-level `ErrorOut` before any section runs); the genome is not
   whole-genome-like (`looks_wgs` false, because "no row means reference" is only true for
   whole-genome data); or `markers_used / n_markers < min_usable_fraction` (0.80, provisional, D16). A failure here changes nothing else in `lineage()` (brief 1). Field values
   for every cause: see 6.3.
2. **Between or outside** (`status = "between_or_outside_reference"`): `margin >
   admix_margin_threshold`. The group, its confidence and the top-three population list are
   withheld (research 8.1.5: the single-population answer for an admixed genome is actively
   misleading, e.g. a CEU x YRI F1 is called ASW 99 of 99); `closest_mixture` names the two
   populations, and the flag field is true. **Exception (D19):** when the group that would
   be withheld is the Americas group `AMERICAS_GROUP` (`CLM+MXL+PEL+PUR`) with tempered group posterior at least
   `group_threshold`, the group, its confidence, the top-three list and the `accuracy`
   block are returned as for a placed answer, together with the Americas mandatory sentence
   (7.2), the flag (true) and `closest_mixture`; `status` stays
   `between_or_outside_reference` and `status_reason` carries the **flagged-Americas
   sentence** of 7.2 (not the withheld-group sentence, because a group is reported). For
   every other group, and for the Americas group below `group_threshold`, nothing is
   reported but the mixture (the withheld-group sentence). The outcome is chosen by the pure,
   numpy-free `classify(group_posteriors, margin_per_marker, admix_threshold, group_threshold)`
   in `finer_ancestry.py` (section 5 stage 3, edit 3), which `decide` calls and the study
   imports, so the quoted figures and the shipped behaviour cannot drift.
3. **Not placed** (`status = "not_placed"`): highest group posterior below `group_threshold`
   (0.60, D4). `status_reason`: "Not reported: the evidence does not single out one
   reference group." No group, no population list. A genome that trips rule 2 never reaches
   this rule: a genome sitting between two groups is caught by the flag first.
4. **Placed** (`status = "placed"`): group, tempered group posterior (3 places), the top
   three populations by tempered posterior with 3-place scores, each with its verbatim
   1000 Genomes description as `label`, and `accuracy` (6.3).

Decision recorded here, not left open (D19): when the flag fires the group is withheld,
except for the Americas group (rule 2), even though the flag false-alarms on 5.0% of unadmixed reference samples by construction and
13.1% of all 2,504 (`admix_false_alarm`, five-chromosome study). Reporting a group beside
the flag everywhere was rejected because the study shows the confident single answer is the
harm for admixed genomes (a European x West-African F1 called ASW 99 of 99); withholding
everywhere was rejected because it would leave 65.6% of ASW-like and 39.8% of Americas-group
genomes with no answer, so the Americas group, whose own definition is admixture, is
answered with its mandatory sentence and the flag shown. The nearest mixture is shown in
both cases. The cost is visible in the quoted figures: in the five-chromosome study
39.8% of the Americas group, 65.6% of ASW and 25.2% of GIH were flagged, so the placed
fraction for those groups is far below 100% and 7.1(c) states it.

### 6.3 Output model

The section is `FinerAncestrySection` (section 3). `FinerAccuracy` and `FinerProvenance`:

```
FinerAccuracy:   group_top1_placed, group_ci (lo, hi), n_group,
                 group_placed_fraction, group_flagged_fraction, group_not_placed_fraction,
                 n_reference_samples
                 # fractions as floats in [0,1], 4 places; from group_accuracy / meta.
                 # Only the placed group's figures (D24): no overall_* field and no
                 # n_groups, so the overall figure never sits beside the group's.
FinerProvenance: release, assembly, build_date, n_markers, n_reference_samples, chroms,
                 ld_regions_excluded, ld_effect, ld_regions_reason,
                 overall_accuracy_all, overall_ci_all (lo, hi), overall_top1_placed,
                 partition, source_urls
                 # The overall figures live ONLY here (the brief requires provenance to show
                 # the accuracy the panel was measured at), labelled study-wide, and are never
                 # rendered in a sentence. No partition_choice (D23), no per-group tables, no
                 # clustered-dropout values (those stay in meta and FINER_ANCESTRY_DATA.md).
```

No field for a country, ethnicity, nationality, region percentage, or origin date/place.
No raw (untempered) posterior and no per-population accuracy anywhere.

**Field values by outcome** (a test asserts the table):

"Flagged-Americas" is the D19 exception column: flagged, group `AMERICAS_GROUP`, tempered
group posterior at least `group_threshold`. "Between_or_outside" is every other flagged
genome (including the Americas group below the threshold).

| field | placed | flagged-Americas (D19) | between_or_outside | not_placed | unavailable (any cause) |
|---|---|---|---|---|---|
| `available` / `reason` | true / None | true / None | true / None | true / None | false / set (the cause's text; no cause names an accuracy figure, D37) |
| `status` | placed | between_or_outside_reference | between_or_outside_reference | not_placed | None |
| `status_reason` | None | the 7.2 flagged-Americas sentence | the 7.2 withheld-group sentence | the 6.2 rule-3 sentence | None |
| `group`, `group_label`, `confidence` | set | set | None | None | None |
| `nearest_populations` | 3 entries | 3 entries | [] | [] | [] |
| `between_or_outside_reference_groups` | false | true | true | false | None |
| `closest_mixture` | None | two codes | two codes | None | None |
| `markers_in_panel`, `markers_used`, `markers_missed` | ints | ints | ints | ints | None, except the usable-floor cause: ints |
| `accuracy`, `accuracy_note` | set | set (same figures as placed for the Americas group) | None | None | None |
| `method`, `resolution` | set | set | set | set | None |
| `statements` | 7.2a list for placed (1, 2, 3, 4, Q, and 5/6 where they apply) | 7.2a list for flagged-Americas (elements 1-7, no Q; the cannot-separate sentence applies, as `CLM+MXL+PEL+PUR` has four members) | 7.2a list for between or outside (elements 1, 2, 3, 7; no Q) | 7.2a list for not placed (elements 1, 2, 3, Q) | `[]` |
| `caveats` | 7.3 | 7.3 | 7.3 | 7.3 | `[]` |
| `provenance` | set | set | set | set | None |

Unavailable means "no other claim" (rule 1), so `statements`, `caveats` and `provenance` are
empty/None, including when the db opened but the genome failed a check. No unavailable cause
carries a measured accuracy figure (D37 amendment: the hard-floor cause is gone); the one
cause whose `reason` carries numbers at all is the usable-marker floor, which states the two
marker counts and the floor fraction, and whose `markers_*` fields are set as the column says.
The all-groups accuracy lines (7.3 caveat 8) are in `caveats` of every `available: true`
column and absent from the unavailable column.

**What `between_or_outside_reference_groups: false` means (D12, decided).** D12 requires that
no wording promise admixture is reliably flagged (backcross detection by the between/outside
rule is 54-97%). The chosen form is silence, not an extra caveat: no template, caveat or
field description anywhere asserts the absence of admixture, and the field is documented (its
`Field(description=...)` and `FINER_ANCESTRY_DATA.md`) as "false means the between/outside rule
did not fire; it does not mean the genome is unadmixed, and the rule misses some recent
admixture". The forbidden phrases of 7.4 step 2 and test 11 enforce the silence.

## 7. Wording (D2, D6, D11)

All sentences are template constants in `finer_ancestry.py` with placeholders; every number
in them is filled from the db (`group_accuracy`, `meta`, `reference_gap_test`), never typed
in. Group labels are the "from-phrases" of section 4, never a bare demonym or nationality
outside the project's own descriptions in parentheses (research 8.2, 8.3).

**Accuracy rendering (defined once).** A fraction `x` in a sentence is rendered
`f"{PERCENT * x:.1f}%"`; a confidence interval as `f"{PERCENT*lo:.1f}%-{PERCENT*hi:.1f}%"`; counts as
plain integers; there is no exception any more (D37 amendment: the truncated hard-floor reason
figure is gone, and `FIGURE_SCALE` survives only in the section 9 worst-case widths).
Structured fields (`accuracy`, `provenance`, `confidence`, `score`) hold
unrendered floats and contain no `%`. The `%` character is allowed only inside two kinds of
rendered string: the 7.1(c) figure sentence and the 13 caveat-8 group lines (7.3) (section 7.4).

### 7.1 Mandatory in `statements` on every response with `available: true`

- **(a) Similarity, not identity.** Prefix `A_PREFIX` = "This is genetic similarity to a
  reference set, not a statement of identity: ", an outcome clause, and suffix `A_SUFFIX` =
  " It is not a statement about nationality, ethnicity, or where anyone's family is from."
  Outcome clauses:
  - placed: "this genome is closest to the 1000 Genomes reference samples from {label}."
  - between or outside (group withheld): "this genome does not sit closest to any single
    group of the 1000 Genomes reference samples."
  - flagged-Americas (D19, group reported beside the flag): "this genome is closest to the
    1000 Genomes reference samples from {label}, and also fits a mixture of two reference
    groups." (`{label}` is the Americas group's label.)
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
  "was flagged as between or outside the reference groups at most {flagged_n} times"
  (`flagged_n` comes from the study's all-pairs margin search, not the shipped top-six rule,
  so a non-zero count is an upper bound on what the shipped rule flags and the sentence says
  "at most"; the study is not edited to measure the top-six count, Rule 2) If the table
  has no row the reader returns `available: false` (the sentence is a condition of shipping,
  D2). The writer's guard (section 5) keeps the sentence true for any rebuild.
- **(c) Where the accuracy applies.** General part, always: "The accuracy figures apply to
  people the reference set represents; they say nothing about people it does not."
  **Figure part (placed and flagged-Americas, also in `accuracy_note`):** "In a held-out test on all
  {n_reference_samples} reference samples, applying the same rules as this result, {group
  placed fraction} of the {n_group} samples from this group were given a group answer and
  {group_top1_placed} of those answers were correct (95% CI {lo}-{hi}); {group flagged
  fraction} were set aside as between or outside the reference groups and {group not-placed
  fraction} were not placed." The figures are `shipped_rule` values, not the unfiltered ones, so
  the sentence describes what was measured, including the placed fraction. It quotes only the
  measured figures of the group the genome was placed in (D24), never an overall figure, so a
  person in the weakest group is not told another group's number; the overall figures exist
  only in `provenance` and are never rendered in a sentence or beside the group figure in
  `accuracy`/`accuracy_note`. The fractions are computed in the reader from the
  stored counts (`n_placed / n` and so on). `group_top1_placed` is never null in a shipped db:
  the writer refuses `n_placed == 0` (section 5, "No group without a quotable accuracy"), and the
  reader treats a null `top1_placed` or zero `n_placed` for any group as a corrupt db and
  returns `available: false` with a reason, rather than rendering a figure.

### 7.2 Additional mandatory sentences

- **Cannot separate** (placed and flagged-Americas responses, groups with more than one member): generated from
  the group's `members` and their descriptions: "In the reference data these cannot be
  told apart at any marker count: {members}." `{members}` is the verbatim
  `populations.description` of each member population (not the codes), in `populations.ord`
  order, joined by the separator `"; "` (semicolon and one space, because the descriptions
  themselves contain commas, e.g. "Han Chinese in Beijing, China"), with no "and" and no
  trailing full stop beyond the sentence's own. For `CLM+MXL+PEL+PUR` that is the four
  descriptions in `ord` order separated by `"; "`. Singleton groups omit the sentence.
- **Americas** (placed, or flagged under the 6.2 rule 2 exception, group `CLM+MXL+PEL+PUR`): "The 1000 Genomes reference samples from
  the Americas are themselves recently admixed, so a match to them means the genome
  resembles that mixture, not a single source population." This group is reported, never
  suppressed or split (D5).
- **Between or outside, group withheld** (flagged, every case except the Americas exception;
  also the `status_reason`): "This genome fits a mixture of two reference groups better
  than any single one (closest: {X} and {Y}). A single closest group is not reported."
  `{X}`, `{Y}` are the two populations' verbatim descriptions.
- **Flagged-Americas** (flagged, Americas exception; also the `status_reason`): "This genome
  is closest to the reference samples from {label}, but it also fits a mixture of two
  reference groups better than any single one (closest: {X} and {Y}); the group shown
  describes the closest reference samples, not a single source." It never says a group is
  not reported.

### 7.2a The `statements` list: elements and order (exact)

`statements` is a list of strings; each element is one of the units below, rendered as one
string, and the list order is fixed as follows (7.1 units first, then 7.2 units):

| # | element | text |
|---|---|---|
| 1 | (a) | `A_PREFIX` + the outcome clause + `A_SUFFIX`, one element |
| 2 | (b) | `B_REGIONS` + one space + the measured gap sentence, one element |
| 3 | (c) general | the general sentence of 7.1(c), its own element |
| 4 | (c) figure | the figure sentence of 7.1(c) (the same string as `accuracy_note`), its own element |
| Q | admixture qualifier | **D30/D32/D36 amendment, made in the implementing commit (D33):** `ADMIX_QUALIFIER`, its own element, present exactly when `between_or_outside_reference_groups` is false, placed immediately after element 4 (or after element 3 when there is no figure sentence). It states what the between/outside check does and does not catch, with both measured scopes: one grandparent from a different continent, and one grandparent from a different reference population on the same continent. Its five integers are rendered from the `meta` keys `admix_xcont_backcross_min/max` and `admix_within_backcross_median/min/max` as "out of every hundred" (no `%`, no hand-typed digit) |
| 5 | cannot separate | 7.2, its own element |
| 6 | Americas | 7.2, its own element |
| 7 | outcome sentence | the withheld-group sentence or the flagged-Americas sentence of 7.2 (the same string as `status_reason`), its own element |

Which elements each outcome has, in this order with the others omitted: **placed**: 1, 2, 3, 4,
Q, then 5 when the group has more than one member, then 6 when the group is the Americas group.
**Flagged-Americas**: 1, 2, 3, 4, 5, 6, 7 (7 is the flagged-Americas sentence; no Q, its flag is
true). **Between or outside**: 1, 2, 3, 7 (7 is the withheld-group sentence; no Q). **Not
placed**: 1, 2, 3, Q. The largest list is therefore the flagged-Americas one and the placed
Americas one, 7 elements each; the 6.3 table row for `statements` and section 9's worst case
follow from this table. Test 8c asserts the exact list and order per outcome.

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
   excluded from marker selection, and the effect of not excluding them was not measured."
6. Always. "A genome is scored only if at least {min_usable_fraction} of the panel's markers
   could be read. That floor is provisional: it rests on a random-dropout curve, and
   clustered dropout (missing markers concentrated in one region) was never measured when it was set, so a
   genome with a poorly covered region may be scored on less evidence than the accuracy
   figures assume." (This describes the query-time refusal threshold, not marker selection; see
   D16: the floor is provisional.) `{min_usable_fraction}` is **not** rendered with the accuracy rule
   (which would give "80.0%", and `%` is forbidden outside the figure sentence): it is
   rendered as a plain decimal fraction, `f"{x:.2f}"` ("0.80"), so the sentence reads "at
   least 0.80 of the panel's markers".
   **Caveat 6 has two texts, chosen by `meta.clustered_dropout` (D26).** (i) When
   `meta.clustered_dropout.rule_floor` is null on a db that carries a measured curve (the
   block has a non-empty `schemes` entry; the CLI writer requires one, so every built db does),
   caveat 6 is: "A genome is scored only if at least {min_usable_fraction} of the panel's markers
   could be read. That floor stays at its provisional setting: it was first set from a
   random-dropout curve, and the clustered-dropout experiment (missing markers concentrated in
   one region) was run but did not support a different value, so a genome with a poorly covered
   region may be scored on less evidence than the accuracy figures assume." (D26: "the caveat
   says the experiment did not support a value".) It must not say the experiment was never
   run. (ii) In every other state (`rule_floor` a number, whether or not the constant has yet
   been moved to it, or a hand-built db whose `clustered_dropout` has no measured `schemes`),
   caveat 6 is the text at the head of this item: "never measured when it was set" stays true
   because it describes when the floor was set. Rewording (ii) once the measurement has set the
   floor is part of the follow-up one-line commit (edit 6) together with its test; it is not
   specified here. Both texts render `{min_usable_fraction}` by the same `f"{x:.2f}"` rule and
   contain no other digit or `%`.
7. Conditional: only when the genome has no `callable_regions` track. "This genome has no
   coverage information, so a marker with no stored variant was read as matching the
   reference; a poorly covered region would be misread."
8. Always (every `available: true` outcome, including flagged, flagged-Americas and not placed;
   D24): the **all-groups accuracy publication**, one caveat per group, in `group_id` order,
   after caveats 1-7, from the template `GROUP_ACCURACY_LINE` = "Accuracy, {label}: {placed
   fraction} of {n} held-out samples were given a group answer and {top1_placed} of those were
   correct (95% CI {lo}-{hi})." `{label}` is `groups.label`; the figures are the
   `group_accuracy` `shipped_rule` columns (never `top1_all`), rendered by the accuracy rule of
   section 7, so these are the same figures the 7.1(c) sentence quotes for the placed group.
   This is the form of D24's publication "in the response caveats": it is a caveat so the
   structured-number rule of 7.4 (floats only under `score`/`confidence`/`accuracy`/
   `provenance`) is untouched, and the `%` and digits are allowed only inside these lines and
   the figure sentence (7.4). The overall figure is not among them. A group measured below any
   former floor is published here like any other (D37 amendment).

### 7.4 Forbidden content

Test 11 serialises each outcome (`model_dump_json()`) and applies, in this order:

1. **Strip exempt text** (exact-string removal, applied to each string value found by walking
   `model_dump()`, not to the JSON text, so JSON escaping cannot break a match). The exempt strings
   nest (`1000 Genomes` occurs inside `B_REGIONS`; every label inside
   the caveat-8 lines and the flagged-Americas sentences; a description
   can occur inside a label), so the removal order is fixed: (1) the rendered accuracy strings (the 7.1(c) figure sentence,
   the 13 caveat-8 group lines, and the unavailable `reason` when there is one), longest first; (2) **every
   `groups.label` and every `populations.description` from the db as one set, longest string
   first** (the descriptions are the project's own sampling descriptions, which legitimately
   contain "Finnish", "British", "Japanese", "Toscani" and so on). They must be one set, not
   two classes, because real labels are substrings of real descriptions (label "Finland" inside
   "Finnish in Finland"; label "Tokyo" inside "Japanese in Tokyo, Japan"): removing labels
   first would leave "Finnish in " / "Japanese in , Japan", the description would no longer
   match, and the forbidden-word step would fail on correct output. The 7.1(b) gap sentence
   quotes the JPT description in every available response, so this would hit every outcome on
   a real db. Longest-first removal strips "Japanese in Tokyo, Japan" whole before "Tokyo" is
   tried; (3) `A_SUFFIX`; (4) the literal `1000 Genomes` (it appears in every outcome clause, `B_REGIONS`, the Americas
   sentence and `method`; its digits are not a measured value). Nothing else is exempt: not the (b) region list,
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
   "per cent", and the D12 phrases that would promise admixture is reliably flagged or
   absent: "not admixed", "unadmixed", "no admixture", "no mixture", "not a mixture", "not
   mixed", "no sign of admixture", "reliably"; and the character `%` (outside the three rendered accuracy strings). `ethnicity` and `nationality` are not forbidden words
   (they appear in `A_SUFFIX` only as negations, and that suffix is stripped).
3. **Numbers**, checkable in two parts. (i) Structured: walk `model_dump()`; a float may
   appear only at keys `score`, `confidence` and inside `accuracy` / `provenance`; an int
   only at keys named `markers_*`, `n_*`, `*_n` or inside `provenance`; any other numeric
   value fails. Booleans are not numbers here: `isinstance(v, bool)` is tested first and a bool
   (e.g. `between_or_outside_reference_groups`) is skipped, since Python treats `bool` as `int`. `build_date` and URLs (which contain `20130502`) are strings in
   `provenance` and are not scanned for digits. (ii) Text: in `statements`, `caveats`, `reason`,
   `status_reason`, `accuracy_note`, `method` and `resolution` (after step 1's stripping),
   every digit run (what remains after step 1, so `1000 Genomes` is not scanned) must equal
   one of the digit runs of the formatted values the test itself substituted into the
   templates (counts, rendered accuracy strings, the rendered `min_usable_fraction`,
   `n_chroms`). **D30/D32 amendment, made in the implementing commit (D33):** that list also
   holds the five integers of the admixture qualifier, rendered from the `meta` keys
   `admix_xcont_backcross_min/max` and `admix_within_backcross_median/min/max`; the test
   derives the allowed digit runs from the panel db it built (every stored number in each of
   the four rendering forms the templates use), so a digit the panel never produced still
   fails.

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
  0.17 s of it scoring. A test with a 20,000-marker synthetic panel asserts under 2 s
  on a cold call with the panel cache reset (the end-to-end figure, including the panel load)
  and, separately, on the minimum of three warm calls (test 12), including a 200,000-interval
  `callable_regions` track read through `tools._build_callable_lookup` (6.1: one approach,
  no fallback).
- Size: `FINER_SECTION_MAX_CHARS = 9500`. **Measured in the implementing commit:** the
  `worst_case_fields()` section serialises to **8,824** characters (7 statements, 20 caveats),
  above the 8,000 the estimate below assumed, so the constant is set from the measurement with
  headroom, as this paragraph directs, and no mandatory wording was trimmed (D2, D24). The
  paragraph's estimate is kept as the reasoning it was. `FINER_SECTION_MAX_CHARS = 8000` was
  [provisional]. The hand-assembled worst case is about
  7,400 characters compact: longest label, three longest descriptions, all 7 caveats, plus the 13
  caveat-8 all-groups accuracy lines (about 2,600 characters: the 13 real labels of the section 4
  table, each line about 125 characters of template and figures at maximal width), all 7
  statements of the flagged-Americas list (7.2a), including a 4-member cannot-separate sentence, the Americas sentence and the flagged-Americas sentence (the last duplicates `status_reason`; this adds roughly 300 characters [estimated] to the earlier worst-case figure, which is provisional and is measured by test 12),
  `accuracy_note` duplicating the figure sentence (now without the overall clause), `accuracy`
  (the placed group only), and the summary `provenance` of 6.3 with three source URLs (no
  partition candidates, D23). That is the earlier estimate of about 5,400 less about 600 for the
  removed partition candidates, overall clause and `overall_*` fields, plus the 2,600 for
  caveat 8. The estimate is provisional: the implementer measures the real worst case with test
  12 and, if it exceeds 8,000, sets the constant from the measured number (rounded up with
  headroom) and re-checks the D15 test of section 12 against it, rather than trimming mandatory wording or
  the all-groups publication (D24). `worst_case_fields()` builds that worst case: the **full
  13-group section 4 label table** and the 26 descriptions, both read from the constants
  `GROUP_LABELS` and `POPULATION_DESCRIPTIONS` of `mcp_server/finer_ancestry.py` (section 4; it
  needs no db and never imports the numpy-using builder), not the 6-group test fixture, longest label, three longest
  descriptions, every caveat including all 13 caveat-8 lines with maximal-width figures, every
  statement. The build-time test (12) computes the real worst case from the model and fails if
  it exceeds the constant; the serialised `FinerAncestrySection` is at most that in every outcome
  (`len(section.model_dump_json()) <= FINER_SECTION_MAX_CHARS`). The section is not list-shaped,
  so `cap()` does not shed. The null-`rule_floor` variant of caveat 6 (7.3 text (i)) is about 70
  characters longer than text (ii); `worst_case_fields()` uses the longer. How it fits inside `lineage()`'s own response bound is settled by D28 (section 12): the
  archaic section sheds at response time, this section never does.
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
  must run (not on Fly; about 20 GB free, 14.4 GiB download, about 3-6 hours), the long-range-LD
  status (and `unmeasured` effect if applicable), and the per-group accuracy table
  **generated** from the db (D24: **every** group's `top1_placed`, its
  95% confidence interval and its placed fraction, plus the "if every genome were given an
  answer" column and the flagged-but-answered count `n_flagged_reported`), not typed. **The
  generator** is the pure function `render_measured_figures(db_path) -> str` in
  `build_finer_ancestry.py` (reads `group_accuracy`, `groups` and `meta` read-only; returns
  markdown) and its CLI wrapper, the builder subcommand `table` (section 5). Its output is the
  doc's **generated region**, delimited by the lines `<!-- measured-figures:begin -->` and
  `<!-- measured-figures:end -->`; `table` replaces exactly that region in `--doc` (and fails
  if either marker line is absent) and touches nothing else. The doc file is committed; the
  owner (or implementer) runs `python build_finer_ancestry.py table` once after the genome-wide
  `all` build and commits the result. **Refusal (D20):** `render_measured_figures` raises, and
  `table` exits non-zero writing nothing, for a db whose `meta.chroms` lists fewer than 22
  autosomes (a `--allow-partial` db), so no five-chromosome figure can reach the doc.

  The file has two parts with different authors; they are listed separately so the D20 rule
  ("no accuracy table and no study figures until the genome-wide build exists") is checkable.

  1. **Hand-written prose, outside the markers** (the same before and after the build, except
     where stated): sources and URLs, release, licence and attribution text from research
     section 9; what the db holds; how it is built and where it must run (not on Fly; about
     20 GB free, 14.4 GiB download, about 3-6 hours); a plain statement that, until the
     genome-wide build exists, no data file ships and the section reports unavailable; the
     partition, stated as the thirteen groups of the spec with the D23 outcome **in words and
     without any number** (the CDX/KHV split was measured in a follow-up study and gave a
     weaker group, lower overall accuracy and worse calibration, so the group stays merged; the
     figures stay in `specs/finer-ancestry/research.md`, labelled as the study; the D25 pool
     note is therefore not needed here, because no figure is quoted); the D12 reading of
     `between_or_outside_reference_groups: false` (6.3); the measured callable-track scan time
     of 6.1 (or "not measured"), which is an implementation measurement, not a study figure,
     and sits in this prose because the generator never sees it; and, if the primary
     long-range-LD table could not be obtained, the sentence saying so (section 5). No
     accuracy table, no per-group figure, and none of the figures `92.6`, `92.9`, `0.059`
     appear here, ever.
  2. **The generated region, between the markers.** Its first line is a sentinel comment.
     *Before the genome-wide build* (the committed state until the owner runs `table`): the
     sentinel `<!-- measured-figures:state=no-data-file -->` and one sentence that no data
     file ships and no figure is available; no `%` and no digit (test 17). *After the build*
     (written by `render_measured_figures`): the sentinel
     `<!-- measured-figures:results_sha256=<64 hex> -->` (from `meta.results_sha256`), then
     the per-group table (D24: **every** group's `top1_placed`, its 95% confidence interval and
     its placed fraction, plus the "if every genome were given an answer" column and the
     flagged-but-answered count `n_flagged_reported`), the overall figures, the long-range-LD
     status (`ld_regions_excluded`, `ld_effect`, `ld_regions_reason`), and the clustered-dropout
     curve with `rule_floor` (and, when `rule_floor` is null, the sentence that the experiment
     did not support a value, D26). Every number in it is generated from the db, not typed.
     **D30/D32/D36 amendment, made in the implementing commit (D33):** it also renders the
     admixture-detection figures from the five `meta` keys, under both scope labels and
     labelled as the shipped top-six rule on backcross simulations - the cross-continental
     range from `admix_xcont_backcross_min/max`, the same-continent median, minimum and maximum
     from `admix_within_backcross_median/min/max` - with the per-cell values beneath them. The
     hand-written prose outside the markers explains that basis **in words only** and carries
     none of those figures (test 17).
  Feasibility figures stay in `specs/finer-ancestry/research.md`, labelled as the study.
- **Follow-up-arm figures carry the pool note (D25).** The follow-up arms (the
  `cdx_khv_split_followup` block and anything else run on the re-extracted marker pool) sit about
  0.2 points off the main run, because the original strict-mask file could not be retrieved. Any
  figure taken from them (D23's KHV 92.9% and group ECE 0.059 against 0.047, D24's weakest-group
  92.6% (89.0-95.1)) must, wherever it is quoted (this spec,
  research-derived prose, commit messages; never `FINER_ANCESTRY_DATA.md`, which carries no study figures), carry the note: "measured on a re-extracted marker
  pool, about 0.2 points off the main run; superseded by the genome-wide build, not reconciled
  with it". The genome-wide build (D7) re-measures everything on one pool and supersedes these
  figures; nobody reconciles the two sets. A review check greps the spec (and commit messages) for
  `92.6`, `92.9` and `0.059` and fails any occurrence without the note nearby; the same figures
  never appear in `FINER_ANCESTRY_DATA.md` at all (above).
- `DEPLOY.md`: a "Finer-ancestry reference panel" paragraph after the ClinVar one, with the
  build command, `gzip -k`, the sftp `put`, the `gunzip` and restart of section 9.
- `specs/mcp.spec.md`: **merge-order dependency.** The `lineage` entry in section 8 exists
  only on the S4 branch (the entry in section 8 of `specs/mcp.spec.md` in `/home/robert/genex-wt/lineage` that lists
  "`finer_ancestry` (reserved, always unavailable)"; find it by that text); this
  worktree has none. If S4 is merged first: the `lineage` entry replaces "`finer_ancestry`
  (reserved, always unavailable)" with the section contract (section 3 and 6.3 here).
  If S4 is not yet merged: do not invent a `lineage` entry; add a subsection "Finer ancestry
  data (S4b)" under section 8 describing the db, builder and section contract and noting
  that the `lineage` embedding lands with S4, and flag the follow-up edit in the commit.
  Either way: section 5 layout lists `finer_ancestry.py`, `build_finer_ancestry.py`,
  `finer_ancestry_study.py`, `FINER_ANCESTRY_DATA.md`; section 14 (Configuration) lists
  `FINER_ANCESTRY_DB`. No change to section 10 (S8).

## 11. Tests (hermetic: `tests/test_finer_ancestry.py`)

No network, no bcftools, no 1000 Genomes data. A small panel is written by
`write_panel_db()`. **Fixture panel:** 10 populations in 6 groups, all ids from the section 4
label table: `FIN` (singleton), `JPT` (singleton; the `GAP_POPULATION`), `CHB+CHS`, `GWD`
(singleton), `MSL` (singleton), `CLM+MXL+PEL+PUR` (the Americas group, four members). The
populations are the real phase 3 codes of those groups, and their descriptions and the group
labels are the real constants, written by `write_panel_db()` (section 4: not overridable); a few
hundred synthetic markers. `GWD` and
`MSL` have per-marker frequencies within 0.02 of each other (the near-identical pair of test 5);
`FIN` and `GWD` are the well-separated pair of test 6. The `reference_gap_test` row is
`JPT` with `n` equal to JPT's `n_samples` and `nearest_called = CHB` (a fixture population
with a description) and `median_posterior >= group_threshold`. The synthetic `results.json`
uses distinct sentinels: `shipped_rule` `top1_placed` values that are distinct per group (e.g.
0.9512 for one group, other distinct values for the rest) with `n_placed > 0` (no floor
constrains them, D37 amendment; a test about a weak group lowers one sentinel freely), and
`top1_all` / `overall_accuracy` sentinels such as 0.8765 (test 15).
**Which refusals live where:** `write_panel_db()` (library, used by most tests) has no
genome-wide gate and does none of the results checks below; it refuses only a group with no
entry in the section 4 label table (it cannot write a label otherwise). The CLI (`write`,
via a `validate_results()` step that tests call directly) holds the genome-wide 22-autosome
gate, `n_placed == 0`, mismatched `results.json` (chroms, `ship_partition != "refined13"`, groups,
`main_n`, missing `shipped_rule`/`clustered_dropout`) and the gap-row guard. It holds **no**
accuracy gate (D24 with the D37 amendment): a weak group is written, the **reader** reports it
with its measured figure (test 1a), and `validate_results()` returns a build-time notice — not
a refusal — for a group below `UPGRADE_BAR_PERCENT` (test 13).
Tests of the refusals (13) go through the CLI or `validate_results()`; tests that need a panel
with arbitrary sentinels use `write_panel_db()` directly. Genomes are built
with the same in-test sqlite construction as `tests/test_pharmacogenomics.py`. Each test names
the behaviour it protects (Rule 8).

1. Missing, unreadable, wrong-schema db, a missing `meta` key, a db with no `reference_gap_test`
   row (or one naming a population with no description: `REASON_NO_GAP_TEST`), a genome with no
   `variants` table: `available: false` with a reason naming the cause; the 6.3 table's unavailable
   column holds field by field; `lineage`-side fields untouched.
1a. A weak group ships its own measured figure (**D37 amendment**, replacing the hard-floor
    test of D24), on dbs built with `write_panel_db()` and sentinel `top1_placed` for one
    group: 0.875 (the 3-chromosome trial build's weakest group, which the withdrawn floor
    withheld), 0.8999, 0.89996 and 0.5 each return `available: true` with the normal `status`,
    no `reason`, the marker counts set, and that group's figure in its own caveat-8 line. With
    the **placed** group at 0.875, `accuracy_note` reads "87.5% of those answers were correct"
    with the group's own interval and placed fraction, `accuracy.group_top1_placed` is 0.875,
    and no other group's figure and no overall figure appears in it; the response still carries
    the D2 mandatory sentences and the D30/D32/D36 qualifier. The published figure is
    `top1_placed`, never `top1_all`, and neither is a gate: a low `top1_all` changes no
    rendered line and a low `top1_placed` is rendered. Two weak groups are both published and
    neither is singled out. A regression guard asserts that neither shipped module has a
    `HARD_GROUP_FLOOR`, `HARD_FLOOR_REASON` or `GROUP_FLOOR` attribute. A null `top1_placed` or
    zero `n_placed` for any group remains unavailable as a corrupt db.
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
   the flag, `closest_mixture` of the two, no group, and the withheld-group `status_reason`.
6a. Americas exception (D19), `compute()`/`decide()` on a flagged genome whose top group is
    `CLM+MXL+PEL+PUR` (the fixture's Americas group): (i) tempered group
    posterior at or above `group_threshold` (including exactly at it, unrounded): `status`
    is `between_or_outside_reference`, flag true, `group`, `group_label`, `confidence`, three
    `nearest_populations`, `accuracy`, `accuracy_note`, `closest_mixture` all set, the
    flagged-Americas `status_reason`, and the cannot-separate, Americas and flagged-Americas
    sentences present; every cell of the 6.3 flagged-Americas column holds; (ii) just below
    `group_threshold`: the between_or_outside column holds (no group, withheld-group
    sentence); (iii) a flagged genome whose top group is any other group: the
    between_or_outside column, however high its posterior. Also asserts `classify` returns
    the same triple that `decide` acts on.
7. Missing-marker rule: a no-call or wrong-allele row marks the marker missed and not 0;
   no row scores 0 on a genome without a track; usable fraction below 0.80 returns
   unavailable with the three marker counts populated; counts add up (`used + missed ==
   in_panel`); `None` entries in `score` equal scoring the sub-panel.
8. Mandatory wording: for placed, flagged-Americas, flagged (group withheld) and not-placed outcomes, `A_PREFIX`, the outcome
   clause for that outcome (four distinct clauses, 7.1(a); the flagged-Americas clause names the
   label and never says "does not sit closest to any single group"), `A_SUFFIX`, `B_REGIONS` (all six region names asserted
   verbatim), the (b) measured sentence and the general (c) sentence are in `statements`
   (not only `caveats`). The (b) measured sentence is built from the db: with sentinel
   `nearest_called`, `nearest_called_n`, `n`, and a non-zero `flagged_n`, those sentinels
   (and the "was flagged ... at most ... times" clause) appear, and with `flagged_n = 0` the "never
   flagged" clause appears; the region list is a constant and is not read from the db. A db
   without `reference_gap_test` returns unavailable.
8b. Caveat 6 follows D26: for dbs whose `meta.clustered_dropout.rule_floor` is 0.85 and 0.70 (with
    `min_usable_fraction` 0.80 and a non-empty `schemes` in both) caveat 6 is byte-identical and
    states that clustered dropout was never measured when the floor was set; for a db with a
    non-empty `schemes` and `rule_floor` null it is the other text, contains "was run" and "did
    not support", does not contain "never measured", and differs from the first; a hand-built db
    with `rule_floor` null and no `schemes` gets the first text. `worst_case_fields()` uses the
    longer of the two.
8c. `statements` list and order (7.2a): for each of placed (single-member group, and the Americas
    group), flagged-Americas, between or outside, and not placed, `statements` equals exactly
    the expected list of elements from 7.2a in that order (element 1 starts with `A_PREFIX` and
    ends with `A_SUFFIX`; element 2 starts with `B_REGIONS`; element 4 equals `accuracy_note`;
    element 7 equals `status_reason`); and its length is 7 for flagged-Americas, 4 for between
    or outside, 3 for not placed. **D30/D32 amendment, made in the implementing commit (D33):**
    the admixture qualifier Q is an element of every list whose flag is false, inserted after
    the figure sentence (or after the general sentence when there is no figure sentence), so the
    measured lengths are 5 for placed (single-member group), 6 for a placed multi-member group,
    7 for flagged-Americas (no Q: its flag is true), 4 for between or outside (no Q) and **4**,
    not 3, for not placed (Q, no figure sentence). Q is absent exactly when
    `between_or_outside_reference_groups` is true.
9. Cannot-separate sentence: present with the right members for a multi-member group (the
   `{members}` string asserted exactly: verbatim descriptions in `populations.ord` order joined
   by `"; "`, e.g. the two `CHB+CHS` descriptions, each of which contains a comma), absent for
   a singleton. Americas sentence present for `CLM+MXL+PEL+PUR` only (placed or flagged-Americas); the
   flagged-Americas sentence only in the flagged-Americas outcome, and the withheld-group
   sentence never in it.
10. Numbers come from the db: change a `top1_placed` sentinel in a rebuilt db and the output
    changes with it; and the static check of section 5 rule 1 (AST rule, allow-list)
    passes on the two files, with a negative case (a temp file containing
    `temper = 0.0253` fails) and a positive control that the regex of rule (iii) matches the
    name `MARGIN_PLACES` (the reason it is `MIXTURE_PLACES`) and matches none of the named
    constants of section 5 (`UPGRADE_BAR_PERCENT`, `UPGRADE_BAR_PLACES`, `GROUP_THRESHOLD`,
    `MIN_USABLE_FRACTION`,
    `MAF_MIN`, `AF_PREFILTER`, `R2_MAX`, `SMOOTH`, `EPS`, `FLOOR_TOLERANCE`, `MIX_TOPN`, `LD_WIN`, `LD_STEP`,
    `SPACING_BP`, `SEED`, `DEFAULT_MARKERS`, `MAX_AUTOSOME`, `MAX_BIND_VARS`,
    `FINER_SECTION_MAX_CHARS`, `FETCH_RETRIES`, `*_MIN_BYTES`, `DISPLAY_PLACES`,
    `MIXTURE_PLACES`, `FRACTION_PLACES`, `FIGURE_SCALE`, `TOP_N_POPULATIONS`, `PERCENT`).
11. Forbidden content walk (section 7.4, steps 1-3) over every outcome. Every db it walks is
    built by `write_panel_db()`, which always writes the real section 4 `GROUP_LABELS` and the
    real verbatim `POPULATION_DESCRIPTIONS` (the constant tables of section 4; for example
    "Finnish in Finland", "Japanese in Tokyo, Japan", "Han Chinese in Beijing, China"), so the
    label-inside-description nesting is always present; it also has a unit case on the strip
    function with label "Tokyo" and description "Japanese in Tokyo, Japan" that fails if labels
    are removed first. Positive controls: the walk fails on an injected "Finnish" outside the exempt strings and on an
    injected "97.0%" outside the rendered accuracy strings (figure sentence, caveat-8
    lines), and on an injected "this genome is not admixed" (D12: no
    template asserts the absence of admixture, so the walk over every outcome, including
    placed, finds none of the D12 phrases of 7.4 step 2). **D30/D32 amendment, made in the
    implementing commit (D33):** the walk also runs over the five rendered qualifier integers
    (allowed, because the panel produced them) with two further positive controls: replacing
    "out of every hundred" with `%` fails the walk, and replacing it with a digit run the panel
    never produced ("out of 1234") fails it too.
12. Size and speed (flagged-Americas included in "every outcome"): section JSON at most `FINER_SECTION_MAX_CHARS` (9,500; measured worst case 8,824, section 9) in every outcome and on
    the worst-case fixture, which is `worst_case_fields()` (section 9): the longest label, three longest
    descriptions, all 7 caveats, all 13 caveat-8 all-groups accuracy lines and all statements (so the
    ~7,400 estimate is checked against
    the real model); a 20,000-marker synthetic panel plus a 200,000-interval
    callable track under 2 s. **Timing policy:** two assertions on the same synthetic
    fixture on every run, each under 2 s, with no retry beyond what is stated. (i) **Cold**
    (the figure the budget is about: the study's 0.81 s is end-to-end, and D12 identifies the
    panel load as almost all of it): the process-level panel cache is reset (`clear_panel_cache()`, so the db is re-opened and re-parsed), then one timed `compute`
    call is asserted under 2 s; this is a single call, since a second one would be warm. (ii)
    **Warm**: after that call, three further timed calls; the assertion is on the minimum of
    the three (a loaded runner slows all three, a transient stall hits one). Independently of
    wall-clock, a deterministic assertion (a counting wrapper) that the callable intervals are
    scanned exactly once per call and that no per-marker query touches `callable_regions`,
    so the algorithm cannot regress silently on a slow runner. The measured scan time on a
    real track (section 6.1) is recorded in `FINER_ANCESTRY_DATA.md`, not asserted.
13. Builder: `write_panel_db` is deterministic (two builds, equal tables); atomic replace
    leaves the old file intact when a write fails midway; the CLI refuses fewer than 22
    autosomes without `--allow-partial`; refuses a `results.json` whose chromosomes,
    `meta.main_n` (including a missing one), group list or `ship_partition` (anything but
    `refined13`) differ, or that has no `shipped_rule`; refuses a gap row whose `n` differs from
    the population's samples or whose `median_posterior` is below `group_threshold`, and
    accepts one exactly equal (the guard compares `median_posterior` with `group_threshold`
    unrounded, not any `shipped_rule` group figure), and the rendered (b) sentence contains
    neither the word "confidence" nor the `median_posterior` sentinel in any rendering (it is
    never presented as a group confidence), and quotes `flagged_n` exactly as stored, in the "at most {flagged_n} times" form when non-zero; stores
    `results_sha256`; the five-chromosome caveat appears exactly when `chroms` has fewer than 22;
    refuses a `results.json` in which any group has `n_placed == 0`, naming the group; **does not
    refuse** a `results.json` with a group at 0.875, 0.85 or 0.5 `top1_placed`: the db is written
    (D24/D37) and `validate_results()` returns exactly one **notice** per such group, which names
    the group and its figure, names the `UPGRADE_BAR_PERCENT` bar and the partition question it
    belongs to, says the panel is written, the section ships and the figure is what those people
    are told, and contains none of "will withhold", "unavailable", "refus", "available: false" or
    "not written"; the bar is read at D22's one-decimal rounding (0.93, 0.92982 and 0.929951 give
    no notice; 0.9294 and 0.92949 give one, rendered "92.9%"), and a group at 0.926 — D24's
    re-extracted-pool figure, which the withdrawn kill switch would have refused — is noticed and
    written; `UPGRADE_BAR_PERCENT` and `UPGRADE_BAR_PLACES` exist on the builder only, are absent
    from `mcp_server/finer_ancestry.py` by name as well as by import (test 14b), so no reader path
    can consult them; `meta.clustered_dropout` is stored and a `results.json`
    without `clustered_dropout` is refused; `rule_floor` on hand-built curves on the six-point grid (usable fractions
    0.95, 0.90, 0.85, 0.80, 0.75, 0.70), baseline `top1_placed` 0.970, a cell "ok" at 0.965 and
    "fail" at 0.940; every case gives a value for every point in both schemes
    (`contiguous_blocks` = A, `whole_chromosomes` = W): (1) A and W ok at all six: 0.70; (2) A and W
    fail at all six: `null`; (3) non-monotone, A and W both ok, fail, ok, ok, fail, fail at
    0.95 ... 0.70: 0.80 (the lowest qualifying measured point, not a scan from 0.95); (3b) A and W
    both ok, fail, ok, ok, ok, ok: 0.70; (4) A and W ok only at 0.95 and 0.85, fail at 0.90, 0.80,
    0.75, 0.70: 0.85 (no interpolation); (5) the worse scheme decides: A ok at all six, W ok at
    all but fail at 0.80: 0.70; and W fail at 0.70 only: 0.75; (6) a drop of exactly 0.01
    (baseline 0.97, A and W mean 0.96 at all six) qualifies: 0.70, while a mean of 0.9599 at
    0.70 only gives 0.75. Static assertion: the builder has no
    `GROUP_FLOOR`, no `select` subcommand, no `--partition` flag and no `partition_choice` or
    `partition_measurements` key in `meta`, and neither `build_finer_ancestry.py` nor
    `finer_ancestry_study.py` contains the string `refined14` (so no `refined14_ea` or `refined14`
    candidate), `GROUP_BAR`, `merge_log`, `partition_marker_curve`, `derive(`, `derived_groups`, `chosen_cut`,
    `chosen_ng` or `group_stability_leave_one_fold_out`; the study's
    `CANDIDATES` has exactly one key, `refined13`, and `SHIP_PARTITION` is the constant
    `"refined13"` with no `os.environ` read.
13b. Builder CLI, hermetic (no network, no bcftools; downloads and bcftools calls are
    injectable): `fetch` with a stubbed downloader writes `name.part` then renames, a md5
    mismatch exits non-zero naming the file and leaves no `.part`; `extract` resume: with
    `done.1.json` valid, chromosome 1 is skipped; with `h0.2.npy` truncated (sha256
    mismatch) or `done.2.json` absent, chromosome 2 is redone; changing `--ld-regions` or
    a constant invalidates all; a failure injected at chromosome 3 leaves 1-2 reusable.
14. Scorer parity: `finer_ancestry.score` returns the same group, group confidence, group
    posteriors, nearest populations, flag, margin and closest mixture as the prototype
    `score`, after applying the prototype's rounding (3 places; 5 for the margin) to
    `score`'s unrounded output (6.1). The test does not import from `specs/`: it loads
    `tests/data/finer_ancestry_parity.json`, a frozen fixture holding the panel, several
    dosage vectors (pure, admixed, abstaining) and the prototype's outputs for them,
    recorded once from `prototype_panel.py` with its sha256 noted in the fixture. The
    group is compared on `score` (which, like the prototype, returns it even when flagged).
    **`nearest_populations`:** the prototype sorts on the ROUNDED score (stable, ties in
    population index order) while `score` sorts on the unrounded posterior (ties by
    `populations.ord`), so for a pure dosage vector the second and third entries both round to
    0.000 and can differ in identity. The fixture therefore also records the prototype's
    rounded score for every population. The test (i) rounds `score`'s top three and asserts
    their score list equals the prototype's top-three score list, always; (ii) asserts
    population identity at a position only when that position's rounded score occurs exactly
    once among all populations' rounded scores in the fixture (otherwise it is a rounding tie
    and only the score is compared); (iii) asserts that the fixture contains at least one pure
    vector with such a tie, so the tie branch is exercised, and that `score`'s own order is
    non-increasing in the unrounded posterior.
    The 6.2 outcome layer is tested separately by tests 3-6.
14b. Constant tables (section 4): `POPULATION_DESCRIPTIONS` has exactly the 26 phase 3 population
    codes, every description non-empty and free of newlines; `GROUP_LABELS` has exactly the 13
    section 4 rows and every group member is a key of `POPULATION_DESCRIPTIONS`;
    `mcp_server/finer_ancestry.py` imports neither numpy nor `build_finer_ancestry` (checked on
    its `ast` imports); a db built by `write_panel_db()` has `populations.description` and
    `groups.label` equal to the constants for its codes (the function takes no description or
    label parameters, section 4), and raises `ValueError` naming a code or group id that is
    absent from the constants; the writer refuses a sample-panel file
    with a population code absent from the table, naming it.
15. Accuracy sources: a synthetic `results.json` carries different sentinel
    values under `candidate_partitions.refined13.per_group`, `confusion_groups`,
    `confusion_groups_posterior` and `shipped_rule`. After the build, `group_accuracy.
    top1_all` and `meta.overall_accuracy` / `overall_ci_*` equal the
    `confusion_groups_posterior` sentinels, the `*_placed` columns equal the `shipped_rule`
    sentinels, the 7.1(c) sentence and the caveat-8 lines contain the `shipped_rule` ones, and none of the mapped
    sentinels appears anywhere in the db or in any output.
16. Callable track: a genome with a `callable_regions` table: a marker with no row inside a
    `callable` interval is scored 0 copies; one inside a low/no-coverage interval or in no
    interval is missed; caveat 7 is absent. Without the table: no-row markers score 0 and
    caveat 7 is present.
17. Long-range LD: `drop_ld_regions` drops markers inside a region and keeps markers just
    outside (inclusive-boundary cases); a regions file with no `# assembly:` header, or one
    that is not `GRCh37`, makes the CLI exit non-zero; with a valid file the db has
    `ld_regions_excluded=price2008`, `ld_effect=not_applicable` and caveat 5 is absent;
    when `extract` ran with `--ld-regions none` (and `write` therefore finds `none` in every
    `done.<c>.json`) it is `none` with `ld_regions_reason` equal to the non-empty constant
    `LD_REGIONS_REASON_NONE` and `ld_effect=unmeasured`, caveat 5 is
    present and contains "the effect of not excluding them was not measured", and
    `provenance.ld_effect == "unmeasured"` and `provenance.ld_regions_reason` is non-empty in
    the output, and `render_measured_figures` on that db states it in the generated region.
    Tie between `extract` and `write` (also test 13): `extract --ld-regions F` then `write` (which
    has no such flag) gives `price2008` / `not_applicable`; `extract --ld-regions none` then
    `write` gives `none` / `unmeasured`; default resolution (with `DEFAULT_LD_REGIONS`
    monkeypatched to a temp path): `extract` with no flag and the file present uses it
    (`price2008`), with no flag and the file absent exits non-zero before any work and names
    `--ld-regions none`, and `--ld-regions none` never reads the file; `done.<c>.json` files that disagree (one `none`, the
    rest a hash, or two different hashes) make `write` exit non-zero naming the chromosomes and
    write no db; `write --ld-regions F` is rejected by argparse (no such flag).
    Doc generator, hermetic (`write_panel_db()` with `chroms` set to 1-22 in `meta`, no
    network): the rendered table holds every group's `top1_placed`, interval, placed fraction,
    `top1_all` and `n_flagged_reported` sentinels and the `rule_floor` / dropout curve from
    `meta`; `table --doc` on a temp copy of the doc replaces only the text between the marker
    lines (bytes outside are unchanged) and exits non-zero when a marker is missing; a db whose
    `chroms` has fewer than 22 autosomes makes `render_measured_figures` raise and `table` exit
    non-zero with the temp doc unchanged; and the committed `FINER_ANCESTRY_DATA.md` has both
    marker lines and a sentinel as the first line between them. The assertion is keyed on that
    sentinel, so it holds before and after the owner commits the generated region and never
    needs editing: if the sentinel is `<!-- measured-figures:state=no-data-file -->`, the region
    has no `%` character and no digit at all; if it is `<!-- measured-figures:results_sha256=<64
    hex> -->`, the 64 characters are hex and the region contains the per-group table header
    (a state a hermetic test cannot compare to a db, since no db is committed). Any other first
    line fails. A second assertion: the hand-written prose outside the markers contains none
    of `92.6`, `92.9`, `0.059`, and no `%`. **D30/D32 amendment, made in the implementing
    commit (D33):** a third assertion on the generator - a rebuilt db carrying distinct
    sentinels in `admix_xcont_backcross_min/max` and
    `admix_within_backcross_median/min/max` makes `render_measured_figures` output contain all
    five rendered values and both scope labels - and a fourth on the committed doc: its prose
    outside the markers contains neither those five values nor a scope figure, because the
    basis is explained there in words only (section 10).

18. `shipped_rule` and the study file contract (hermetic, imports
    `finer_ancestry_study` as a module, no data). (a) `shipped_rule` on hand-built inputs
    covers the 6.2 precedence: a sample over the margin threshold is `flagged` even when
    its top group posterior is below `group_threshold` (flag before abstention); a sample
    under the margin threshold and below `group_threshold` is `not_placed`; otherwise
    `placed`, correct iff the highest-posterior group equals the true group; per group and
    overall `n_placed + n_flagged + n_not_placed == n`; `top1_placed` is `None` for a group
    with `n_placed == 0`; thresholds are compared on unrounded values (a margin exactly at
    the threshold is not flagged); the Americas exception (D19): a flagged sample whose top group
    is `AMERICAS_GROUP` with posterior at or above `group_threshold` lands in `n_placed`
    (and `n_correct_placed` when it is the true group) and in `n_flagged_reported`, not in
    `n_flagged`; below `group_threshold`, or for any other group, it is `n_flagged`; ; a flagged sample whose TRUE group is not the Americas group (e.g. IBS+TSI, and ACB+ASW+ESN+YRI)
    but whose top group is `AMERICAS_GROUP` at or above `group_threshold` is counted in the true
    group's `n_placed` and `n_flagged_reported`, not in its `n_correct_placed`, and is absent from
    the Americas group's row; and the
    invariant `n_placed + n_flagged + n_not_placed == n` holds per group and overall in every
    case, with `n_flagged_reported <= n_placed`; patching `AMERICAS_GROUP` changes the result
    (the identity comes from the shared constant). (b) `read_alleles` and `read_sample_panel` read files
    written in the `extract` format (four-column `alleles.<c>.tsv`, a `.panel` file passed
    by path) without error, and `read_alleles` fed a five-column file also works (extra
    columns ignored). (c) Parity: hand-built samples (pure, flagged-Americas at/below the
    threshold, flagged other, not placed, exactly at each threshold) go through `classify`
    directly, through `shipped_rule`, and through `decide` on a matching `scored` dict; the
    three agree on outcome and group for every sample. (d) Dropout recompute: on a hand-built
    held-out sample, the clustered-dropout cell function removes a known marker subset, and the
    per-marker margin it passes to `shipped_rule` equals the top-six margin recomputed on the
    remaining markers divided by their count (not by the full-panel `nmk`); with `f = 0` it
    reproduces the no-dropout `shipped_rule.overall` exactly. With two folds whose selected marker sets differ, each fold's removed subset is drawn from that fold's own markers (independent per fold, edit 6), and the pooled per-repetition `top1_placed` and realised fraction are computed over all held-out samples of all folds.

19. All-groups accuracy publication (D24). For every `available: true` outcome (placed,
    flagged-Americas, flagged with group withheld, not placed), `caveats` ends with exactly one
    caveat-8 line per group in the db, in `group_id` order, each carrying that group's
    `top1_placed`, 95% interval and placed fraction rendered from the `shipped_rule`
    sentinels (never `top1_all`, never the mapped sentinels), including groups other than the
    one the genome was placed in; the placed group's line carries the same figures as the 7.1(c)
    sentence; no sentence, `accuracy_note` or `accuracy` field contains an overall figure (the
    `overall_*` sentinels appear only under `provenance`), and `FinerAccuracy` has no `overall_*`
    field; the unavailable outcomes have no caveat-8 lines.

## 12. Decisions settling earlier open questions, and what remains open

One item is pending: an owner-pending operational answer (the build machine, which does not
block implementation). There is no open spec question: D15's mechanism is settled by D28 (below).

- **Owner-pending operational answer (not an open spec question): which machine runs the
  genome-wide build?** (D7, D14.) It needs a machine
  with about 20 GB free, a 14.4 GiB download, about 3-6 hours, and bcftools/tabix; it cannot run
  on Fly. D14 fixes the pattern: a one-off build on a machine the owner names, seeded onto
  the Fly volume like `clinvar.db` (1000 Genomes phase 3, release 20130502, is frozen, so a
  scheduled rebuild buys nothing). The machine is the owner's to name and is still
  unanswered; D14 settles that the stream does not wait for it, so nothing in this spec
  depends on the answer. Implementation does not wait for it: until the build has run the section
  ships `available: false` with its reason.
- **D15, corrected by D28: the archaic bound is not lowered; the lineage stream sheds archaic
  items at response time.** D15 said the archaic section's bound gives, not the global cap:
  the finer-ancestry wording is not negotiable and `config.max_response_chars` is not changed
  (the default stays 50,000). The all-four-sections worst case exceeds the budget once this
  section is added, so something has to give, and D15's proposal to lower the archaic section's
  bound rested on a false premise: that bound was applied at panel load to the running sum of
  worst-case item sizes, not to the actual response, so lowering it would have dropped archaic
  items from **every** `lineage()` call. D28 reverses it, and lineage D27 (now landed in
  `/home/robert/genex-wt/lineage`) implements the alternative:
  - `ARCHAIC_SECTION_MAX_CHARS` no longer exists. `_read_archaic` admits every valid item
    (comment "D27: every valid item is admitted"), so all 13 archaic items are shown. S4 D12
    ("all 13 verified items are shown") and the S4 tests that expect 13 items
    (`test_no_aggregate_or_forbidden_word_in_the_shipped_panel_or_refusals`,
    `test_shipped_archaic_panel_loads_every_verified_item`,
    `test_shipped_panel_matches_the_verified_record_field_by_field`) are unaffected.
  - Archaic shedding happens at response time in `L._enforce_budget(out, notes)`: items are
    dropped from the end only when the real response would exceed the budget, with the
    "not shown" note saying so, and D22's `response_too_large` error is the backstop. This
    stream relies on it and owns no lineage constant change. This stream merges after the
    lineage stream.
  - The finer-ancestry section is never shed or trimmed to make room (D2, D24).
  **The D15 test (concrete).** The existing `ToolTests.test_worst_case_response_fits_the_budget`
  in `tests/test_lineage.py` already builds the maximal maternal, paternal and 40-item archaic
  sections, computes `base` (the response with `archaic.items = []`, i.e. everything no shedding
  can reach), asserts `base + self.FUTURE_SECTION_CHARS + item_max <= budget` with the class
  constant `FUTURE_SECTION_CHARS = 8_000`, then calls `L._enforce_budget(out, ["n" * 200] * 10)`
  and asserts the result is not an `ErrorOut`, is within `budget`, and keeps at least one archaic
  item. It still passes `finer_ancestry=real.finer_ancestry` (the unavailable section). This
  stream edits it as follows, and nothing else in it:
  1. Replace `finer_ancestry=real.finer_ancestry` with the maximal section built by
     `finer_ancestry.worst_case_fields()` (wrapped as a `FinerAncestrySection`), so `base`
     includes the real maximal finer section and the structural assertion
     `base <= budget` and the room assertion now measure it.
  2. **D34 amendment, made in the implementing commit (D33; the dated note of D29 closed the review loop, not this document).** Edit (2) is **dropped**: with the maximal finer section inside `base`,
     an assertion against `FUTURE_SECTION_CHARS` would reserve the same characters twice (the
     "future section" is this one), so the class constant `FUTURE_SECTION_CHARS` is deleted and
     the room assertion becomes `base + item_max <= budget`, with a comment saying the reserved
     section has arrived. Test 12 already bounds the section against
     `FINER_SECTION_MAX_CHARS`, and the D15 test asserts that bound holds for the worst-case
     section it builds. This is a correction, not a relaxation: the measured numbers of the
     implementing commit are non-sheddable base **39,010** of 50,000 (maternal 9,456, paternal
     18,264, archaic frame 218, finer_ancestry 8,824), largest archaic item 2,838, room left
     10,990 — so `base + item_max = 41,848 <= 50,000` holds and `max_response_chars` stays at
     50,000 (D28).
  3. After `_enforce_budget`, assert in addition that the returned finer section equals the
     input `worst_case_fields()` section (intact, not shed or trimmed) and that, if
     `len(shed.archaic.items) < len(archaic.items)`, the dropped items are named in the
     returned `notes`.
  No numeric size literal from superseded code is pinned. The test's existing structural
  assertion (non-sheddable base, now including the finer section bound, plus one largest
  archaic item `<= config.max_response_chars()`, which is 50,000 with
  `GENOSCOPE_MAX_RESPONSE_CHARS` unset) is the guard, so growth of any section fails it. The
  implementer reads the sizes (non-sheddable base, maternal, paternal, archaic frame, largest
  item, room left) from the test's own printed line and records them in the commit message; they
  are measured, not specified here. Changing the finer section or `FUTURE_SECTION_CHARS` requires
  editing this test, which is the point.
- **D16 (was OPEN QUESTION 2): the 0.80 usable-marker floor ships as provisional.** Caveat 6
  says plainly that it rests on a random-dropout curve and that clustered dropout was never
  measured. A clustered-dropout experiment is added to the study and run in the genome-wide
  build (D7); the floor is then set from that measurement. 0.90 is not adopted: it has no
  better evidence. The experiment is the sixth study edit (section 5 stage 3); this build
  still writes 0.80 and records the measurement.
- **D21 (was OPEN QUESTION 2): the floor rule is fixed before the data exists.** The usable
  fraction floor is the lowest usable fraction at which clustered-dropout `top1_placed`
  among placed genomes stays within one percentage point of the no-dropout figure, taken
  from the worse of the two dropout schemes. Some poorly covered genomes will then be told
  the panel cannot place them, which is the honest outcome. Until the genome-wide
  measurement exists the constant stays 0.80 and caveat 6 stays.
- **D20: `FINER_ANCESTRY_DATA.md` has no accuracy table until the genome-wide build exists**
  (section 10).
- **D17 (was OPEN QUESTION 4): the no-exclusion fallback ships with the long-range-LD effect
  recorded as `unmeasured`** in provenance, in caveat 5 and in `FINER_ANCESTRY_DATA.md`. The
  measurement needs the Price et al. table, which is exactly the case where the fallback
  does not apply.
- **D19: the flag withholds the group except for the Americas group.** See 6.2 rules 2 and
  the decision paragraph after them, the 6.3 flagged-Americas column, 7.1(a) and 7.2, and
  the study's `shipped_rule` stage 3 (the Americas group is identified by the shared
  `AMERICAS_GROUP` constant).
- **D23: the partition is frozen at 13 groups (`refined13`); D13 is closed by measurement.**
  This supersedes D18 (no second partition is measured or chosen: no `refined14_ea` candidate,
  `select` subcommand, `partition_choice` or `partition_measurements`) and the 14-group half of
  D22 (the `top1_all` double bar for an upgrade has no candidate to apply to). D22's other half
  stands as the answer to which figure is quoted and tested: `top1_placed`, the figure
  users see. The CDX/KHV split measured KHV 92.9%, overall -0.3 points, group ECE 0.059 against
  0.047 and 1.5 points less coverage (follow-up arm, re-extracted marker pool, about 0.2 points
  off the main run; superseded by the genome-wide build, not reconciled with it, D25). No
  further partition work.
- **D24: the 93% floor is a publication requirement, not a kill switch** (replaces the
  mechanical 93% refusal of earlier revisions). The weakest `refined13` group measures 92.6%
  (89.0-95.1) on the re-extracted pool (about 0.2 points off the main run; superseded by the
  genome-wide build, not reconciled with it, D25), so `refined13` ships regardless. Spec
  consequences: no `GROUP_FLOOR` and no refusal in the builder, writer, `validate_results()`,
  allow-list or tests (section 5 "Partition (D23) and group accuracy (D24)"); every group's
  accuracy, interval and placed fraction published in `caveats` (7.3 caveat 8) and in
  `FINER_ANCESTRY_DATA.md` (section 10); and the accuracy sentence quotes the placed group's
  figure, never the overall (7.1(c)). An upgrade candidate with more groups is not in scope
  (D23).
- **D37 (owner, post-merge): D24's hard floor is withdrawn and the section always ships on
  accuracy grounds.** The reader has no `HARD_GROUP_FLOOR` and no `HARD_FLOOR_REASON`, and a
  group measured below the old floor is published with its figure instead (6.2 rule 1, 7.1(c),
  7.3 caveat 8, test 1a). Everything else of D24 stands, as does the build-time 93.0% bar for
  adopting a partition with more groups (D22): the builder prints it as a notice to the
  operator — the one person who can act on a weak group, by choosing a different partition —
  worded so that it cannot be read as a withholding, from the builder-only constants
  `UPGRADE_BAR_PERCENT`/`UPGRADE_BAR_PLACES` that no reader path can reach (section 5,
  test 13). See the amendment at the top of this spec.
- **D25: follow-up-arm figures carry the pool note** wherever quoted, and the genome-wide build
  supersedes them rather than reconciling them (section 10).
- **D26: the usable-fraction floor is chosen from the measured grid** (1.00, 0.95, 0.90, 0.85,
  0.80, 0.75, 0.70), the lowest measured point within one percentage point of the no-dropout
  `top1_placed` under the worse of the two schemes, no interpolation; if none qualifies the
  floor stays 0.80 and `FINER_ANCESTRY_DATA.md` says the experiment did not support a value
  (section 5 stage 3 edit 6). When `rule_floor` is null on a db with a measured curve, caveat 6 says the experiment
  was run and did not support a value (7.3 text (i)), as D26 requires, and the data doc says the
  same; when a value is found, caveat 6 is reworded by the follow-up commit that sets the floor.
- **D27: the partition is single in shipped code.** One partition, thirteen label rows, no
  `refined14_ea` candidate, no `select` subcommand, no union-of-partitions handling (see D23 and
  the static assertion in test 13). D22's two-figure rule survives only as the written bar a
  future candidate must clear.
