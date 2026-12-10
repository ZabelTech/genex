# Plan: Finer ancestry (`lineage().finer_ancestry`, stream S4b)

Implements `specs/finer-ancestry/spec.md` (revision 8) exactly, with `decisions.md` D1-D31
binding. Section numbers ("spec 6.2", "stage 3 edit 6") refer to that spec. Conventions:
repo `CLAUDE.md` (Rules 2, 3, 7, 8, 10, 11).

## 0. Facts re-derived at plan time (D29)

D29 requires every fact about code outside this stream to be re-read against merged
`integration`. Checked in this worktree (HEAD `41c4ee0`, "Merge branch 'feat/lineage' into
integration"), so the lineage stream **is merged** and the plan stage may proceed:

- `mcp_server/lineage.py` exists. `FinerAncestrySection(_Section)` has `method`,
  `resolution`, `nearest_populations: list[NearestPopulation]`, `accuracy_note` (names
  exactly as spec section 3). `_Section` = `available`, `reason`, `caveats`.
  `_section_finer_ancestry(gn, ctx)` returns `FinerAncestrySection(reason=FINER_ANCESTRY_REASON)`.
  `_Ctx` has `population`, `fun_ctx`, `has_track`, `looks_wgs(gn)`. Sections run through
  `_isolated`. `FINER_ANCESTRY_REASON` is defined near line 85.
- D28 landed: `ARCHAIC_SECTION_MAX_CHARS` does **not** exist in `lineage.py` (grep empty);
  `_enforce_budget(out, notes)` sheds archaic items at response time and returns
  `ErrorOut(error_type="response_too_large")` as backstop. `config.max_response_chars()` default
  is 50,000. This stream changes no lineage constant.
- `tests/test_lineage.py`: class constant `ToolTests.FUTURE_SECTION_CHARS = 8_000`;
  `test_finer_ancestry_is_reserved_with_the_d7_sentence` (with class attr `D7_REASON`);
  `test_worst_case_response_fits_the_budget` passes `finer_ancestry=real.finer_ancestry`;
  `_Base.setUp` saves `("GENOME_DB", "SNPEDIA_DB", "GENOSCOPE_MAX_RESPONSE_CHARS")`.
  `_write_genome(path, rows, *, total_variants, autosomes, callable, dpgq)` builds a genome
  with `variants(chrom TEXT, pos, ref, alt, gt, filter, dp, gq, ...)` and index `idx_pos`;
  production genomes (`webapp.py`) create `idx_variants_pos ON variants(chrom, pos)`.
- The `lineage` tool docstring is 1,321 characters whitespace-normalised against the 1,500
  bound of `tests/test_steering_text.py::LengthBudgetTests`; the line
  "`finer_ancestry`: reserved, not built yet." is 42 characters, so the replacement line may be
  at most about 220 characters.
- `tools._build_callable_lookup(conn)` (returns `callable_at(norm_chrom, pos)` or `None`),
  `tools._norm_chrom`, `tools._has_table`, `tools._looks_like_wgs` exist. `tools.py` does not
  import `lineage` or `finer_ancestry`, so `finer_ancestry.py` importing `.tools` is cycle-free
  (confirmed again in step 4).
- `config.catalog_sig(path)` is a bare `os.stat`. `config.clinvar_db_path()` is the template
  for `finer_ancestry_db_path()`.
- `requirements.txt` already lists `numpy>=1.26` (offline builders only) and `pyliftover`.
  No new dependency.
- **Environment caveat (Rule 11).** The sandbox `python3` used for planning has neither
  `pydantic` nor `numpy` and no `pytest`, and no project environment exists on this machine
  (no venv in the worktree or in `/home/robert/genex`; `/usr/bin/python3.12` has none of numpy,
  pydantic, mcp). So no baseline run was possible at plan time. Step 1 creates the environment
  (a Python 3.12 venv outside the repo, `pip install -r requirements.txt`, as CI does) and stops
  and reports if that fails.
- `bcftools` and `tabix` exist on this machine's PATH; the 14.4 GiB build is still not run in
  this batch (D7, D14).

Sizes are deliberately not pinned here. Where a size matters (section 9 of the spec, the D15
test) the plan says "measure with test X and record it", per D29.

## 1. Approach

Build in layers that each leave the suite green, from pure code outward:

1. A pure-Python, numpy-free runtime module `mcp_server/finer_ancestry.py` holding the
   constant tables, `classify`, `score`, `read_genome`, `decide`, the wording templates,
   the db reader, `compute()` and `worst_case_fields()`.
2. An offline builder `build_finer_ancestry.py` whose **module top level imports no numpy** and
   which imports `finer_ancestry_study` (numpy) lazily inside the subcommands that need it.
   That keeps `write_panel_db`, `validate_results`, `rule_floor`, `render_measured_figures`
   and the CLI parser importable and testable in the hermetic suite, and means the runtime
   never touches numpy (spec 14b).
3. `finer_ancestry_study.py`, promoted from `specs/finer-ancestry/study.py` with the seven
   edits of spec stage 3, and the extract/fetch/resume machinery of the builder.
4. Wiring into `lineage.py` and the S4 test edits last, because they are the only edits to
   another stream's files and they are what turns the feature on (and the section stays
   `available: false` until a db exists, so wiring is safe to land before the genome-wide
   build).

Rejected alternatives: (a) a `FinerAncestrySection` defined in `finer_ancestry.py` and
imported by `lineage.py`: the spec fixes the model in `lineage.py` (field names are S4's) and
`finer_ancestry.py` returns a plain dict from `compute()` so there is no import cycle;
(b) numpy in the scorer: the study measured pure Python at 0.17 s, not worth a runtime
import; (c) adding a `select` / 14-group path: closed by D23/D27; (d) editing
`specs/finer-ancestry/study.py` in place: the parity fixture records the prototype's sha256 and
the research evidence stays frozen, so the study is copied, not moved.

Every number the user sees comes from the db; the AST test (spec test 10) enforces it.

## 2. Steps

Run the test files named in each step's "Check". Commit boundaries follow the steps (the
implementer commits only when the user asks; the steps are the natural checkpoints, Rule 9).

### Step 1. Environment, baseline and config

Files: `mcp_server/config.py`.

1. **Create the environment** (outside the repo): `python3.12 -m venv
   <venv>`, where `<venv>` is a directory in the implementer's own scratch directory (outside
   the repo and the worktree; not a path inherited from the planning session), then
   `<venv>/bin/python -m pip install -r requirements.txt` from the worktree root. If either
   command fails (no Python 3.12, no network), **stop and report** the error; do not substitute
   another interpreter and do not claim any test result (Rule 11). All later commands use
   `<venv>/bin/python` (written `python` below). `bcftools`, `samtools`, `tabix` are on PATH
   (CI installs the same three packages; needed by `test_upload`/`test_e2e_ingest`).
2. Run the baseline exactly as CI does (`.github/workflows/tests.yml`):
   `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v` and
   `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py` (bare-function tests that `discover`
   does not collect). Record both pass counts and any pre-existing failure (reported, not fixed).
   Without `GENOSCOPE_USAGE_LOG=off` the suite writes `data/usage.jsonl`; never run without it.
3. Add `finer_ancestry_db_path()` next to `clinvar_db_path()`: `$FINER_ANCESTRY_DB`, else
   `data/finer_ancestry.db`, same docstring style ("Optional (section reports unavailable
   when absent)").

Check: baselines recorded; `python -c "from mcp_server import config; print(config.finer_ancestry_db_path())"`
prints `.../data/finer_ancestry.db`, and honours the env var.

### Step 2. `mcp_server/finer_ancestry.py`: constants, `classify`, `score`

Files: new `mcp_server/finer_ancestry.py`. Pure Python and `sqlite3`/`math`/`json`/`bisect`
only; no numpy, no `build_finer_ancestry` import (spec 14b checks the `ast` imports).

Contents of this step (the rest of the module comes in step 4):

- Constants, named so the AST rule (spec 5 "Rules", test 10) passes: `GROUP_THRESHOLD = 0.60`,
  `MIN_USABLE_FRACTION = 0.80`, `HARD_GROUP_FLOOR = 0.90`, `EPS = 1e-9`, `MIX_TOPN = 6`,
  `DISPLAY_PLACES = 3`, `MIXTURE_PLACES = 5`, `FRACTION_PLACES = 4`, `FIGURE_SCALE = 10`,
  `TOP_N_POPULATIONS = 3`, `PERCENT = 100`, `MAX_BIND_VARS = 900`, `AMERICAS_GROUP =
  "CLM+MXL+PEL+PUR"`, `SCHEMA_VERSION`. (`GAP_POPULATION` is defined once, in
  `build_finer_ancestry.py`, step 3; the reader reads the gap row from the db and never uses the
  constant.)
  No other float literal; no numeric literal in any assignment/keyword/dict key whose name
  matches `(?i)temper|admix|margin|accuracy|top1|(^|_)ci($|_)|calib|placed|flagged`.
- `POPULATION_DESCRIPTIONS` (26 phase 3 codes -> the project's verbatim sampling description) and
  `GROUP_LABELS` (the 13-row table of spec section 4, `group_id -> from-phrase`). The
  descriptions are transcribed once from `README_populations.md` and
  `phase3/20131219.populations.tsv` (URLs in a comment above the table). The implementer fetches
  those two files once with `curl` into the scratchpad (not the repo), transcribes, and diffs
  the 26 codes against the codes in `specs/finer-ancestry/results.json` `meta.pops`. If the
  network is unavailable the implementer stops and reports it (a hand-typed description from
  memory is not acceptable: they are quoted verbatim to users, D2).
- `classify(group_posteriors, margin_per_marker, admix_threshold, group_threshold)` ->
  `(outcome, group | None, flagged_reported)` in the exact 6.2 order: flag first
  (`margin > admix_threshold`, strict, unrounded), with the Americas exception (top group
  `AMERICAS_GROUP` and posterior `>= group_threshold` -> outcome `placed`-like answer with
  `flagged_reported=True`); else not placed if top posterior `< group_threshold`; else placed.
  Outcomes as strings `"placed" | "flagged" | "not_placed"`. Ties between groups broken by
  `group_id` order so it is deterministic.
- `score(dos, panel)`: moved from `specs/finer-ancestry/prototype_panel.py` (`score`, lines
  364-427) with spec 6.1's changes: unrounded outputs, returns `group`, `group_confidence`,
  `group_posteriors`, `nearest_populations` (sorted on unrounded posterior, ties by
  `populations.ord`), `between_or_outside_reference_groups`, `mixture_margin_per_marker`,
  `closest_two_population_mixture`; drops `group_label`, `confident`, `markers`; accepts `None`
  entries in `dos` (contribute nothing, margin divided by markers actually scored); tempering
  always applied from `panel["temper"]`; mixture search over the `MIX_TOPN` best populations.
  The `panel` argument is the in-memory structure the reader builds (step 4), with the same
  shape the prototype used (`populations`, `markers` rows carrying frequencies, `groups`,
  `temper`, thresholds).
- `gt_alt_copies` moved from the prototype (lines 319-330) unchanged.

**Test module created in this step.** New `tests/test_finer_ancestry.py` with: the module
docstring; environment hygiene (a base class saving/restoring `FINER_ANCESTRY_DB` and calling
`clear_panel_cache()` in `setUp`/`tearDown`; `clear_panel_cache` is added to the module as a
stub-free function in this step); the genome helper (an in-test `_write_genome`-style sqlite
builder copied in shape from `tests/test_lineage.py`, not imported across test modules, Rule 3);
and the plain-data fixture panel definition (10 populations in 6 groups: `FIN`, `JPT`,
`CHB+CHS`, `GWD`, `MSL`, `CLM+MXL+PEL+PUR`; a few hundred synthetic markers; `GWD`/`MSL` within
0.02 per marker; `FIN`/`GWD` well separated) as a Python structure that needs no db. The
db-writing fixture helper arrives in step 3. **numpy is never imported at the top of this
module** (see step 7).

**Parity fixture (test 14) is created here**, because it needs only `score`:
`tests/data/finer_ancestry_parity.json` is generated once by running
`specs/finer-ancestry/prototype_panel.py` `score` (pure Python) over the fixture panel and
several dosage vectors (pure, admixed, abstaining, at least one pure vector with a
rounded-score tie for positions 2-3), storing the prototype's rounded outputs, its rounded score
for every population, and the prototype file's sha256. The generation script lives in the
scratchpad and is not committed. The test loads the JSON and never imports from `specs/`.

Tests landing in this step: 14 (parity), 14b first two clauses (constant tables, `ast` import
check), the **`classify`/`score` unit cases only** of 3-6 and 6a first half (all 6.2
orderings, exact-at-threshold, Americas exception just above/below/at the threshold, `None`
entries equal to scoring the sub-panel), 7 last clause (tempering always on). The outcome
assertions of 3-6 (`status`, `status_reason`, three populations with labels, threshold read from
`meta` in a rebuilt db) need the step-3 db fixture and the step-4 reader and land in step 4.
Check: `python -m unittest tests.test_finer_ancestry`.

### Step 3. Builder core (no numpy, no network): `build_finer_ancestry.py` part 1

Files: new `build_finer_ancestry.py` at the repo root (style of `build_pop_freq.py`: module
docstring, argparse, prints what it did, non-zero exit on any failure, no silent skips).

Contents of this step:

- Constants: `SHIP_PARTITION = "refined13"`, `GAP_POPULATION = "JPT"`, `GROUP_THRESHOLD`,
  `MIN_USABLE_FRACTION` (imported from `mcp_server.finer_ancestry` so there is one definition),
  `MAF_MIN = 0.05`, `AF_PREFILTER = 0.02`, `R2_MAX = 0.1`, `SMOOTH = 1.0`, `FLOOR_TOLERANCE = 0.01`,
  `EPS = 1e-9`, `LD_WIN = 100`, `LD_STEP = 50`, `SPACING_BP = 1000`, `SEED = 20130502`,
  `DEFAULT_MARKERS = 20000`, `MAX_AUTOSOME = 22`, `FETCH_RETRIES = 1`, the `*_MIN_BYTES`
  sanity sizes, `DEFAULT_LD_REGIONS = <repo root>/ld_regions_price2008_grch37.txt`,
  `LD_REGIONS_REASON_NONE` text of spec section 5.
- `write_panel_db(path, *, populations, groups, markers, meta, group_accuracy,
  reference_gap_test)`: one transaction into `<path>.tmp`, `fsync`, `os.replace`, temp removed on
  any failure and the old file untouched. Tables exactly as spec section 4 (`meta`,
  `populations`, `groups`, `group_accuracy`, `reference_gap_test`, `markers` with
  `idx_markers_pos`). `populations.description` and `groups.label` are written only from
  `POPULATION_DESCRIPTIONS` and `GROUP_LABELS`; `ValueError` naming the code/id when absent.
  Refuses nothing about accuracy (D24) and applies no genome-wide gate (library function).
- `validate_results(results, *, markers, chroms, group_threshold, populations,
  allow_partial=False)`: the 22-autosome gate lives here (test 13 calls this function directly
  with and without `allow_partial`; the `write` CLI passes `--allow-partial` through). The CLI-side
  refusals of spec 5 "Rules": `ship_partition == "refined13"`; group list equals
  `GROUP_LABELS` keys; `meta.main_n == markers` (missing -> refuse); `meta.chroms` equals the
  chromosomes written; `shipped_rule` and `clustered_dropout` present (non-empty `schemes`);
  any group with `n_placed == 0` -> refuse naming the group; the reference-gap guard
  (`GAP_POPULATION` row exists, `n == n_samples`, `median_posterior >= group_threshold`, unrounded);
  all 22 autosomes unless `--allow-partial`. **No accuracy gate and no `GROUP_FLOOR`**; a warning
  is logged naming any group below 0.90 (`HARD_GROUP_FLOOR`) and the exit code stays zero.
- `results_to_db_inputs(results, ...)`: maps `results.json` to the table rows: `top1_all`,
  `ci_all_*`, `overall_accuracy`, `overall_ci_*` only from `confusion_groups_posterior`;
  `*_placed`, `n_flagged`, `n_flagged_reported`, `n_not_placed`, `n_correct_placed`,
  `overall_*placed*` only from `shipped_rule`; gap row from `leave_one_pop_out["JPT"]`
  (`nearest_called` = highest count in `nearest_calls` with ties by population code; its own
  single-population count; `flagged_n = round(flagged_by_rule * n)`); `temper =
  calibration_tempered.T_mean`; `admix_margin_threshold = admix_threshold_per_marker`;
  `clustered_dropout` copied with `rule_floor` computed by `rule_floor()`;
  `results_sha256` of the file bytes. Nothing taken from `candidate_partitions[...]` or
  `confusion_groups`. **D30 range (exact selection rule).** `meta.admix_xcont_backcross_min`
  and `meta.admix_xcont_backcross_max` are the minimum and maximum `flagged_by_rule` over exactly
  those `admix_sim` keys that (i) end in `:backcross` and (ii) whose two parent populations
  (the key's text before `:` split on `x`) have different `superpop` in the `populations` input
  (the same `(pop, superpop, n_samples)` rows the writer gets). F1 cells, same-group and
  same-continent backcross cells are excluded: in the five-chromosome `results.json` the
  selection is the six cross-continental backcross cells (CEUxCHB, CEUxYRI, YRIxCHB, CEUxGIH,
  TSIxGIH, IBSxYRI), which is where D12's 54-97% comes from; min/max over all 24 cells would
  give 1.1%-100%, which is wrong. The values are stored unrounded; nothing is hard-coded.
  `validate_results` refuses (naming the problem, no db) when `admix_sim` is absent, when the
  selected set is empty, when a parent code is missing from `populations`, or when a selected
  `flagged_by_rule` is outside [0, 1].
- `rule_floor(clustered_dropout, baseline_top1_placed)`: pure, per spec stage 3 edit 6
  (a)-(d): candidates `1 - f` for the six nominal fractions. The builder's top level is
  numpy-free and `finer_ancestry_study.DROPOUT_FRACTIONS` is only importable lazily, so the
  fractions are **derived from the per-fraction cells of `clustered_dropout.schemes` in
  `results.json`** (the set of fractions keyed in each floor scheme); `rule_floor` refuses
  (raises, so `write` exits non-zero with no db) when `contiguous_blocks` and `whole_chromosomes`
  carry different fraction sets or the set is not six values. There is no top-level study import
  and no second hand-typed tuple in the builder (test 13 case: mismatched sets refuse). Both `contiguous_blocks` and
  `whole_chromosomes` must qualify (`baseline - mean <= FLOOR_TOLERANCE + EPS`), lowest
  qualifying candidate, `None` if none, no interpolation.
- `read_ld_regions(path)` and `drop_ld_regions(markers, regions)` (pure; inclusive
  boundaries; refuses missing/non-`GRCh37` `# assembly:` header, chrom outside 1-22,
  start >= end).
- LD-setting derivation for `write`: read every `done.<c>.json`; all same non-`none` hash ->
  `price2008` / `not_applicable` / `""`; all `none` -> `none` / `unmeasured` /
  `LD_REGIONS_REASON_NONE`; any disagreement -> exit non-zero naming the chromosomes, no db.
- `render_measured_figures(db_path) -> str` and the `table` subcommand: refuses a db with fewer
  than 22 autosomes (raises; CLI exits non-zero with the doc unchanged); output starts with
  `<!-- measured-figures:results_sha256=<64 hex> -->`, then the per-group table (every group's
  `top1_placed`, 95% CI, placed fraction, `top1_all`, `n_flagged_reported`), overall figures, the
  D30 range (`meta.admix_xcont_backcross_min` / `_max`, with the note that it is an all-pairs
  upper bound on what the shipped rule detects), LD
  status, the clustered-dropout curve with `rule_floor` (or the sentence that the experiment
  did not support a value, D26). `table --doc` replaces exactly the text between the
  `<!-- measured-figures:begin -->` / `<!-- measured-figures:end -->` lines and fails if either
  marker is absent.
- argparse skeleton with the subcommands of spec 5 (`fetch`, `extract`, `build`, `measure`,
  `write`, `all`, `table`); there is no `select` subcommand and no `--partition` flag; `write`
  has no `--ld-regions` flag. The numpy/bcftools bodies arrive in step 8; until then
  `fetch`/`extract`/`build`/`measure` raise `NotImplementedError` behind the parser (replaced in
  step 8, and the static test fails if any such stub remains).

**Test additions in this step.** The `write_panel_db`-dependent fixture helper in
`tests/test_finer_ancestry.py` (builds the step-2 fixture panel, gap row `JPT` -> `CHB`, and a
synthetic `results.json` with distinct sentinels per source block, `top1_placed` values all above
0.90 unless a test is about the hard floor, only through `write_panel_db()`; a test that needs an
odd label/description edits the row with `sqlite3` afterwards). Every reader test in step 4 uses
it.
Check: run `python -m unittest tests.test_finer_ancestry`. Tests landing in this step, one entry
per test number, with the clauses that land here (everything else of that number lands where the
last column of the step-5 map says):

- 13 (pure/builder-library clauses only): writer determinism and atomic replace;
  `validate_results` refusals (including "does not refuse a group at 0.85" and the
  `allow_partial` gate called directly); `rule_floor` cases 1-6 and 3b on the six-point grid and
  the mismatched-fraction-set refusal; the D30-range cases of `results_to_db_inputs` (selection
  rule, the six cross-continental cells, and the `validate_results` refusals for absent
  `admix_sim`, empty selection, unknown parent code, out-of-range `flagged_by_rule`). Not here:
  the "(b) sentence" and five-chromosome caveat (step 4, need the reader), the static part (step
  7), 13b (step 8).
- 14b: the `write_panel_db` `ValueError` clauses. The sample-panel-file refusal is step 8.
- 15: writer-side clauses only (`results_to_db_inputs` / db row sentinels per source block). The
  7.1(c) sentence and caveat-8 lines are step 4.
- 17 (functions on files and dbs, no CLI, no network): `read_ld_regions` / `drop_ld_regions`
  (boundaries, header refusals); the `done.<c>.json` LD-setting derivation function on fake
  `done` files (all-same hash, all `none`, disagreement refusal naming the chromosomes);
  `render_measured_figures` and the `table` subcommand's underlying function (fewer-than-22
  refusal, sha header, marker replacement and missing-marker failure, and the D30 sentinel
  assertion on the generated region). Not here: caveat 5 and `provenance.ld_effect` /
  `ld_regions_reason` read-out (step 4); the argparse-level LD tie between `extract` and `write`
  (step 8); committed-doc assertions (step 9).

### Step 4. `finer_ancestry.py`: reader, outcome layer, wording, `compute`

Files: `mcp_server/finer_ancestry.py` (extends step 2); `mcp_server/lineage.py` and
`tests/test_lineage.py` (model-field edit only, first action below).

- **First action: model fields (so every test of this step measures the real model).**
  `_Section`/`FinerAncestrySection` set no `model_config`, so pydantic would silently drop
  unknown keys of `compute()`; tests 11 and 12 (defined on `model_dump_json()`) and the forbidden-
  content walk would be vacuous without the fields. Before anything else in this step:
  (1) define `FinerAccuracy` and `FinerProvenance` (pydantic models) in `finer_ancestry.py`
  (a stub-free definition with the spec field lists; `decide` fills them later in this step);
  (2) in `lineage.py` add the new fields to `FinerAncestrySection` (spec section 3, all
  defaulting to null/empty), import `FinerAccuracy`, `FinerProvenance` from `finer_ancestry`
  (no cycle: `finer_ancestry` never imports `lineage`), and add the D12
  `Field(description=...)` on `between_or_outside_reference_groups` ("false means the
  between/outside rule did not fire; it does not mean the genome is unadmixed...");
  (3) in `tests/test_lineage.py` rewrite the field-set half of
  `test_finer_ancestry_is_reserved_with_the_d7_sentence` now, because its exact
  `set(f.model_dump())` assertion breaks the moment fields are added: assert the S4 set plus the
  new names, new fields at defaults, and keep the D7 `reason` assertion unchanged (the stub
  `_section_finer_ancestry` and `FINER_ANCESTRY_REASON` still exist until step 6);
  (4) run `python -m unittest tests.test_lineage` green. All size and forbidden-content tests of
  this step (8c, 11, 12, 19, D30) build the section as
  `FinerAncestrySection(**compute(...))` / `FinerAncestrySection(**worst_case_fields())` and use
  `model_dump_json()`; none serialises the raw dict.
- Wording constants exactly as spec section 7 (`A_PREFIX`, `A_SUFFIX`, the four outcome clauses,
  `B_REGIONS` naming the six regions, the gap-sentence template, the general and figure
  sentences of 7.1(c), cannot-separate, Americas, withheld-group, flagged-Americas,
  `GROUP_ACCURACY_LINE`, the seven caveat templates with both texts of caveat 6, the rule-3
  sentence, `REASON_NOT_INSTALLED`, `REASON_NO_GAP_TEST`, `HARD_FLOOR_REASON`, the other fixed
  unavailable reasons). Accuracy rendering helpers: `f"{PERCENT * x:.1f}%"`, CI form,
  `min_usable_fraction` as `f"{x:.2f}"`, hard-floor figure truncated with
  `floor(PERCENT * x * FIGURE_SCALE) / FIGURE_SCALE`.
- **D30 (binding, not written out in spec 7).** When `between_or_outside_reference_groups` is
  false on a response with `available: true` (placed, placed-Americas and not placed), the
  response must say in user-visible text that recent mixed ancestry is often but not always
  detected, with the measured range, and a test asserts it whenever the flag is false. The spec
  (6.3 "silence" paragraph, 7.2a, 7.4) predates D30, so the plan adds one `statements` unit, the
  **qualifier Q**, and records the spec changes as an amendment forced by D30 (list below).
  - **Text (template constant `ADMIX_QUALIFIER`).** "The check for a genome that sits between
    reference groups does not catch every recently mixed genome: in simulated genomes with one
    grandparent from a different continental region, that check flagged at most {lo} to {hi} out
    of every hundred." with `{lo}`/`{hi}` from the two `meta` keys of step 3, rendered
    `f"{round(PERCENT * x)}"` (integers, **no `%` character**; D30's "measured range" is
    satisfied by the numbers, the basis is named in the sentence). **The template contains no
    digit**: "hundred" is spelled out, so the only digit runs in Q are the two rendered integers
    and the 7.4 step 3(ii) amendment below (which adds exactly those two integers to the allowed
    runs) is sufficient; no literal `100` is added to any allowed list. Using `out of every
    hundred` rather than `%` means the three-place `%` allowance of spec 7 and 7.4 steps 1(1) and 2 stays
    exactly as written and no `%` rule is loosened. It contains none of the 7.4 forbidden words or
    phrases ("not admixed", "reliably", "no mixture", "percent", ...); a test asserts this.
  - **Basis, stated in the sentence and the doc.** The study computes `admix_sim` with the
    all-pairs search (`margins(G, f)`, `topn=None`, 325 pairs), whereas the shipped rule searches
    the top six. The figures are therefore an **upper bound** on what the shipped rule detects,
    exactly as the spec words `reference_gap_test.flagged_n` ("at most"). Hence "at most" in the
    sentence and `FINER_ANCESTRY_DATA.md`. The plan chooses this over adding a top-six
    recomputation to the promoted study: step 7 stays exactly the seven spec edits and nothing
    else, and the claim is never "the shipped rule detected". (Option: see OPEN QUESTION 1.)
  - **Exact position and resulting lists.** Q is inserted immediately after element 4 (the figure
    sentence) when element 4 exists, else immediately after element 3, and before the cannot-
    separate and Americas elements. It is absent whenever the flag is true. Numbering of 7.2a
    otherwise unchanged. Exact lists and lengths: **placed, single-member group**: 1, 2, 3, 4, Q
    (5); **placed, multi-member group**: 1, 2, 3, 4, Q, 5 (6); **placed-Americas** (flag false;
    four-member group): 1, 2, 3, 4, Q, 5, 6 (7); **not placed**: 1, 2, 3, Q (4);
    flagged-Americas (flag true): 1, 2, 3, 4, 5, 6, 7 (7, no Q); between or outside (flag true):
    1, 2, 3, 7 (4, no Q).
  - **Every place the spec is amended (same commit as step 4; step 9 edits the spec file):**
    spec section 4 `meta` required keys (the two new keys); section 5 `results_to_db_inputs` /
    "Rules" (selection rule and refusals); section 6.3 "silence" paragraph (replaced: the field
    is still documented as "does not mean unadmixed", and now a qualifier sentence accompanies the
    false case) and the `statements` row; section 7 "Accuracy rendering" paragraph (adds the
    integer-out-of-100 form used only by Q; `%` allowance unchanged); 7.2a table and outcome
    lists (Q and the lengths above); 7.4 step 3(ii) (the substituted-value list gains the two
    rendered integers of Q and nothing else, the template having no digit; step 1(1) exempt list and step 2 `%` clause are **not** changed);
    section 9 worst case (the longest list becomes the larger of placed-Americas-with-Q and
    flagged-Americas); section 11 test 8c lengths (5, 6, 7, 7, 4, 4), test 11 (walk covers Q; a
    positive control injects a `%` into Q's rendered text and must fail, and one replaces Q's
    digits with a value not substituted and must fail; plus a case with sentinel `meta` values
    rendering e.g. 54 and 97, so neither `{lo}` nor `{hi}` is 100, which must pass, and a case
    where `{hi}` renders 100, which must also pass), test 12 (size over both 7-element
    lists), and a new test D30 below. Test 8c asserts the exact list per outcome.
  - **D30 test.** For every outcome with the flag false (placed single, placed multi,
    placed-Americas, not placed) `statements` contains `ADMIX_QUALIFIER` rendered with the db's
    two meta values at its exact position; for flagged-Americas and between-or-outside it does
    not. Changing the sentinel `meta` values in a rebuilt db changes the rendered integers.
- `worst_case_fields()` takes the **maximum serialised length over both candidates**: the
  placed-Americas section with Q (and the placed-Americas caveats) and the flagged-Americas
  section (7 elements incl. the flagged-Americas sentence duplicating `status_reason`); it does
  not assume the flagged-Americas outcome is the longer.
- DB reader: `os.path.exists` check before `config.catalog_sig` (spec 6 preamble), then
  read-only open (`mode=ro` URI), per-`catalog_sig` in-process cache with
  `clear_panel_cache()`; validation of `schema_version`, every required `meta` key, the
  gap-test row and its descriptions, null/zero `group_accuracy`, and the hard floor (unrounded,
  strict `<`, lowest group, ties by `group_id`).
- `read_genome(gn, markers, has_track)`: moved from the prototype (lines 332-362) and rewritten
  for spec 6.1: chunked `chrom IN (bare, 'chr'+bare) AND pos = ?` lookups through
  `idx_variants_pos` with `MAX_BIND_VARS`, missed vs 0-copy rule, track via
  `tools._build_callable_lookup(gn)` scanned exactly once per call, panel chroms through
  `tools._norm_chrom`, no per-marker query touching `callable_regions`, no-call or
  wrong-allele rows -> missed.
- `decide(scored, meta)`: calls `classify`, builds the output dict per the 6.3 table (all six
  columns), statements per 7.2a, caveats per 7.3 including the 13 caveat-8 lines, `accuracy`
  (`FinerAccuracy`), `provenance` (`FinerProvenance`), `accuracy_note`. `FinerAccuracy` and
  `FinerProvenance` are the pydantic models defined in the first action above (pydantic is a runtime dependency already).
- `compute(gn, *, looks_wgs, has_track) -> dict`: returns exactly the `FinerAncestrySection`
  field names (a constant list `SECTION_FIELDS` the test compares against); never raises for the
  rule-1 causes; usable-fraction floor returns ints for `markers_*` only; one
  `genoscope.finer_ancestry` info log line (outcome, used/missed, elapsed ms; no genotype, no
  path).
- `FINER_SECTION_MAX_CHARS = 8000` (provisional) and `worst_case_fields()` built from
  `GROUP_LABELS` and `POPULATION_DESCRIPTIONS` only (no db, no builder): longest label, three
  longest descriptions, every caveat including 13 maximal-width lines and the longer caveat-6
  text, every statement of the longer of the two 7-element lists (taken as the maximum of the two
  candidate sections, see the D30 bullet). Test 12 measures the real maximum and, if above
  8,000, the constant is set from the measurement (rounded up with headroom) and the step-6 D15
  test constant is raised with it; mandatory wording is never trimmed (D2, D24).

Check: the outcome assertions of 3-6 (`status`, `status_reason`, three populations with labels,
threshold read from `meta` in a rebuilt db), the reader-output clauses deferred from step 3 (test
15's 7.1(c) sentence and caveat-8 lines, test 17's caveat 5 and `provenance.ld_effect` /
`ld_regions_reason`, test 13's five-chromosome caveat), tests 1 (without its S4-hook and
`lineage`-side-fields-untouched clauses, which land in step 6), 1a, 2, 6a second half, 7, 8, 8b, 8c, 9, 10 (both halves: first, changing a
`top1_placed` sentinel in a rebuilt db changes the output; second, the AST no-hand-typed-numbers
rule over `build_finer_ancestry.py` and `mcp_server/finer_ancestry.py`, with its negative case and
positive control on the regex: `MARGIN_PLACES` matches, every named constant does not; rerun
after step 8 for the builder's final text), 11, 12 (size part), 16, 19, 13's "(b) sentence"
part, plus the D30 test. Timing parts of test 12 land here too (cold and warm
under 2 s on a 20,000-marker synthetic panel plus 200,000-interval track, counting wrapper for
the single scan). `python -m unittest tests.test_finer_ancestry`. Test 12 fixes
`FINER_SECTION_MAX_CHARS` here; **step 6 follows directly and its first action is the D15 test
(see step 6)**, so the sizing question is settled before anything else is built.

### Step 5. Test landing map and gap check

No new files. The test module and fixtures now exist (steps 2-3); this step only verifies
coverage due so far. Landing map by step (spec section 11 numbers): step 2: `classify`/`score` unit cases of 3-6,
6a first half, 7 last clause, 14, 14b (constants, imports); step 3: 13 (writer/validator
clauses), 14b (writer), 15 (writer-side), 17 (db/builder-side, non-network parts), D30-range
tests; step 4: 3-6 outcome assertions, 1 (reader part), 1a, 2, 6a second half, 7, 8, 8b, 8c, 9,
10, 11, 12, 16, 19, 13 "(b) sentence" and five-chromosome caveat, 15 reader-output clauses, 17
reader-output clauses, D30; step 6: test 1's S4-hook and `lineage`-side-fields-untouched
clauses; step 7: 18 and the static part of 13; step 8: 13b, 17 (CLI/LD tie), the
builder behaviours listed there (17's argparse-level LD tie is the only 17 clause here); step 9: 17
committed-doc assertions. Gap check for this step: grep the test module for only the tests due by
step 4 (2, 3-5, 6, 6a, 7, 8, 8b, 8c, 9, 10, 11, 12, 14, 14b, 15, 16, 19, D30, 1 reader part, 1a,
and the step-3 clauses of 13 and 17) and fail the step if any is missing; the rest (1 hook
clauses, 13 static part, 13b, 17 CLI and doc clauses, 18) are checked in step 10, which repeats
the grep for every number 1-19 plus 1a, 6a, 8b, 8c, 13b, 14b and D30.
Check: `python -m unittest tests.test_finer_ancestry`.

### Step 6. Wire into `lineage.py` and fix the S4 tests

Files: `mcp_server/lineage.py`, `tests/test_lineage.py`.

`lineage.py` (edits by symbol, not line number):

- (The new `FinerAncestrySection` fields, the `FinerAccuracy` / `FinerProvenance` import and the
  D12 `Field(description=...)` were already added at the start of step 4; not repeated here.)
- Replace the `_section_finer_ancestry` body with the one-line `compute()` call; delete
  `FINER_ANCESTRY_REASON`; reword the section comment from "reserved" to "finer ancestry".
- Docstring: replace the "reserved, not built yet." line with one of at most about 220
  characters (group of 1000 Genomes reference samples closest to the genome, a similarity
  statement not a nationality, can refuse); update the module docstring's "reserved
  finer-ancestry slot" phrase. Verify the whitespace-normalised docstring stays <= 1,500
  (`tests/test_steering_text.py`).
- Constraint: `FINER_ANCESTRY_DB` is read only through `config.finer_ancestry_db_path()` inside
  `compute`, never in `lineage.py`.

`tests/test_lineage.py` (only these):

- `_Base.setUp`: add `FINER_ANCESTRY_DB` to the saved-keys tuple and set it to a path that does
  not exist; `tearDown` already restores by loop.
- Finish `test_finer_ancestry_is_reserved_with_the_d7_sentence` (its field-set half was
  rewritten in step 4): now that `compute()` is wired, make it the "no panel installed" version
  (`reason == finer_ancestry.REASON_NOT_INSTALLED`), and delete the class attribute `D7_REASON`.
- `test_no_aggregate_or_forbidden_word_in_the_shipped_panel_or_refusals`: replace the
  `L.FINER_ANCESTRY_REASON` entry in `refusals` with `REASON_NOT_INSTALLED`, `REASON_NO_GAP_TEST`
  and the other fixed unavailable reasons (not `HARD_FLOOR_REASON`, covered by test 11).
- **Order inside this step.** The model fields already exist (step 4). Do this D15
  test edit first, and run `python -m unittest tests.test_lineage` immediately, before any other
  work, with `FINER_SECTION_MAX_CHARS` as fixed by step 4's test 12. With the model fields in place `base` already
  contains the maximal finer section and the unchanged room assertion
  `base + FUTURE_SECTION_CHARS + item_max <= budget` adds another 8,000 on top, and the D30
  qualifier makes the section longer; this could not be measured at plan time. **If the room
  assertion fails, stop and report the printed sizes (non-sheddable base, maternal, paternal,
  archaic frame, largest archaic item, room left, `FINER_SECTION_MAX_CHARS`) to the owner. Do not
  change `config.max_response_chars`, any lineage code, the assertion, or the mandatory
  wording.** The other edits of this step proceed only after the owner answers.
- `test_worst_case_response_fits_the_budget`, exactly the three edits of spec section 12 "The D15
  test": (1) `finer_ancestry=` the `FinerAncestrySection(**finer_ancestry.worst_case_fields())`;
  (2) `assertLessEqual(finer_ancestry.FINER_SECTION_MAX_CHARS, self.FUTURE_SECTION_CHARS)`;
  (3) after `_enforce_budget`, assert the finer section is intact and shed items are named in
  `notes`. The implementer copies the test's printed "worst-case lineage response" line
  (non-sheddable base, maternal, paternal, archaic frame, largest archaic item, room left) into
  the commit message; these are measured, not specified (D29).
- `test_one_section_raising_never_fails_the_tool` and the 13-archaic-item tests are untouched.
- Edit `specs/lineage/spec.md`: the "Section 4: finer ancestry (reserved)" heading and the
  other passages found by searching `reserved` / `finer` become "filled by S4b, see
  `specs/finer-ancestry/spec.md`"; the exhaustive list of fields set when a section is
  unavailable (near the text "this list is exhaustive") gains the `finer_ancestry`
  `markers_in_panel`, `markers_used`, `markers_missed` entry for the usable-floor cause.

Check: `python -m unittest tests.test_lineage tests.test_steering_text tests.test_finer_ancestry`
(test 1's "through the S4 hook" and "`lineage`-side fields untouched" clauses land here, in
`tests/test_finer_ancestry.py`, now that the wiring exists);
then `python -c "import mcp_server.lineage, mcp_server.finer_ancestry"` and a fresh-interpreter
test that imports `finer_ancestry` first (no cycle, spec 6.1); the pass count is the baseline
from step 1 plus the new tests, with the same tests replaced one for one.

### Step 7. `finer_ancestry_study.py` (promoted study)

Files: new `finer_ancestry_study.py` at the repo root, copied from
`specs/finer-ancestry/study.py` (which, with `prototype_panel.py` and `results.json`, is left
byte-identical).

Apply exactly the seven edits of spec stage 3 and nothing else (no top-six recomputation of
`admix_sim`; the D30 sentence is worded as an upper bound instead, step 4):

1. Parameterise `CHROMS`, work dir, `MAIN_N` (from `--markers`, `MARKER_COUNTS` = `[MAIN_N]`),
   `SHIP_PARTITION = "refined13"`; replace the `sys.argv` and `os.environ.get` reads at the top
   with an explicit `main(args)` entry point the builder calls (the module is importable with no
   side effects, which test 18 requires).
2. Record `meta.main_n`, `meta.marker_counts`, `meta.peak_rss_mb`, `meta.stage_seconds`.
3. `shipped_rule(group_posteriors, margins_per_marker, true_groups, admix_threshold,
   group_threshold)` pure function using `classify`/`AMERICAS_GROUP` imported from
   `mcp_server.finer_ancestry`, new `results["shipped_rule"]` block (per group and `overall`,
   Wilson CI via the study's `wilson`), per-marker top-six margin divided by the fold-mean `nmk`,
   `T_mean` tempering, aggregation by TRUE group with the Americas-exception rule.
4. Reduced-pool bookkeeping; remove the "panel that would ship" block (study lines 564-594,
   including `panel_<n>.json` and the `gzip` shell-out) so there is no `ship_panel` key.
5. `read_alleles(work, chroms)` (first four columns) and `read_sample_panel(path)`; remove the
   `{WORK}/panel.tsv` lookup and the five-column `split`.
6. Clustered-dropout experiment: `DROPOUT_FRACTIONS = (0.05 ... 0.30)`, schemes
   `contiguous_blocks`, `whole_chromosomes`, `random`, 20 repetitions, `SEED`-derived generator
   seeded by `(scheme, f, repetition, fold)`, independent draw per fold on that fold's own
   selected markers, cell function recomputes likelihoods, tempered posteriors, group
   posteriors and the top-six margin on the remaining markers and divides by the number of
   markers remaining. The existing `missingness` block is kept unchanged.
7. Single partition: `CANDIDATES` reduced to `refined13`; remove `snp2pop10`, `refined12`,
   `refined14_ea`, `refined14`, `superpop5`, `derived`, `derive()`, `merge_log`, `cuts`,
   `chosen_cut`, `chosen_ng`, `GROUP_BAR`, `derived_groups`, `partition_marker_curve`, and the
   leave-one-fold-out stability block with its `res[...]` assignment and `log` lines;
   `chosen_groups` assigned from `CANDIDATES["refined13"]`; `SHIP_PARTITION` constant, no
   environment read. (D29's "derive() removal versus the leave-one-fold-out block" is resolved by
   edit 7e: both go; the plan adds a static `ast` check that no remaining line reads the removed
   names.)

Check: tests 18 (a)-(d) and the static part of 13 (`CANDIDATES` has one key, no `refined14`,
`GROUP_BAR`, `merge_log`, `partition_marker_curve`, `derive(`, `derived_groups`, `chosen_cut`,
`chosen_ng`, `group_stability_leave_one_fold_out`, no `os.environ` read for the partition). These
tests need numpy. Real basis: no file under `tests/` imports numpy today (grep is empty);
numpy is in `requirements.txt` for the offline builders and CI installs `requirements.txt`, so
a missing numpy must **fail** loudly, not skip (Rule 11). The `import numpy` (and the
`finer_ancestry_study` import) lives **inside the study test class** (`setUpClass` or the test
body), never at module top, so a missing numpy cannot take down the runtime tests in the same
module and the tests of `mcp_server/finer_ancestry.py` and the numpy-free builder parts stay
numpy-free. Because `measure` needs real extracted data and is
not hermetic, the implementer **also runs it once end to end on a small `--chroms` subset**
(for example chromosome 22 only, using the local `bcftools`/`tabix` and a downloaded chr22 VCF
of about 200 MB), with `--work` pointing at a directory in the implementer's scratch space
**outside the worktree** so the VCF and `.npy` files can never appear in `git status` to catch any leftover `NameError`, and records that run (command, elapsed,
result keys present) in the commit message. If the network or disk is unavailable this is
reported as **not run**, never as passed (Rule 11).

### Step 8. Builder pipeline: fetch, extract, build, measure, write, all

Files: `build_finer_ancestry.py` (replaces the step-3 stubs); `ld_regions_price2008_grch37.txt`
(if obtainable).

- `fetch`: `urllib` download to `name.part`, rename on success, md5 check against the
  `*.md5` beside each VCF, size/line-count and `tabix`/header sanity for mask and panel file,
  one retry, `.part` removed on failure, pre-staged valid files reused. Downloader and
  subprocess runner are injectable parameters so test 13b needs no network.
- `extract`: per autosome in the spec order (a)-(f); promote the bcftools pipeline from
  `prototype_panel.py` `cmd_extract` (lines 92-160), with the prefilter in the bcftools
  expression, duplicate-position drop, spacing thinning, `drop_ld_regions`, MAF filter, LD
  prune (window 100, step 50, r2 < 0.1) over all samples, save the four per-chromosome files
  `h0.<c>.npy`, `h1.<c>.npy`, `pos.<c>.npy`, `alleles.<c>.tsv` (exactly four tab-separated
  columns), then `done.<c>.json` last; `samples.txt` (VCF sample order) is written **once per
  run**, not per chromosome (together: the five files of the file contract). Resume rule: skip only if every listed file matches size and sha256 and parameters
  (including the regions hash) equal. LD regions: default `DEFAULT_LD_REGIONS` when it exists;
  absent and no flag -> exit non-zero before any work naming `--ld-regions none`.
- `build`: pool the pruned chromosomes, call `finer_ancestry_study.select_markers` with the
  study's signature on an all-true pruned mask (no second `maf`/`ld_prune`), compute shipped
  frequencies (Laplace smoothing, rounded to 4 places), write `shipped_panel.json`.
- `measure`: call the promoted study, write `results.json`, log peak RSS and elapsed time per
  stage into `meta`.
- `write`: `validate_results`, derive the LD setting from `done.<c>.json`, `write_panel_db`
  to `--out` (default `config.finer_ancestry_db_path()`), `--allow-partial` for fewer than 22
  autosomes. `all` chains the five stages and stops at the first failure.
- `ld_regions_price2008_grch37.txt` (D10, spec 5 "Long-range LD"): try to obtain Table 1 of
  Price et al. 2008 (AJHG, PMID 18606306) from the paper itself (publisher or PMC full text via
  `curl`), establish the paper's source assembly **from the paper**, lift once to GRCh37 with
  `pyliftover` and the UCSC chain, header lines `# assembly: GRCh37`, `# source_assembly: ...`,
  chain name. Time-box this at one attempt per source. If the primary table or its assembly
  cannot be established, do **not** create the file; instead edit spec 5's long-range-LD
  paragraph to say the file was not produced and why, record it in the commit message and in
  the prose of `FINER_ANCESTRY_DATA.md`, and keep the builder default behaviour (the owner
  passes `--ld-regions none`, D17: effect `unmeasured`).

Further spec 5 behaviours that must not be missed, each with its covering test (all in
`tests/test_finer_ancestry.py`, hermetic, injected downloader/runner):

- `extract` downloads a chromosome's VCF itself when absent (the same code as `fetch`) and
  deletes it after success unless `--keep-vcf` (13b: VCF absent triggers the injected downloader
  once; present after run only with `--keep-vcf`; not deleted on failure).
- `samples.txt` written once per run (13b: two chromosomes, one write; content equals the fake VCF
  sample order).
- `build`, `measure` and `write` take `--sample-panel`, default `{work}/dl/<panel file name>`
  (13b/17: parser defaults and an explicit path reaching the study's `read_sample_panel`).
- `build` asserts `AMERICAS_GROUP` is a group of the shipped partition (`refined13`) and exits
  non-zero otherwise (test 5/13: patch `AMERICAS_GROUP` to an absent id, expect a refusal).
- The writer path refuses a **sample-panel file** containing a population code absent from
  `POPULATION_DESCRIPTIONS`, naming the code (test 14b last clause). This is a check on the panel
  file at `build`/`write`, distinct from `write_panel_db`'s `ValueError` on its inputs.

Check: tests 13b (hermetic CLI: md5 mismatch leaves no `.part`; resume skip/redo cases;
failure at chromosome 3 leaves 1-2 reusable; changed `--ld-regions` invalidates all) and 17
(argparse-level clauses only: the LD tie between `extract` and `write` through the CLI with injected downloader/runner, default resolution with `DEFAULT_LD_REGIONS`
monkeypatched, `write --ld-regions F` rejected by argparse), using fake extract outputs written
in the `extract` file format. `python build_finer_ancestry.py --help` lists exactly the seven
subcommands. No stub remains (test asserts no `NotImplementedError` in the builder).

### Step 9. Documentation

Files: `mcp_server/FINER_ANCESTRY_DATA.md` (new), `DEPLOY.md`, `specs/mcp.spec.md`,
`specs/lineage/spec.md` (edits in step 6), `specs/finer-ancestry/spec.md` (the D30 amendment of
step 4 only, including the spec section 10 amendment list: the generated measured-figures region
renders the D30 range from the two `meta` keys with its all-pairs upper-bound note, and the prose
outside the markers explains the basis in words only; test 17's doc-generator part gains a
sentinel assertion that a rebuilt db with distinct `admix_xcont_backcross_min/max` sentinels
makes `render_measured_figures` output contain both rendered values and the upper-bound note, and
that the committed doc's prose outside the markers contains neither).

- `FINER_ANCESTRY_DATA.md` in the style of `mcp_server/PGX_DATA.md`: sources and URLs, release,
  licence and attribution (research section 9), what the db holds, how and where it is built
  (not on Fly, about 20 GB free, 14.4 GiB, 3-6 hours), the 13 groups with the D23 outcome in
  words and **no number**, the D30 basis explained **in words only** (the range is measured on
  cross-continental backcross simulations with the all-pairs search, so it is an upper bound; no
  figure, no `%`, no digit run for it outside the markers; the numbers live only in the generated
  region), the D12 reading of `between_or_outside_reference_groups: false`,
  the callable-track scan time (**"not measured"** unless a real genome with a
  `callable_regions` table is available in the batch; a synthetic-track number is never
  substituted), the LD status sentence if the primary table was not obtained, and the
  generated region: `<!-- measured-figures:begin -->`, sentinel
  `<!-- measured-figures:state=no-data-file -->`, one sentence that no data file ships and no
  figure is available (no `%`, no digit), `<!-- measured-figures:end -->`. The prose outside
  contains none of `92.6`, `92.9`, `0.059` and no `%` (D20, D25). Add the committed-doc
  assertions of test 17 now (D31: keyed on the sentinel, not on absence of digits).
- `DEPLOY.md`: "Finer-ancestry reference panel" paragraph after the ClinVar block with the
  build command (`python build_finer_ancestry.py all --work <dir>`), `gzip -k`, sftp `put`,
  `gunzip`, `fly machine restart` (spec section 9).
- `specs/mcp.spec.md`: the `lineage` entry (S4 is merged, so edit it in place): replace
  "`finer_ancestry` (reserved, always unavailable)" with the section contract (statuses,
  abstention, flag, mandatory wording, unavailable until the db is seeded); add
  `finer_ancestry.py`, `build_finer_ancestry.py`, `finer_ancestry_study.py`,
  `FINER_ANCESTRY_DATA.md` to the section 5 layout and `FINER_ANCESTRY_DB` to the section 14
  table. No change to section 10 (S8). `specs/mcp.spec.md` section 8 lists the data files of
  `lineage`: add the db there, not in a new subsection (that fallback was for an unmerged S4).

### Step 10. Final pass

- Full gap check: grep `tests/test_finer_ancestry.py` (and `tests/test_lineage.py` for the D15
  edits) for every spec section 11 number 1-19 plus 1a, 6a, 8b, 8c, 13b, 14b and the D30 test, and
  fail the step if any is missing or any clause named in the step-5 map has not landed.
- Full suite in the step-1 environment, exactly as CI: `GENOSCOPE_USAGE_LOG=off python -m
  unittest discover -s tests -v` and `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py`;
  compare to the step-1 baselines plus the new tests and confirm no test is skipped silently
  (Rule 11).
- Grep checks: `92.6`, `92.9`, `0.059` appear only with the pool note (spec 10 D25) in any file or
  commit message; no `refined14` string in the shipped path; no hand-typed accuracy number
  (test 10).
- `git status` shows no `data/finer_ancestry.db` and nothing under `specs/finer-ancestry/`
  modified except `plan.md` and the D30 amendment.

## 3. Testing

Existing coverage: `tests/test_lineage.py` (section wiring, budget, archaic shedding),
`tests/test_steering_text.py` (docstring bound, instruction substance). These must stay green
with exactly the edits of step 6.

New: `tests/test_finer_ancestry.py` covering spec section 11 tests 1, 1a, 2-9, 8b, 8c, 10-19 and
the D30 test; `tests/data/finer_ancestry_parity.json` for test 14. Hermetic: no network, no
bcftools, no 1000 Genomes data; the study and builder-CLI tests use hand-built inputs and
fake extract outputs. Each test names the behaviour it protects (Rule 8); positive controls
exist for the forbidden-word walk (test 11), the AST rule (test 10) and the timing assertion's
counting wrapper (test 12).

Commands (from the repo root, step-1 venv):

```
python -m unittest tests.test_finer_ancestry
python -m unittest tests.test_lineage tests.test_steering_text tests.test_finer_ancestry
GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v     # full suite, final pass (as CI)
GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py                # standalone runner, as CI
python -c "import mcp_server.lineage, mcp_server.finer_ancestry"
python build_finer_ancestry.py --help
```

## 4. Verification (end to end)

1. Hermetic: build a small panel db with `write_panel_db` into a temp dir, point
   `FINER_ANCESTRY_DB` at it and `GENOME_DB` at a synthetic genome, call
   `lineage._lineage(None)` and read `finer_ancestry`: each of the five outcomes (placed,
   flagged-Americas, between or outside, not placed, unavailable) renders its 6.3 column and
   its 7.2a statements. Unset the env var: `reason == REASON_NOT_INSTALLED` and the other three
   sections are unchanged (compared field by field against a run without the module).
2. Through the MCP layer (existing `test_no_genome_is_a_structured_error_through_the_mcp_layer`
   path) the tool's `structuredContent` contains `finer_ancestry` with the new fields.
3. Small real run (best effort, reported as not run if impossible): `python
   build_finer_ancestry.py all --work <dir> --chroms 22 --markers 2000 --ld-regions none`
   (`<dir>` outside the worktree, in scratch space),
   then `write --allow-partial --out <tmp>` to a temp path (never to `data/`), call
   `compute` against any local whole-genome result db, confirm under 2 s and a plausible group.
   That db has `chroms = 22`, so the five-chromosome caveat appears and `table` refuses it
   (the D20 guard is thereby exercised for real).
4. The genome-wide build itself is **not** run (D7, D14); the owner names the machine. After it
   runs: `python build_finer_ancestry.py all --work <dir>` (`<dir>` outside the worktree), `table`, commit the doc region,
   seed per `DEPLOY.md`, set `MIN_USABLE_FRACTION` from `meta.clustered_dropout.rule_floor` in a
   one-line follow-up commit with its caveat-6 rewording and test (D16, D21, D26).

## 5. Risks

- **Spec size and drift.** The spec is long and quotes another stream's code; D29 froze it.
  Mitigation: step 0 re-derived those facts; the D15 test prints measured sizes instead of
  pinning them; any lineage change that lands before this one merges is handled by re-running
  step 0.
- **D30 vs the spec's "silence" rule (section 6.3) and test 11.** D30 is binding and later than
  the spec text. The plan adds one statement unit and amends every spec place listed in step 4;
  the qualifier avoids `%` so the `%` allowance is untouched. The range is selected only from
  cross-continental backcross cells (a same-continent cell at 1.1% must not set the low end,
  tested with a low sentinel), and is worded "at most" because `admix_sim` uses the all-pairs
  search. If `results.json` lacks the cells the writer refuses.
- **No verified descriptions without network.** Step 2 stops rather than guessing.
- **No environment on this machine.** Step 1 builds a venv from `requirements.txt`; failure there
  stops the work. The implementer states the exact interpreter and versions in the commit message.
- **Study edits break `measure`, which is not hermetic.** Mitigated by the one-chromosome run
  of step 7 and by `ast` checks for the removed names. A leftover `NameError` would otherwise
  surface hours into the owner's genome-wide build.
- **Timing budget.** 2 s asserted cold and warm on a synthetic fixture; the real-track scan
  cost is recorded as "not measured" if no real genome is available. A scan over 1 s on a real
  track is reported to the owner as a finding (spec 6.1), not worked around.
- **Size budget.** `FINER_SECTION_MAX_CHARS = 8000` is provisional and the D30 sentence adds to
  the worst case; test 12 measures it, and a rise propagates to `FUTURE_SECTION_CHARS` in the
  lineage test. If the lineage worst case then no longer fits 50,000, that signals the budget
  question, never a reason to trim wording (D2, D24).
- **Wrong figure quoted.** The three accuracy sources (`confusion_groups_posterior`,
  `shipped_rule`, mapped blocks) are separated by test 15 with distinct sentinels.
- **Premature publication of five-chromosome figures.** `table` and the doc guard (D20, D31) plus
  the grep in step 10.
- **Deploy.** No Dockerfile change; the db is seeded by hand. Until seeded, the section reports
  unavailable, which `lineage()` already handles.
- **Long-range-LD table not obtainable.** Handled by the fallback of spec 5 (D17), recorded
  loudly.

## 6. Open questions

OPEN QUESTION 1: How should the D30 qualifier ("recent mixed ancestry is often but not always
detected, with the measured range") be sourced and worded?
- Option A (planned): the cross-continental-backcross range of step 3 stored as two `meta` keys,
  rendered as integers ("out of every hundred", no digit in the template) and worded "at most" (all-pairs-search upper bound). Cost: one
  `meta` pair, writer checks, a spec amendment (listed in step 4).
- Option A2: as A, but also add a top-six recomputation of `admix_sim` to the promoted study as an
  eighth, declared edit, so the figure is the shipped rule's own and "at most" can be dropped.
  Cost: step 7 no longer matches the spec's seven edits, more work in the non-hermetic study.
- Option B: a fixed sentence without numbers ("often but not always"). Simplest, no schema change,
  but D30 asks for "the measured range".
The plan proceeds with A unless the owner prefers A2 or B.

Not open, carried from D14: the machine for the genome-wide build is the owner's to name; it
blocks nothing here.
