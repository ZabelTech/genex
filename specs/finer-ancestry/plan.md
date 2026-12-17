# Plan: Finer ancestry (`lineage().finer_ancestry`, stream S4b)

Implements `specs/finer-ancestry/spec.md` (revision 8) exactly, with `decisions.md` D1-D36
binding (the plan relies on D32-D34 and D36). Section numbers ("spec 6.2", "stage 3 edit 6") refer to that spec. Conventions:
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
- `tests/test_lineage.py`: class constant `ToolTests.FUTURE_SECTION_CHARS = 8_000` (removed in step 6, D34);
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
   edits of spec stage 3 plus the eighth, D32 edit (step 7), and the extract/fetch/resume machinery of the builder.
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
orderings, exact-at-threshold, Americas exception just above/below/at the threshold), 7 last
clause (`None` entries in `score` equal scoring the sub-panel), and the `score`-level half of 4
(tempering always applied: with a panel whose raw posterior would exceed 0.99, `score` returns the
tempered value, no switch). The output-level half of 4 (the returned `confidence` equals the
tempered value and no raw posterior appears anywhere in the output) needs the reader and lands in
step 4. The outcome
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
  and `meta.admix_xcont_backcross_max` are the minimum and maximum `flagged_by_shipped_rule` (the
  field added by the D32 study edit, step 7: the same simulation scored with the top-six search and
  the shipped threshold; **not** the all-pairs `flagged_by_rule`) over exactly
  those `admix_sim` keys that (i) end in `:backcross` and (ii) whose two parent populations
  (the key's text before `:` split on `x`) have different `superpop` in the `populations` input
  (the same `(pop, superpop, n_samples)` rows the writer gets). F1 cells and
  same-continent backcross cells (equal `superpop`, same-group pairs included) are excluded from this pair: in the five-chromosome `results.json` the
  selection is the six cross-continental backcross cells (CEUxCHB, CEUxYRI, YRIxCHB, CEUxGIH,
  TSIxGIH, IBSxYRI). D12's 54-97% was measured with the all-pairs search on those same cells and
  is **not** quoted anywhere; the shipped numbers come from the top-six re-measurement. Min/max
  over all 24 cells would reach down to about 1%, which is wrong for the cross-continental claim
  (the same-continent cells get their own three keys, next paragraph). The five-chromosome
  `results.json` has no `flagged_by_shipped_rule` field, so the writer refuses it; tests use
  fixtures that carry the field. The values are stored unrounded; nothing is hard-coded.
  **Same-continent figures (D36).** `meta.admix_within_backcross_median`,
  `meta.admix_within_backcross_min` and `meta.admix_within_backcross_max` are the median
  (standard median, mean of the two middle values for an even count), minimum and maximum
  `flagged_by_shipped_rule` over exactly those `admix_sim` keys that end in `:backcross` and whose
  two parent populations have the **same** `superpop` and **different population codes**. One rule,
  no further exclusion: same-group pairs under `refined13` (CEUxGBR, GIHxPJL in `results.json`)
  are **included**, because D36 quotes "the median and the range across the simulated
  same-continent cells" and D32's span reaches down to about 1% (CEUxGBR, 0.011). On the
  five-chromosome `results.json` the selection is six cells (CEUxGBR 0.011, YRIxLWK 0.192,
  CEUxTSI 0.232, CHBxJPT 0.282, GIHxPJL 0.344, FINxTSI 0.525; median about 0.26, min about 0.01;
  these are all-pairs figures, shown only to fix the selection, and the shipped numbers come from
  the top-six re-measurement). Same-population parents (F1-like) cannot occur in `:backcross`
  keys. The rule is written once as a shared helper that takes a predicate on the two superpops
  and is complemented by the cross-continental predicate. They are rendered by the same code path as the
  cross-continental range. **There is no gate on their values**: no ceiling, no median test, no
  `WITHIN_CONTINENT_CEILING` (D36: a build refusal belongs on a claim that would overstate the
  tool, not on a caveat that understates it; a borderline cell such as FINxTSI at 0.525 does not
  withhold the feature). The builder logs every same-continent cell with its value, and
  `render_measured_figures` / `FINER_ANCESTRY_DATA.md` show the per-cell figures.
  `validate_results` refuses (naming the problem, no db) only on **missing or malformed data**:
  when `admix_sim` is absent, when a selected cell (either selection) lacks
  `flagged_by_shipped_rule`, when either selected set is empty, when a parent code is missing from
  `populations`, or when a selected `flagged_by_shipped_rule` is outside [0, 1].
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
  D30 range (`meta.admix_xcont_backcross_min` / `_max`, labelled as measured with the shipped
  top-six rule on cross-continental backcrosses), the D36 same-continent median and range and
  the per-cell same-continent figures, LD
  status, the clustered-dropout curve with `rule_floor` (or the sentence that the experiment
  did not support a value, D26). `table --doc` replaces exactly the text between the
  `<!-- measured-figures:begin -->` / `<!-- measured-figures:end -->` lines and fails if either
  marker is absent.
- argparse skeleton with the subcommands of spec 5 (`fetch`, `extract`, `build`, `measure`,
  `write`, `all`, `table`); there is no `select` subcommand and no `--partition` flag; `write`
  has no `--ld-regions` flag. The numpy/bcftools bodies arrive in step 8 (nothing produces the new extract file contract
  or `--sample-panel` inputs before then, so no real run is possible earlier); until then
  `fetch`/`extract`/`build`/`measure` raise `NotImplementedError` behind the parser (replaced in
  step 8, and the static test fails if any such stub remains).

**Two fixtures, kept apart.** The 6-group step-2 fixture panel (FIN, JPT, CHB+CHS, GWD, MSL,
CLM+MXL+PEL+PUR; no CEU, YRI, GIH, TSI, IBS) is used only for `write_panel_db` and reader tests.
Its synthetic `results.json` carries `admix_sim` cells that make `results_to_db_inputs` produce
the `admix_xcont_backcross_*` and `admix_within_backcross_*` keys (the reader requires all five): `FINxGWD:backcross`
(cross-continental) and `CHBxJPT:backcross` (same superpop), each with `flagged_by_shipped_rule`.
The test-13 `validate_results` cases (group list equals all 13 `GROUP_LABELS` keys, the 22-autosome
gate, "does not refuse a group at 0.85") and the D30-range cases (six
cross-continental cells CEUxCHB, CEUxYRI, YRIxCHB, CEUxGIH, TSIxGIH, IBSxYRI plus same-superpop
cells with a spread of values, including one above 0.5) use a **second synthetic `results.json` and a `populations` list covering all 26 codes in
the 13 `refined13` groups**, plain data, no db and no `write_panel_db`.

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
  `allow_partial` gate called directly), plus the D36 same-continent figures: median, min and max of
  the same-superpop cells are stored; a high sentinel (0.6, majority at 0.6) does **not** refuse;
  refuses only on no same-superpop cell or one lacking the field; `rule_floor` cases 1-6 and 3b on the six-point grid and
  the mismatched-fraction-set refusal; the D30-range cases of `results_to_db_inputs` (selection
  rule, the six cross-continental cells, and the `validate_results` refusals for absent
  `admix_sim`, empty selection, unknown parent code, out-of-range `flagged_by_shipped_rule` in a
  selected cell, a selected cell lacking `flagged_by_shipped_rule` (the five-chromosome research
  `results.json` shape), and a low sentinel in a same-superpop backcross cell that must not move
  `admix_xcont_backcross_min`, a low sentinel (e.g. 0.011) in a **same-group** same-superpop cell
  (CEUxGBR, on the 26-population fixture) that **does** move `admix_within_backcross_min` (and
  the median accordingly) and does not move `admix_xcont_backcross_min`, pinning that same-group
  pairs are included, and a low sentinel in a cross-continental cell that must not move the
  `admix_within_*` keys). Not here:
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
  - **Text (template constant `ADMIX_QUALIFIER`, D32, D36).** "The check for a genome that sits
    between reference groups does not catch every recently mixed genome: in simulated genomes with
    one grandparent from a different continent, that check flagged {lo} to {hi} out of every
    hundred, and in simulated genomes with one grandparent from a different reference population on the same
    continent it flagged a median of {wmed} out of every hundred, ranging from {wlo} to {whi}." with the five values from
    the `meta` keys of step 3 (`admix_xcont_backcross_min`/`_max`, `admix_within_backcross_median`/
    `_min`/`_max`), rendered `f"{round(PERCENT * x)}"` (integers, **no `%` character**). No
    "at most" and no qualitative word such as "frequently": every number comes from the build and
    none is typed by hand, so the sentence stays true whichever way the genome-wide measurement
    moves (D36). The sentence carries its scope: the first range is for recent mixing between
    continents and the second for mixing within one. **The template contains no digit**: "hundred"
    is spelled out, so the only digit runs in Q are the five rendered integers and the 7.4
    step 3(ii) amendment below (which adds exactly those five integers to the allowed runs) is
    sufficient; no literal `100` is added to any allowed list. Using `out of every hundred`
    rather than `%` means the three-place `%` allowance of spec 7 and 7.4 steps 1(1) and 2 stays
    exactly as written and no `%` rule is loosened. It contains none of the 7.4 forbidden words or
    phrases ("not admixed", "reliably", "no mixture", "percent", ...); a test asserts this.
  - **Basis (D32, option A2).** The study's `admix_sim` uses the all-pairs search
    (`margins(G, f)`, `topn=None`), more generous than the shipped top-six search. Rather than
    quote that figure and weaken it with "at most", step 7 adds an eighth study edit that scores
    the same simulated genomes with the top-six search and the shipped threshold, and the
    qualifier quotes that. The same-continent figures come from the same top-six re-measurement
    (D36), selected by the complementary rule of step 3, and gate nothing. The small real run
    (step 8) records those cells and the three figures, report-only.
  - **Exact position and resulting lists.** Q is inserted immediately after element 4 (the figure
    sentence) when element 4 exists, else immediately after element 3, and before the cannot-
    separate and Americas elements. It is absent whenever the flag is true. Numbering of 7.2a
    otherwise unchanged. Exact lists and lengths: **placed, single-member group**: 1, 2, 3, 4, Q
    (5); **placed, multi-member group**: 1, 2, 3, 4, Q, 5 (6); **placed-Americas** (flag false;
    four-member group): 1, 2, 3, 4, Q, 5, 6 (7); **not placed**: 1, 2, 3, Q (4);
    flagged-Americas (flag true): 1, 2, 3, 4, 5, 6, 7 (7, no Q); between or outside (flag true):
    1, 2, 3, 7 (4, no Q).
  - **Every place the spec is amended (same commit as step 4; step 9 edits the spec file):**
    spec section 4 `meta` required keys (the five new keys); section 5 `results_to_db_inputs` /
    "Rules" (selection rule and refusals); section 6.3 "silence" paragraph (replaced: the field
    is still documented as "does not mean unadmixed", and now a qualifier sentence accompanies the
    false case) and the `statements` row; section 7 "Accuracy rendering" paragraph (adds the
    integer-out-of-100 form used only by Q; `%` allowance unchanged); 7.2a table and outcome
    lists (Q and the lengths above); 7.4 step 3(ii) (the substituted-value list gains the five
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
    five meta values at its exact position, and the test asserts **both halves** (D32, D36) separately:
    the rendered cross-continental range integers, and the rendered same-continent median and range
    integers (distinct sentinels, so a swapped pair fails), in the same rendered statement, and asserts the scope phrase of each half verbatim ("one grandparent from a different continent" and "one grandparent from a different reference population on the same continent"); for flagged-Americas and between-or-outside it does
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
under 5 s on a 20,000-marker synthetic panel plus 200,000-interval track, counting wrapper for
the single scan). `GENOSCOPE_CHECK_TIMING=1 python -m unittest tests.test_finer_ancestry`. Test 12 fixes
`FINER_SECTION_MAX_CHARS` here; **step 6 follows directly and its first action is the D15 test
(see step 6)**, so the sizing question is settled before anything else is built.

### Step 5. Test landing map and gap check

No new files. The test module and fixtures now exist (steps 2-3); this step only verifies
coverage due so far. Landing map by step (spec section 11 numbers): step 2: `classify`/`score` unit cases of 3-6,
6a first half, 7 last clause (`None` entries in `score` equal the sub-panel), 4 `score`-level half
(tempering), 14, 14b (constants, imports); step 3: 13 (writer/validator
clauses), 14b (writer), 15 (writer-side), 17 (db/builder-side, non-network parts), D30-range
tests; step 4: 3-6 outcome assertions, 4 output-level half (confidence equals the tempered
value, no raw posterior in the output), 1 (reader part), 1a, 2, 6a second half, 7, 8, 8b, 8c, 9,
10, 11, 12, 16, 19, 13 "(b) sentence" and five-chromosome caveat, 15 reader-output clauses, 17
reader-output clauses, D30; step 6: test 1's S4-hook and `lineage`-side-fields-untouched
clauses; step 7: 18 and the static part of 13; step 8: 13b, 17 (CLI/LD tie), the
builder behaviours listed there (17's argparse-level LD tie is the only 17 clause here); step 9: 17
committed-doc assertions. Gap check for this step: grep the test module for only the tests due by
step 4 (2, 3-5 including 4 with both its `score`-level and its output-level assertion, 6, 6a, 7 including the `None`-entries clause, 8, 8b, 8c, 9, 10, 11, 12, 14, 14b, 15, 16, 19, D30, 1 reader part, 1a,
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
- **Order inside this step (D34).** The model fields already exist (step 4). Do this D15
  test edit first, and run `python -m unittest tests.test_lineage` immediately, before any other
  work, with `FINER_SECTION_MAX_CHARS` as fixed by step 4's test 12. With the model fields in
  place `base` already contains the maximal finer section, so the old room assertion
  `base + FUTURE_SECTION_CHARS + item_max <= budget` would count the same reserved characters
  twice (the "future section" is this one). **Replace it** with `base + item_max <= budget`
  (`base` = the worst-case response with the finer section included; `item_max` = the largest
  sheddable archaic item), and put a comment on the edit saying the reserved section has
  arrived. Delete `FUTURE_SECTION_CHARS` and the spec-section-12 edit (2) that compared
  `FINER_SECTION_MAX_CHARS` against it; test 12 already bounds the section. This is a correction,
  not a relaxation, and the test prints the real measured sizes (non-sheddable base, maternal,
  paternal, archaic frame, largest archaic item, room left, `FINER_SECTION_MAX_CHARS`), which
  the implementer copies into the plan report. **If the corrected assertion still fails, stop
  and report the printed sizes. Do not change `config.max_response_chars` (it stays 50,000,
  D28), any lineage code, or the mandatory wording.** The other edits of this step proceed only
  after the owner answers.
- `test_worst_case_response_fits_the_budget`, the edits of spec section 12 "The D15
  test" as amended by D34: (1) `finer_ancestry=` the `FinerAncestrySection(**finer_ancestry.worst_case_fields())`;
  (2) the room assertion replaced as in the bullet above (spec section 12's edit (2), against
  `FUTURE_SECTION_CHARS`, is dropped by D34 and the spec amended accordingly, step 9);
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

Apply the seven edits of spec stage 3 plus the eighth, D32 edit below, and nothing else:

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
   markers remaining. **Zero-marker guard:** when a draw would leave a fold with zero markers
   (e.g. `whole_chromosomes` on a single chromosome, which removes everything at every
   fraction), the cell raises a `ValueError` naming the scheme, the fraction and the fold; it
   never returns an empty mean or a silent `n_placed == 0`. The existing `missingness` block is
   kept unchanged.
7. Single partition: `CANDIDATES` reduced to `refined13`; remove `snp2pop10`, `refined12`,
   `refined14_ea`, `refined14`, `superpop5`, `derived`, `derive()`, `merge_log`, `cuts`,
   `chosen_cut`, `chosen_ng`, `GROUP_BAR`, `derived_groups`, `partition_marker_curve`, and the
   leave-one-fold-out stability block with its `res[...]` assignment and `log` lines;
   `chosen_groups` assigned from `CANDIDATES["refined13"]`; `SHIP_PARTITION` constant, no
   environment read. (D29's "derive() removal versus the leave-one-fold-out block" is resolved by
   edit 7e: both go; the plan adds a static `ast` check that no remaining line reads the removed
   names.)
8. **D32 edit (top-six `admix_sim`).** In the `admix_sim` loop (study lines ~700-765), after the
   existing all-pairs `margins(G, store[f]["f"][:, mk])` call, also call
   `margins(G, store[f]["f"][:, mk], topn=MIX_TOPN)` on the same simulated genomes `G` (it returns
   a `(margin, lls)` tuple; take `[0]`), append `float(m6[i] / len(mk))` per row to a per-row
   top-six margin list accumulated across folds alongside `rows` (the cell's flag rate is computed
   over all `rows` of the cell, not per fold), and
   record per cell `flagged_by_shipped_rule = mean(top6_margin_per_marker > thr)` over those rows
   with `thr = res['admix_threshold_per_marker']` (the study's single threshold, the 0.95
   quantile of `marg_pure / nmk`, applied unchanged to the top-six margin; there is no second
   threshold) and `len(mk)` the fold's marker count, as the existing `margin_per_marker` in that
   loop and the runtime's markers-scored divisor use. The existing
   `flagged_by_rule` (all-pairs) field is left as it is. The builder's `write` selects only the
   new field (step 3). `MIX_TOPN` does not exist in `study.py` (the existing `marg_top6` call,
   line ~655, passes the literal `topn=6`): `finer_ancestry_study.py` imports `MIX_TOPN` from
   `mcp_server.finer_ancestry` alongside `classify`/`AMERICAS_GROUP` (edit 3) and uses it at the
   existing `marg_top6` call too, so there is one definition of 6. Declared in the spec as stage 3
   edit 8 (step 9 amendment).

Check: tests 18 (a)-(d) (clause (d) also asserts the zero-marker guard: a one-chromosome fixture under `whole_chromosomes` raises `ValueError` naming scheme, fraction and fold) and the static part of 13 (`CANDIDATES` has one key, no `refined14`,
`GROUP_BAR`, `merge_log`, `partition_marker_curve`, `derive(`, `derived_groups`, `chosen_cut`,
`chosen_ng`, `group_stability_leave_one_fold_out`, no `os.environ` read for the partition). These
tests need numpy. Real basis: no file under `tests/` imports numpy today (grep is empty);
numpy is in `requirements.txt` for the offline builders and CI installs `requirements.txt`, so
a missing numpy must **fail** loudly, not skip (Rule 11). The `import numpy` (and the
`finer_ancestry_study` import) lives **inside the study test class** (`setUpClass` or the test
body), never at module top, so a missing numpy cannot take down the runtime tests in the same
module and the tests of `mcp_server/finer_ancestry.py` and the numpy-free builder parts stay
numpy-free. The real end-to-end `measure` run is **not** done here: the stubs of
step 3 remain until step 8 and nothing yet produces the extract file contract the promoted study
reads; that run is step 8's Check.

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

**Small real run (moved here from step 7; best effort, reported as not run if network or disk is
unavailable, never as passed, Rule 11).** With the pipeline bodies in place, run on chromosomes 20, 21 and 22
(local `bcftools`/`tabix`, downloaded VCFs of roughly 0.7 GB in total; at least two chromosomes are required because the `whole_chromosomes` dropout scheme removes whole chromosomes, and three also exercise all three `pool_depth` subsets) with `--work` in the
implementer's scratch space **outside the worktree**, so no VCF or `.npy` can reach `git status`
and any leftover `NameError` from the study edits surfaces here rather than hours into the owner's
build: `python build_finer_ancestry.py all --work <dir> --chroms 20,21,22 --markers 2000 --ld-regions none
--allow-partial --out <tmp>` (or run `fetch`, `extract`, `build`, `measure` individually, then
`write --allow-partial --out <tmp>`). Record in the commit message the command, elapsed time and
the `results.json` keys present.

**Success criterion.** The smoke run succeeds when `fetch`, `extract`, `build` and `measure`
complete with no exception and `results.json` has the expected keys (`shipped_rule`,
`clustered_dropout`, `meta.main_n`, `admix_sim[*].flagged_by_shipped_rule`, and none of the
removed keys). Research measured overall group top-1 of 0.863 on chr22 alone with 2,000 markers
(`pool_depth.chr22_n2000`); the three-chromosome smoke run is not comparable to that figure, and several groups will be below `HARD_GROUP_FLOOR`: `write` may
legitimately refuse (a group with `n_placed == 0`, the JPT gap guard) and `compute` may return `available: false` with `HARD_FLOOR_REASON`. Such a refusal by a
named data guard is an expected, recorded outcome, not a failure; record which guard fired.
**Report-only (D36):** the same-continent `:backcross` cells' `flagged_by_shipped_rule` and their
median, min and max are recorded and logged, never gating. Only if a db was written: call `compute` on a local genome,
check under 2 s, and confirm `table` refuses the partial db. Otherwise report the timing check and
the `table` refusal as **not exercised** (Rule 11), not as passed.

### Step 9. Documentation

Files: `mcp_server/FINER_ANCESTRY_DATA.md` (new), `DEPLOY.md`, `specs/mcp.spec.md`,
`specs/lineage/spec.md` (edits in step 6), `specs/finer-ancestry/spec.md` (the D30/D32 amendment of
step 4, plus stage 3 edit 8 of step 7 and the D34 change to the spec section 12 room assertion,
each marked in the spec as "D30/D32/D34 amendment, made in the implementing commit" per D33,
with a dated note that D29 closed the review loop, not the document; including the spec section
10 amendment list: the generated measured-figures region renders the D32 range from the two
`meta` keys labelled as the shipped top-six rule on cross-continental backcrosses, and the prose
outside the markers explains the basis in words only; test 17's doc-generator part gains a
sentinel assertion that a rebuilt db with distinct `admix_xcont_backcross_min/max` and
`admix_within_backcross_median/min/max` sentinels makes `render_measured_figures` output contain
all five rendered values and both scope labels, and
that the committed doc's prose outside the markers contains neither; and spec section 5
"Rules" gains the D36 same-continent selection (three keys, data-completeness refusals only,
explicitly **no** value gate); plus the long-range-LD paragraph if step 3 changed it).

- `FINER_ANCESTRY_DATA.md` in the style of `mcp_server/PGX_DATA.md`: sources and URLs, release,
  licence and attribution (research section 9), what the db holds, how and where it is built
  (not on Fly, about 20 GB free, 14.4 GiB, 3-6 hours), the 13 groups with the D23 outcome in
  words and **no number**, the D30 basis explained **in words only** (the figures are measured on
  cross-continental and same-continent backcross simulations scored with the shipped top-six rule;
  no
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
  modified except `plan.md` and `spec.md` (the stage 3 edit 8, D30/D32/D34 and within-continent
  amendments of steps 4, 7 and 9, and the long-range-LD paragraph if touched); `study.py`,
  `prototype_panel.py` and `results.json` stay byte-identical.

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
   build_finer_ancestry.py all --work <dir> --chroms 20,21,22 --markers 2000 --ld-regions none
   --allow-partial --out <tmp>` (`<dir>` outside the worktree, in scratch space; `<tmp>` a temp
   path, never `data/`: without these flags `all` would stop at the 22-autosome gate and default
   to `data/finer_ancestry.db`; this is the same run as step 8's Check), call
   Success is: `fetch`, `extract`, `build`, `measure` finish without exception and `results.json`
   has the expected keys (see step 8). A `write` refusal by a named data guard, or a hard-floor
   `available: false` from `compute`, is an expected recorded outcome. Only if a db was written:
   `compute` against a local whole-genome result db in under 2 s, and `table` refuses the partial
   db (D20 guard exercised). Otherwise report those two as not exercised.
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
  tested with a low sentinel) and is measured with the shipped top-six rule (D32 study edit 8), so
  no "at most" hedge; the sentence also quotes the same-continent median and range from the same
  measurement (D36), with no qualitative word and **no build gate**: a refusal belongs on a claim
  that would overstate the tool, and a more favourable measurement should produce a more accurate
  sentence, not a refused build (FINxTSI at 0.525 is not a reason to withhold the feature).
  If `results.json` lacks the cells or the `flagged_by_shipped_rule` field the writer refuses.
- **No verified descriptions without network.** Step 2 stops rather than guessing.
- **No environment on this machine.** Step 1 builds a venv from `requirements.txt`; failure there
  stops the work. The implementer states the exact interpreter and versions in the commit message.
- **Study edits break `measure`, which is not hermetic.** Mitigated by the one-chromosome run
  of step 8 and by `ast` checks for the removed names. A leftover `NameError` would otherwise
  surface hours into the owner's genome-wide build.
- **Timing budget.** 5 s asserted cold and warm on a synthetic fixture; the real-track scan
  cost is recorded as "not measured" if no real genome is available. A scan over 1 s on a real
  track is reported to the owner as a finding (spec 6.1), not worked around.
- **Size budget.** `FINER_SECTION_MAX_CHARS = 8000` is provisional and the D30/D32 sentence adds
  to the worst case; test 12 measures it. The lineage assertion no longer reserves a separate
  future section (D34), so the section is counted once, inside `base`. If the lineage worst case
  then no longer fits 50,000, stop and report the printed sizes: that signals the budget question,
  never a reason to trim wording or touch `max_response_chars` (D2, D24, D28).
- **Wrong figure quoted.** The three accuracy sources (`confusion_groups_posterior`,
  `shipped_rule`, mapped blocks) are separated by test 15 with distinct sentinels.
- **Premature publication of five-chromosome figures.** `table` and the doc guard (D20, D31) plus
  the grep in step 10.
- **Deploy.** No Dockerfile change; the db is seeded by hand. Until seeded, the section reports
  unavailable, which `lineage()` already handles.
- **Long-range-LD table not obtainable.** Handled by the fallback of spec 5 (D17), recorded
  loudly.

## 6. Open questions

None open. Resolved by decisions: D32 (qualifier sourced from a top-six re-measurement, option A2,
with the within-continent half, now quoted as measured numbers and ungated, D36), D33 (spec amended in the implementing commit), D34 (double-counted
future-section term removed, sizes printed).

Not open, carried from D14: the machine for the genome-wide build is the owner's to name; it
blocks nothing here.

## Deviations

Recorded by the implementing pass; each is the smallest adaptation that still satisfies the
spec, and none changes a user-visible promise.

1. **No venv was built (step 1).** The task named the interpreter
   (`/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`, Python 3.12 with numpy 2.3.5,
   scipy 1.16.3, pydantic 2.12.4, fastmcp/mcp installed), so step 1's `requirements.txt`
   install was a no-op rather than a fresh environment.
2. **`margins()` moved to module level in the promoted study.** In
   `specs/finer-ancestry/study.py` it is nested inside `main()`; `dropout_cell()` and spec test
   18(d) call it, so the promoted `finer_ancestry_study.py` defines it at module level. Body
   unchanged.
3. **`FINER_SECTION_MAX_CHARS` is 9,500, not the provisional 8,000** (spec section 9 amended,
   D33). Measured worst case with the D30/D32/D36 qualifier: 8,824 characters. The lineage
   worst case stays inside 50,000 (39,010 of 50,000 non-sheddable), so `max_response_chars` was
   not touched.
4. **Spec section 12 edit (2) dropped (D34).** The lineage worst-case assertion counts the
   finer-ancestry section once, inside `base`, instead of reserving a separate future-section
   term; `FUTURE_SECTION_CHARS` and `D7_REASON` are deleted from `tests/test_lineage.py`.
5. **The per-VCF `*.md5` files do not exist.** Measured on both hosts on 2026-12-10: every
   `*.vcf.gz.md5` and `*.tbi.md5` answers HTTP 404. `fetch_file` therefore logs the missing
   digest loudly and verifies by minimum size plus a successful index/header read, rather than
   failing every download; `published_md5` records the measurement.
6. **The VCFs are fetched from the AWS mirror, not EBI.** EBI now serves the v5b genotype files;
   the S3 mirror still serves the v5a files the study measured, so `VCF_DIR_URL` points at
   `https://1000genomes.s3.amazonaws.com/release/20130502/`. The mask and panel come from EBI.
7. **The strict mask is translated to the VCFs' chromosome names.** The published
   `20140520.strict_mask.autosomes.bed` names chromosomes `chr1`...`chr22` while the phase 3
   VCFs use bare `1`...`22`; passing the published BED straight to `bcftools -T` matched nothing
   and yielded zero sites with no error (seen in the real smoke run). `mask_targets()` writes a
   per-chromosome targets file with the VCF spelling and fails loudly for a chromosome the mask
   does not cover.
8. **`ld_regions_price2008_grch37.txt` was not produced (D10's time-box).** Table 1 of Price et
   al. 2008 could not be obtained from the paper: the PMC article page serves a CAPTCHA to an
   automated client, the publisher's full text answers 403, and Europe PMC reports the article
   as not open access (`isOpenAccess: N`). Nothing was taken from a secondary copy. The spec
   section 5 paragraph, `FINER_ANCESTRY_DATA.md` and caveat 5 record it; the build is run with
   `--ld-regions none`, giving `ld_regions_excluded=none`, `ld_effect=unmeasured`.
9. **`specs/mcp.spec.md` section 5's layout block was left alone** (it lists only the v1 modules,
   so adding the four new files there would have been a change the spec text does not describe);
   the new files are named in the data-files sentence, the §7.2 table and §14 instead.
10. **`DROPOUT_REPS` is patched to 2 inside the hermetic end-to-end builder test only** (20 reps
    on a fake world buys nothing); the shipped default stays 20.
11. **The task's "no network" premise was wrong.** The 1000 Genomes hosts are reachable from
    this machine, so verification 3's small real run was actually run (chromosomes 20, 21, 22):
    see the implementer's report for the outcome. No genome, reference or catalog data was
    otherwise available, so every test is hermetic as planned.
12. **`dropout_rng()` extracted in the promoted study.** The per-fold generator was built
    inline inside `dropout_cell`, where no test could reach the seed recipe (a mutation that
    dropped the fold index from it survived the suite). It is now a three-line module-level
    helper that `dropout_cell` calls and test 18(d) asserts on; the seed recipe is unchanged.
13. **Two assertions are made on the study's source rather than on its output.** The
    hermetic fake world is too small for the top-six margin and the all-pairs margin to
    separate numerically, so test 18 pins D32's `flagged_by_shipped_rule` provenance by
    asserting the `margins(..., topn=MIX_TOPN)` call and the field that reads it (the
    end-to-end run still asserts the measurable property, shipped rate <= all-pairs rate).
14. **Test-section headers name their spec test numbers.** Step 10's gap grep expects every
    spec section 11 number to be findable in the test module; the classes carried behavioural
    names only, so each got a one-line header naming the spec test(s) it lands.
15. **Post-merge, after this plan was executed: D37 (owner) withdrew the runtime accuracy
    floor.** Every site this plan built for D24's hard floor is removed rather than adapted:
    the plan's `HARD_GROUP_FLOOR = 0.90` in step 4's constant list and its allow-list entry,
    step 8's builder warning for a group below 0.90 (replaced, on the coordinator's
    instruction, by a build-time **notice** at the surviving bar: `UPGRADE_BAR_PERCENT = 93`
    with `UPGRADE_BAR_PLACES = 1` in the builder only, read at D22's one-decimal rounding,
    worded "published, not withheld" and refusing nothing — the operator is the one person who
    can act on a weak group, by choosing a different partition), the truncated hard-floor reason of the
    rendering rules, step 4's hard-floor branch in `_read_panel`, and the hard-floor entries in
    the step 5 landing map (spec test 1a) and the forbidden-content walk. The builder's
    `validate_results()` keeps its warnings channel, and the notice above is now its only
    producer (the CLI still prints what it returns). What the plan built for D24's other half — the
    per-group accuracy sentence, the all-groups caveat lines, the overall figure confined to
    provenance — and the D30/D32/D36 qualifier are untouched. Spec amended in the same commit
    per D33; see the amendment at the top of `spec.md` and its D37 entry.
    The plan's own earlier text (steps 4, 5, 8, 9 and verification 3) still names the floor as
    built; read those passages as history. In particular verification 3's expectation changes:
    a trial build whose weakest group measures below 0.90 — the 3-chromosome run measured 87.5%
    — no longer makes `compute` return `available: false`; it returns the ordinary section with
    87.5% quoted for a genome placed in that group. A `write` refusal by a named **data** guard
    (`n_placed == 0`, the JPT gap guard, the 22-autosome gate) is still the only expected
    refusal there.
