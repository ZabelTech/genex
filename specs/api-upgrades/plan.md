# Plan: api-upgrades (stream S6)

Implements `specs/api-upgrades/spec.md` exactly; `decisions.md` D1..D10 binding. Repo `CLAUDE.md`
rules apply (surgical edits, tests state intent, fail loud). Line numbers are approximate;
re-find by symbol name. Python: `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`.

## Approach

Build bottom-up so the suite is green after every step: (1) config/schema scaffolding with no
behaviour change, (2) the builder (standalone), (3) Part 3 (small, isolated), (4) Part 2 (new
module), (5) Part 1 in three slices: shared collapse helper (pure refactor), validation lookup,
grade rule. The collapse helper is extracted first, with existing discover tests as the safety
net, before `best_per_trait` is layered on. The performance data is a separate SQLite file read
through `connect_ro("prs_performance")` (D1); every new behaviour degrades to the pre-feature
output when the file is absent. Rejected: putting the table in `prs.db` (invalidates
`catalog_sig`, D1); making `_grade_prs` take validation (spec keeps its signature, new caveat
tokens carry the rule, so discover and the collapse need no plumbing).

## Steps

Every step ends with the full suite run (`GENOSCOPE_USAGE_LOG=off <py> -m unittest discover -s tests`)
green with zero skips. Tests for each part land in the step that implements it, all in
`tests/test_api_upgrades.py` (spec test item numbers in brackets).

1. **Scaffolding, no behaviour change.**
   - `mcp_server/config.py`: add `prs_performance_db_path()` (`$PRS_PERF_DB` else
     `SCRIPT_DIR/data/prs_performance.db`); add `"prs_performance"` to `_RESOLVE` and
     `"PRS_PERF_DB"` to `_ENV`.
   - `mcp_server/schemas.py`: move `CallQuality` above `Finding`; add `Finding.call:
     CallQuality | None = None`; add `PrsHeadline`, `PrsValidation` (above `RiskFactor`);
     `RiskFactor.validation: PrsValidation | None = None`, `RiskFactor.other_scores_for_trait:
     int | None = None`; update the `caveats` comment with the two new tokens; `PrsOut.notes:
     list[str] = []`.
   - `tests/__init__.py`: `os.environ.setdefault("PRS_PERF_DB", <path under a non-existent dir>)`.
   - `tests/test_discover.py` `test_output_models_gain_no_fields` (~425-430): reword to assert
     `Finding` gains only nested `call`, no flat `dp`/`gq`.
   - Create `tests/test_api_upgrades.py` with the import-time force: before any `mcp_server`
     import, `os.environ["PRS_PERF_DB"] = <non-existent path>` (unconditional assignment).
     Under `unittest discover -s tests`, `tests/__init__.py` is skipped, so this module's import
     is the only thing isolating the other modules; later steps add test classes to this file.
     Add one small test now: `config.prs_performance_db_path()` honours `PRS_PERF_DB` and the
     default ends in `data/prs_performance.db`.
   - Check: full suite green (425 OK plus the new test).

2. **`build_prs_performance.py`** (repo root; style of `build_pop_freq.py`: argparse, module-level
   DDL constant, exit codes 0/1/2). Stdlib only except `from mcp_server import config`, used for
   the `--out` default `config.prs_performance_db_path()` (spec 1.3; precedent
   `build_genome_summary.py` line 22). Args `--metrics/--samples/--scores/--src-dir/--out`.
   Functions: CSV readers (required-column check -> exit 1), ancestry split (protect the
   "Greater Middle Eastern (...)" category) and D6 map, PSS aggregation (sum individuals parsed via
   `float`, union categories), `external` from scores CSV PGP (0 if either missing), headline metric
   parser (AUROC, C-index, first R2-type pair by regex `(?<![A-Za-z])R(?:2|²)` case-insensitive,
   OR, HR, Beta, else NULL). Parsing rules to implement explicitly: an `Other Metric(s)` value
   written `est [lo, hi]` fills `ci_lower`/`ci_upper`, whereas `est (se)` leaves both NULL;
   Other Metric(s) name-then-number regex tolerant of commas in names. Write to a temp file in
   the output directory then `os.replace`; meta table (source names, sha256, date, Lambert 2024
   citation). Printed counts, in this set: input rows, rows written, NULL-metric rows,
   NULL-`superpop` rows, distinct scores, output bytes. Does not download.
   - Tests added now [item 6]: builder on tiny CSV fixtures in a temp dir: required-column exit
     1, missing input exit 2, exit 0 on success, a failed run (exit 1) leaves an existing output
     file byte-identical in place (temp-file-then-`os.replace`), ancestry split and D6 map, the
     comma-containing "Greater Middle Eastern (...)" category kept whole (not split), PSS
     aggregation (individuals only), `external`, each metric family, printed counts, idempotent
     rerun, `prs.db` untouched (size and mtime equal before and after). Explicit metric cases:
       - R2-type predicate accepts: `R²`, `partial-R2`, and `Nagelkerke's R2*100` (name stored
         verbatim with the printed number, not rescaled).
       - R2-type predicate rejects `Partial Correlation (partial-r)`: it falls through to
         OR/HR/Beta, or to a NULL metric when none exists (one fixture each).
       - An `Other Metric(s)` entry whose name contains a comma parses with the right name/number.
       - `Other Metric(s)` `est [lo, hi]` fills `ci_lower`/`ci_upper`; `est (se)` leaves both NULL.
     Each test has a docstring saying why it matters.
   - Check: those tests, `--help`, full suite.

3. **Part 3 `call` on findings** (`mcp_server/tools.py`, `_query_findings`). `_carried_genotypes`
   already returns `(Finding, row)` pairs. Replace `carried = [f for f, _ in pairs]` with a loop that
   sets `f.call = CallQuality(dp, gq, filter, low_confidence=_low_confidence(dp, gq, filt))`
   using `"dp" in row.keys()` guards as discover does (find the existing guard code in the
   discover genotype path and mirror it; do not copy `_low_confidence`). pmid/genoset stay None.
   Add a short `call` mention to the `query_findings` docstring (budget 1,900 chars). Move
   `specs/backlog/genotype-confidence.spec.md` to `specs/implemented/` with only the status line
   changed.
   - Tests added now [item 8]: `call` populated with and without `dp`/`gq` columns (fixtures
     modelled on `tests/test_tools.py`), low_confidence flag, pmid/genoset None.
   - Check: those tests, `tests/test_steering_text.py`, full suite.

4. **Part 2 `mcp_server/vocabulary.py`.** Models `VocabularyEntry`, `VocabularyOut(Capped)`
   (`LIST_FIELD = "entries"`). `list_vocabulary` with `@mcp.tool() @tool_guard`, worker in
   `asyncio.to_thread`. Own SQL copied in semantics (not reused) from `resources._prs_topics`
   and `_mesh_vocabulary` (uncapped, same ordering), `tools._has_table` for table-missing ->
   empty plus the resources' exact note; `config.connect_ro` NotFound propagates for absent file.
   Validate `kind` (GenoscopeError naming both values); `contains` strip/None, case-insensitive
   (prs_topics: topic or any trait); clamp limit 1..200, offset >= 0; page the full list; `next`
   built exactly as spec (paging hook with `repr` quoting, then `polygenic_scores(topics=[...])`
   for prs_topics only). `mcp_server/server.py`: add `from . import vocabulary as _vocabulary
   # noqa`. Docstring "Use when ...", <= 1,500 chars, only real tool/param names.
   `tests/test_summary_hooks.py`: add `"list_vocabulary"` to `_TOOLS`; extend the ~1030 `seen`
   exclusion with a comment.
   - Tests added now [items 7, 9], both kinds (`prs_topics`, `mesh`) unless noted:
       - paging: `limit`/`offset`, clamping (limit 1..200, offset >= 0), `total_matches`; offset
         beyond the end returns an empty page and keeps `total_matches`.
       - `contains`: case-insensitive; for `prs_topics` matches on a trait label (not just the
         topic); empty or whitespace-only is treated as None (same result as unset).
       - table missing gives an empty result with the exact note string from Part 2 for each kind.
       - database file absent gives the `NotFound` `ErrorOut` for each kind.
       - unknown `kind` error text names both values.
       - a page whose serialised size exceeds the response cap is truncated and carries the
         truncation signal (build with long synthetic entries).
       - exact `next` strings: default limit, non-default limit (`limit=` appears), and `contains`
         set versus unset (`contains=` appears only when set, with `repr` quoting).
       - the uncapped full list equals the resource payload's list.
       - registration and description starts "Use when" [item 9].
     Hook execution: every hook string emitted by `list_vocabulary` is executed through
     `_exec_hook`, imported with the suite's dual import (`try: from test_summary_hooks import
     _exec_hook` / `except ImportError: from tests.test_summary_hooks import _exec_hook`, as at
     `tests/test_summary_hooks.py` lines 24-28); it works once this step has added
     `list_vocabulary` to `_TOOLS`.
     Fixture: do NOT use `tests/test_discover.py`'s `build_world(..., prs=...)`. Its `_build_prs`
     (~line 318) fills `prs_scores`, `prs_models` and `prs_distributions` but never inserts into
     `prs_score_topics`, so `list_vocabulary(kind='prs_topics')` returns zero entries, no
     `polygenic_scores(topics=[...])` hook is emitted, and a "not an ErrorOut" assertion would
     pass vacuously. Do not edit `test_discover.py`'s shared `_build_prs`. Also do not add topic
     rows after the precompute: any write to prs.db changes `catalog_sig`, the precompute goes
     stale, and the hook returns the "not precomputed" `ErrorOut`. Instead the new test module
     builds its own PRS fixture: create the schema, insert `prs_score_topics` rows (pattern:
     `tests/test_prs.py` lines 61-68, which inserts topics after `create_schema`) BEFORE the
     precompute runs, then run the precompute. Use enough topics to span more than one page at a
     small `limit`.
     Assertions, in order: (1) the exact string `polygenic_scores(topics=['<first topic>'])`
     (with the real first topic, `repr` quoted) is present in `next`; assert this before executing
     anything so the test cannot pass vacuously; (2) execute it through `_exec_hook` and assert
     the result is not an `ErrorOut`. Multi-page case (required): with `limit` smaller than the
     topic count, assert the paging hook is present in `next`, execute it through `_exec_hook`,
     and assert it returns the next page and is not an `ErrorOut`.
   - Check: those tests, `test_steering_text`, `test_instructions_name_every_tool`,
     `test_summary_hooks`, full suite.

5. **Part 1 in `mcp_server/tools.py`** (three slices, suite green after each):
   a. **Collapse helper.** Add `_collapse_best_per_trait(factors, grade_of)` returning
      `[(kept, K)]` in first-seen trait order using `_trait_key` and the existing key
      `(_GRADE_ORDER[grade], -(coverage or 0.0), score_id)`. Replace the inline grouping in
      `_discover_prs` with it. Pure refactor; existing discover tests are the net.
      Tests added now [item 1(b), helper half]: call `_collapse_best_per_trait` directly with the
      grade function each tool uses, on discover's member set versus `polygenic_scores`' member
      set (build both from the same fixture factors; discover's set is exactly spec 1.1 set E:
      factors with a percentile that are not `homref_sensitive`, with NO grade filter, because in
      `_discover_prs` (~3017-3049) `min_evidence` is applied only after the collapse, to the
      kept in-tail scores; `polygenic_scores`' set is all factors). Four spec cases, each a named test:
        1. Tie on grade and coverage resolved by lowest `score_id`; same kept score in both sets.
        2. A group with a B member, a no-percentile member and a `homref_sensitive` member: kept
           score identical in both sets, K in `polygenic_scores` larger by 2 than in discover.
        3. A group whose only members are no-percentile or `homref_sensitive`: the trait key is
           present in the `polygenic_scores` result, absent from discover's.
        4. A group whose discover members are all D with an extra, higher-coverage member only in
           `polygenic_scores`' set: kept scores may differ; assert the documented divergence
           (the test names it as documented behaviour, not a bug).
      Plus first-seen trait order is preserved.
   b. **Validation lookup, caveats, grade, basis, notes.** Helpers: `_pop_known(population)`
      (strip/upper in `_SUPERPOPS`, else None); `_prs_validation(score_ids, pop_known) ->
      (dict[str, PrsValidation], note|None)`: presence check via
      `connect_ro("prs_performance")`, catching `NotFound`, `sqlite3.Error` and missing table;
      it never lets `NotFound` (or any exception) escape. This matters because `genome_summary`
      (~2477) wraps its `_polygenic_scores` count call in `except NotFound as e:` and, for any
      entity other than `prs`, reports "polygenic scores are not precomputed for this genome"; a
      leaked `NotFound(entity='prs_performance')` would produce that false note. Batched
      `score_id IN` (900), builds `ancestries`, `matches_population`, headline per D5 order,
      `note` templates verbatim. Module constant for the missing-file note text.
      In `_polygenic_scores`: compute the lookup for all candidate `sids` that survive
      filtering (pre-collapse set when `best_per_trait`), set `f.validation`, append
      `no_published_evaluation` / `not_evaluated_in_population` to caveats, add both tokens to
      `_PRS_KNOWN_CAVEATS`. `_grade_prs`: signature unchanged; the C branch becomes
      `if "low_coverage" in caveats or "no_published_evaluation" in caveats or
      "not_evaluated_in_population" in caveats or ancestry_flag: return "C"`. (Adding the tokens
      to `_PRS_KNOWN_CAVEATS` alone would grade them B, which breaks D4/D10.) D still comes only
      from an unrecognised caveat. Missing-file note goes on `PrsOut.notes` on every path
      including the empty-candidates early return (check presence before that return), empty
      page, and `best_per_trait`.
      Extend `_prs_basis(coverage, caveats, ancestry_flag, validation=None, population=None)` per
      1.5 (default args keep the old string exactly). `_discover_prs` passes `f.validation` and
      `_pop_known(pop)` to `_prs_basis`, and appends exactly the module constant for the
      missing-file note, once, after its own notes, iff that constant is in `out.notes`
      (spec 1.4), and nothing else from `out.notes` (`PrsOut.notes` also carries the collapse
      line from 5c). Do this on all return paths including zero-candidate (read the function end
      to end). `genome_summary` count call keeps working (uses only `.total_matches`).
      Update `tests/test_discover.py` `test_only_mismatch_note` to include the new note.
      Tests added now [items 2, 3, 4, 5]: validation present/absent, ancestry mismatch incl.
      mixed rows and normalised population, missing-file note on every path, table-driven
      `_grade_prs` (C for each new token alone, D only for unknown caveat, B baseline), `_prs_basis`
      pins, and for item 3 a test asserting `genome_summary`'s polygenic count and notes are
      identical with and without the performance file (no false "not precomputed" note).
   c. **`best_per_trait`.** Add as last parameter to `polygenic_scores`, `_polygenic_scores`,
      `_polygenic_scores_hooked` (default False; pass through). In `_polygenic_scores`: after the
      `min_coverage` loop, when true call the helper with `grade_of = _grade_prs(f.caveats,
      f.ancestry_flag)` over all factors, set `other_scores_for_trait = K` on kept, then sort,
      then slice; `total_matches` = collapsed count; add the collapse note when any K > 0.
      Tests added now [item 1(a) and the remaining item 1 assertions]:
        - End-to-end equality with discover: a fixture where every trait is in a tail
          (percentile >= 99 or <= 1) so discover drops nothing; call
          `discover(lens='polygenic_extremes', min_evidence='D', limit=<large>)` and assert its
          set of `(trait key, score_id)` pairs equals the pairs from
          `polygenic_scores(best_per_trait=True)` (large limit) on the same keys.
        - `total_matches` equals the number of distinct trait keys.
        - `limit=1` paging (offset 0,1,2,...) walks every trait key exactly once, in the same
          stable order as the unpaged result.
        - Default `best_per_trait=False` returns all scores, each with
          `other_scores_for_trait` None; with True, `other_scores_for_trait` equals K on kept.
        - The `PrsOut.notes` collapse line appears iff some K > 0: assert present on a fixture
          with a multi-score trait, and absent on a fixture where every trait has one score
          (both directions), and absent when `best_per_trait=False`.
        - Early return (no candidates), beyond-end offset, and `min_coverage` all-drop still
          behave (and carry the missing-file note per 5b).
   d. **Docstring** for `polygenic_scores`: add the two caveat tokens, `best_per_trait`, and
      `validation` clauses; trim existing wording only; verify <= 1,500 normalised chars with a
      one-liner and run `tests/test_steering_text.py`.

6. **Test hygiene pass on `tests/test_api_upgrades.py`.** Confirm every test has a docstring
   stating intent. Any per-test setUp/tearDown that touches `PRS_PERF_DB` restores it by setting
   it back to the forced non-existent path, never by popping it (popping would let the real
   `data/prs_performance.db` leak into other modules under `unittest discover -s tests`). Perf
   DB fixtures come from running the builder on tiny CSVs in a temp dir; prs.db fixtures modelled
   on `tests/test_prs.py`. No new behaviour here.

7. **Docs.** `specs/mcp.spec.md`: `list_vocabulary` (section 8), `polygenic_scores` additions
   (`best_per_trait`, `validation`, `PrsOut.notes`), `Finding.call`, `data/prs_performance.db` /
   `PRS_PERF_DB` in the layout (7.x) and configuration (14) sections. Own sections only.

8. **Real builder run.** Download the three PGS Catalog CSVs under
   `/tmp/claude-1000/s/470482332199/scratchpad/dl/api-upgrades/`, run with `--out
   .../dl/api-upgrades/out/prs_performance.db` (never the default), compare counts with research
   §3 (24,088 evals, 6,962 scores, 2,618 NULL superpop, 3,634 external), explain differences,
   delete files > 5 MB. If the real run exposes a parser defect, fix it with a new fixture test
   in `tests/test_api_upgrades.py` and rerun the builder before step 9.

9. **Final verification run (last step).** Confirm `data/prs_performance.db` does not exist in
   the worktree (spec 1.3); then run, in order: (a) the brief's exact test command, (b) the same
   with `PRS_PERF_DB=/nonexistent/prs_performance.db`, (c) `GENOSCOPE_REQUIRE_AUTH=0 <py>
   tests/test_upload.py` (6/6). Report counts and zero skips for each.

## Testing

- Existing coverage: `tests/test_discover.py` (collapse, `_prs_basis` pins, notes), `test_prs.py`,
  `test_tools.py`, `test_steering_text.py`, `test_summary_hooks.py`.
- New: `tests/test_api_upgrades.py`, grown step by step as above. Existing-test edits to list in
  the hand-back: `tests/__init__.py`, `tests/test_discover.py`
  (`test_output_models_gain_no_fields`, `test_only_mismatch_note`), `tests/test_summary_hooks.py`
  (`_TOOLS`, `seen` assertion), `tests/test_steering_text.py` only if lengths require.
- Commands (zero skips), run in the order of step 9:
  - the brief's exact command (`GENOSCOPE_USAGE_LOG=off <py> -m unittest discover -s tests`)
  - same with `PRS_PERF_DB=/nonexistent/prs_performance.db` prefixed
  - `GENOSCOPE_REQUIRE_AUTH=0 <py> tests/test_upload.py` (6/6)

## Verification

Run step 9 (three commands, after confirming `data/prs_performance.db` is absent); check no skipped
tests. Real builder run (step 8) with counts reported. Manual hermetic exercise: in a Python shell against the test fixtures call
`polygenic_scores(best_per_trait=True)` and `list_vocabulary(kind='mesh', contains='diab')` and
inspect `validation`, `notes`, `next`. Confirm `git status`/`ls` shows only the listed files
changed and no `data/prs_performance.db`. Do not push or deploy; never touch `/home/robert/genex`.

## Risks

- **Discover output drift.** Mitigation: refactor step 5a alone first; the only intended change
  is the extra note (1.4) and grade lowering only when perf data exists.
- **Description length** (`polygenic_scores` has ~40 spare chars). Mitigation: trim existing text,
  measure with the same normalisation as the test.
- **Real files on dev machine altering existing tests.** Mitigation: `PRS_PERF_DB` forced in
  `tests/__init__.py` and at import of the new test module (never popped).
- **Builder parsing of messy catalog text** (free-text metrics). Mitigation: NULL metric rows are
  kept as evaluations; real run compares counts with research.
- **`_prs_basis` signature change** has other callers/pins. Mitigation: defaulted params; grep all
  callers before editing.
- **Missing-file note on every path** is easy to miss on early returns. Mitigation: dedicated
  tests for the early return, beyond-end offset, and `min_coverage` all-drop cases.

## Open questions

None. D9/D10 settle escalations.

## Deviations

- `VocabularyOut.cap` is overridden to rebuild the paging `next` hook after the response cap trims
  `entries` (otherwise the hook would skip the dropped entries). Not in the plan; covered by a test.
- Validation lookup runs on all factors surviving `min_coverage` (not just the page) in both modes.
- `_collapse_best_per_trait` takes `grade_of` as a per-factor callable; a small `_prs_grade(f)` helper added.
- Builder `Other Metric(s)` name pattern is `[^=]+?` so an unparsable `name = NA` pair is skipped
  rather than glued onto the next name.
- Real run: NULL superpop 2,604 vs research 2,618 (see hand-back); step 6 hygiene folded into step 1-5 tests.
