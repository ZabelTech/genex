# Spec: api-upgrades (stream S6 of insight surface v2)

Status: proposed. Worktree `/home/robert/genex-wt/api-upgrades`, branch `feat/api-upgrades`.
Inputs: `specs/api-upgrades/brief.md`, `research.md` (file:line map and PGS Catalog facts),
`decisions.md` (D1 to D9, binding; cited below as D1..D9). Plan context:
`specs/plans/insight-surface-v2.plan.md`. Builds on [[prs-scoring]], [[insight-discover]],
[[summary-hooks]], [[response-size-limit]], [[usage-logging]].
Line numbers are from research.md and may drift; implementers re-find by name.

## Goal

Three small upgrades to the MCP API. (1) `polygenic_scores` can return one score per trait
(`best_per_trait`), with the same choice `discover` makes, and each score carries a
`validation` block from PGS Catalog performance metadata (how many published evaluations,
in which ancestries, whether any is by another publication, one headline evaluation). That
signal feeds the polygenic evidence grade so a score never earns B for a person whose
ancestry it was never evaluated in. (2) `list_vocabulary` exposes the polygenic topics and
MeSH descriptors, searchable and paged, for clients whose model cannot read resources.
(3) `query_findings` results of type `snpedia` carry `call` (depth, genotype quality,
filter, low-confidence flag) like `discover` insights do.

## Non-goals

- Any change to `prs.db` or its build scripts (D1).
- Filter parameters for call quality (`min_dp`, `pass_only`), configurable thresholds (D8).
  The backlog's "configurable" thresholds are dropped; `_DP_MIN`/`_GQ_MIN` stay constants.
- Changes to `INSTRUCTIONS`, `prompts.py`, `skills/`, or other tools' docstrings (stream S8).
  The resources `genome://prs/topics` and `genome://mesh` stay unchanged, and `resources.py`
  is not edited.
- Using metric values (AUROC, R2, OR...) to set a grade, comparing metrics across scores, or
  presenting a metric as the score's own discrimination (many are covariate-adjusted; OR/HR/
  Beta carry no unit).
- `best_per_trait` on `discover`; changing `discover`'s drill-down hook meaning.
- Real genome or deployment access. Tests are hermetic.

## Part 1. Polygenic score upgrades

### 1.1 Shared collapse helper (tools.py, discover section)

Extract discover's per-trait collapse (`_trait_key` grouping plus
`min(members, key=(_GRADE_ORDER[grade], -(coverage or 0.0), score_id))`, currently inline in
`_discover_prs`) into one helper, e.g. `_collapse_best_per_trait(factors, grade_of) ->
list[tuple[RiskFactor, int]]` returning `(kept, number_of_other_scores)` per trait key.
`_discover_prs` calls it on its own member set (factors with a percentile and not
`homref_sensitive`, as today); its kept scores, K, and trait order are unchanged on existing
fixtures. Its `notes` gain one new line only when the performance file is absent (1.4), which is
the single deliberate output change on existing fixtures (see 1.4 for the tests it touches).
`polygenic_scores` calls the same helper (D3). `grade_of` is
`_grade_prs(f.caveats, f.ancestry_flag)`.

**Invariant (precise).** The two tools feed different member sets to the helper: discover
collapses only factors with a percentile that are not `homref_sensitive` (set E); `polygenic_scores`
collapses every factor that survives `min_coverage`, adding no-percentile members and
`homref_sensitive` members (set X).

> **Amended (prs-calibration merge).** Every caveat the code emits is now registered in
> `tools._PRS_CAVEAT_CAP` with a grade cap, and the fail-closed D is reserved for a token
> that is not ours. A no-percentile member (`no_reference_distribution`,
> `reference_distribution_outdated`) still grades **D**; a `homref_sensitive` member now
> grades **C**. So clause (a) below holds for a **B** member, not for "a B or C member":
> in a key whose best E member is C, an X-only `homref_sensitive` member is also C and can
> win on coverage. Both are C, so neither reaches the default `min_evidence='B'` deck, and
> the kept factor still carries `homref_sensitive` in `caveats`. Pinned by
> `test_api_upgrades.CollapseHelperTests.test_all_c_group_may_differ_now_that_homref_is_registered_at_c`.

Therefore: (a) for every trait key discover evaluates, the kept score is identical in both
tools whenever E has a B member for that key (an X member grades C or D and loses on grade);
when every E member grades no better than the best X member, an X member can win on coverage or
`score_id`, so the kept score
may differ; this is accepted and stated, not hidden. (b) K (`other_scores_for_trait`) may exceed
discover's count for the same key, because it also counts X members. (c) `polygenic_scores` may
have trait keys discover never evaluates (all members in X). New caveats from 1.5 only lower
grades to C, so they do not alter this reasoning.

### 1.2 `best_per_trait` parameter

- `polygenic_scores(..., best_per_trait: bool = False)`; added as the **last** parameter of
  the tool, `_polygenic_scores`, and `_polygenic_scores_hooked`, with default False (D2). The
  three positional callers (tools.py ~1920, ~2477, ~3015) keep working unchanged.
- Order inside `_polygenic_scores`: candidates, per-factor build, `min_coverage` filter,
  then collapse (when true), then `order_by` sort, then `offset`/`limit` slice.
  `total_matches` counts collapsed results when true, factors otherwise.
- Only factors that survive the `min_coverage` filter take part. A score with no percentile
  or flagged `homref_sensitive` still takes part (the key does not use percentile); see the
  invariant in 1.1 for how this differs from discover's member set.
- `trait` is a substring filter, so `trait='diabetes'` may span several trait keys: the result
  has one score per key, not one in total.
- New optional field `RiskFactor.other_scores_for_trait: int | None = None`: set to K (the
  number of other scores sharing the trait key among the filtered candidates) on kept factors
  when `best_per_trait` is true; None otherwise. It is a field, not a caveat: unknown caveats
  grade D in `_grade_prs`.
- When `best_per_trait` is true and any kept factor has K > 0, add a `notes` line saying
  results were collapsed to one score per trait and to call without `best_per_trait` for all
  scores.
- `PrsOut` (schemas.py ~288) has only `total_matches`, `factors`, `next` today. It gains
  `notes: list[str] = []` (default empty, so existing constructions and serialisations keep
  working). `PrsOut` is added to the schemas.py edit list and to the `specs/mcp.spec.md` update.
- `discover`'s drill-down hook `polygenic_scores(trait=...)` is unchanged (all scores).

### 1.3 Performance catalog: `build_prs_performance.py` and storage

Per D1 the data lives in its own file `data/prs_performance.db`, never in `prs.db`.

**Config.** `mcp_server/config.py` gains `prs_performance_db_path()` returning
`$PRS_PERF_DB` else `SCRIPT_DIR/"data"/"prs_performance.db"`, registered in the same
label-to-env mapping the other catalogs use (config.py ~291) so `connect_ro("prs_performance")`
works read-only. `catalog_sig` is untouched and never computed on this file.

**Builder** (repo root, style of `build_pop_freq.py`):
- Inputs: three PGS Catalog bulk CSVs, from `--metrics`, `--samples`, `--scores` paths or one
  `--src-dir` containing `pgs_all_metadata_performance_metrics.csv`,
  `pgs_all_metadata_evaluation_sample_sets.csv`, `pgs_all_metadata_scores.csv`. The script does
  not download; downloading is a documented manual step (URL base
  `https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/`).
- Output: `--out` (default `config.prs_performance_db_path()`). Built to a temp file in the same
  directory then atomically renamed, so it is idempotent and never leaves a half-built file.
  Prints input row counts, rows written, rows with NULL metric, rows with NULL `superpop`,
  distinct scores covered, output bytes.
- Exit codes: 0 built; 1 runtime failure (unreadable or malformed input, missing required
  column; the existing output is left in place); 2 usage error (bad arguments, missing input
  file).
- Table (DDL a module constant):
  ```sql
  CREATE TABLE prs_performance (
    ppm_id TEXT PRIMARY KEY, score_id TEXT NOT NULL, pgp_id TEXT, pmid TEXT,
    external INTEGER NOT NULL,       -- 1 when pgp_id differs from the score's development PGP
    ancestry TEXT,                   -- broad categories verbatim, '|'-joined
    superpop TEXT,                   -- EUR/EAS/SAS/AFR/AMR when ALL categories map to one, else NULL
    n_individuals INTEGER,
    metric TEXT, estimate REAL, ci_lower REAL, ci_upper REAL);
  CREATE INDEX idx_prs_performance_score ON prs_performance(score_id);
  CREATE TABLE prs_performance_meta (key TEXT PRIMARY KEY, value TEXT);
  ```
  `prs_performance_meta` records source file names, sha256, build date and the PGS Catalog
  citation (Lambert et al., Nat Genet 2024, doi:10.1038/s41588-024-01937-x), for attribution.
- One row per evaluation (PPM). A row with no parsable metric is still written with NULL
  metric (it counts as an evaluation).
- Joins and parsing rules:
  - Evaluation to sample set on `PSS`. A PSS spanning several sample-set rows: sum
    `Number of Individuals` (float strings such as "2221.0" parsed; empty is NULL; case counts
    are not stored because nothing reads them) and union the ancestry categories.
  - The sample-set `Polygenic Score (PGS) ID` cell may list several scores; the join is on PSS
    only, and the evaluated score is the metrics row's `Evaluated Score`.
  - `external` = the evaluation's PGP differs from the score's `PGS Publication (PGP) ID` in
    the scores CSV. If either PGP is missing, `external` is 0 (conservative: claims no
    independence it cannot show).
  - `Broad Ancestry Category` splits on ", " except that the category "Greater Middle Eastern
    (Middle Eastern, North African or Persian)" is protected from splitting.
  - **Ancestry mapping (D6, conservative).** Only: European to EUR; East Asian to EAS; South
    Asian to SAS; African unspecified, African American or Afro-Caribbean, Sub-Saharan African
    to AFR; Hispanic or Latin American to AMR. Everything else (Greater Middle Eastern, Asian
    unspecified, South East Asian, Oceanian, Central Asian, Native American, Other, Other
    admixed, Not reported, NR, empty) is unmapped. `superpop` is set only when every category
    of the evaluation maps to the same superpopulation; mixed or unmapped gives NULL, and such
    evaluations never count as "the person's ancestry".
  - **Headline metric per row**, first available in this order: AUROC, C-index, first R2-type
    pair in `Other Metric(s)`, OR, HR, Beta, else NULL. **R2-type predicate (deterministic):** a
    pair is R2-type iff its name matches the regex `(?<![A-Za-z])R(?:2|²)` (case-insensitive),
    i.e. contains "R2" or "R²" not preceded by a letter; the first such pair in the Catalog's
    listed order wins. So "R²", "partial R²", "partial-R2", "Incremental R2...", "Nagelkerke's
    Pseudo-R²" and "Variance explained (Nagelkerke's R2*100)" are R2-type; "Partial Correlation
    (partial-r)" is not (a correlation, not R2) and is skipped. A `*100` label is kept verbatim
    and its number is stored as printed (a percentage, not rescaled; no unit is invented). Standard columns parse as
    `est [lo,hi]` or `est (se)` (an SE is not an interval: `ci_lower`/`ci_upper` stay NULL).
    `Other Metric(s)` parses as `name = number[, name = number...]` with a name-then-number
    regex that tolerates commas inside names; a number followed by `[lo, hi]` fills
    `ci_lower`/`ci_upper`, one followed by `(se)` or nothing leaves them NULL. `metric` is the label as the Catalog prints it
    (for the standard columns, the column's short label: "AUROC", "C-index", "OR", "HR",
    "Beta"). No unit is invented.
- **Suite isolation.** A present default file must never change existing tests (real PGS ids
  could coincide with fixture ids and alter caveats, grades, and the `_prs_basis` pins in
  `tests/test_discover.py` ~590-602, 1233, 1286). So: `tests/__init__.py` gains
  `os.environ.setdefault("PRS_PERF_DB", <path in a non-existent directory>)`, next to the
  existing `GENOSCOPE_USAGE_LOG` default; because `unittest discover -s tests` skips
  `tests/__init__.py` (its own comment says so), `tests/test_api_upgrades.py` also forces
  `PRS_PERF_DB` to a non-existent path at import (before any `mcp_server` import) and restores it
  per test. The suite must pass under the brief's exact binding command, which sets no
  `PRS_PERF_DB` (`GENOSCOPE_USAGE_LOG=off .../python -m unittest discover -s tests`), relying on
  that import-time force; Verification also runs it with `PRS_PERF_DB` set. CI
  (`.github/workflows/tests.yml`) is not edited and is not claimed to set the variable: `data/`
  is gitignored so CI never has the file, and the workflow is outside this stream's allowed
  files. Tests that need performance data point `PRS_PERF_DB` at
  their own fixture DB (and restore it). "Grades identical to before" is thus independent of
  whether `data/prs_performance.db` happens to exist. `tests/__init__.py` is added to the
  existing-test edit list.
- Verification run (success criterion): run once against the real current PGS Catalog files,
  downloaded under `/tmp/claude-1000/s/470482332199/scratchpad/dl/api-upgrades/` (never in the
  repo; delete files over 5 MB afterwards). The real run MUST pass `--out` under that same
  scratchpad directory (e.g. `.../dl/api-upgrades/out/prs_performance.db`); it must never use
  the default `--out`, which is `data/prs_performance.db` inside the worktree (gitignored, so a
  stray file would go unnoticed). Before the final test run, check that
  `data/prs_performance.db` does not exist in the worktree. Report row counts and compare with research §3:
  24,088 evaluations (release 2026-11-24), 6,962 distinct scores, 2,618 NULL `superpop`,
  3,634 external; differences are explained (a newer release) or investigated, not hidden.

### 1.4 `validation` block (query time)

`RiskFactor.validation: PrsValidation | None = None` (new small models in `schemas.py`):

```
PrsHeadline:   metric: str | None, estimate: float | None, ci_lower: float | None,
               ci_upper: float | None, n: int | None, ancestry: str | None,
               external: bool, pmid: str | None
PrsValidation: evaluations: int, external_evaluations: int, ancestries: list[str],
               matches_population: bool | None, headline: PrsHeadline | None, note: str
```

- Lookup reads only `prs_performance` through `connect_ro("prs_performance")`, once per call
  for all returned factors (batched `score_id IN (...)`, at most 900 ids per statement). It
  never touches `prs_models`. It runs after the collapse and the slice for the returned
  page, but the grade inputs (1.5) need it for every factor that takes part in a collapse, so
  when `best_per_trait` is true it runs on the pre-collapse set (the small table makes this
  cheap). In fact it always runs on every factor that survives `min_coverage`, in both modes
  (accepted: about 0.14 s on the real file).
- **Population normalisation.** `_polygenic_scores` receives `population` raw. For everything in
  this section and 1.5 (`matches_population`, the headline's first sort key, the
  `not_evaluated_in_population` caveat) the person's superpopulation is
  `pop_known = population.strip().upper()` if that is in `_SUPERPOPS` (tools.py ~988), else None
  (unknown). This normalisation is used only by the new validation logic; it does not change the
  existing reference-panel selection, which keeps comparing `population` as given (so `'eur'`
  gets today's panel behaviour and treats the validation as EUR; accepted and tested).
- `evaluations` counts all rows for the score; `external_evaluations` those with
  `external=1`. **`ancestries`**: for each evaluation row, one entry: the row's `superpop` code
  when `superpop` is non-NULL; otherwise the row's verbatim `ancestry` string (the '|'-joined
  categories as stored, e.g. "Greater Middle Eastern (Middle Eastern, North African or
  Persian)", or "European|African unspecified"), or the literal "not reported" when `ancestry`
  is NULL or empty. The list is the de-duplicated, plainly lexicographically sorted entries. A
  mapped code therefore appears only for rows whose categories all map to that one code (the
  rows `matches_population` counts), and a mixed row (all categories mapped but to different
  superpopulations, or mapped plus unmapped, `superpop` NULL) is never shown as a code.
- `matches_population` is None when `pop_known` is None; otherwise True iff at least one
  evaluation has `superpop` equal to `pop_known`. Consequently `ancestries` contains `pop_known`
  iff `matches_population` is True.
- **Headline (D5)**: one evaluation chosen by this order: (1) `superpop` equals `pop_known`
  (when known); (2) `external=1`; (3) largest `n_individuals` (NULL last); (4)
  smallest `ppm_id`. `headline` is null only when `evaluations` is 0. `headline.ancestry` is
  the verbatim `ancestry` string. A headline row with NULL metric is returned with metric
  null and its N and ancestry; it is not skipped.
- `note` templates (deterministic strings; `{A}` is `", ".join(ancestries)`, mixing codes and
  verbatim strings as defined above): zero evaluations: "no published evaluation in the PGS
  Catalog"; `pop_known` set, at least one evaluation, no match: "evaluated only in {A} samples;
  none in {POP}" (e.g. "evaluated only in EUR samples; none in AFR", or "evaluated only in
  European|African unspecified samples; none in EUR" for a mixed-only score); otherwise: "N
  evaluations (K by another publication) in {A}". Notes say what was measured; no
  claim about predictive quality is made. The headline's metric label is shown verbatim and
  the tool description says values are not comparable across scores.
- When the performance file is absent (or the table is missing, or unreadable): `validation`
  is None on every factor, grades are exactly as before this feature, and `notes` carries one
  line per call. Presence is checked once per call, independently of the id list, so the line is
  emitted whenever the file or table is absent, including when `_prs_candidates` is empty (the
  early `PrsOut(total_matches=0, factors=[])` return carries `notes=[line]`), when the page is
  empty (offset beyond the end, or everything dropped by `min_coverage`), and when
  `best_per_trait` is set. When the file and table are present no line is emitted, even for an
  empty page. The line is: "PGS Catalog performance data not built (run build_prs_performance.py);
  validation omitted and grades do not account for it" (D1). Never raises.
- **Where the note surfaces.** The lookup returns the note to its caller (a small
  `(validation_by_score, note | None)` result), and `_polygenic_scores` puts it in
  `PrsOut.notes`. `_discover_prs` discards the `PrsOut` wrapper today, so it explicitly appends
  the same note to its own `notes` (after its existing notes, once), and so it reaches
  `DiscoverOut.notes` through `_discover`. Decision: yes, discover propagates it, because
  `discover(lens='polygenic_extremes')` grades without the validation signal in that state and
  CLAUDE.md rule 11 (fail loud) and the brief ("a missing catalog must degrade to a clear notes
  message") forbid saying nothing. The note is emitted on every `_discover_prs` return path
  including the early return with zero candidates ("no candidates for lens ..."), since the
  grading it qualifies happened either way. The internal count call in `genome_summary`
  (tools.py ~2477) uses only `.total_matches`; it discards notes and surfaces nothing, and a
  missing performance file must not make it fail. Consequence for 1.1's "unchanged" claim:
  every existing `polygenic_extremes` test now has this one extra note, since no performance
  file exists in the fixtures; the claim is therefore "kept scores, K, and trait order
  unchanged; notes gain exactly this line". The existing tests whose notes assertions change:
  only `tests/test_discover.py` `test_only_mismatch_note` (~1361, whole-list `assertEqual`).
  The others use `assertIn`, `count`, or `any`, and `test_notes_exist_once_on_both_layers`
  (~1368) compares inner and outer notes (equal) and uniqueness (the note appears once).

### 1.5 Grade rule (D4)

New caveat tokens, added to `_PRS_KNOWN_CAVEATS` so they do not trigger the fail-closed D:
- `no_published_evaluation`: performance data present and the score has zero evaluations.
- `not_evaluated_in_population`: performance data present, the caller's superpopulation is
  known, the score has at least one evaluation, and none has `superpop` equal to it.

`_polygenic_scores` appends these to `RiskFactor.caveats` after the existing caveats. In
`_grade_prs` both tokens yield C (like `low_coverage`); D still arises only from an
unrecognised caveat. The `_grade_prs(caveats, ancestry_flag)` signature does not change, so
`discover` and the collapse need no extra plumbing, and existing grade pins stay valid.
Statements:
- Performance data present, population known, an evaluation in that superpopulation exists
  (any publication): the new rule adds no caveat; the score can still be C or D for existing
  reasons, and is B otherwise.
- Zero evaluations: C at most, whatever the population (interpretation of D4: "a score with
  no evaluation at all is at most C" is read as independent of the population clause).
- Population unknown, evaluations exist: no downgrade. Performance file absent: no downgrade.
- Metric values, N, external-ness and the headline never change the grade. A is never given.
- **`_prs_basis` wording.** Its signature becomes `_prs_basis(coverage, caveats,
  ancestry_flag, validation=None, population=None)`: `validation: PrsValidation | None` and
  `population: str | None` (the normalised `pop_known` of 1.4, via one shared helper). `_discover_prs`
  passes `f.validation` and its normalised population (`validation` is non-None exactly when the
  performance file is present). The `PrsValidation` model gains no population field. With `validation=None` (file absent, and every existing
  caller and pin) the output is exactly the current string, including "no validation metric
  stored". With `validation` present the fixed clause "no validation metric stored" is
  replaced (never kept alongside) by the evaluation summary: "PGS Catalog evaluations: N (K by
  another publication) in {A}" (`{A}` as in 1.4), or "no published evaluation in the PGS
  Catalog" when N is 0 (this is also the `no_published_evaluation` clause; it is not repeated).
  When the `not_evaluated_in_population` caveat is present (which implies `population` is
  not None) a further clause "; no published evaluation in the person's ancestry (<POP>)" is
  appended after the summary, with <POP> = `population`. Example, EUR-only evaluations, AFR
  person, coverage 0.99, one evaluation: "published PGS Catalog score; coverage 0.99; PGS Catalog
  evaluations: 1 (0 by another publication) in EUR; no published evaluation in the person's
  ancestry (AFR)". The remaining clauses (low
  coverage, mismatch, unrecognised caveat) follow as today. Metric values do not appear in the
  basis.
- `discover` therefore grades with the new rule automatically (its `population` is passed to
  `_polygenic_scores`); this is the only behaviour change to `discover`, and it only lowers B
  to C in the cases above. `discover`'s per-trait winner can change as a result (grade comes
  first in the key); that is intended and shared with `best_per_trait` by construction.

### 1.6 Tool text

`polygenic_scores` docstring (and the `RiskFactor.caveats` comment in schemas.py, which lists
the same tokens today) gains the two new tokens: "Caveats: low_coverage, no_reference_distribution,
palindromic, homref_sensitive (an extreme that may come from assuming reference),
no_published_evaluation, not_evaluated_in_population" so the description is not silently
incomplete; the extra characters are paid for inside the 1,500 budget by trimming existing
wording in that docstring only. It also gains one short clause for `best_per_trait=True` (keeps the best-graded
score per trait; results still follow `order_by`) and one for `validation` (evaluated in which ancestries; metric
labels are not comparable across scores). It must stay at most 1,500 chars after whitespace
normalisation; only about 40 chars are free today, so trim existing wording in that
docstring only. `tests/test_steering_text.py` constraints apply (every `name(arg=...)` is a
real tool and parameter; `polygenic_scores` still mentions `discover`).

## Part 2. `list_vocabulary`

New module `mcp_server/vocabulary.py` with its Pydantic models; registered by one added
import line in `mcp_server/server.py`. Resources are unchanged.

- Signature: `list_vocabulary(kind: str, contains: str | None = None, limit: int = 50,
  offset: int = 0)`, `@mcp.tool()` over `@tool_guard` (D7). `kind` is a plain `str` validated
  in code (a `Literal` would be rejected by the framework before `GenoscopeError` could
  explain). Description opens "Use when ...", at most 1,500 chars, says it is for clients
  that cannot read `genome://prs/topics` / `genome://mesh`.
- Result `VocabularyOut(Capped)`: `kind`, `total_matches` (count after `contains`, before
  paging), `entries` (the `LIST_FIELD`), `notes: list[str]`, `next: list[str]`. Entry model
  `VocabularyEntry` with declared fields `name: str`, `score_count: int | None = None`,
  `traits: list[str] | None = None`, `ui: str | None = None`, `n: int | None = None`,
  `major_n: int | None = None`. All six keys are always serialised (no exclude-none mechanism);
  fields not applicable to the kind are `null`. `prs_topics` fills `name`, `score_count`,
  `traits`; `mesh` fills `name`, `ui` (may itself be null), `n`, `major_n`. The resource-equality
  test compares the kind's applicable fields against the resource entries.
- `kind='prs_topics'`: the same topics, ordering (most scores first, then topic) and trait
  lists as `_prs_topics` (`prs_score_topics` joined to `prs_scores`). `kind='mesh'`: the same
  descriptors, ordering (document frequency desc, then descriptor), `ui` (MAX), `n`, `major_n`
  as `_mesh_vocabulary`. The module has its own queries because the resource helpers cap
  before returning; a test asserts the full uncapped list equals the resource's list (same
  order and values) so the two cannot drift.
- `contains`: case-insensitive substring; for `mesh` on the descriptor; for `prs_topics` on
  the topic name or any of its trait labels. Empty or whitespace-only `contains` is treated as
  None.
- Paging runs on the full filtered list, then `Capped` applies on the returned page (D7).
  `limit` is clamped to 1..200 (default 50), `offset` to >= 0. When more entries remain
  beyond the page, `next` has the ready call
  `list_vocabulary(kind='<kind>'[, contains='<contains>'][, limit=<limit>], offset=N)` with
  `N = offset + len(entries)`: `contains` is included only when not None (after the
  empty-to-None normalisation), and `limit` only when it differs from the default 50, using the
  clamped value, so a caller who used a non-default limit keeps the same page size. The string
  is built with `repr`-style single quotes for string values and is exactly reproducible in a
  test (e.g. `"list_vocabulary(kind='mesh', contains='diab', limit=20, offset=20)"`);
  when `Capped` truncates a page, the standard truncation note and resume `next` apply
  (`_cap_response` reads `kwargs["offset"]`).
- Errors: unknown `kind` raises `GenoscopeError` (structured `ErrorOut` through `tool_guard`)
  naming the two valid values. Two distinct missing-source cases:
  - The database file itself is absent (`prs.db` for `prs_topics`, the pubmed db for `mesh`):
    `config.connect_ro` raises `NotFound`, which propagates through `tool_guard` as the usual
    structured `ErrorOut` (the same condition for which the resources return
    `error_payload(...)`), not an empty result. Decision: other tools do the same for absent
    data, and an empty list would look like "no vocabulary" rather than "not installed".
  - The file exists but the table is missing (no `prs_score_topics`; no `mesh`): an empty
    result (`total_matches` 0, `entries` empty) with one `notes` line using the resources'
    existing wording: `prs_topics` "no PRS source built (run build_prs_models.py)"; `mesh`
    "this corpus carries no MeSH data". The resources have a note for both table cases, so no new
    wording is needed.
- Offsets beyond the end return empty `entries` with `total_matches` intact.
- Read-only connections only (`config.connect_ro("prs")` / `("pubmed")`), blocking work in
  `asyncio.to_thread` as other tools do.
- `next` order and content (a presence check guards nothing; entries come from the database
  itself): first the paging hook above when more entries remain, then, for `kind='prs_topics'`
  only and only when the page has at least one entry, `polygenic_scores(topics=['<name of the
  first entry on the page>'])` (string via `repr`, e.g. `"polygenic_scores(topics=['diabetes'])"`).
  `kind='mesh'` emits no follow-up hook (no tool takes a descriptor as a parameter); its `next`
  is only the paging hook, or `[]`. At most 2 strings. `tests/test_summary_hooks.py` `_TOOLS`
  gains `"list_vocabulary": list_vocabulary` (definite edit; the paging string is itself a
  `list_vocabulary(...)` call), and its ~1030 assertion becomes `seen == set(_TOOLS) -
  {"query_variant", "genome_summary", "list_vocabulary"}` with a comment that `list_vocabulary`
  hooks are executed through `_exec_hook` in `tests/test_api_upgrades.py` (every emitted string
  resolves and is not an `ErrorOut`).
- Description must not contradict `INSTRUCTIONS`, which already names `list_vocabulary`
  (`test_instructions_name_every_tool` passes as-is).

## Part 3. Call confidence on `query_findings`

- `schemas.py`: move `CallQuality` above `Finding`; add `Finding.call: CallQuality | None =
  None` (D8). Flat `dp`/`gq` fields are not added.
- `_query_findings`: replace `carried = [f for f, _ in pairs]` so each `snpedia` finding's
  `call` is set from the matched genome row of its pair: `dp`, `gq` (None when the genome has
  no such column, using the same `"dp" in row.keys()` guards as discover), `filter` (the row's
  `filter` value), `low_confidence = _low_confidence(dp, gq, filter)` (imported/reused, not
  copied; thresholds `_DP_MIN = 10`, `_GQ_MIN = 20`; None means unknown, not low).
- `pmid` and `genoset` findings keep `call = None`. No change to ordering, paging, counts or
  other fields.
- The `query_findings` description gains at most a short mention of `call`; the budget is
  1,900 chars (1,838 now). No filter parameters.
- Backlog: move `specs/backlog/genotype-confidence.spec.md` to
  `specs/implemented/genotype-confidence.spec.md`, changing its status line to "superseded by
  `specs/api-upgrades/spec.md` Part 3; stale in 11 places per research §5", and nothing else.
  (The directory is not a git repository in this environment; use `mv`/`git mv` as available.)
  If `specs/api-upgrades/` is later archived the pointer is updated by the orchestrator.

## Tests: `tests/test_api_upgrades.py` (hermetic, no skips)

Each test's docstring says why the behaviour matters (CLAUDE.md rule 8). Fixtures follow
`tests/test_prs.py` (prs.db via `build_prs_models.create_schema`, genome with precompute) and
`tests/test_tools.py` (genome with `dp`/`gq`), with a small performance DB built by calling the
builder on tiny CSV fixtures (also exercising the builder end to end), pointed at by `PRS_PERF_DB`.

1. Collapse: discover only returns in-tail traits and applies `min_evidence`, so the kept set
   is not observable from its output on an arbitrary fixture. The test therefore (a) uses a
   fixture where every trait is in a tail (percentile >= 99 or <= 1) and calls discover with
   `min_evidence='D'`, `limit` large, then compares the `(trait key, score_id)` pairs of its
   insights with `polygenic_scores(best_per_trait=True)` on the same keys; and (b) compares the
   shared helper `_collapse_best_per_trait` directly on discover's member set versus
   `polygenic_scores`' member set. Cases: a tie on grade and coverage resolved by `score_id`;
   a group with a B member plus a no-percentile member and a `homref_sensitive` member (kept
   score identical in both tools, K larger in `polygenic_scores` by the two extras); a group
   whose only members are no-percentile or `homref_sensitive` (a trait key present in
   `polygenic_scores`, absent from discover); a group whose discover members are all D with an
   extra member of higher coverage (kept scores may differ; asserts the documented behaviour).
   Also: `total_matches` equals the number of trait keys; paging with `limit=1` walks all traits
   with stable order; default False returns all scores; `other_scores_for_trait` is K; the
   `PrsOut.notes` collapse line appears iff some K > 0.
2. Validation present: counts, external count, `ancestries`, headline selection order (matching
   ancestry beats external beats size beats id), verbatim metric label, CI absent when the
   source had an SE.
3. Validation absent cases (the discover half also covers 1.4's note propagation: the note is in
   `DiscoverOut.notes` once, including on the zero-candidate early return, and `genome_summary`
   is unaffected): score with zero evaluations (`validation` with 0 and null headline,
   caveat `no_published_evaluation`); performance file missing, table missing: `validation`
   None on all factors, grades identical to a run without the feature, one `notes` line; the same
   single line on the zero-candidate early return, on an offset beyond the end, and when
   `min_coverage` drops every factor; no line when the file is present and the page is empty.
4. Ancestry mismatch: population EUR/AFR vs evaluations only EUR gives
   `not_evaluated_in_population`, grade C, `matches_population` False; unmapped-only ancestry
   (e.g. Greater Middle Eastern) does not count as a match; mixed ancestry set has NULL
   `superpop`; population unknown gives no downgrade. Mixed rows: 'European|African
   unspecified' (mapped to different superpopulations) and a mapped-plus-unmapped row give
   `ancestries` containing the verbatim string and no code, `matches_population` False for an
   EUR person, `note` "evaluated only in European|African unspecified samples; none in EUR",
   and caveat `not_evaluated_in_population`; a score with an additional pure-EUR row lists
   both and matches. Lower-case or padded population (' eur ') is normalised for validation
   while the reference-panel selection is unchanged. `_prs_basis` with `validation=None` equals
   the current string; with validation present it never contains "no validation metric stored";
   the exact example string of 1.5 is pinned (including the "(AFR)" clause), and the zero-evaluation
   basis has the "no published evaluation in the PGS Catalog" clause once.
5. Grade rule: table-driven `_grade_prs` with the new tokens (C), unknown token still D,
   existing pins unchanged; metric values (a tiny AUROC) do not change the grade.
6. Builder: parsing of `est [lo,hi]`, `est (se)`, `Other Metric(s)` with comma names, R2-type predicate (accepted: "R²", "partial-R2", "Nagelkerke's R2*100" kept verbatim with
   its printed number; rejected: "Partial Correlation (partial-r)", which falls through to OR/HR/
   Beta or NULL), `Other Metric(s)` value with `[lo, hi]` filling the CI and with `(se)` leaving it
   NULL, multi-row PSS summation (individuals only), comma-containing ancestry category, `external` derivation, idempotent rerun,
   exit codes 0/1/2, `prs.db` untouched (size and mtime equal before and after, so
   `catalog_sig` is stable).
7. `list_vocabulary`: both kinds; paging (`limit`/`offset`, beyond-end, clamping); `contains`
   filter (case-insensitive; topics match on trait labels); `total_matches`; unknown kind error
   text; table missing gives empty-with-note (exact strings in Part 2) for both kinds; database
   file absent gives the `NotFound` `ErrorOut` for both kinds; `next` string exact for default
   limit, non-default limit, and `contains` set/unset; a page larger than the response cap is capped with the
   truncation signal; uncapped full list equals the resource payload's list.
8. `call` on findings: with `dp`/`gq` columns (values, low-confidence true for dp<10, gq<20 or
   filter not PASS); without the columns (`dp`/`gq` None, `low_confidence` from filter only);
   pmid and genoset findings have `call` None.
9. Description tests live in the existing `tests/test_steering_text.py` (see below); this file
   adds a check that `list_vocabulary` is registered and its description starts "Use when".

Existing-test edits, each listed in the hand-back, made only where a pinned field set or
description changes: `tests/test_discover.py` `test_output_models_gain_no_fields` (~425-430)
reworded to assert the new intent (`Finding` gains only the nested `call`, not flat `dp`/`gq`);
`tests/__init__.py` (the `PRS_PERF_DB` default above); `tests/test_discover.py`
`DiscoverPrsAllMismatchTests.test_only_mismatch_note` (~1361, the only `assertEqual` on a whole
`polygenic_extremes` `notes` list) to include the new missing-file note (1.4); other notes
assertions there use `assertIn`/count/`any` and are unaffected;
`tests/test_summary_hooks.py` (`_TOOLS` and the ~1030 `seen` assertion, as specified in Part 2);
`tests/test_steering_text.py` only if description lengths require it. No other existing test is edited (the `_prs_basis` pins stay valid because they run without a
performance file; see 1.5).

## Docs

`specs/mcp.spec.md`: update only this stream's own sections: add the `list_vocabulary` tool
(section 8), the `best_per_trait`/`validation` additions to `polygenic_scores`, the `call`
field on findings, `PrsOut.notes`, the new catalog `data/prs_performance.db` (`PRS_PERF_DB`) in the layout and
configuration sections (7.x, 14).

## Files this stream edits

New: `build_prs_performance.py`, `mcp_server/vocabulary.py`, `tests/test_api_upgrades.py`.
Edited: `mcp_server/tools.py` (the `polygenic_scores` section and its worker, `_query_findings`
snpedia call fill, `_grade_prs` neighbourhood and `_PRS_KNOWN_CAVEATS`, `_prs_basis` clauses,
the collapse helper and its use in `_discover_prs` including the missing-file note, two
docstrings), `mcp_server/schemas.py`
(`RiskFactor` including its `caveats` comment, `PrsOut` (`notes`), `Finding`, `CallQuality`
move, new small models), `mcp_server/config.py` (path
function and label), `mcp_server/server.py` (one import), `specs/mcp.spec.md`, the backlog
move, and the listed tests. Not touched: `app.py`, `prompts.py`, `skills/`, `resources.py`,
`prs.db` build scripts, `webapp.py`.

## Verification

- `GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests`
  (the brief's exact command, no `PRS_PERF_DB`), and the same with
  `PRS_PERF_DB=/nonexistent/prs_performance.db` prefixed, both pass with zero skips (baseline 425 OK), and
  `GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py`
  passes 6/6.
- The one real run of `build_prs_performance.py` (1.3) writes under the scratchpad (explicit
  `--out`), and is reported with counts versus research §3.
- Deploy ordering note for the orchestrator: shipping `data/prs_performance.db` needs no
  precompute rerun (D1). Until it ships, behaviour is as before this feature.

## Decisions taken in this spec (not in decisions.md; reversible by the orchestrator)

- Zero-evaluation scores are C irrespective of population knowledge (reading of D4).
- New caveat tokens carry the grade rule, so `_grade_prs`'s signature and existing pins hold.
- `other_scores_for_trait` as a field on `RiskFactor` (not a caveat, which would grade D).
- `external` is 0 when either PGP is missing; ancestry mapping and headline order exactly per
  D5/D6.
- `kind` is a `str` validated in code; `limit` default 50, max 200.
- `discover` propagates the "performance data not built" note (once, all return paths); this
  changes one existing test's whole-list notes assertion (1.4).
- `list_vocabulary` with the database file absent returns the `NotFound` `ErrorOut`; with only
  the table missing, an empty result plus the resources' note wording (Part 2).
- Validation uses a normalised population (`strip().upper()` in `_SUPERPOPS`); reference-panel
  selection is untouched (1.4).
- `ancestries` lists the verbatim string for any row without a single mapped `superpop` (1.4).
- New caveat tokens are added to the `polygenic_scores` docstring and `RiskFactor.caveats`
  comment (1.6).
- `_prs_basis` takes a `population` keyword (normalised `pop_known`) rather than growing
  `PrsValidation`; `n_cases` is not stored; the missing-file note is emitted on every
  `polygenic_scores` path including empty ones; `list_vocabulary` emits a `polygenic_scores`
  hook for `prs_topics` only; `VocabularyEntry` serialises all fields with nulls.
- Resource helpers are not reused (they cap before returning and `resources.py` is out of
  scope); an equality test guards drift.

## Open questions

None. D9 settles escalations; every judgement call in research §9 is covered by D1 to D8.
