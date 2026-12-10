# Plan: traits-v2 (multi-site models in the traits panel and the `fun` lens)

Implements `spec.md` exactly; `decisions.md` D1 to D12 binding; repo `CLAUDE.md` (11 rules:
surgical edits, tests state why, fail loud) and the brief's shared v2 rules apply. Nothing in
this plan adds scope beyond the spec. Worktree `/home/robert/genex-wt/traits-v2`; all paths
below are relative to it. Never touch `/home/robert/genex`; no push, PR or deploy.

## Approach

Everything lives in `mcp_server/tools.py` inside the `# --- fun lens` block (lines ~3103 to
3550 today: `_Panel`, `_validate_trait`, `_read_panel`, `_classify_site_row`, `_site_rows`,
`_FunCtx`, `_Geno`, `_determine_genotype`, `_fun_pop_freq`, `_discover_fun`). The work splits
into four layers, each landing green before the next:

1. Loader: schema v2 (`models` list, `blood_group` category, `_validate_model`, panel-wide
   uniqueness across traits and models). Pure functions of JSON; tested with synthetic
   fixtures in a new `tests/test_traits_v2.py`.
2. Rule evaluation as pure functions over counter values (lookup, thresholds, any_allele,
   ancestry override, monotone enumeration). No DB access, so the 81-tuple ABO enumeration
   and the unread-subset enumerations are cheap unit tests.
3. Genome reading: indel-evidence gate, `_determine_model_site` (windowed, span-overlap
   classification), per-site result, hard stop, `not_all_assumed`, then the rule step.
4. Lens integration: `_discover_fun` builds model insights, new sort key, new notes, counts.

Design choices and rejected alternatives:

- **Do not reuse `_classify_site_row`/`_determine_genotype` for model sites.** The single-SNP
  path deliberately `ignore`s anchored indels and accepts only SNV alleles; the spec requires
  the opposite for models (any overlapping non-exact row is `unexpected_allele`). A flag on the
  old function would risk the "byte-identical single-SNP behaviour" criterion. Instead a new
  `_classify_model_row` and `_determine_model_site` are added, and only the **missing-row
  branch** (callable_regions / not_wgs / implausible_reference / assumed; lines 3379-3395) is
  factored out of `_determine_genotype` into a shared helper `_missing_row_geno(gn, snp, ctx,
  allow_assumed_freq=True)`; `_determine_genotype` calls it and its existing tests
  (`DeterminationTests`, `LensNoRowBranchTests`) prove it unchanged. The helper returns the
  same `_Geno` objects, so the model path wraps it. Rejected: duplicating the branch (drifts),
  or generalising `_Geno` (touches the trait path).
- **Row reduction is also shared.** The "no-call / allele outside {ref, alt} / prefer non-ref
  over 0/0 siblings / conflicting rows" reduction from `_determine_genotype` (3365-3378) is
  needed for models with multi-base alleles. Factor it into `_reduce_matching_rows(rows,
  ref, alt)` returning `(alt_copies, call_row)` or a reason, and make `_determine_genotype`
  use it only if the existing tests stay byte-identical; if the refactor needs more than a
  mechanical move, leave the trait path alone and copy ~12 lines (surface it in the report,
  CLAUDE.md rule 6). Decision default: copy for the genotype tuple logic is NOT allowed to
  change trait behaviour; prefer the mechanical extraction.
- **Counters and enumeration evaluate on integers, not strings**, so one function
  `_eval_rule(model, counters, pop) -> outcome_key` serves the real path, the monotone
  enumeration (up to 3^8 assignments x tiny rule = trivial) and the tests.
- **Panel content is not written by this stream.** Until the orchestrator delivers
  `mcp_server/traits_panel.json` v2, work runs against fixtures; the shipped-panel tests
  (groups A, B, G, and edited tests 4-6) cannot pass before delivery. See Risks.

## Steps

Each step lists files, change, and the check. Run the focused module after each step
(`<py> -m unittest tests.test_traits_v2 -v` style; `<py>` is the venv in Testing).

### 1. Constants and `_Panel`
`mcp_server/tools.py`, fun-lens constants block:
- Add `"blood_group"` to `_FUN_CATEGORIES` and `"blood_group": "blood group"` to
  `_FUN_CATEGORY_PHRASE`.
- Add `_INDEL_EVIDENCE_MIN = 10_000`, `_MODEL_OVERLAP_WINDOW = 1000`,
  `_FUN_MODEL_UNDETERMINED_ORDER = _FUN_UNDETERMINED_ORDER + ("no_indel_evidence",
  "all_sites_assumed")`, key sets `_FUN_MODEL_KEYS`, `_FUN_MODEL_REQUIRED`, site/counter/term/
  rule key sets, `_FUN_COUNTER_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,15}")`,
  `_FUN_OUTCOME_KEY = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,30}")`.
- `_Panel`: append `models: list = field(default_factory=list)` as last field (positional
  construction keeps working; `field` is already imported, used by `_FunCtx`).
Check: `python -c "import mcp_server.tools"` and the existing test module still imports.

### 2. `_validate_model(entry, model_index)` and loader changes
`mcp_server/tools.py` next to `_validate_trait`; `_read_panel`.
- `_validate_model` follows the spec's checking order exactly: `not_object`, `unknown_key`
  (a recursive walk: top-level keys, each site, counter, term, rule, row, band, pre_check,
  outcome, evidence), `missing_key` (top-level only), `bad_id`, `bad_title`, `bad_category`,
  `bad_gene`, `bad_sites`, `bad_site.<key>`, `overlapping_sites` (same-chrom spans of
  `[pos, pos+len(ref)-1]`; different chromosomes never compared), `bad_counters`,
  `bad_rule.*` (type, counters, counter, rows, default, bands, outcome, unused_outcome),
  `bad_pre_checks`, `bad_outcomes.<key>` / `bad_outcomes`, then the trait-shared tail
  (`bad_self_check`, `bad_grade`, `bad_basis`, `bad_pmids`, `bad_populations`, `bad_caveats`,
  `bad_curator_note`). Reuse `_nonblank`, `_FUN_ID`, `_FUN_RSID`, `_FUN_CHROMS`. To avoid
  copying the trait tail, extract `_validate_common_tail(entry)` from `_validate_trait`
  ONLY if that is a pure move (the trait function's return strings and order unchanged);
  otherwise duplicate the ~20 lines. Returns `{**entry, "file_index": len(traits)+model_index}`
  - the caller supplies `len(data["traits"])`.
- `_read_panel`: shape check keeps `traits` required list; `models` absent -> `[]`, present
  non-list -> existing wrong-shape fatal; version check `!= 2` -> `unsupported schema_version
  (expected 2)`; "has no traits" fatal only when both lists are empty; run trait validation
  loop unchanged, then the model loop sharing the same `seen_id/seen_rsid/seen_site` sets
  (a model contributes every site's rsid and `(chrom, pos)`; its `duplicate_*` check precedes
  adding; a model that duplicates is skipped as a whole and adds nothing to the sets); skipped
  label for an id-less model `#m<i>`. Return `_Panel(traits, skipped, None, models)`.
- `_load_panel` log line is unchanged (it already logs once per load on `genoscope.panel`).
- Same step, `tests/test_fun_traits.py` edits 1-3 (the loader goes v2-only here, so the
  synthetic-panel helpers must move with it):
  1. `_panel_obj` (line 93): `"schema_version": 1` -> `2` (no `models` key by default).
  2. `LoaderTests.test_fatal_causes_have_exact_strings` (~line 223): the `schema_version=2`
     case becomes `schema_version=1`; all three string expectations -> `unsupported
     schema_version (expected 2)`.
  3. `LensDegradationTests.test_panel_fatal_degrades_with_note` (~1040): expected note ends
     `(expected 2)`; bad value 9 kept.
  Also here: grep `tests/test_fun_traits.py` for any other pin on the 18 traits, `schema_version`, `_Panel(` or panel ids (e.g. `LoaderTests` 182-254, `ShippedPanelTests` 275-325) and list
  any additional edit in the final report before making it.
From Step 2 on, `tests/test_fun_traits.py` is green except the tests that read the shipped v1
file (`ShippedPanelTests`, `ShippedLensTests`, see Risks). Steps 4 and 6 run `DeterminationTests`,
`LensNoRowBranchTests`, `LensOrderingTests` and `LensFieldTests` as the trait-path regression gate.
Check: new loader tests (E) green with fixtures; `LoaderTests` and `LensDegradationTests` green.

### 3. Pure rule evaluation
`mcp_server/tools.py`, new helpers in the fun-lens section:
- `_counter_values(model, copies: dict[rsid -> alt copies])`: ref-term contributes
  `2 - copies`.
- `_apply_rule(model, counters, pop) -> outcome_key`: lookup (row match on tuple, else
  `default`; then `outcome_if_ancestry` for `pop or "unknown"` if the matched row has it - the
  default path has no gate), thresholds (greatest `min` <= value), any_allele.
- `_resolve_unread(model, copies, unread, pop) -> outcome_key | None`: if no unread, the
  outcome; else enumerate every copy assignment (0/1/2) to the unread sites, set of outcome keys; one
  key -> it, else `None`. Enumerate without `itertools` (tools.py does not import it, and no import
  is added): `combos = [()]` then `for _ in unread: combos = [c + (v,) for c in combos for v in
  range(3)]`, all inside the fun-lens section. Assumed/confirmed sites carry 0 alt copies.
Check: unit tests - 81 ABO tuples (every `b != b2` tuple -> `indeterminate`), thresholds and
any_allele boundaries, ancestry override for AFR/unknown/EUR/AMR, forced TAS2R38 cases.
While the shipped panel is undelivered these use temporary real-coordinate fixture models
(see Step 8). They are scaffolding only: the final versions of these tests load the shipped
models (Step 8, Step 10).

### 4. Genome reading
`mcp_server/tools.py`:
- Extract `_missing_row_geno` from `_determine_genotype` (mechanical move; trait tests prove
  identity). For indel sites no `ref_freq` lookup is performed (`implausible_reference` is
  skipped when `len(ref) > 1 or len(alt) > 1`).
- `_FunCtx` gains `_indel_ok: bool | None = None` and `indel_evidence(gn)`: bounded
  `SELECT count(*) FROM (SELECT 1 FROM variants WHERE length(ref) <> length(alt) AND alt
  NOT GLOB '*[^ACGTacgt]*' LIMIT ?)` (an empty-string alt also needs excluding: add `AND alt
  <> ''`), compare `>= _INDEL_EVIDENCE_MIN`; memoised per request. Tests patch
  `tools._INDEL_EVIDENCE_MIN` (read at call time, not bound as a default).
- `_classify_model_row(row, site)` implementing the spec table in order: `,` in ALT ->
  unexpected; exact -> `match`; same pos/REF with placeholder ALT -> `match`; same pos/REF
  other ALT -> unexpected; single-base REF mismatch at the same pos with single-base site
  ref -> `ref_mismatch`; anything else overlapping -> unexpected. Rows are fetched by
  `_model_site_rows(gn, site)`: same ordering as `_site_rows`, `pos BETWEEN site.pos - W AND
  site.pos + len(ref) - 1`, then filtered in Python to span-overlap.
- `_determine_model_site(gn, model, site, ctx) -> _SiteRes` (new small dataclass: `kind` in
  called/confirmed/assumed/unread/ref_mismatch, `copies`, `reason`, `call_row`,
  `stored_chrom`).
- `_determine_model(gn, model, ctx, pop) -> _ModelEval` (new dataclass per spec): step 1
  indel gate (no site read) -> step 2 sites -> step 3 `ref_mismatch` hard stop (log once per
  process per model id via `_REF_MISMATCH_LOGGED`) -> step 4 `not_all_assumed` -> step 5
  `_resolve_unread`; unread reason = first of `_FUN_UNDETERMINED_ORDER` among unread sites'
  reasons; `forced_unread` set when an outcome stands with unread sites.
Regression gate before and after the `_missing_row_geno` extraction: `DeterminationTests`,
`LensNoRowBranchTests` (green since Step 2).
Check: DB-level tests (D, C) with `_genome` fixtures and temporary fixture models (switched to
the shipped models in Step 10); the 6 classification rows of the spec table each have a case
using synthetic models (engine mechanics).

### 5. Insight construction
`mcp_server/tools.py`, `_discover_fun`: factor the model insight build into
`_model_insight(model, ev, pop, in_corpus, retracted)` returning `(sort_key, Insight, meta)`.
The trait loop body is untouched except for the two lines Step 6 changes (the `ranked.append`
at tools.py:3535 and the `n_assumed` sum at 3540). Contents per the spec's "Insight fields" table and
caveat order (including the literal formats `assumed_reference_sites: a, b` and
`unread_sites_do_not_change_outcome: a, b`, rsids in site-list order); `call` = weakest called
row (low-confidence first, then lowest `gq`; null when no called row or for a
non-determination); `next` = `query_variant(chrom=<stored chrom>, pos=N)` for called sites in
site order (max 3) then `search_literature(pmid=...)`; empty for non-determination.
Reason texts as a dict constant. `self_check` only for a determinate outcome.
Check: F tests.

### 6. `_discover_fun` integration
`mcp_server/tools.py`:
- Evidence filter on `traits + models`; `withheld` counts both. `kept_models` parallels
  `kept` (tools.py:3444).
- Add model rsids to the single `_fun_pop_freq` query (SNV sites only are looked up, but
  including all is harmless; keep one query) and fill `ctx.ref_freq` for model sites with
  single-base ref (`{ref};{ref}` label).
- The `if kept:` guard (tools.py:3453), the `config.connect_ro("genome")` open and the
  `_fun_pop_freq` rsid list (3445) now cover kept traits plus kept models: `if kept or
  kept_models:` and the rsid list is trait rsids plus every model site rsid, so a models-only
  panel or page still opens the genome and still gets population frequencies. Open the genome
  once; evaluate traits (existing loop unchanged) then models.
- Models: the `_fun_corpus` lookup takes the PMIDs of every kept model whatever its result
  kind. The spec requires `evidence` as for traits (retracted PMIDs removed) and lists
  `curated_citation_retracted` among the three caveats a non-determination carries. Only
  `search_literature` in `next` is omitted for a non-determination.
- Two edits inside the trait loop's tail, both mechanical: (a) the trait
  `ranked.append(((low_conf, outside, grade, file_index), ins, g))` at tools.py:3535 gains the
  leading `False` (the `not_determinate` element), so trait order is unchanged; (b)
  `n_assumed = sum(1 for _, _, g in ranked if g.assumed)` at 3540 reads `_Geno.assumed` from
  the third tuple element, which model entries do not have. Change the third slot to a plain
  boolean `assumed` for both kinds: traits append `g.assumed`; a model entry appends True
  when its result is determinate or indeterminate and at least one site is assumed, else
  False (non-determinations never count). The sum becomes `sum(1 for _, _, a in ranked if
  a)`. Nothing else reads that slot (verify with grep before editing).
- Sort key `(not_determinate, low_confidence_call, outside, grade_ord, file_index)`; traits
  get `False` first element, so trait order is unchanged. Non-determination: low_conf and
  outside both False.
- Notes in the exact spec order: population (existing, outside this function), skipped,
  undetermined traits, not_wgs why, implausible why (trait counts only, unchanged text),
  **models note** (`{n} model(s) were not determined from this genome and are listed after
  every result with a determinate outcome ({reason}: {k}, ...)`, order
  `_FUN_MODEL_UNDETERMINED_ORDER`, only non-determinations), assumed-reference note (count
  now includes models with an assumed site whose result is determinate or indeterminate;
  text unchanged), withheld, empty-result. The empty-result condition `total == 0 and not
  n_und and not withheld` must remain correct with models (models in `total`).
- `total_matches` = eligible traits + all model results.
Check: `DeterminationTests`, `LensNoRowBranchTests`, `LensOrderingTests`, `LensFieldTests` green (regression gate); whole `test_fun_traits.py` green apart from the shipped-panel tests; F tests.

### 7. `specs/mcp.spec.md`
Edit only the fun-lens sentence of the `discover` paragraph as the spec words it. Check by
diff: one paragraph changed.

### 8. `tests/test_traits_v2.py`
New file. Imports `FunCase, _genome, with_panel, _panel_obj, _entry, G1...` from
`test_fun_traits` (`from test_fun_traits import ...`, same style as other modules; check
`tests/__init__.py` import path by looking at how `test_steering_text.py`/`test_summary_hooks.py`
import siblings before choosing). Organise by the spec's groups, one `TestCase` class per
group: `OracleTests` (A), `ReferenceTrapTests` (B), `AboConditionTests` (C), `PolicyTests`
(D), `ModelLoaderTests` (E), `ModelLensTests` (F), `ShippedPanelV2Tests` (G). Helpers:
- `model_entry(**ov)`: a small valid fixture model (2 sites, lookup) used by loader tests;
  plus temporary `abo_model()`, `fut2_model()`, `tas2r38_model()`, `mc1r_model()`,
  `lactase_model()` fixtures so groups B/C/D, the enumerations and the oracle plumbing can be
  developed before the shipped panel exists. They are scaffolding: a second copy of the rule
  tables proves nothing about the shipped file (e.g. a shipped ABO row with b != b2 lies
  outside the 27 verified rows and the oracle in A would not see it). Final versions of
  groups B, C and D, the 81-tuple ABO test and the ABO/FUT2 unread-subset tests load models
  from the shipped panel: `tools._load_panel().models` with `file_index` stripped (as edit 5
  does), or the shipped JSON read from the `SHIPPED` constant and passed as `panel=`, for EUR,
  AFR and unknown ancestry where the spec says so (spec preamble: real panel =
  `mcp_server/traits_panel.json`). Hand-built models remain only as synthetic ones for loader
  (E) and engine-mechanics tests. The fixture functions are deleted in Step 10.
- `panel_with_models(models, traits=())` -> v2 panel obj via `_panel_obj` (after its edit)
  with a `models` key.
- `genome_rows_for(model_entry, copies: dict)` building variant rows (`1 -> 0/1`,
  `2 -> 1/1`, `0 -> none`) from a model's own sites.
- Group F additions: a non-determination whose cited PMID is retracted in the fixture corpus
  drops that PMID from `evidence.pmids` and carries `curated_citation_retracted` (alongside
  only the other two caveats a non-determination may carry); a models-only panel still opens
  the genome and returns model insights.
- Group C(5) ('outcome equals the panel sentence exactly, ends with the not-a-blood-test line')
  compares against the shipped model's sentence, read from the loaded shipped panel.
- Group A (oracle) loads `specs/traits-v2/panel.verified.json` (assert exists), builds each
  genome from the verified entry's `sites` and `rule.input_alleles` (`counts: "ref"` ->
  `2 - value`), runs `discover(lens='fun', population=...)` against the **real shipped
  panel**. Mechanism: `with_panel(obj_or_text)` takes a panel object or JSON text, not a path,
  and `FunCase.world()` always installs a panel through it (synthetic `_panel_obj()` when
  `panel is None`). So read the shipped file (existing `SHIPPED` constant in test_fun_traits.py)
  once, and pass its parsed object (or text) as `panel=` to `self.world(...)`. Patches `_INDEL_EVIDENCE_MIN` to 1 and adds one unrelated indel row,
  `wgs=True`. Row count assert 69 plus placements as the spec says; the TAS2R38 AAI/AAI row
  adds a `callable_regions` track. Verified-id -> shipped-id map hard-coded. Ancestry-gate cases (A and C(3)) obtain
  "population unresolved" with `self.world(..., pop_freq=False)` and no `population=` argument
  (precedent: test_fun_traits.py lines 894 and 971), and assert `out.population is None` so the
  gate case cannot pass vacuously.
- Each test docstring says why the behaviour matters (rule 8). For tests that must fail if
  logic changes, include at least one negative control per policy (e.g. forced vs unforced
  counterparts in D, per spec).
Check: all groups present; no `skipTest`/`skipUnless` anywhere (`grep -n skip tests/
test_traits_v2.py` returns nothing).

### 9. Remaining edits to `tests/test_fun_traits.py` (4-6 of the spec's six; 1-3 landed in Step 2)
These need the delivered panel.
4. `ShippedPanelTests._lactase` and `test_rs4988235_literals` (~298-325): look up the site
   `rs4988235` among `tools._load_panel().models` id `lactase_persistence` sites; literals
   unchanged; populations `["EUR"]`; sentence rule replaced as in the spec.
5. `ShippedLensTests.test_lactase_strand_and_direction_guard` (~1058): v2 panel with only
   the shipped `lactase_persistence` model, one row at rs4988235 (`0/1`, `1/1`) or none with
   `wgs=True`; assert by `outcome` text found by id `lactase_persistence`.
6. `ShippedLensTests.test_shipped_panel_limit_25_is_not_error_out` (~1083): copy `traits`
   and `models`; count compares with `len(traits) + len(models)`; docstring 18 -> 21; the
   `"could not be determined"` note filter is not edited.
Also check `tests/test_discover.py`, `test_summary_hooks.py`, `test_steering_text.py` and
`tests/test_tools.py` for panel-shape dependence (`grep -rn "traits_panel\|_load_panel\|
schema_version" tests mcp_server`); `tools.py:2539` (`_load_panel().traits`) stays correct.
Check: edited module fully green after the panel is delivered; before delivery only the
shipped-panel tests (`ShippedPanelTests`, `ShippedLensTests`), `test_summary_hooks.py` (~507 and
~1040) and `ShippedPanelTests.test_loads_clean` may fail (full list in Risks).

### 10. Panel integration (when delivered)
Orchestrator writes `mcp_server/traits_panel.json`. Then: run `_read_panel()` through a
one-off check: `fatal is None`, `skipped == []`, 16 traits, 5 models in the stated order. If
the loader reports any `unknown_key` or other skip, STOP and report; do not edit data (spec).
Then switch the tests that used temporary fixtures to the shipped models: groups B, C, D,
the 81-tuple ABO test, the ABO/FUT2 unread-subset tests and the forced TAS2R38 cases take
their models from `tools._load_panel().models` (`file_index` stripped) or the shipped JSON via
`panel=`, for EUR, AFR and unknown ancestry as the spec says; delete `abo_model()`,
`fut2_model()`, `tas2r38_model()`, `mc1r_model()`, `lactase_model()` and
`grep -n "_model()" tests/test_traits_v2.py` returns only synthetic-model helpers. Then the
oracle tests (A) and shipped guards (G) must pass.

## Testing

Existing coverage: `tests/test_fun_traits.py` (loader, determination, lens, shipped panel),
`tests/test_steering_text.py` (docstring limits; untouched), `tests/test_discover.py`
(other lenses; confirm unaffected).

New: `tests/test_traits_v2.py` (groups A to G above). Mapping of the success criteria:
- five-model oracle: A; reference traps: B; six ABO conditions: C (one test each, named in
  docstrings); ancestry gate: C(3); indel-evidence gate: C(2); no-call policy: D; non-WGS
  never assumed: B/D; malformed model skipped + log + lens survives: E.
- Count/ordering/notes/envelope: F; shipped panel literals: G.

Commands (both must pass, zero skips; baseline 425 tests, upload 6/6):

```
GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests
GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py
```

Focused loop: `cd tests && GENOSCOPE_USAGE_LOG=off <py> -m unittest test_traits_v2 test_fun_traits`
(adjust to how `discover -s tests` resolves sibling imports). Report final counts and that
`skipped=0`.

## Verification

1. Both commands above, zero skips, counts reported (expect 425 + new tests).
2. Loader smoke on the shipped file: `python -c "from mcp_server import tools; p =
   tools._load_panel(); print(p.fatal, p.skipped, len(p.traits), len(p.models))"` -> `None []
   16 5`.
3. End-to-end through the real tool on a hermetic fixture world (the test harness
   `FunCase.world`): ABO `T>TC` het alone -> blood group A with the not-a-blood-test
   sentence; no ABO rows on WGS+indel -> `O` with assumed caveats; SNV-only WGS -> ABO
   `not determined` with the exact sentence; lens `limit=25` fits the response cap.
4. `git diff --stat` shows only: `mcp_server/tools.py`, `tests/test_fun_traits.py`,
   `tests/test_traits_v2.py`, `specs/mcp.spec.md`, plus the orchestrator's panel. `git diff
   mcp_server/tools.py` hunks all lie in the fun-lens section / panel loader (no import added;
   Step 3 enumerates without `itertools`). No change to
   `schemas.py`, `app.py`, `prompts.py`, `skills/`, the `discover` docstring.
5. No real-data checks here (none on this machine); the orchestrator runs them.

## Risks

- **Panel delivery ordering.** Once the loader is v2-only, the still-v1 shipped file is
  fatal for the lens, so tests that read the shipped file (`ShippedPanelTests`,
  `ShippedLensTests`, group A/G, `test_shipped_panel_limit_25...`) cannot pass before the
  orchestrator delivers. Verified: the shipped file is `schema_version` 1, 18 traits, no
  `models`, so under the v2-only loader `_load_panel().traits` is empty at tools.py:2539 and
  `genome_summary` stops offering `discover(lens='fun')`. Expected pre-delivery failures
  therefore also include `tests/test_summary_hooks.py` at ~line 507 (`out.next ==
  ["discover(lens='fun')", "discover(lens='polygenic_extremes')"]`) and ~line 1040
  (`test_genome_summary_next_follows_its_own_sections`), and
  `ShippedPanelTests.test_loads_clean` in test_fun_traits.py. None of these needs a test edit
  after delivery. Mitigation: implement and verify everything else against fixtures
  first; run the full suite only after delivery; if delivery is not available when code is
  done, report exactly which tests fail and why, using the full list above plus the shipped-panel
  tests (rule 11), never skip them and never edit
  the panel.
- **Trait path regression** from extracting `_missing_row_geno` / row reduction. Mitigation:
  mechanical moves only, run `DeterminationTests` and `LensNoRowBranchTests` (green from Step 2, because
  `_panel_obj` moves to v2 there) after the
  extraction before touching anything else; fall back to duplication if not mechanical.
- **Silent wrong ABO/other call** (the stated medical-adjacent risk). Mitigation: the 81-tuple
  and unread-subset enumerations, per-table-row oracle from the independent verified file,
  the six condition tests, no-call-never-O test.
- **Indel-count query cost** on a 4.87M-row genome (one bounded scan per request, only when a
  model has an indel site). Bounded by `LIMIT`, memoised; accepted by spec. Confirm the query
  uses `length(ref) <> length(alt)` without an index: a full scan stops at 10,000 hits so
  WGS genomes return fast; indel-free genomes scan fully (accepted).
- **`unknown_key` strictness**: the verified file has keys (`literature`, `type`,
  `palindromic`, ...) the schema rejects; the orchestrator is to fold them. Mitigation: the
  Step 10 check stops and reports rather than loosening the loader.
- **Count invariant**: `assertInvariant` and the limit-25 test parse notes by the phrase
  "could not be determined"; the models note must not contain it (test asserts).
- **`file_index` collisions**: models index from `len(data["traits"])` (raw list length, not
  valid count), as the spec states; sort ties are therefore stable.
- **Log noise**: `ref_mismatch` once per process per model id via the shared set; tests reset
  it through `with_panel`.

## Open questions

None. The spec leaves none and `decisions.md` settles all judgement calls; the two
implementation-level choices above (mechanical extraction vs duplication of the shared
helpers; fixture models inside the new test file) have an objectively safer default stated in
the steps.

## Deviations

- Panel was already delivered, so no temporary fixture models (`abo_model()` and the like) were
  ever written; groups B, C and D run against the shipped panel from the start (steps 8 and 10
  merged). The only hand-built models in `tests/test_traits_v2.py` are synthetic loader/engine ones.
- `_missing_row_geno(gn, snp, ctx)` has no `allow_assumed_freq` parameter: indel sites simply get
  no `ctx.ref_freq` entry, so the plausibility guard never fires for them.
- `_reduce_matching_rows` was extracted as a mechanical move and the trait path uses it.
- `_validate_common_tail` extracted from `_validate_trait` as a pure move (same tokens and order).
- Edit 5 to `test_fun_traits.py`: the `i.genotype` assertion was dropped (a model has no genotype);
  the world also gets `wgs=True` so the lactase `0/0` case becomes "no row".
- Call quality for a model: a called row with no `gq` counts as the weakest (spec silent).
- Mutation checks (gate, exact match, monotone, pre-check, indel gate, duplicate_site, unknown_key,
  overlap, counter ref/alt, unexpected-allele handling) each turn the suite red; the "monotone
  returns None always" mutation hangs rather than failing, so it is caught only by a timeout.
