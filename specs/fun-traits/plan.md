# Plan: curated fun-traits panel + `fun` lens in `discover`

Implements `specs/fun-traits/spec.md` exactly, with `decisions.md` binding (D1-D11). Section
names below ("Loader", "Genotype determination", ...) refer to spec headings; the spec's
exact strings, orders and reason tokens are the source of truth and are not repeated here
beyond what is needed to locate the work.

## Approach

Everything lands in three places (spec "Files touched"): the `# ─── discover ───` section
at the end of `mcp_server/tools.py` (new code appended after `_discover_prs`, before
`_discover`; lines ~1779-2369 today), the `Insight` model in `mcp_server/schemas.py`
(~line 306), and a new `tests/test_fun_traits.py`. No other tool, test, `INSTRUCTIONS` or
prompt file is edited. `tests/test_discover.py` is imported from, never edited.

Strategy: build bottom-up in pure, separately testable pieces, each green before the next:
(1) schema fields, (2) panel loader (pure, no DB), (3) genotype determination (genome DB
only), (4) the lens assembling insights (rarity, retraction/`next`, ordering, notes),
(5) docstring (wiring lands in step 4), (6) shipped-panel guard tests, (7) docs. The shipped panel and `panel-exclusions.md` are delivered by the orchestrator (D7, D11); there is no converter and no `build_panel.py`, and the implementer never edits panel data. The loader and
determination are plain functions over dicts and sqlite connections so tests use synthetic
panels and tiny hand-built genome DBs. The lens does not reuse `_Cand`/`_cand_insight`
(they assume SNPedia findings, clumping and per-lens keys); it builds `Insight` directly,
which is simpler than bending them (rejected alternative: generalise `_Cand`; it would
touch shared code the parallel `summary-hooks` branch also edits).

Existing helpers reused (all verified to exist): `_norm_chrom`, `_gt_alleles`,
`_low_confidence`, `_has_table`, `_has_columns`, `_callable_status`,
`_discover_population`, `_rarity_phrase`, `_GRADE_ORDER`, `config.connect_ro`,
`CallQuality`, `Rarity`, `Evidence`, `DiscoverOut`, `GenoscopeError`, `NotFound`.
`_plus_genotype`/`_discover_rarity` take a Finding/row pair and look up by `f.id`; the fun
lens does its own small `pop_freq` read keyed by the panel rsid (one query for all panel
rsids in the resolved population) and applies the same `_rarity_phrase` and the same
missing/zero-freq rules, rather than faking a Finding.

Assumption (spec-silent, low risk): panel traits are held as plain validated dicts plus a
`file_index`, in a small `@dataclass _Panel(traits, skipped, fatal)` (dataclass already
imported).

## Steps

Interpreter: every command in this plan uses `$PY`, defined in step 0 as
`/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` (the interpreter named in
the brief; verified to exist, import `mcp, fastapi, numpy`, and run the 255-test suite
OK; `python` is not on PATH and `/usr/bin/python3` has no `mcp` module). Run commands
from the worktree root.

Run the focused tests after each step with BOTH
`GENOSCOPE_USAGE_LOG=off $PY -m unittest tests.test_fun_traits -v` and
`GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests -p 'test_fun_traits.py' -v`
(test_discover.py's header warns the two resolve sibling imports differently, so the new
file must pass under both), and the full suite at the end of steps 1, 5 and 7.

0. **Interpreter and baseline** (no code change). Set
   `PY=/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` and confirm
   `$PY -c "import mcp, fastapi, numpy"`. Fallback ONLY if that interpreter is missing or
   fails the import check: create a new venv in the scratchpad
   (`python3 -m venv /tmp/claude-1000/s/470482332199/scratchpad/venv`, then
   `.../venv/bin/python -m pip install -r requirements.txt`; `requirements.txt` is NOT
   edited; the `mcp-oauth` pin needs `git` and network) and point `$PY` at it.
   Then run both baselines before any code change:
   `GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests -v` (expect 255 OK) and
   `GENOSCOPE_REQUIRE_AUTH=0 $PY tests/test_upload.py` (expect 6/6). If either baseline
   cannot be reproduced (interpreter/install fails, count differs, failures), STOP and
   report; do not proceed to step 1.

   **Delivered-panel pre-check (stdlib only, read-only, no code written yet).** Before
   step 1, run a throwaway stdlib `python3 -I` snippet (kept in the scratchpad, not in the
   repo) that reads `mcp_server/traits_panel.json` and evaluates the spec's hard-coded
   literal guards: the rs4988235 entry exists with chrom `2`, pos 136608646, ref `G`, alt
   `A`, strand `+`, populations `["EUR"]`; the `hom_ref` sentence substring rule; for each
   class, case-insensitively on `title` + `label` + sentence (the text the lens puts in
   `title` + `outcome`): `hom_ref` contains `non-persistent`, `het` and `hom_alt` contain
   `persistent` and not `non-persistent`; and `(see rule)` appears nowhere in the file. If
   any check fails, report the exact failures to the orchestrator before writing any code.
   What is and is not blocked by a failure: steps 1-5 (schema, loader, determination,
   lens, docstring, all on synthetic panels) proceed after the report; only step 6's
   rs4988235 strand/direction guard and done-criterion 3 are blocked until the
   orchestrator resolves the escalation (this matches the spec's handoff rule that
   loader, lens and synthetic-panel tests may proceed while shipped-panel work is
   blocked). Known today: the delivered rs4988235 entry (title `Lactose tolerance`, labels
   `Lactase likely switches off` / `Likely digests milk as an adult`, sentences saying
   `lactase-persistence variant(s)`) fails the `persistent` / `non-persistent` guard for
   all three classes. That mismatch is resolved by the orchestrator (panel or spec
   amendment, see Risks), never by the implementer weakening the test or editing data.

1. **Schema** (`mcp_server/schemas.py`, `Insight`). Add `outcome: str | None = None`,
   `self_check: str | None = None`, `category: str | None = None` after `next`. Update the
   `kind`/`source` inline comments to include `"trait"` / `"curated_panel"`. Update the
   comment on `Evidence.pmids` to say: non-retracted cited PMIDs present in the local
   corpus, except lens `fun`, where curated PMIDs are kept whether or not in the corpus
   and only corpus-marked-retracted ones are removed. Check: full existing suite still
   green (additive defaults).

2. **Loader** (`tools.py`, discover section). At the top of the section add `import
   logging` and `_panel_log = logging.getLogger('genoscope.panel')` (top-of-file imports
   untouched). Add:
   - `_PANEL_PATH = os.path.join(os.path.dirname(__file__), 'traits_panel.json')`,
     `_PANEL_CACHE = None`, `_REF_MISMATCH_LOGGED = set()`, constants for allowed
     categories, populations, key sets, and the reason-token order.
   - `_Panel` dataclass and `_load_panel()` (reads module global `_PANEL_PATH` at call
     time so tests can patch it; returns the cached `_Panel`; never raises; never called
     at import). Fatal strings and check order exactly per the spec table (missing ->
     `OSError`/`UnicodeDecodeError` -> JSON -> shape -> schema_version must be int `1`
     and not bool -> build -> empty list). Use `os.path.exists` for "not found" vs read
     errors for "could not be read".
   - `_validate_trait(entry, file_index) -> (trait_dict | None, reason | None)`: runs the
     fixed order `not_object, unknown_key, missing_key, bad_id, bad_title, bad_category,
     bad_gene, bad_snp.<field>, bad_outcomes.<class>, bad_self_check, bad_grade,
     bad_basis, bad_pmids, bad_populations, bad_caveats, bad_curator_note`. Small helper
     `_nonblank(s, maxlen=None)` implements the string rule (strip for emptiness and
     length; raw value kept). `bool` is excluded from `pos` int checks; `pmids` must be
     list of unique digit-strings. Unknown keys inside trait/`snp`/`outcomes`/outcome
     object/`evidence` are all `unknown_key` at position 2 (check all nested objects
     before `bad_id`); nested missing keys use the nested tokens; non-object `snp`/
     `outcomes`/`evidence` map to `bad_snp.rsid`/`bad_outcomes.hom_ref`/`bad_grade`.
   - Panel-level pass: duplicate `id`, `rsid`, `(chrom,pos)` checked last in that order,
     first in file order wins. Id for skipped rendering: the entry's `id` if it is a
     usable string else `#<file_index>`.
   - One `_panel_log.error(...)` per load listing fatal/skipped reasons (cached load means
     once per process).
   Check: loader tests in step 2b below.

   2b. **Loader tests** in `tests/test_fun_traits.py` (create the file here). Helpers: a
   `_good_entry(**overrides)` builder, a `with_panel(obj_or_text)` context manager that
   writes a temp file, patches `tools._PANEL_PATH`, resets `tools._PANEL_CACHE = None` and
   `tools._REF_MISMATCH_LOGGED.clear()`, and restores. Import form for reusing the
   `tests/test_discover.py` builders (one form, works under both run modes):
   ```
   try:
       import test_discover as td
   except ImportError:
       from tests import test_discover as td
   ```
   (Order matters: under `unittest discover -s tests` run from the worktree root, `from
   tests import test_discover` would also succeed, because the cwd is on `sys.path` and
   `tests/__init__.py` exists, and would load a second copy `tests.test_discover` beside the
   discovered `test_discover`. Trying the bare name first yields one module object in both
   run modes; under `python -m unittest tests.test_fun_traits` the bare import fails and
   the fallback is used.)
   Import the module only, never its TestCase classes by name (that would make unittest
   collect them a second time inside test_fun_traits); use `td._build_genome` and
   `td.build_world` as attribute accesses, and do not subclass `td._WorldCase` (write own
   helpers). Check at the end of 2b: both focused invocations above pass and the number
   of tests run is identical under each, with no duplicated test_discover tests. Cases: every list item under
   spec "Tests > Loader" and "Loader strictness" (one test per rule, valid siblings still
   load; fatal causes with exact strings; unknown key; `pos` str/float/bool; int pmids;
   empty traits fatal; two failing rules report the earlier; identical `skipped` across
   runs; chdir to temp dir and the default path still resolves). Each test docstring states
   the why (Rule 8).

3. **Genotype determination** (`tools.py`).
   - `_WGS_MIN_VARIANTS = 2_000_000`; `_looks_like_wgs(conn)` per spec (meta
     `total_variants` valid non-negative int else `count(*)`; 22 `SELECT 1 ... WHERE chrom
     IN (?, ?) LIMIT 1` checks).
   - `_classify_site_row(row, snp) -> 'ignore' | 'match' | 'ref_mismatch' |
     'unexpected_allele'` implementing rules 5a, 1, 4, 2, 3, 5 in that evaluation order
     (use the spec's order verbatim; write the rules as one commented if-chain).
   - `_site_rows(gn, trait, cols)`: one statement `WHERE chrom IN (?, ?) AND pos = ?` with
     `(c, 'chr'+c, pos)` and `ORDER BY gq IS NULL, gq, dp IS NULL, dp, rowid` (terms
     omitted when `_has_columns(gn,'variants','dp','gq')` is false). Columns
     `rowid`-ordered, selecting `rsid, chrom, pos, ref, alt, gt, filter[, dp, gq]`.
   - `_determine_genotype(gn, trait, ctx) -> _Geno` where `_Geno` has `cls`
     (`hom_ref|het|hom_alt|None`), `reason` (None or token), `call_row` (or None),
     `assumed` / `confirmed` flags, `stored_chrom`, `genotype` string. `ctx` carries the
     per-call `has_callable` flag, lazily computed `looks_wgs` (evaluate once per call, only when needed), and (D10) `ref_freq`, a mapping `rsid -> frequency of the (ref;ref) genotype in the resolved population` (empty when no population, no snpedia `pop_freq` table, or no row), preloaded by the lens from the same single `pop_freq` query used for rarity (step 4) so `_determine_genotype` needs only the genome DB. Flow: classify every row; any `ref_mismatch` wins, else any
     `unexpected_allele` -> undetermined (ref_mismatch logs once per process per trait id
     via `_REF_MISMATCH_LOGGED`); matching rows -> case 1 (no-call / third allele /
     split-sibling combination / `conflicting_rows` / weakest-evidence call row); no
     matching rows -> case 2 (`callable_regions` via `_has_table` + `_callable_status`
     with both prefix forms, plus the one extra `SELECT chrom ... LIMIT 1` for the stored
     chrom form) or case 3 (`_looks_like_wgs` false -> `not_wgs`; else the D10 plausibility guard: if `ctx.ref_freq` has the trait's rsid with a value `< _ASSUMED_REF_MIN_FREQ` (named constant `0.02`) -> undetermined `implausible_reference`; otherwise, including no frequency available, assumed `hom_ref`). The guard applies only in case 3, never to a real `0/0` row or a coverage-confirmed reference.
     Class from the pair: `hom_ref` iff `(ref,ref)`, `hom_alt` iff `(alt,alt)`, else `het`;
     `1/0` falls out of `_gt_alleles`. Genotype display `(A;G)` sorted pair, built as in
     `_plus_genotype` style.
   Check: tests in step 3b.

   3b. **Determination tests** (`tests/test_fun_traits.py`). A `_genome(rows, *, meta=None,
   callable=None, prefix=True, dpgq=True)` builder creating a tiny genome DB with the same
   columns as `td._build_genome` (reuse via the step 2b import form where it helps, never edit),
   and optionally `meta`, `callable_regions`, and all 22 autosomes. Call
   `_determine_genotype` directly with a synthetic trait. This step covers only the
   bullets under spec "Genotype determination" whose outcome `_determine_genotype`
   itself produces (class, `reason`, `call_row`, `assumed`/`confirmed` flags): sibling
   combinations, `conflicting_rows`, `ref_mismatch` once-only logging (`assertLogs` on
   `genoscope.panel`, two calls), anchored deletion/insertion ignored, MNV, `*`, unsplit
   `GA,T` / `A,T` (reason `unexpected_allele`, also with `callable_regions` present),
   `.` and `<NON_REF>` placeholders with `0/0` vs `0/1`, `N` ref/alt, empty/null alt,
   null gq/dp tiebreak, the no-row branches at flag level (`confirmed`, `reason no_coverage`, `assumed`, `reason not_wgs`), the D10 guard at flag level (`ref_freq` below the constant gives `implausible_reference`; at the constant, absent or empty gives assumed; ignored for a real `0/0` row and for a coverage-confirmed reference even with a low frequency), `_looks_like_wgs`, one test per case (patch `tools._WGS_MIN_VARIANTS` or the meta value rather than building 2M rows): (i) no `meta` table at all (unmodified `td._build_genome` fixture) falls back to `count(*)` without error; (ii) false below `_WGS_MIN_VARIANTS`; (iii) false at or above the threshold with one autosome missing; (iv) true with `meta.total_variants` at the threshold and all 22 autosomes; (v) `count(*)` fallback when the `meta` `total_variants` key is absent; (vi) separately, `count(*)` fallback when its value is invalid (non-integer, and negative); (vii) `chr`-prefixed and (viii) unprefixed chrom storage, each exercising the 22-autosome check, chrom prefix
   both ways, differing genome rsID, palindromic site, and a `1/0` and `0/0` row.
   Spec fixture bullet "a trait whose notable outcome is `alt/alt` and one whose notable
   outcome is `ref/ref`" at flag level: with synthetic sites where the GRCh37 reference
   allele is the trait allele, a hom-alt row (`1/1`) yields class `hom_alt` and no row
   (confirmed or assumed) yields class `hom_ref`, so classification is by genotype class,
   not by "has the variant".
   Lens-level outcomes (caveats, `call` object, notes, ordering, "not returned") are NOT
   asserted here; they are covered in step 4b.

4. **Lens assembly** (`tools.py`): `_discover_fun(pop, min_evidence, limit, offset)`
   returning `_LensResult` (so `_discover` stays uniform).
   - Load panel; fatal -> `_LensResult([], 0, 0, [f"fun panel unavailable: {fatal}; the
     other lenses are unaffected"])`. Skipped note exact template.
   - Evidence filter on valid traits (`_GRADE_ORDER[grade] <= bar`), `withheld` counted
     before genotype determination.
   - Open genome once (`config.connect_ro("genome")`, `NotFound` propagates as for other
     lenses), determine each kept trait; collect undetermined counts by reason; build the undetermined note (reason order `no_call, unexpected_allele, ref_mismatch, conflicting_rows, no_coverage, not_wgs, implausible_reference`) and the separate `not_wgs` and `implausible_reference` why-notes (the latter names the resolved population code) in the spec's fixed order and wording.
   - Per eligible trait build `Insight` per the "Insight fields" table: `id`=rsid,
     `kind='trait'`, `source='curated_panel'`, title `"{title}: {label}"`, `why` via a
     fixed `_FUN_CATEGORY_PHRASE` map, genotype `(A;G)`, null direction/magnitude/
     percentile/raw_score, `evidence.basis` with the exact claim-level prefix, `call`
     `CallQuality(...)` with `_low_confidence(dp, gq, filter)` for real calls else null,
     `clump_size=1`, `outcome`, `self_check`, `category`.
   - Rarity (and the D10 `ref_freq` input, computed BEFORE genotype determination from the same query): when `pop` and snpedia `pop_freq` exist, one query
     `SELECT rsid, genotype, freq FROM pop_freq WHERE population=? AND rsid IN (...)`;
     map to `Rarity(population, genotype_freq, phrase=_rarity_phrase)`; no rows for the
     rsid in that population -> null, no caveat; rows but label freq <= 0 -> null plus
     `genotype_not_in_population_table`. `NotFound` (no snpedia.db) -> all null.
   - Citations: one `articles` lookup (`pubmed` via `connect_ro`; tolerate `NotFound`;
     `_has_table(pm,'articles')`; `retracted` only if `_has_columns(pm,'articles',
     'retracted')`). Per trait: remove retracted PMIDs from `evidence.pmids` (caveat
     `curated_citation_retracted` once), first in-corpus non-retracted PMID drives
     `search_literature(pmid=...)`.
   - `next`: real call `query_variant(chrom='<stored chrom>', pos=N)`; confirmed
     reference uses the callable_regions stored chrom; assumed reference none; then
     `search_literature`.
   - Caveat order exactly per table; ancestry caveat from `pop` vs `trait.populations`
     (`ancestry_unknown` when `pop is None`).
   - Sort key `(low_confidence, outside_or_unknown_ancestry, grade_ord, file_index)`;
     page with `[offset:offset+limit]`; `total_matches` = eligible count.
   - Notes appended in the spec's fixed order (skipped, undetermined, not_wgs why, implausible_reference why, assumed-reference count over all eligible, withheld only when `withheld > 0 and
     len(insights) < limit` using the fun-specific `min_evidence='B'` string, empty
     result note). The population notes come first from `_discover` (`notes + r.notes`
     already does this).
   - **Dispatch wiring (moved here from step 5 so the 4b tests can run)**: add `"fun"` to
     `_DISCOVER_LENSES` (fifth) and add the `lens == "fun"` branch in `_discover`
     (tools.py ~2318) calling `_discover_fun`. Today `discover(lens='fun')` raises
     `GenoscopeError` (tools.py ~2354); after this it returns a `DiscoverOut`. Check that
     `test_validation_errors_list_valid_values` still passes unmodified.
   Check: lens tests in step 4b.

   4b. **Lens tests**: build worlds with `test_discover.build_world` plus direct inserts
   (as the spec instructs: `meta` row, chr1..chr22 rows, `callable_regions`). A local
   `_exec_next` that also dispatches `query_variant` (import `query_variant`). Fixture
   constraint: `_query_variant` (tools.py:365) selects `gq,dp` unconditionally and matches
   `chrom=?` exactly, so a `query_variant(chrom=..., pos=N)` drill-down cannot run against
   a `dpgq=False` genome. The three `next`-execution cases (real, assumed, confirmed) must
   therefore use genomes WITH `dp`/`gq` columns; the no-`dp`/`gq` fixture is used only for
   the `call`-fields-null and ORDER BY-terms-omitted tests. Record this in the
   implementation report as a known limitation (do not edit `query_variant`). One test
   class per spec "Lens and envelope" bullet group: field contract, rarity (assumed
   hom-ref label lookup, AFR vs EUR-only rows null, freq 0 caveat), `next` execution for
   real/assumed/confirmed (including differing genome rsid with `snpedia.db` absent),
   retraction (full, `no_tier`), exact withheld note, ancestry caveats + ordering, min
   evidence A, count invariant over all scenarios, paging/clamping/offset-past-end,
   determinism, panel-fatal degradation (`good_news` still works), other-lenses-unchanged
   (including with missing panel path), notes order (exact lists), and the rs4988235
   strand/direction guard (once step 6 is available; before that, with a synthetic
   entry carrying the same labels).

   Four no-row branch tests through `discover(lens='fun')`, one per branch of the spec's
   "four no-row branches" list (these outcomes are set in `_discover_fun`, so they are
   asserted here, in addition to the flag-level ones in 3b; assert the spec's exact note
   strings). Branches 1-3 use a WGS-like genome (meta `total_variants` >= 2,000,000, all
   22 autosomes), no row at the trait site:
   - branch 1 (`callable_regions` has a `callable` interval covering the site): insight
     returned with caveat `confirmed_reference_by_coverage`, `call is None`, no
     `assumed_reference_no_coverage_track` caveat, and no aggregate assumed-reference
     note.
   - branch 2 (`callable_regions` has a low-coverage interval, and a second case with no
     interval): trait not returned even though the upload is WGS-like; the undetermined
     note carries `no_coverage: 1`.
   - branch 3 (no `callable_regions` table, WGS-like): returned with caveat
     `assumed_reference_no_coverage_track`, `call` null, and the aggregate
     assumed-reference note present.
   - branch 4 (no `callable_regions`, small upload, not WGS-like): not returned, counted
     under `not_wgs`, and the separate why-note is present.
   - D10 plausibility guard (spec cases a-d), WGS-like genome, no `callable_regions`, no row at the site, `pop_freq` rows in the snpedia fixture: (a) `(ref;ref)` freq below `_ASSUMED_REF_MIN_FREQ` (for example 0.01): not returned, undetermined note carries `implausible_reference: 1`, the why-note names the population code, count invariant holds; (b) freq at or above the constant (0.02 and 0.5): returned, assumed, as branch 3; (c) no `pop_freq` row for the rsid, and separately no resolved population: returned, assumed; (d) a real `0/0` row and a `callable`-confirmed reference, each with a below-constant frequency: returned, guard not applied. Plus one exact-string test for the combined undetermined note with `not_wgs` and `implausible_reference` and the note order (undetermined, not_wgs why, implausible why, assumed-reference, withheld).
   - Extra control (optional): matching real row present gives normal `call` fields and
     neither assumption caveat nor assumed note.

   Lens-level tests for spec "Genotype determination" bullets that 3b cannot assert:
   - Spec fixture bullet (`alt/alt` notable outcome vs `ref/ref` notable outcome): two
     synthetic traits with distinct per-class `title`/`label`/`outcome` text, the
     reference allele being the trait allele; a hom-alt genome row must emit the
     `hom_alt` outcome object's title/outcome, and an absent row (confirmed or assumed
     reference) must emit the `hom_ref` outcome object's title/outcome. A "has the
     variant" keyed implementation would fail this.
   - Low-confidence call: one trait with a real call at low dp/gq (or a non-PASS
     filter) and one with a normal real call; both returned, the low one sorts after the
     normal one regardless of grade/file order, carries caveat `low_confidence_call`,
     and has `call.low_confidence` true (the normal one has a `CallQuality` with it
     false).
   - Undetermined note string: a genome producing one trait each of no-call,
     unexpected allele (third allele), `ref_mismatch` and `conflicting_rows`; assert the
     exact undetermined note, with reasons in the spec's fixed order (for example
     `no_call: 1, unexpected_allele: 1, ref_mismatch: 1, conflicting_rows: 1`; take the
     exact wording and order from the spec's note template), none of the four traits
     returned.
   - Never assumed/confirmed: with a WGS-like genome and a `callable` interval covering
     each site, a rule-5a row (unsplit `GA,T` ALT, `0/2`), a rule-5 row (`N` ref, and
     empty/null alt) are NOT returned (trait absent from insights, counted under
     `unexpected_allele`, no `confirmed_reference_by_coverage` or assumed caveat).
   These tests also cover: lens name case-insensitive, `isinstance(out, DiscoverOut)`, and
   population notes first in `notes`.

5. **Docstring** (`tools.py`; the `_DISCOVER_LENSES` and `_discover` wiring already
   landed in step 4): edit the `discover` docstring per spec
   ("Tool docstring": lens list gains the `fun` clause; PROXY rule gains the `fun`
   exception). Measure the normalised length (`" ".join(doc.split())`) and keep it < 1500;
   keep all keywords the description test checks. Check: `tests/test_discover.py`
   description test and `test_validation_errors_list_valid_values` pass unmodified; new
   docstring test asserts `< 1500` and contains `fun`; full suite green.

6. **Shipped-panel guards** (D7, D11: `mcp_server/traits_panel.json`, 18 traits, and `specs/fun-traits/panel-exclusions.md` are already delivered in the worktree by the orchestrator; the implementer never writes or edits either). Add tests: shipped panel loads with
   `fatal is None`, `skipped == []`, >= 1 trait, populations/categories in allowed sets;
   no `(see rule)` anywhere; every entry has the three outcomes; rs4988235 literal spot
   check (chrom `2`, pos 136608646, ref `G`, alt `A`, strand `+`, populations `["EUR"]`,
   `hom_ref` sentence substring rule) failing, never skipping, if absent; the
   `panel-exclusions.md` test (exists, non-empty, mentions MC1R red hair and ABO blood
   group as "needs a model (v2 candidate)"; fails if absent). Strand/direction guard
   through the lens with the real rs4988235 entry: `(G;G)` title+outcome contains
   `non-persistent`; `(A;G)`/`(A;A)` contain `persistent` and not `non-persistent`. The
   spot checks do not read `panel.verified.json`. If the delivered panel fails the loader
   or any shipped-panel guard test (including the rs4988235 strand/direction guard), stop
   and report to the orchestrator; do not edit panel data and do not weaken or skip the
   test. Known today: the delivered rs4988235 entry fails the strand/direction guard for
   all three classes (see step 0 pre-check and Risks), so this step cannot go green until
   the orchestrator resolves it. Add a `limit=25` test: shipped panel,
   WGS-like fixture genome (meta `total_variants` >= 2,000,000, all 22 autosomes),
   `discover(lens='fun', limit=25)` is a `DiscoverOut`, not `ErrorOut` (default response
   cap is 50,000 chars, config.py:260).

7. **Docs and wrap-up**: copy `spec.md` to `specs/implemented/fun-traits.spec.md`
   (adjust the status line from draft to implemented); update `specs/mcp.spec.md` section
   8 (the `discover` lens list and `Insight` fields). Run the full suites (below).

## Testing

- New: `tests/test_fun_traits.py` (loader, determination, lens, shipped-panel guards,
  docstring).
- Existing, must stay green without edits: `tests/test_discover.py` (in particular
  `test_validation_errors_list_valid_values` at ~831 and the description test), the rest
  of `tests/`.
- Commands (`$PY` from step 0): `GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s
  tests -v` (baseline 255 OK; expect 255 + new tests) and
  `GENOSCOPE_REQUIRE_AUTH=0 $PY tests/test_upload.py` (6/6). The new file is also run with
  `$PY -m unittest tests.test_fun_traits -v`.
- If an existing discover assertion unexpectedly needs a change, stop and name the exact
  assertion in a report before editing (spec "Existing tests").

## Verification

1. Full suites above green; zero skipped tests (Rule 11): grep the run for `skipped`.
2. With the delivered panel in place, a quick read-only run against a fixture genome:
   `GENOME_DB=<fixture> SNPEDIA_DB=... $PY -c "import asyncio; from mcp_server.tools
   import discover; print(asyncio.run(discover(lens='fun', limit=25)))"` shows traits with
   `outcome`, `self_check`, notes in the specified order, and `discover()` (default lens)
   output unchanged.
3. Optional manual check on the production genome only if the orchestrator approves
   (read-only, measured size 4,870,614 rows): `_looks_like_wgs` is true, no
   `callable_regions` table, so reference traits come back flagged
   `assumed_reference_no_coverage_track` with the aggregate note. Not required for done.
4. Confirm the change set with `git status --short` (shows untracked files) together with
   `git diff --stat` (tracked only). Expected paths exactly: modified
   `mcp_server/tools.py` (discover section only), `mcp_server/schemas.py` (`Insight` and
   the `Evidence.pmids` comment), `specs/mcp.spec.md`; untracked
   `tests/test_fun_traits.py`, `specs/implemented/fun-traits.spec.md`, the
   orchestrator-delivered `mcp_server/traits_panel.json`, and the whole `specs/fun-traits/`
   directory (shown by `git status --short` as the single entry `?? specs/fun-traits/`;
   it holds the feature's own brief, spec, plan, decisions, research, panel and
   `panel-exclusions.md` files and is expected untracked). Anything else is a defect;
   `requirements.txt` must be unchanged. The implementer must not commit (per the brief).

## Risks

- **Merge with `summary-hooks`** (edits other parts of `tools.py`/`schemas.py`): mitigated
  by confining edits to the discover section and the `Insight` class, and adding new
  code as new functions rather than modifying shared ones. The only edits to existing
  discover lines are the `_DISCOVER_LENSES` tuple, the `_discover` dispatch and the
  docstring.
- **Panel not yet delivered / fails loader or a guard**: lens and tests use synthetic
  panels; step 6 is blocked and reported rather than patched around. Shipped-panel tests
  fail loudly. This is a known, present mismatch: the delivered rs4988235 entry says
  `Lactose tolerance` / `lactase-persistence variant(s)` and never `persistent` or
  `non-persistent` in the required form, so the spec's strand/direction guard fails for
  all three classes. The implementer may edit neither the panel nor the spec; the
  orchestrator resolves it (see escalation). Mitigation: the step 0 pre-check surfaces it
  before any code is written; the guard test is never weakened or skipped.
- **Silent inversion from wrong strand/direction**: no run-time strand handling by design;
  mitigated by the `ref_mismatch` check against the genome REF, the rs4988235 literal
  guard, and fixtures covering ref-is-trait-allele and palindromic sites.
- **Row-classification complexity** (rules 5a/1/4/2/3/5, split siblings): the likeliest
  place for bugs. Mitigation: implement as one ordered if-chain mirroring the spec,
  with a test per rule that fails if the branch is removed.
- **Performance**: ~20 indexed point queries plus up to 22 existence checks and one
  `count(*)`/meta read only on the no-row, no-`callable_regions` path, evaluated once
  per call. `count(*)` on 4.87M rows is only the fallback when `meta.total_variants` is
  absent. Query shape keeps `chrom` as the leading predicate to use `idx_variants_pos`.
- **Docstring length** (<1500 after normalisation, ~400 char budget): measure in a test.
- **Test fixtures**: shared `_build_genome` lacks `meta` and all autosomes; the new file
  adds them directly in temp DBs and never edits the shared builder.
- **Response cap**: insights with long caveats could trigger `_cap_response`; limit is
  already clamped to 25, and the cap sheds trailing items with a truncation flag. A test
  at `limit=25` with the shipped panel confirms no `ErrorOut`.
- **Logging state across tests**: module-level cache and logged-id set must be reset in
  every test helper (`setUp`), or order-dependent failures appear.

## Open questions

None for the implementer. Escalation to the orchestrator (not a user judgement call
within this plan): the delivered rs4988235 panel entry fails the spec's strand/direction
guard substrings (see step 0 and Risks); the panel entry or the spec guard wording must be
amended by the orchestrator. Decisions D1-D11 and the spec close all judgement calls; the two small assumptions (plain-dict traits in
a `_Panel` dataclass; lens builds `Insight` directly instead of reusing `_Cand`) are
implementation-internal and not user-facing.

## Deviations

- Step 4b/4 and 3b tests: the plan's "mid-section" ordering of test steps was collapsed into one test file written after the code (all steps still covered; both focused run modes pass with 63 tests each).
- Step 0 pre-check: passed (rs4988235 literals, direction substrings, no `(see rule)`), per D12; the plan's "fails today" text is out of date.
- Shipped-panel `limit=25` test asserts the result is a `DiscoverOut`, not truncated, and that the count invariant holds.
- `_validate_trait` accepts `bad_gene`/`bad_curator_note` only when the key is present (optional keys), as in the spec table.
