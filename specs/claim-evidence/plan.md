# Plan: claim-level evidence, actionability, sensitivity, `highlights` and `actionable`

Implements `specs/claim-evidence/spec.md` (cited "§n") under `decisions.md` D1-D20. This
file is a record of what was built, not a description of the code as it stands: every step
and deviation below about the **medicine-advice filter** (D26/D32/D34/D41/D42/D43/D45/D46)
was later undone by **D48 (owner)**, which removed the filter and its whole apparatus. The
same is true of every step and deviation about the **`serious` hold-back on `highlights`**
(D9/D21/D22/D33/D38): **D49 (owner)** removed that too, in a second pass after D48, so the
deck now shows what its sources find and `sensitivity` is only a label. The classifier itself (`_sensitivity`, the gene, rsID and
keyword lists, the measured exception list) survives untouched. Repo
CLAUDE.md is the generic behavioural rulebook (surgical changes, tests encode intent, fail
loud); it sets no build commands. Test runner is stdlib `unittest` (tests import
`from test_tools ...`, so every run uses `-s tests`). Every command below uses the interpreter from Step 0 (`$PY`), never bare `python` (D19).

## Approach

Layer the change bottom-up so each step leaves the suite green: (1) data plumbing that nothing
reads yet (config, `build_gwas.py`, schema fields with a temporary default-free construction
fixed in the same step), (2) pure functions (prefix, `_actionability`, `_sensitivity`) wired
into every existing `Insight(...)` construction site, (3) the GWAS reader and statement
attachment, (4) the pgx source, (5) the two new lenses plus the default flip, (6) the
independent `clinical_variants` grade and `genome_summary` hooks, (7) docs and the real build.

Strategy choices:
- Everything stays in `mcp_server/tools.py` next to the existing lens code (Rule 10: the
  codebase already keeps all lenses there). `pgx.py`/`clinical.py` import from `.tools`, so
  `tools.py` reaches them only with function-local imports (§5).
- `_LensResult` is extended with `shortfall_notes`, `unavailable`, and a separate
  `gwas_note` (kept out of `notes` so `highlights` can emit it once, §6 step 8). Single-lens
  output keeps the same `notes` order, with the GWAS note appended at the end of the lens's
  own notes.
- Sensitivity and actionability are computed where each `Insight` is built (4 sites:
  `_cand_insight`, the PRS block in `_discover_prs`, `_model_insight`, the trait block in
  `_discover_fun`), because `_sensitivity` needs data (SNPedia summary, GWAS traits) that is
  not on the finished `Insight`.
- Rejected: a ClinVar-aware `serious` (forbidden by D3); sequential-vs-threaded source
  evaluation (spec says sequential); a generic registry of lens sources (single use, Rule 2).
  `highlights` is a plain function calling the five source functions in fixed order.

## Steps

### Step 0. Environment (D19)
There is no `python` on PATH and `/usr/bin/python3` lacks `pydantic` and `mcp`. Do not create
a venv. Use the interpreter that works here:
`PY=/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`.
Check: `$PY -c "import pydantic, mcp.server.fastmcp"` succeeds, and
`GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` runs to a baseline
result, recorded before any change. If the import fails, stop and report; do not install
into the system Python.

### Step 1. Config, schemas, existing sites (suite green)
Files: `mcp_server/config.py`, `mcp_server/schemas.py`, `mcp_server/tools.py`, plus the
shared test fixtures (item 6).
1. `config.py`: add `gwas_db_path()` (after `clinvar_db_path`, line ~78): `$GWAS_DB` else
   `data/gwas.db`; add `"gwas": gwas_db_path` to `_RESOLVE` and `"gwas": "GWAS_DB"` to `_ENV`
   (lines ~309-312).
2. `schemas.py`: add `GwasStatement` (before `Evidence`, line 478); `Evidence.associations:
   list[GwasStatement] = []`; `Insight.actionability` and `Insight.sensitivity` as required
   `str`; extend `kind`/`source` comments (`pharmacogene`, `cpic`); `DiscoverOut.next:
   list[str] = []`. Field comments carry the content moved out of the docstring (§8:
   misclassification caveats, GWAS fields, none-means-no-source-backed-action, D15 mirror-build
   consequence, VKORC1/CYP4F2).
3. `tools.py`: add pure helpers `_actionability(...)` and `_sensitivity(...)` with the
   module-level compiled keyword regex (§4.2 plural/possessive/stem policy, `ALS`
   case-sensitive), the fixed gene set, gene tokeniser (`re.split(r"[^A-Za-z0-9]+")`), and a
   lazily cached ACMG gene set read from `clinical.ACMG_PATH` (`acmg_sf.json`, `genes[].gene`)
   via function-local `from . import clinical`, exposed as a separate cached loader helper
   (e.g. `_acmg_genes()`) that Step 5 calls up front; missing or unparsable file raises
   `GenoscopeError` (do not reuse `_load_acmg()`, which returns None silently). Rule order:
   gene (1), rs429358 (2), panel `light` (3), keyword over title/SNPedia summary/GWAS traits (4),
   `health` (5).
4. Wire into every `Insight(` site: `_cand_insight` (3165; pass `c.finding.summary` and GWAS
   traits, step 3), PRS block (3300; keyword on title + `trait_reported`), `_model_insight`
   (4139), trait block (4265). `_cand_insight` also builds genoset insights and genoset
   `_Cand`s have `finding=None` (tools.py ~3197-3199), so the summary passed to `_sensitivity`
   is `c.finding.summary` for genotype candidates and the genoset's own summary for genoset
   candidates (§4.2: genoset summary and title; `_genoset_title` at tools.py:2824 returns the
   summary, so the title suffices, otherwise carry it from `gs_by_id`). Never dereference
   `c.finding` without a None check. Lifestyle list `{"lactase_persistence", "alcohol_flush_aldh2",
   "alcohol_flush_adh1b"}` is matched on the panel entry id (`t['id']` / `model['id']`) inside
   `_discover_fun`, not on `Insight.id` (§4.1).
5. Basis prefixes (§3): replace `_FUN_BASIS_PREFIX` with the literal `"claim-level: "` (keep a
   constant named `_FUN_BASIS_PREFIX = "claim-level: "` so `test_traits_v2.py:807` keeps working);
   `_cand_insight`: prefix `"paper-type proxy: "` onto the basis at insight construction by
   building a NEW Evidence, `c.evidence.model_copy(update={"basis": "paper-type proxy: " +
   c.evidence.basis})`, and never mutating `c.evidence`. `_discover_evidence` returns ONE
   shared `deg` Evidence for every rsID and genoset on the degraded path (tools.py:3086-3088)
   and `ev_rs[c.id]` is assigned by reference (tools.py:3205), so an in-place assignment would
   stack the prefix once per insight. Do not change `_snpedia_basis` or `_evidence_for`, whose
   output other tests pin; the degraded basis gets the prefix by the same copy-and-prefix.
   Test (Step 7 (e)): on the degraded path, two insights on the same page each have `basis ==
   'paper-type proxy: ' + <degraded text>` (prefix exactly once, not `startswith`);
   PRS: `"score-level: " + _prs_basis(...)`.
6. Test hermeticity for the mirror: every fixture that sets `GENOME_DB`, `SNPEDIA_DB`,
   `PUBMED_DB`, `PRS_DB` (`tests/test_discover.py:34` `_ENV_KEYS`, `use()` at :56, class setUp at
   :380; same pattern in `test_fun_traits.py`, `test_traits_v2.py`, `test_summary_hooks.py`)
   gains `GWAS_DB`: added to the saved/restored key tuple and defaulted to a nonexistent path
   in a per-test temp dir; tests that need a mirror point it at a synthetic db. Per D20 the
   helper is extended so every environment variable the new code reads is set (the four
   existing keys plus `GWAS_DB`; any further variable a new code path reads is added the same
   way), never left to the developer's own environment. Without this
   `config.gwas_db_path()` falls back to the repo's `data/gwas.db`, and the Step 9 real build
   would silently change every existing discover test (associations, D15 `sensitivity` flips,
   missing mirror note). Add a guard test that, with the fixtures active, `gwas_db_path()` is
   not under the repo `data/`.
Check: `GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` fails only where tests pin the old prefix or
construct `Insight` without the new fields; update those in Step 8 (listed there) or here as
needed so the suite is green at the end of this step. Add the first unit tests for helpers
(Step 7 list).

### Step 2. `build_gwas.py` (independent of the server)
File: new `/home/robert/genex-wt/insight-discover/build_gwas.py`, modelled on
`build_clinvar.py` (BuildError/UsageError, `main(argv) -> int` returning 0/1/2, `download()`
helper, temp output in the output dir + `os.replace`, workdir handling).
- Args: `--assoc --studies --efo-map [--release] [--out] [--download] [--workdir]`; with
  `--download`, resolve `releases/latest/` once to the dated directory (final URL after
  redirect, else directory listing) and download all three files from it; release date per §1.2
  step 9 order (flag, release_dir, zip_member with warning, else fail).
- Streaming zip member read via `zipfile.ZipFile.open` + `csv.reader(delimiter="\t",
  quoting=csv.QUOTE_NONE)` (wrap `io.TextIOWrapper`); accept a plain TSV too.
- Required-column lookup by name for all three files; wrong field count aborts with line
  number; row filter `^rs\d+$` and `float(PVALUE_MLOG) > 7.30103`; k-URI explode; efo id = text
  after last `/`; per-pair PMID -> `ukb` flag (per-pair reading: a PMID is non-UKB for a pair
  when none of that PMID's rows for that pair has a UKB/UKBB study; unknown study = non-UKB,
  counted); R2 rule; trait label from efo-map then fallback; best row for `best_mlog`/`best_p`;
  alias table with conflict drop; `gwas_meta` keys per §1.2; build report counts to stdout and
  `gwas_meta`; abort on zero pairs; warn (not abort) beyond 5% of 38,794 (D18).
- Memory: accumulate per pair a small dict `{pmid: ukb_only_bool}` plus best row only (about
  hundreds of thousands of rows after the filter); never hold the full file.
Check: `tests/test_gwas_build.py` (Step 7); run once on the real download in Step 9.

### Step 3. GWAS reader and statement attachment
File: `mcp_server/tools.py`.
- `_gwas_for_rsids(rsids) -> (dict, note | None)` (§1.3): one `config.connect_ro("gwas")`;
  chunked (900) `IN` lookups on `gwas_assoc`, then on `gwas_rsid_alias` for rsIDs with no
  direct hit (direct match wins); read `release` from `gwas_meta`; build `GwasStatement` with
  the exact §2 `basis`, top 3 ordered by publications desc, best_mlog desc, trait asc. `NotFound`
  -> absent note; any other exception (`sqlite3.Error`, missing table/key) -> `_log.exception`
  + unreadable note with the exception class name. Never raises.
- `_discover_genotype_lenses`: after clump/paging select the returned page's SNPedia genotype
  candidates, call `_gwas_for_rsids` once for them (only when there is at least one), set
  `evidence.associations` on a copy of the Evidence (do not mutate the shared `ev_rs` object),
  feed the traits to `_sensitivity`, return the note as `_LensResult.gwas_note`. Grade, basis,
  `why`, `title`, ordering never read the statements (test asserts).
- Plumbing that must land in this step (so the step constructs and its check can pass):
  add `gwas_note: str | None = None` to `_LensResult` (tools.py:3137, currently four fields)
  as the first defaulted field, and in the same edit change the `_PrsResult(...)` call at
  tools.py:3328 to pass `base_rate=base` by keyword (the Risks section's fix; positional
  `base` would otherwise land in the new field). In `_discover`, for single lenses append
  `gwas_note` to the end of that lens's `notes`. (Step 5 later adds `shortfall_notes` and
  `unavailable` after it, and the highlights/actionable use of `gwas_note`.)
- Step 8 pin updates for the 'mirror not built' note on single-lens `surprising`, `good_news`
  and `risks` assertions are made at the end of this step (not deferred), each with its stated
  reason, so the suite is green at this boundary.
Check: unit tests with a tiny synthetic gwas.db; absent and garbage file give notes;
`GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` green.

### Step 4. Pharmacogenomics source
File: `mcp_server/tools.py` (function-local `from . import pgx`).
- `_discover_pgx(min_evidence) -> _LensResult` per §5: call `pgx._pharmacogenomics(None)`
  once; per gene apply inclusion rules (phenotype non-null and `len(phenotype_candidates) <= 1`;
  not `Indeterminate`; differs from `pgx._normal_phenotype(bundle.genes[g.gene])` and a None
  comparator yields no insight; qualifying drugs level in A, A/B, B with
  `applies_to_phenotypes` null or containing the phenotype; `applies_to_scores` ignored).
  `_normal_phenotype` takes `GeneData`, so obtain the bundle once from `pgx.load_bundle()`
  (cached by `_BUNDLE_CACHE` keyed on path and mtime, pgx.py:107/405-424) and look each gene
  up with `bundle.genes.get(g.gene)`, never `bundle.genes[g.gene]`: `load_bundle()` moves
  malformed genes into `bundle.dropped`, and `PgxOut` can carry genes not in `bundle.genes`.
  A missing `GeneData` means no comparator, hence no insight (same as the None-comparator
  rule of §5 rule 2); it must not raise `KeyError` out of the source.
  PGx inclusion matrix (every §12 PGx case gets a test, each producing an insight or none as
  stated): normal phenotype (none); ambiguous phenotype with several candidates (the
  pharmacogenomics module's D18 conventional call, not this feature's D18: `phenotype`
  non-null, `len(phenotype_candidates) > 1`, as set at pgx.py:1174-1225): none (spec §5 rule 1
  and §12, D14; the `len(phenotype_candidates) <= 1` rule must not be loosened); `Indeterminate` (none, e.g. CYP2C9 `n/a`);
  withheld phenotype (none); SLCO1B1 single-site fallback (`fallback` set, phenotype null,
  drugs listed: none); VKORC1 and CYP4F2 (never); agreed-phenotype case (several diplotypes,
  one phenotype, `ambiguity` non-null: insight); DPYD and ABCG2 with a comparator, DPYD pair
  with `applies_to_scores` set qualifies regardless of score; a gene whose `_normal_phenotype`
  is None with a determined phenotype (none; pins that a determined phenotype with `_normal_phenotype(gd)` returning None never becomes an insight); a gene in `PgxOut`
  but absent from `bundle.genes` or in `bundle.dropped` (none, no `KeyError`); only C/D pairs
  (none); a drug whose `applies_to_phenotypes` excludes the phenotype (no pair); A gives
  grade A, A/B and B give grade B; `caveats` carry call confidence.
- Fixed templates for `title`, `why`, `basis`, caveats (including
  `"this is not a prescribing instruction"` and `call_confidence:`), `next`; grade A -> A,
  A/B or B -> B; sort (grade, gene); `min_evidence` filtering with `withheld_below_evidence`;
  `actionability = discuss_with_clinician`; sensitivity via Step 1 helper with the gene.
- Template strings held as module constants so the forbidden-token test can strip placeholders
  (test (a)-(e) of §5).
Check: `tests/test_claim_evidence.py` PGx cases using a synthetic bundle via
`pgx.PANEL_PATH` or by patching `pgx._pharmacogenomics` to return built `PgxOut`s (follow the
patterns in `tests/test_pharmacogenomics.py`).

### Step 5. Lenses `highlights` and `actionable`, default flip
File: `mcp_server/tools.py`.
- `_LensResult` gets `shortfall_notes: list = field(default_factory=list)` and
  `unavailable: str | None = None` (`gwas_note` and the `_PrsResult(..., base_rate=base)`
  keyword fix already landed in Step 3); `_PrsResult` subclass default ordering stays valid
  (dataclass defaults after non-defaults; `base_rate` also has a default, keep field order
  consistent). Introduce one helper `_shortfall(notes, shortfall,
  text)` used at each existing shortfall site (`_withheld_note` appends in
  `_discover_genotype_lenses` and `_discover_prs`, the "no candidates" notes, fun withheld and
  panel-has-no-valid-entries) so those texts are in both `notes` and `shortfall_notes`. The
  polygenic reference-mismatch withheld note in `_discover_prs` (tools.py ~3311-3318, '{wm} of
  the {n} in-tail traits graded below {min_evidence} have a reference population mismatch ...;
  pass min_evidence='C' to include them') is not produced by `_withheld_note`; route it through
  `_shortfall` too (spec §6 step 8 'withheld ... pass min_evidence=...' class), so `highlights`
  never prints it verbatim next to the deck's own withheld note (it is computed against the
  source's limit=25 list with a hardcoded 'C'). Single-lens `polygenic_extremes` output keeps
  the text unchanged.
- `_discover_fun`: set `unavailable` (and keep its existing note text for `lens='fun'`); add
  optional parameters to restrict to lifestyle ids before grading (`only_ids`) and an
  `undetermined_variant` flag giving the highlights/actionable wording of §4.1; return
  undetermined model insights flagged so the deck can drop them (identify by a
  `not_determined_*` caveat token, not text).
- ACMG load failure must fail the call (§4.2). `_sensitivity` raises `GenoscopeError` lazily
  and every source calls it, so a per-source `except GenoscopeError` would turn a broken
  `mcp_server/acmg_sf.json` into five 'source unavailable' notes and an empty deck. Therefore
  `_discover_highlights` and `_discover_actionable` each load the cached ACMG gene set once,
  up front, right after the genome check and OUTSIDE every per-source try/except (call the
  cached loader helper from Step 1 item 3; its result is reused by `_sensitivity`), so the
  error propagates and the call returns `ErrorOut`. Single lenses already propagate it.
- `_discover_highlights` per §6: genome check (`closing(config.connect_ro('genome'))`) first,
  then the ACMG load above; `_discover_population(population, 'surprising')` once (it
  branches on `lens` for its could-not-infer note; spec §6 step 1 says same inference as
  `surprising`), passing its `has_pf` result on to `_discover_genotype_lenses` and its
  `gate_pop` result to `_discover_fun`; sources in order fun, surprising, pgx, good_news, polygenic_extremes at
  `limit=25, offset=0`, one `_discover_prs` call; per-source `GenoscopeError` -> note
  `"{source} source unavailable: {message}"`; drop undetermined panel insights; remove
  `serious`; round-robin with in-round advance on duplicate ids; `k` computed after
  interleave over distinct removed ids not present in the interleaved list; slice; notes in
  the §6 step 8 order (population, unavailable, kept degrade, GWAS once, pgx-gap, held-back,
  truncation, withheld, empty-deck); when the fun `_LensResult.unavailable` is set (spec §6
  step 3): emit one `"fun source unavailable: {message}"` note, DROP the lens's own "fun panel
  unavailable: ...; the other lenses are unaffected" note (tools.py:4161) and suppress the
  empty-deck / "no candidates for lens" note; `next = ["discover(lens='risks')"]` iff `k > 0`;
  `base_rate` only if a PRS insight is on the page.
- `_discover_actionable` per §7: genome check; ACMG load (outside per-source handling);
  `_discover_population(population, 'surprising')` once, `has_pf` / `gate_pop` passed on as for
  highlights; when fun `unavailable` is set, emit one `"fun source unavailable: {message}"`
  note, DROP the lens's own "fun panel unavailable" note and suppress the empty-deck /
  "no candidates for lens 'actionable'" note (spec §6 step 3); fun filtered to the three lifestyle ids before
  grading, read unpaged; pgx; bands `discuss_with_clinician` then `lifestyle`, grade then source
  order; no serious hold-back (D16); degrade notes + pgx-gap note + the two shortfall notes;
  `next = ["clinical_variants()"]` always.
- `_discover`: dispatch the two new lenses; pass `next` into `DiscoverOut` (the single-lens
  `gwas_note` attach is already done in Step 3). `discover()`: default `lens="highlights"`,
  `limit: int | None = None` resolved to 8 or 5 then clamped; `_DISCOVER_LENSES` gains the two
  values (error message lists all seven); replace the docstring with the §8 text and measure
  `len(" ".join(d.split())) < 1500` (`test_tool_descriptions_within_budget`).
- Nothing in `discover` references `clinvar`; no `include_clinical` param (D3).
Check: new tests in `tests/test_claim_evidence.py` (Step 7);
`GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` green.

### Step 6. `clinical_variants` grade and `genome_summary` hooks
Files: `mcp_server/clinical.py`, `mcp_server/tools.py`.
- `ClinicalFinding` gains `grade: str` and `basis: str`; fill in `_render` (line ~923) from
  `f.stars` and `p["low_penetrance"]` per §10; add one docstring sentence on the tool. Budget: the normalised
  `clinical_variants` docstring is already 1377 characters and
  `tests/test_steering_text.py::test_tool_descriptions_within_budget` caps every tool except
  `query_findings` at 1500, leaving about 120 characters; the sentence must be at most 100
  characters, e.g. "Each finding has grade and basis, independent of discover's grades." Measure
  with `len(" ".join(d.split()))` and run that test. No other
  field, ordering or wording change.
- `_genome_summary` (tools.py ~2735): `discover()` is offered when any of: SNPedia present;
  `_load_panel().traits` non-empty; polygenic scores evaluated > 0; `pgx.load_bundle()` succeeds
  (function-local import, `try/except Exception` -> not working, with `_log.exception`
  only for non-GenoscopeError). Keep position first and `nxt[:3]`.
- `_infer_ancestry_hooked`: `discover(lens='surprising', population=...)` (line ~2046).

### Step 7. Tests
See Testing below.

### Step 8. Update existing tests (each change justified, none weakened)
Per §12 "Existing tests": `tests/test_discover.py` tests that call `discover()` and assert
`surprising` behaviour (rows ~630-711, 816-821, 844-849, 887-905, 993-1030, 1083-1093) pass
`lens='surprising'`; `test_caller_population_other_than_eur_has_no_rows` and
`test_genome_without_dp_gq` rewritten per §12; `_DISCOVER_LENSES`/validation test gains two
values; tests pinning `basis` text gain prefixes (`test_fun_traits.py:675`,
`test_traits_v2.py:807`, SNPedia and PRS basis assertions); `test_fun_traits.py`
`test_other_lenses_do_not_see_the_panel` and `test_description_mentions_fun_and_stays_short`
per §12 (the `< 1500` limits unchanged); `tests/test_summary_hooks.py` (~925, ~956, ~1036,
and `test_snpedia_db_absent`) per §11; clinical tests that compare whole serialized findings
gain `grade`/`basis`. Find the exact set by running `GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` after Steps 1, 3, 5, 6 and fixing
only genuine pin-changes; any other failure is a bug to fix in code.
Expected pin change, not a bug (made at the end of Step 3, see there): single-lens SNPedia calls (`surprising`, `good_news`, `risks`)
now carry the §1.3 'mirror not built' note whenever a SNPedia genotype rsID is on the page
(fixtures default `GWAS_DB` to a nonexistent path), so existing note-list assertions on those
lenses are updated to include it (or to filter it) with a stated reason. New tests with a
synthetic mirror cover the present case.

### Step 9. Docs and the real build
- `specs/mcp.spec.md` §8 (and the data-source row 5): lenses, default, limit defaults, new
  fields, prefixes, GWAS statement, pgx source, actionable, highlights algorithm summary,
  `clinical_variants` grade/basis, `genome_summary` hook rule, full misclassification and
  VKORC1/CYP4F2 text, D15 consequence; `gwas.db` added, `clinvar.db` explicitly not.
- `specs/implemented/fun-traits.spec.md` line 47: append the one-line supersession note.
- `DEPLOY.md`: GWAS Catalog mirror paragraph after line ~99 (ClinVar paragraph), per §13; no
  `fly.toml`/`Dockerfile`/`entrypoint.sh` change.
- Real build (D19: `data/` is absent and gitignored here, so nothing needing a real genome,
  SNPedia, PRS or ClinVar database runs in this worktree; this step needs only network): Use a scratch directory
  outside the tracked tree and write there explicitly:
  `W=/tmp/claude-1000/s/470482332199/scratchpad/gwas-build; mkdir -p $W; $PY build_gwas.py
  --download --workdir $W/dl --out $W/gwas.db` (about 756 MB stream; needs network, never
  bare `python`). Record pairs, rsIDs, release date, release source and which UKB reading was
  used against 38,794/25,946 in the final summary/PR (D18). Never commit the db. After the
  build re-run the full suite as `GWAS_DB=$W/gwas.db GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests` (GWAS_DB exported) to prove it stays green with a
  real mirror reachable (Step 1 item 6 hermeticity: fixtures must override it). If the
  download is impossible (no network), say so in the summary (Rule 11); the synthetic
  `tests/test_gwas_build.py` still covers the script.
- Stale-text record for stream S8 (spec non-goals; do NOT edit these files): list in the final
  summary/PR that these texts go stale: (a) `mcp_server/prompts.py:136`
  `discover(population='<their superpopulation>')`, (b) the 'rare in their ancestry' wording at
  `mcp_server/app.py:18-19`, (c) the old `surprising (default ...)` docstring text (replaced
  in `discover()` by Step 5, but any copy elsewhere, e.g. prompts or specs, is S8's), (d) the `surprise` prompt at
  `mcp_server/prompts.py:56-62` ('Call discover() for genotypes that are rare in their
  ancestry ... mostly from discover()'), which the spec names explicitly and which changes
  meaning once the default is `highlights`, (e) `skills/genoscope/recipes.md:17`
  ('`discover()` (lens `surprising`)'), (f) `mcp_server/prompts.py:41` (genome_overview calls
  `discover()` beside `discover(lens='fun')`, now overlapping).

## Testing

Commands (from the repo root; `$PY` per Step 0, D19). The two commands CI runs
(`.github/workflows/tests.yml`), with the environment this host needs:
- `GENOSCOPE_USAGE_LOG=off timeout 900 $PY -m unittest discover -s tests -v`
- `GENOSCOPE_REQUIRE_AUTH=0 timeout 300 $PY tests/test_upload.py`
For fast iteration use `-s tests -p "test_x.py"` (e.g. `GENOSCOPE_USAGE_LOG=off timeout 300
$PY -m unittest discover -s tests -p "test_claim_evidence.py"`); the dotted `tests.test_x`
form is not used because tests import `from test_tools ...`.

New tests, hermetic, tiny synthetic catalogs, reusing the `build_world`/`use` helpers in
`tests/test_discover.py` (import from there or `test_tools`):
- `tests/test_gwas_build.py`: every bullet of §12 "build_gwas.py": R2 matrix, exact `5E-8`
  excluded and `4.9E-8` kept, `1E-5698` via `PVALUE_MLOG`, multi-SNP/chr:pos/` x ` rows dropped,
  two-URI rows, trait fallbacks, aliases, bad header / short row / zero pairs fail loud with no
  output and an existing db unchanged, `--release` rules and release-source precedence, and a
  fixture that separates the per-pair from the all-studies UKB reading.
- `tests/test_claim_evidence.py` also covers every §12 `discover` bullet; the ones easy to
  miss are listed explicitly here:
  (a) `discover()` with no arguments equals `lens='highlights'`; default limit 8 for
  highlights and 5 for every other lens; explicit limit clamps to 1..25.
  (b) an undetermined `lactase_persistence` model is absent from `highlights` and
  `actionable`; the lens-specific '... are not shown here; discover(lens='fun') lists them
  (...)' note is present there; `lens='fun'` keeps the original 'listed after every result'
  text.
  (c) `actionable` with nothing eligible emits the "no candidates for lens 'actionable'" note;
  an out-of-range `offset` emits neither that note nor the withheld note.
  (d) the pharmacogene-gap note is present when the pgx source raised and when it returned
  no insight, and sits after the GWAS note and before the held-back note.
  (e) the degraded SNPedia path (grade null: citation tables or tiers unavailable) carries
  the `paper-type proxy: ` prefix exactly once: for two insights on the same page `basis ==
  'paper-type proxy: ' + <degraded text>` (catches in-place mutation of the shared `deg`
  Evidence, which `startswith` would not).
  (f) a polygenic score whose title or `trait_reported` matches a keyword is `serious`.
  (g) a truncated source (>25 eligible) gives the truncation note and `total_matches` and `k`
  computed over the top 25.
  (h) the PGx inclusion matrix of Step 4, including the None-comparator negative and the
  dropped/absent-gene no-`KeyError` case.
  (i) ACMG failure: with `clinical.ACMG_PATH` patched to a missing file and to a garbage
  file (cached gene set reset between cases), `highlights`, `actionable` and one single lens
  each return `ErrorOut` via `mcp.call_tool`, not a deck with 'source unavailable' notes.
  Further coverage in the same file: sensitivity rules and order (including the panel-vs-SNPedia
  same-title case that fails if rule 3 moves after rule 4), tokenisation, plural/possessive,
  `ALS`; actionability ids incl. rsID-keyed alcohol-flush insights; basis prefixes for every
  lens (closed set); GWAS statement present/absent/unreadable/alias, grade/basis/why unchanged
  with vs without mirror, D15 flip (`health` -> `serious` once the mirror exists); PGx inclusion
  matrix and D14 wording tests (a)-(e) incl. negative control; `highlights` (round-robin with
  stubs per source, duplicate advance in-round, serious hold-back and `k` rules incl. the `rs671`
  panel/SNPedia fixture, paging page 2 == items 9-16 of a `limit=25` call, notes classification
  by `shortfall_notes`, a withheld polygenic reference-mismatch trait yields only the deck's own
  withheld note, exact held-back / withheld / truncation / empty-deck texts, GWAS note
  once, pgx-gap note once and absent in other lenses, `_discover_prs` called once via a patch
  counter, out-of-range offset, failing source becomes a note, `fun` panel `unavailable` asserting exactly one "fun source unavailable" note and the original "fun panel unavailable" note absent);
  `actionable` (also a `fun` panel `unavailable` case asserting the same note rules and no "no candidates for lens 'actionable'" note; min_evidence='A' case, eligibility-scoped counts, band order, serious PGx item
  via a patched serious-gene set, fixed `next`, resolves via `mcp.call_tool`); genome missing
  -> error for both lenses; `discover` never opens clinvar (patch `config.connect_ro` to fail on
  `"clinvar"`, run every lens) and has no `include_clinical`; `len(out.model_dump_json()) <=
  budget` for a full page with 3 statements per insight; every `next` string parses and
  resolves through `mcp.call_tool`; `discover` description `< 1500` after whitespace collapse.
- Genoset coverage: a keyword-bearing genoset on a `good_news` and a `risks` page raises no
  error and gets `sensitivity=serious`; genotype candidates unchanged.
- Hermeticity: the fixture-default `GWAS_DB` test from Step 1 item 6.
- `tests/test_clinical_variants.py`: grade table, `low_penetrance` cap, other fields and order
  identical to pre-change output for the same fixture.
- Rule 8: tests that must be able to fail (e.g. the "k counts zero when the panel twin is
  shown" and the D14 negative control) are written first against a deliberately wrong stub.

## Verification

1. Full suite green, no skips introduced.
2. End-to-end through `mcp.call_tool`, in the synthetic world of `tests/test_discover.py`
   (`build_world`/`use`, with `GWAS_DB` pointing at a synthetic mirror): `discover()` returns 8
   mixed items with a held-back note when applicable; `discover(lens='actionable')`;
   `discover(lens='surprising')` shows `associations` on SNPedia items; `clinical_variants()`
   findings show `grade`/`basis`; `genome_summary()` `next` starts with `discover()`. Per D19 any
   check needing real data is written as a hermetic-fixture step; what genuinely needs it is
   handed to the orchestrator as a deploy-time check. A live
   check against real databases (env vars `GENOME_DB`, `SNPEDIA_DB`, `PUBMED_DB`, `PRS_DB`,
   `GWAS_DB`) is NOT possible from this checkout: there is no `data/` and no genome, SNPedia or
   PRS database here, and none is assumed elsewhere on the host. Unless the user supplies those
   paths, the live check is not run and the final summary must say so (Rule 11).
3. With `GWAS_DB` pointed at a nonexistent path (synthetic world), confirm `discover` works and
   carries the mirror-absent note.
4. Real `build_gwas.py --download` counts (Step 9, scratch `--out`) recorded vs 38,794 pairs /
   25,946 rsIDs (warn beyond 5%); this needs only network, not a genome.
5. Grep `discover` code paths for `clinvar` (none).

## Risks

- **Large `tools.py` edits touch four Insight sites and many pinned tests.** Mitigate with the
  Step 1 green checkpoint and by running the suite after each step.
- **Docstring budget** (1500 normalised chars, three tests). The spec text is 1450; measure
  and trim by the §8 priority list if a word changes.
- **`_LensResult` dataclass field order** (non-default after default raises at import); add new
  fields last with defaults and verify `_PrsResult` still constructs positionally
  (`_PrsResult(insights, total, withheld, notes, base)` at line ~3333 passes `base` fifth,
  so new defaulted fields must go after `base_rate` in the subclass or be keyword-only;
  safest: pass `base_rate=` by keyword at that call).
- **Real build memory/time** (756 MB stream): pair table holds only filtered rows; run once
  and observe peak memory. Release-directory resolution mechanism is unverified; fall back to
  `--release` + local files if `latest/` listing format differs, and record which path was used.
- **UKB reading uncertainty (D18)**: the count may differ from 38,794; reported, not forced.
- **Sensitivity depends on the mirror (D15)**: documented in docs and field comments.
- **pgx `load_bundle` cost/caching** when called from `discover` and `genome_summary`: verify
  it is cached; if not, call once per `discover` and use a cheap path-exists/parse check for the
  summary hook.
- **Circular imports**: `pgx`/`clinical` import `.tools`; all uses from `tools.py` are
  function-local.
- **Cap interaction**: more bytes per insight; `Capped.cap` already sheds trailing list items,
  and tests assert the budget on a full page.

## Open questions

None. All judgement calls are settled by D1-D20; implementation choices above (constant kept as
`_FUN_BASIS_PREFIX`, `gwas_note` as a separate `_LensResult` field, sequential sources) have
objectively sufficient justification.

## Deviations

Every step of the plan was executed in order. Seven deviations, all small, none changing
observable behaviour the spec defines:

1. **`tests/test_fun_traits.py::test_highlights_and_actionable_do_load_the_panel`** (new,
   per spec section 12). `actionable` is asserted only to LOAD the panel there, not to
   produce a `curated_panel` insight: that test's world injects a synthetic panel which
   contains none of the three lifestyle ids, so `actionable` legitimately returns nothing
   from it. The `curated_panel`-insight assertion is scoped to `highlights`; the lifestyle
   path is covered end to end in `tests/test_claim_evidence.py::ActionableTests`.

2. **Eligibility-scoped counts (spec section 12, `actionable`).** The spec asks for a
   fixture "where only a non-lifestyle entry is below `min_evidence`" asserting
   `withheld_below_evidence == 0`. The shipped panel has no C- or D-grade entries, so the
   only `min_evidence` at which a non-lifestyle entry is below the bar is `'A'` — and at
   `'A'` the lifestyle entry `alcohol_flush_adh1b` (grade B) is itself below it. The test
   therefore asserts `withheld_below_evidence == 1` for `actionable` against a strictly
   larger count for `lens='fun'` over the same fixture, which demonstrates the scoping
   just as directly. Reaching 0 would have required a synthetic panel, which would have
   tested the fixture rather than the shipped data.

3. **`_LIGHT_SOURCES` contains `"lineage"`** (D7) although no `discover` source emits that
   value today. It is kept because D7 names it, and is reachable and tested only through
   `_sensitivity` directly.

4. **Step 8 risk did not materialise.** The plan expected the new "GWAS Catalog mirror not
   built" note to break existing note assertions; it did not, because those assertions use
   `any(...)` rather than exact note-list equality. No test needed that change.

5. **`_withheld_note` (the pre-existing single-lens note) was left as it is**, with its
   hard-coded `min_evidence='C'` suggestion, even though the new deck note computes the
   next lower grade properly. Changing it is outside this spec (CLAUDE.md Rule 3); it is
   recorded here as a defect to fix separately.

6. **The real `build_gwas.py --download` was not run.** This machine has no network
   access (`Connection refused` to the GWAS Catalog host), so the one manual check the
   spec asks for — the real build's pair and rsID counts against research section 3
   (about 38,794 pairs / 25,946 rsIDs) — has NOT been performed. It is listed in the
   implementation report as a check to run where the catalogs are reachable.

7. **Mutation testing was done per behaviour, not per test method.** 70 mutations were
   applied (one per rule, note, ordering or gate this stream adds), each proved to turn
   the relevant tests red and each restored and verified with `cmp`; 163 test methods were
   added in total. Two mutations initially survived and exposed real gaps, which were
   fixed and re-proved red: a trait-label test that used the same string for the EFO map
   and `MAPPED_TRAIT` (so it passed without the map being read), and the note-classification
   test whose "looks like a shortfall note" text did not in fact contain the words a
   substring classifier would match.

## Deviations, review round (D21 to D31)

All eleven decisions were implemented. Four deviations, one of them substantive:

8. **D23(a) is implemented against the bundle's CPIC ALLELE FREQUENCIES, not against
   "the bundle's own recommendation text" — the literal reading is impossible.** The
   decision asks that the insight fire when "the bundle's own recommendation for that
   phenotype differs from the recommendation for the gene's population-typical
   phenotype", verified "against the bundled CPIC recommendation text". There is no
   recommendation text in `mcp_server/pgx_panel.json`: I searched every string in the
   bundle and the only per-phenotype signal is CPIC's STRENGTH label (Strong / Moderate /
   Optional / No Recommendation), which `pgx.CLASSIFICATION_NOTE` already warns "may well
   be to use the standard dose".

   I measured what the nearest literal rule — fire only when the strength label differs
   from the typical phenotype's — would do to the shipped bundle: it silences **CYP2C9
   Poor Metabolizer, TPMT Poor Metabolizer, NUDT15 Poor Metabolizer, DPYD Poor
   Metabolizer, UGT1A1 Poor Metabolizer and ABCG2 Poor/Decreased Function**, leaving only
   CYP2C19 and SLCO1B1. That is a worse outcome than the defect D23 was raised for.

   The implemented comparator is the gene's POPULATION-TYPICAL phenotype, read from the
   bundle's own CPIC allele frequencies (`GeneData.freq`): the most frequent allele per
   CPIC population group, the modal winner across groups, paired with itself. Measured
   over all eleven genes it gives CYP3A5 Poor Metabolizer (matching the 0.857 European PM
   in `specs/pharmacogenomics/research.md`) and agrees with the old `_normal_phenotype`
   comparator for every other gene, so CYP3A5 is the only gene whose behaviour changes —
   which is exactly the defect. A union-across-populations variant was also computed and
   rejected: it makes CYP2C19 Poor Metabolizer typical (Oceanian `*2`) and UGT1A1 Poor
   Metabolizer typical (African `*80`), gutting the feature. The spec records all of this
   in section 5 rule 2.

9. **D23(b) is not reachable end to end with the current bundle, and is pinned at unit
   level.** An all-reference call yields each gene's reference phenotype, which for every
   shipped gene — CYP3A5 included, once the comparator is fixed — is also its typical
   one, so rule 2 returns before the grade is set. The guard is kept because D23 requires
   it and because the comparator is read from CPIC frequency data a future bundle can
   move; the test says so, in the same way round one pinned the unreachable
   `_LOWER_GRADE['D']` state.

10. **D25's second note was restructured after measurement.** The first implementation
    emitted "N pharmacogene(s) could not be determined from this genome" for VKORC1 and
    CYP4F2, which is untrue: they ARE called, they have no CPIC phenotype to compare.
    `g.confidence == 'not_determined'` is the discriminator, and the two reasons now have
    separate notes. The "no population-typical phenotype" case and the "no phenotype at
    all" case share one note, because both mean the same thing to the reader.

11. **D27 needed a third catch the decision does not mention.** Catching per source was
    not enough: a corrupt `snpedia.db` fails in the deck's PRELUDE (`_discover_population`
    reads `pop_freq` for ancestry), which has no source to be degraded away, so the
    default call still raised `ToolError`. The deck branch and the single-lens branch are
    both wrapped, turning an unexpected exception into a structured `GenoscopeError`;
    `GenoscopeError` itself is re-raised unchanged so an absent `prs.db` stays a
    documented `not_found`.

Also recorded, not deviations:

- Round one's deviation 5 (`_withheld_note` hard-coding `min_evidence='C'`) is **fixed**
  here under D30; `specs/insight-discover/spec.md` and its frozen copy carry the
  amendment.
- **`build_gwas.py --download` still cannot be run** (`URLError [Errno 111] Connection
  refused` to the GWAS Catalog host). The D28 changes alter which rows the real build
  keeps, so the real pair and rsID counts have NOT been re-measured; see the
  implementation report.
- **`build_gene_lookup.py`'s output format changed** (every GENEINFO symbol, joined with
  `/`). The already-seeded `data/snpedia.db` keeps single symbols until the dbSNP scan is
  re-run, so the D30 fix does not take effect on the deployment until then. `DEPLOY.md`
  says so.


## Deviations, review round 2 (D32 to D40)

1. **D32: the bundle alone cannot catch "Avoid codeine".** The decision says the medicine
   list "comes from the shipped CPIC bundle's own drug names rather than anything
   hand-typed". Measured: `pgx_panel.json` holds 44 distinct drug names and **codeine is
   not one of them** (grep count 0 across the whole repo except `decisions.md`; the only
   drug named in `pgx.NOT_CALLABLE` is ivacaftor). "Avoid codeine" is D14's own example, so
   the bundle list is kept as the decision asks and `_MEDICINE_STEMS` is added beside it:
   INN morphemes (`statin`, `prazole`, `olol`, `codeine`, `azepam`, ...), not drug names,
   matched as a word suffix at a minimum word length of 6. Measured over the offline
   corpus plus 125 adversarial biochemistry words, the stems add **zero** false positives
   once `terol` is removed (`cholesterol` ends in it). `MIN_LEN` 6 vs 7 was measured over
   the same corpus: the two differ only by bare class nouns that 6 catches correctly
   (`statin`, `azepam`; `fibrate` and `thiazide` in the earlier run), and 6 still excludes
   `April`.

2. **D32: one narrow exemption was needed, and is stated in the spec.** With the new
   clause 2, the CPIC card withheld ITSELF: `_PGX_WHY` renders "...voriconazole; B for
   doxepin; raise it with a prescriber...", so a verb sat beside two medicine names. Five
   tests failed. `source == "cpic"` now skips clauses 1-3 on the rendered template fields
   only -- the template is governed by D14's own machine check, which is stricter about the
   words it may contain -- while its `caveats`, which are copied verbatim from the bundle,
   ARE still scanned. Verified that the bundle's `skipped` caveats, its top-level
   `disclaimer`, `display_notes`, `diplotype_note` and `phase_note` all pass the filter.

3. **D33: no false positive beyond the five named ones exists offline.** The decision asks
   for a measurement rather than the five strings the reviewer tried. Measured over the
   offline corpus (sources listed in spec section 4.2; 4,627 strings in the final run):
   the keyword rule matches 143, the medicine filter matches 39 and NONE of those 39 is
   shipped data, and
   every match from SHIPPED data is either correct (ACMG phenotype labels) or in a field
   `_sensitivity` never reads (`NOT_CALLABLE` reasons, panel `caveats`/`curator_note`). The
   five D33 names appear only in `decisions.md`. The exception list therefore covers exactly
   the measured families and nothing speculative. The real GWAS/SNPedia vocabularies are on
   the deploy list.

4. **D37: the CPIC source cannot contribute to `withheld_below_evidence` with real data.**
   The decision asks for the deck's pharmacogene slot, its evidence bar "and its share of
   the withheld count" to be observable in the fixture world. The first two are now
   observable: `wgs_world()` makes the fixture genome whole-genome-like (a
   `meta.total_variants` row and a row per autosome, which `_looks_like_wgs` needs) and
   gives it CYP2C19 `*2/*2`, so a grade-A `discuss_with_clinician` card appears in slot 3.
   The third is **unreachable**: measured across the bundle, all 27 gene-phenotype pairs
   that produce an insight are grade A, because every qualifying drug set contains a
   level-A pair, so no bar can withhold one. The measurement itself is now a test, so a
   bundle refresh that introduces a B-only pair turns this into a reachable case instead of
   passing quietly, and the state is still exercised through a stub.

5. **D37: the gate population is decisive in the fixture, so BOTH branches are tested.**
   The decision says to "exercise the ancestry-gate population". In the fixture world the
   inferred EUR posterior passes `_ancestry_decisive`, so the gate opens on the inferred
   value; the test asserts that against `_ancestry_decisive(anc)` itself rather than
   assuming it, and a second test lowers the confidence to check the closed-gate branch
   (display EUR, gate `None`).

6. **D37: one round-2 test had to be re-scoped, not just extended.**
   `test_raising_the_bar_never_adds_an_item` asserted the subset relation on the DECK's
   page. With a fixture rich enough to fill the 25-item page that invariant is false by
   design: a looser bar adds candidates, which pushes items off a fixed-size round-robin
   page. It is now asserted per SOURCE (where it is a real invariant) plus a deck-level
   `total_matches` monotonicity test. Round 2's version passed only because the fixture
   was too thin to fill a page -- which is the same class of defect D37 is about.

7. **D40: `base_rate` is dropped only by the MEDICINE FILTER, not by an empty page.** The
   first attempt nulled `base_rate` whenever no polygenic insight was on a single-lens page.
   That broke `test_discover.DiscoverPrsTests.test_afr_on_eur_only_panel_is_all_mismatch_
   grade_c`, which documents the opposite and deliberate behaviour: a tightened
   `min_evidence` that empties the page KEEPS the base rate, because the base rate describes
   the evaluated set and not the page. D40's wording is specific ("dropped when the medicine
   filter removes the last polygenic item"), so the rule now lives in `_discover_prs`, next
   to the filter, and fires only there.

8. **D36: the ClinVar file guard needed a ClinVar file.** `use(paths)` sets the five
   discover sources and `CLINVAR_DB` is not one of them, so `config.clinvar_db_path()`
   resolved to `data/clinvar.db`, which does not exist on this machine -- the guard would
   have compared against a path nothing could open and could never have fired. The test now
   builds a real one-record mirror and points `CLINVAR_DB` at it, which is also the stronger
   check: the file exists, holds a pathogenic record, and is still never opened.

9. **D39: `_is_ukb_cohort` was rewritten, not patched.** The six spellings the decision
   names fail for three different reasons (`_` and a digit are not `\b` boundaries; `UK-BB`
   splits the abbreviation; `the UK Biobank` is not at the start), so the pattern now allows
   a separator run between any two letters, ends the abbreviation on a non-LETTER, and is a
   `search` rather than a `match`. Verified over 19 spellings that must match and 15 that
   must not -- `UK Blood Donors`, `UKBEC`, `UKBS`, `UKTwins` and `UK Household Longitudinal
   Study` are all still refused, which is the constraint the decision keeps.

10. **One defect of my own round-two work, found while moving the filter (D34).**
    `_discover_pgx` measured `withheld_below_evidence` AFTER the medicine filter, so a
    filtered pharmacogene card was reported twice -- once under its own note and once as
    withheld below the evidence bar -- and the two notes disagreed about the same card.
    The count is now taken before the filter, as `_discover_genotype_lenses` already did.
    Fixed and pinned, because it is the same class of defect D34 exists to remove.

11. **Nothing outside D32-D40 was changed.** Two things found and NOT fixed, per the "report
    rather than fix" instruction: the reviewer's own 44-mutation list is not in the worktree
    (there is no review report under `specs/`), so the re-run of those mutations could not be
    repeated here; and `_discover_pgx` takes no `limit`/`offset` of its own, which is fine
    for the deck but means a future `lens='pharmacogenomics'` would need paging added.


## Deviations, review round 3 (D41 and D42)

1. **D41's reporting test is applied to the whole string, its dose test to the matched
   phrase.** The decision words the rule as a property of the string ("a string that states
   a risk ... and contains no instruction aimed at the reader"), but "a dose phrase that
   tells the reader what dose to use still withholds" is a property of what matched. So
   `_reports_rather_than_instructs(text, phrase)` takes both: the reporting idiom and the
   imperative are looked for in the whole text, the dose word only inside the matched
   phrase. Measured on the four real strings plus 26 others, that combination gives the
   right answer for every one.

2. **The imperative test needed TWO halves, not one.** A clause-opening advice verb is not
   enough: "lower risk for cocaine" opens with `lower`, which is a bare verb form, so a
   plain imperative test put the costliest false positive straight back. The pattern
   therefore also refuses a verb whose object is a reporting word. And the verb list had to
   become BARE FORMS (`avoid`, `reduce`, `lower`) rather than the stems the advice clauses
   use (`avoid`, `reduc`, `lower`): a stem match reads "increased" and "reduction" as
   imperatives, which is precisely the confusion D41 exists to remove. `_IMPERATIVE_VERBS`
   is a third pinned list for that reason.

3. **`caine` is kept and `cocaine` is excluded by name.** D41 asks that `-caine` and any
   other morpheme matching a non-prescription substance be reconsidered. Measured over 80
   recreational, dietary and biochemical substances: **cocaine is the only non-prescription
   substance any stem reaches**, and the four other `-caine` words the stem finds are
   prescription local anaesthetics (lidocaine, benzocaine, procaine, bupivacaine). Dropping
   the stem would lose those for one exclusion, so `_NOT_MEDICINES = {"cocaine"}` excludes
   the word instead -- from the stem words AND from the bundle-derived names, so a future
   bundle listing cocaine cannot reintroduce it. The 80-substance measurement is kept as a
   test.

4. **The conservative half is recorded as a choice, not an oversight.** "Higher doses are
   associated with increased myopathy risk" reports, yet it is still withheld, because its
   matched phrase contains a dose word. D41's instruction clause covers it, every costly
   false positive measured so far named no dose at all, and a sentence about what dose to
   take is what D14 exists to stop. The spec says so and a test asserts it, so the next
   real-vocabulary run can revisit it on evidence rather than rediscovering it.

5. **The reporting-idiom list is exactly the four D41 names.** `risk`/`risks`, `associat*`,
   `response to`, `levels of`. A test asserts that "chance of", "likelihood",
   "probability", "odds", "correlates" and "predisposition" are NOT in it -- not because
   they are wrong, but because only the deployment can measure whether they appear in the
   real vocabulary, and guessing here is how the list goes stale in the other direction.
   The deploy list says to re-measure.

6. **D42 names the sites in a note rather than in a new response field.** The ids are
   carried internally on `_LensResult.medicine_withheld_ids` and rendered into one extra
   note on the single-lens path. A new `DiscoverOut` field would have cost budget on every
   response including the overwhelming majority that withhold nothing, and the codebase
   already points at other tools from note text ("pharmacogenomics(gene=...) reports
   them"). The note is bounded at `_MEDICINE_WITHHELD_IDS_MAX` (10) names plus a count, and
   a test asserts the worst case -- a full page of long-trait insights with three GWAS
   statements each, plus the note at maximum length -- still serialises inside
   `config.max_response_chars()` untruncated.

7. **The decks deliberately do NOT name the sites.** `surprising` and `good_news` grade the
   same SNPedia candidates, so a note carrying ids differs between the two sources and
   defeats `_deck_notes`'s de-duplication, printing the hold-back twice -- the defect D30
   fixed. The deck keeps its single aggregate note and the lens it points at names the
   sites. D42 asks for the single-lens path specifically, so this is the decision's own
   scope, but it is worth stating: a deck user sees the count, not the rsIDs.

8. **Two defects in my own new code, both found by their own tests.** (a) D42's note used
   `sorted(ids)[:MAX]`, which does not de-duplicate, so an id withheld by two lenses was
   listed twice and read as two findings at two sites -- fixed to `sorted(set(ids))`.
   (b) The bundle-path half of the cocaine exclusion was **unobservable**: the shipped
   bundle does not list cocaine, so `assertNotIn("cocaine", _medicine_names())` held
   whether the exclusion was there or not, and a mutation removing it passed. The test now
   stubs a bundle that DOES list cocaine (beside warfarin, so the test also sees that real
   medicines still come through), which is the case a bundle refresh would create.

9. **Nothing outside D41-D42 was changed.** One thing noted and not fixed: the four
   withheld rsIDs are now named on the single-lens path, but `query_findings` is reached
   only through that note's text -- the lens's `next` list is still empty (D40 pins that),
   so a client that follows `next` mechanically will not visit them. Whether `next` should
   carry `query_findings(rsid=...)` when something was withheld is a judgement for you, not
   a defect I should decide on my own.


## Deviations, review round 3 continued (D43)

1. **The pointer is chosen per id kind, because `next` entries are run, not read.** D43
   words the offer as `query_findings(rsid=...)`, and for an rsID that is exactly what it
   is. But a single lens can withhold a **polygenic score** (`polygenic_extremes`) or a
   **genoset** (`surprising`/`good_news`/`risks`), and `_norm_rsid` is a permissive
   `(?:rs)?(\d+)$` search: `PGS000018` becomes `rs18` and `gs1` becomes `rs1`. Either
   pointer would return a real, confident response **about a different thing** -- a silent
   wrong answer, which is worse than no answer. So `_withheld_next(ids, lens)` emits
   `polygenic_scores(score_id=...)` for a score, `query_findings(rsid=...)` for the first
   withheld rsID, and nothing for a genoset or a gene name. Both silently-wrong cases are
   asserted in the tests as the reason, not just the rule.

2. **The genoset case is a documented limit, not a closure.** `query_findings` has no
   parameter that names a genoset -- they are returned only on a whole-genome query -- so a
   genoset-only withholding leaves `next` empty and the note points at bare
   `query_findings()`, which does reach it. Giving genosets an id route means a new
   parameter, which D43 does not ask for and I did not add. Flagged here and in the test
   that pins it.

3. **The note and `next` are rendered from one string.** `_medicine_withheld_ids_note` now
   takes the pointer `next` carries. This also corrected a defect in my own D42 note: it
   said `query_findings(rsid=...)` unconditionally, so on the `polygenic_extremes` lens it
   told the reader to make a call that cannot reach the withheld score. One string means
   prose and `next` cannot name different calls, and a mutation that lets them diverge is
   red.

4. **D40's pin is amended in place, not replaced.** The existing test still asserts
   `next == []` on all five old lenses in a fixture that withholds nothing, with a
   docstring naming the single exception and where it is pinned; the positive case lives in
   `WithheldIsReachableByNextTests`. A mutation that offers the pointer when nothing was
   withheld is red against both.

5. **The decks are unchanged**, in notes and in `next`. Naming ids there breaks
   `_deck_notes`'s de-duplication (the D42 finding, now stated in the spec), so the deck
   points at the lens and the lens points at the item. A mutation adding a withheld-site
   pointer to a deck's `next` is red.

6. **Budget.** `next` is not the `LIST_FIELD`, so capping never sheds it; it is measured
   as part of the serialised response like any other field. The D42 worst-case test now
   also sets `next`, so the full page plus the maximal note plus the offer is asserted
   inside `config.max_response_chars()` with `truncated` false.
