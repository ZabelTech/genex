# Plan: `genome_summary` tool + result hooks

Implements `specs/summary-hooks/spec.md` exactly (decisions D1 to D9 in `decisions.md` are
binding; section numbers below refer to the spec). Worktree `/home/robert/genex-wt/summary-hooks`,
branch `feat/summary-hooks`. Do not commit, push or deploy; the orchestrator does.

Interpreter for every command (run from the worktree root):
`PY=/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` (see Step 0: that venv may not
exist and must be preflighted or recreated before anything else).

## Approach

Build bottom-up so every step leaves the suite green: (1) additive schema fields, (2) small
shared helpers, (3) the pure converter `_wikitext_to_text`, (4) the pure variant-statistics
code, (5) the precompute script and its one-call `webapp.py` hook, (6) the `genome_summary`
tool, (7) the `next` hooks on the five old tools, (8) docs and the single test_discover edit.
All new code lives in one new `# ─── genome_summary ───` section of `mcp_server/tools.py`
inserted immediately before the `# ─── discover (insight-discover spec) ───` header (currently
line 1779), plus surgical edits in the existing tool bodies above it. Nothing is edited inside
the discover section; new schema models go before the `# ─── discover` block in `schemas.py`.
Module-level names in the discover section (`_rarity_phrase`, `_TIER_LABEL`, `_direction`,
`_SUPERPOPS`) are resolved at call time, so the new section may reference them even though
they are defined later in the file.

Rejected alternatives: computing `next` in the async tool bodies (it would put blocking
SQLite on the event loop; spec D-c); editing `_infer_ancestry` / `_polygenic_scores` to add
`next` (discover and `genome_summary` call them and must not pay for hook checks); an
in-process memo (D4).

## Steps

Each step ends with a stated check. Run the quick check after each step:
`GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests` (baseline 255 OK).

### Step 0. Preflight (no edits)

- Run `$PY -c "import mcp, pydantic"`. If it fails (the venv is absent), recreate it:
  `python3 -m venv /tmp/claude-1000/s/470482332199/scratchpad/new && /tmp/claude-1000/s/470482332199/scratchpad/new/bin/pip install -r /home/robert/genex-wt/summary-hooks/requirements.txt`
  (`requirements.txt` itself is not edited), then re-run the import check with that `PY`.
- Confirm the baseline before any edit: `GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests`
  must report 255 tests OK. If it does not, stop and report (Rule 11); do not proceed.

### Step 1. Schema fields and models (`mcp_server/schemas.py`) plus D5 test edit

- Add `next: list[str] = []` as the last field of `VariantsOut`, `FindingsOut`, `AncestryOut`,
  `LiteratureOut`, `PrsOut`.
- `Finding`: add `rarity_phrase: str | None = None` (next to `population_geno_freq`) and
  `evidence_label: str | None = None` (next to `evidence_tier`); update the class docstring and
  the `content` comment to "plain-text SNPedia page prose | abstract". `Article`: add
  `evidence_label: str | None = None`.
- New models in a `# ─── genome_summary ───` block placed immediately before
  `# ─── discover (insight-discover spec)`: `SummarySubject`, `VariantCounts`, `SexCheck`,
  `CallQualityStats`, `CoverageSummary`, `SnpediaCounts`, `AncestrySummary`, `AnnotationSummary`,
  `GenomeSummaryOut`, exactly as in spec 1.2 (plain `BaseModel`, not `Capped`; `SexCheck`
  includes `x_haploid_calls`). Field descriptions must not say "variants the person carries"
  (wording rule).
- `tests/test_discover.py` (~line 428): add `"next"` to the expected set in
  `test_output_models_gain_no_fields`. This is the only edit to that file (D5).
- Check: full suite green (255 OK). `$PY -c "from mcp_server.schemas import GenomeSummaryOut"`.

### Step 2. New tools.py section scaffold and small helpers

In `mcp_server/tools.py`:
- Top of file: add `import logging` to the stdlib imports; extend the `.schemas` import with the
  new models. After the imports: `_log = logging.getLogger("genoscope.tools")`.
- New section header `# ─── genome_summary ───` before the discover header. First contents:
  - `_tier_label(tier)`: `_TIER_LABEL.get(tier)` for ints 1..4 else `None`.
  - `_hint(label, fn)`: runs `fn()`, returns its value; on `GenoscopeError` returns `None`
    silently; on any other `Exception` logs `_log.warning("next hint %r suppressed", label,
    exc_info=True)` and returns `None`. Never raises (D9). This is the one wrapper every
    prerequisite check uses.
  - Presence checks, each using `closing(config.connect_ro(...))` plus `_has_table` / one
    indexed `LIMIT 1` read, each wrapped by `_hint`: `_has_genotype_attrs(rsid=None)`,
    `_has_pop_freq()`, `_has_precomputed_prs()` (order per spec 2.1: `connect_ro("prs")`
    first, then genome `prs_precomputed` row for `config.catalog_sig(config.prs_db_path())`),
    `_pmids_in_corpus(pmids)` (chunked by 900, `str()` on both sides, `_has_table(pm,'articles')`
    guard, returns the present set).
  Presence checks are computed once per call by the caller and shared between candidates.
- Wire `evidence_label`: in `_pmid_findings` add `evidence_label=_tier_label(tier)` to the
  `Finding(type='pmid', ...)` construction; in `_article_from_row` add
  `evidence_label=_tier_label(evidence_tier)`.
- Wire `rarity_phrase`: in `_attach_population_freq`, after `f.population_geno_freq = af`, set
  `f.rarity_phrase = _rarity_phrase(af, pop)` only when `af > 0`.
- Check: suite green; temporary smoke in a REPL that `_hint(...)` swallows a `RuntimeError`
  and logs. (Real tests in step 9.)

### Step 3. `_wikitext_to_text` (same section) and its call sites

- Implement `_wikitext_to_text(wikitext) -> str | None` per spec 2.2 as a single
  left-to-right scanner with depth counters for `{{ }}` and `[[ ]]` (unbalanced opener is
  emitted literally; no `try/except`). Structure it as small pure helpers so each is testable:
  `_split_template(body)` (nesting-aware split on `|`; first `=` splits name/value; names
  trimmed, case-insensitive), `_clean_arg(value)` (drop nested templates, apply link rule,
  strip quote marks), `_render_template(name, args)` dispatching through an explicit
  allow-list dict keyed by lower-cased name (`clinvar`, `pmid auto`, `pmid auto gwas`, `omim`,
  `pmid`, `gwas summary`, `report ge`, `doi`, `hgsnp`, `haplogroup`, ClinGen transclusion
  prefixes) that returns `(text, is_block)`; unknown names and the explicit drop list
  (`rsnum`, `genotype`, `on chip`, `population diversity`, `genoset`, `#show:`...) return
  nothing. `_CLNSIG_WORDS` dict (0..7, 255) for the ClinVar code mapping; ClinVar-only
  continuation rule (positional argument after a named one is re-joined with `|`); multi-valued
  `CLNDBN`/`CLNREVSTAT`/`CLNACC` listing per spec (drop empty and `not_provided`, dedupe, keep
  order, join `, `).
- Rule order: 0 `#REDIRECT`, 1 comments/`<ref>`/`<nowiki>`/`<gallery>`/magic words, 2 templates
  (block lines get newlines around them; their text is opaque to rule 5), 3 `{| |}` tables
  dropped, 4 links, 5 line-start constructs (headings, `*`/`#` lists to `- `, `:` indent, `;`
  definitions, then quote marks, `<br>`, tags), 6 whitespace. Empty result returns `None`.
- Call sites: `_attach_content_and_pmids` (`f.content = _wikitext_to_text(_wikitext(...))`) and
  `_attach_genoset_content` (same). `_wikitext` itself is unchanged.
- Update the `query_findings` docstring wording "wikitext" to "plain-text SNPedia page prose"
  (minimal).
- Check: suite green with no assertion edits (spec "Existing assertions affected": the
  `test_findings_content_is_wikitext` assertions on "oxytocin" still pass; if any other existing
  test fails, stop and correct the spec/plan list rather than editing the test, Rule 11).
  Quick manual check on the spec's literal examples (`GWAS (PMID 123): Trait; p=1e-8; OR 1.4;
  risk allele A`, ClinVar multi-valued line).

### Step 4. Variant statistics (pure code, same section)

- Constants: `STATS_VERSION = 1`, `X_RATIO_MALE_MAX = 0.4`, `X_RATIO_FEMALE_MIN = 0.7`,
  `Y_CALLS_MALE_MIN = 1000`, and the four GRCh37 PAR windows as a named dict.
- `_variant_stats(gn) -> dict`: the 1.3 scan statement verbatim (`GROUP BY chrom`, no CTE),
  built so `dp`/`gq` terms are omitted when `_has_columns(gn,'variants','dp'/'gq')` is false
  (`has_dp`/`has_gq` in the result); then for each group whose
  `_norm_chrom(chrom).upper()` is `X` or `Y`, two indexed PAR range queries with the group's raw
  `chrom` value; NULL sums read as 0; result dict exactly as the 1.3 "Result dict" (JSON-safe).
- `_fold_stats(stats) -> (VariantCounts, SexCheckInputs, CallQualityStats)` pure function shared
  by the stored and live paths: chromosome classification (`1..22`, `X`, `Y`, `M`/`MT`, other),
  non-PAR derivation by subtraction, `haploid`, `hom_ref_rows`, `other_gt`, Ti/Tv rounding to 3
  decimals, means to 1 decimal, missing-column notes.
- `_sex_check(fold, recorded) -> SexCheck`: 1.4 logic (strict `<` and `>=`, `None` handling,
  disagreement -> `undetermined`), `x_haploid_calls`, normalisation of `recorded`, and the
  exhaustive note table as a lookup keyed by (recorded kind, inferred kind) with exact strings
  from the spec. The D8 reasoning goes in a comment above the constants.
- Check: a REPL run on a tiny hand-built sqlite genome gives expected counts; suite green.

### Step 5. Precompute script and webapp hook

- New `build_genome_summary.py` (repo root), modelled on `build_prs_precomputed.py`: argparse
  `--genome` (default `config.genome_db_path()`); exit 1 genome missing (stderr), exit 2 no
  `variants` table (print a message), else open read-only, call `_variant_stats`, then
  `CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT)` and
  `INSERT OR REPLACE INTO meta(key,value) VALUES('genome_summary_stats', json)` in one write
  transaction; print timing; `main(argv=None) -> int`. The JSON is `_variant_stats` output
  (carries `stats_version` and `row_count`).
- `webapp.py`: after the `_safe_step(job_id, "prs_precompute", ...)` call (~line 664-665) add
  one comment line and one `_safe_step(job_id, "genome_summary", log_path, job_dir, log,
  "build_genome_summary.py", "--genome", "result.sqlite")` call. Nothing else in `webapp.py`
  (another session has uncommitted edits there). No `WORK_PHASES` entry. Re-read `_safe_step`
  (webapp.py:382) and `_phase_view` once more while editing to confirm the unknown phase key is
  harmless as stated in spec 1.7; if not, stop and report.
- Check: run the script on a fixture genome via `main([...])`; `git diff --stat webapp.py` shows
  only the added lines.

### Step 6. `genome_summary` tool

- `_genome_summary() -> GenomeSummaryOut` (blocking worker) in the new section:
  1. `with closing(config.connect_ro("genome")) as gn:` (NotFound propagates -> standard
     `ErrorOut`); read `meta` itself (not `config.genome_demographics`): subject + `recorded`
     sex, `genome_summary_stats`, `total_variants`, `variants_with_rsid`.
  2. Stored stats: used only if JSON parses, `stats_version == STATS_VERSION` and
     `row_count == SELECT count(*) FROM variants`; else `_variant_stats(gn)` live plus the exact
     "computed live" note. Never writes. `_has_table(gn,'meta')` guards every meta read.
  3. Fold into `VariantCounts` (with fixed `no_rsid_note`), `SexCheck`, `CallQualityStats`;
     meta cross-check note (exact string) only when both keys are numeric and differ.
  4. `coverage`: `callable_regions` presence and one `GROUP BY status` query per spec 1.5
     (three cases: absent, present-empty, present).
  5. Annotation parts, each in its own guard catching only `GenoscopeError`: SNPedia counts:
     first, a direct check (NOT the `_hint`-wrapped `_has_genotype_attrs()` helper, which
     swallows `sqlite3.OperationalError` that spec 1.5 says must propagate from the summary's
     own source reads) `with closing(config.connect_ro("snpedia")) as sn:` then
     `_has_table(sn, 'genotype_attrs')`. `_carried_genotypes` (tools.py:1086-1120) runs
     `SELECT ... FROM genotype_attrs` with no table check and would raise
     `sqlite3.OperationalError` on an existing `snpedia.db` lacking that table. When the table
     is absent set `snpedia=None` plus the fixed note "SNPedia data is not available" and skip
     both `_carried_genotypes` and the genoset count. When present: `_carried_genotypes(None x 6)`
     and `_direction`, `genosets_firing` via `_has_table(sn,'genoset_attrs')` then
     `len(_genoset_findings(None,None,None,None))`;
     polygenic count via `_polygenic_scores(None, None, None, 0.9, None, "coverage_desc", 1,
     0).total_matches` with the two distinct notes keyed on `entity`; `articles` count with the
     `_has_table` guard; ancestry via `_infer_ancestry()` with the two distinct notes (a) and
     (b). `sqlite3.OperationalError` is not caught (spec 1.5).
  6. `next` per 1.8 from the built summary (no extra DB checks).
- Tool: `@mcp.tool() @tool_guard async def genome_summary() -> GenomeSummaryOut | ErrorOut`
  with the short "Use when" docstring, `return await asyncio.to_thread(_genome_summary)`.
  Registered before `discover` because it sits above that header.
- Check: suite green; `genome_summary` appears in `mcp._tool_manager.list_tools()` (or via
  `asyncio.run(mcp.list_tools())`); run against the discover fixture world from a REPL.

### Step 7. `next` hooks on the five existing tools (spec 2.1)

Builders live in the new section; each takes the finished result and call arguments and returns
`list[str]` (max 3), using `_hint`-wrapped prerequisite helpers from step 2 and Python-repr
quoting (`f"query_findings(rsid={rsid!r})"`).
- `_query_variant`: both `VariantsOut` return sites; only the normal-hit site gets `next`
  (`query_findings(rsid=...)` with the queried normalised rsID for by-rsID, first row's stored
  rsID for by-position, omitted when empty; requires a `genotype_attrs` row). Coverage-status
  site: `next == []`.
- `_query_findings`: set `out.next` before the existing return (and leave `[]` on the early
  empty return). First-item-only rules on `out.findings[0]`: `infer_ancestry()` when no
  `population` and first is snpedia (needs `pop_freq`); `search_literature(pmid=<first cited pmid
  present in corpus>)` via `_pmids_in_corpus`; `discover()` for whole-genome browse (no rsid,
  gene, chrom, keyword; needs `genotype_attrs`). Empty `findings` -> `[]`.
- `infer_ancestry` tool body: `asyncio.to_thread(_infer_ancestry_hooked)` where the new worker
  calls `_infer_ancestry()` then sets `next`. Gating per spec 2.1, each string independently:
  `query_findings(population=..)` and `discover(population=..)` are each gated on
  `_has_genotype_attrs()` only; `polygenic_scores(population=..)` is gated on
  `_has_precomputed_prs()` only. A null `superpopulation` gives `next == []`.
- `search_literature`: `_search_literature` gets `next` at its two return sites that produce
  results (the FTS result wrapper and the LIKE-fallback return) via
  `_literature_next(out, query, include_abstract)`; `_fetch_article` unchanged (no `next`);
  empty `articles` -> `[]`. Rule 1 (the `search_literature(pmid=...)` hint) is emitted only
  when `include_abstract` is False. Rule 2 (`query_findings(keyword=...)`) is emitted only when
  `_has_genotype_attrs()` passes, i.e. `_hint`-wrapped `connect_ro("snpedia")` +
  `_has_table(sn, 'genotype_attrs')`; with `snpedia.db` removed no `query_findings` string is
  emitted (Verification 9). The early `match is None` return in `_search_literature_fts`
  (tools.py:1424-1426) is left untouched with `next == []`. `_pmids_in_corpus` is wrapped by
  `_hint` and can return `None`; callers treat `None` as an empty set.
- `polygenic_scores` tool body: `_polygenic_scores_hooked(...)` wrapper (same args) that calls
  `_polygenic_scores` and sets `next` (`infer_ancestry()` if no population and `pop_freq`
  present; `discover(lens='polygenic_extremes'[, population=<normalised>])`, population only
  when `population.strip().upper() in _SUPERPOPS`). Empty `factors` -> `[]`.
- One-line docstring mention of `next` (and of `genome_summary` where natural) per affected tool.
- Check: suite green; each existing tool run on the discover fixture world returns the expected
  strings (`search_literature` keyword checks need the in-file manifest/FTS fixture from Testing,
  not the bare discover world).

### Step 8. Docs

- `specs/mcp.spec.md` §8: add `genome_summary` row to the tool table and implementation notes
  for `next`, `rarity_phrase`, `evidence_label`, plain-text `content`, and the precompute
  (done last, after tests pass).
- Copy `specs/summary-hooks/spec.md` to `specs/implemented/summary-hooks.spec.md` only if the
  orchestrator asks (the brief says this happens after implementation; do it at the end and
  list it in the report).

### Step 9. Tests (`tests/test_summary_hooks.py`, new; see Testing)

Written alongside steps 3 to 7 (test-first where cheap: converter table, sex-check boundaries),
completed here.

## Testing

Fixtures. Do not edit `tests/test_tools.py` or `tests/test_discover.py` (except D5). The new
file needs both import styles to work (`python -m unittest tests.test_summary_hooks` and
`unittest discover -s tests`), so it imports the discover world builders with
`try: from test_discover import build_world, use, run, budget
except ImportError: from tests.test_discover import build_world, use, run, budget`
(bare name first so each run mode uses a single module object: under
`unittest discover -s tests` the loader already imports `test_discover`, and trying
`tests.test_discover` first would load a second copy, the hazard its module docstring warns
about; the fallback serves `python -m unittest tests.test_summary_hooks`). Import only; the source
file is not modified.

Literature fixtures (the discover world cannot exercise keyword search). `build_world` builds no
full-text manifest and no `articles_fts` table (`_build_pubmed` creates only `articles` and
`authors`), so with no manifest `_search_literature` (mcp_server/tools.py:1356) sets
`ft = " AND 0"` and every keyword search returns zero articles and `next == []`. The new file
therefore must: (a) build a manifest in-file, `fulltext(pmid, status)` with `status='downloaded'`
rows as `_build_manifest` does at tests/test_tools.py:262, and set `FULLTEXT_MANIFEST` to it,
saving and restoring that variable itself (`use()` restores only the four `*_DB` keys); (b) for
the FTS path, create an `articles_fts` FTS5 table in a copy of the fixture pubmed DB made inside
the new file (test_discover.py stays unedited), with at least one test hitting the FTS return
site and one hitting the LIKE-fallback return site; (c) keep one case with no manifest asserting
`articles == []` gives `next == []`. All search_literature NextHookTests cases (rules 1 and 2,
the `include_abstract` case, the no-snpedia.db case, `_exec_hook` on emitted strings) and the
HookContentTests `evidence_label` checks on keyword/LIKE paths run on this fixture. `_exec_next` is NOT imported: it dispatches through a hard-coded dict of
three tools. The new file defines its own local `_exec_hook(s)` using the same `ast.parse(s,
mode="eval")` + `ast.literal_eval` approach (no eval), with a dispatch dict covering all seven
registered tools (`query_variant`, `query_findings`, `infer_ancestry`, `search_literature`,
`polygenic_scores`, `discover`, `genome_summary`), tolerating zero-keyword calls such as
`discover()` and `infer_ancestry()`, and failing the test (`self.fail`) on an unknown tool name
(spec 2.1 "parses to a registered tool name"). Variant-statistics tests build their own small genome DBs in-file (they need
specific chrom/PAR/gt mixes that `_GENOME_ROWS` lacks), including a `chr`-prefixed and a
bare/lower-case-`chrx` variant, no-`dp`/`gq` columns, and no-`meta` table.

Test classes map to spec Verification items:
1. `VariantStatsTests` (V1, V2, V3, V7a): exact counts, `alt='*'/'.'/'N'` in `indel_other`,
   PAR edge rows (just inside/outside each of the four windows), haploid `gt='1'`, `0/0` and
   `0|0` -> `hom_ref_rows == 2`, rounding of Ti/Tv and means, meta-total cases (i)-(iii),
   missing dp/gq notes, empty `callable_regions`, no-rsID wording and a scan of every string of
   the payload for "novel", "private mutation" and "variants the person carries"; sex-check
   boundaries via the named constants; the full 1.4 note table (every recorded x inferred
   cell); `consistent` cases; the female branch with `x_het_ratio=None` does not raise.
   Named end-to-end sex-check scenarios (V3), each a fixture genome run through
   `_variant_stats` -> fold -> `_sex_check`: (a) diploid-only male-like (low non-PAR X het
   share, >= 1000 non-PAR Y rows) -> `male`; (b) male-like with only haploid `gt='1'` non-PAR X
   calls -> `male` (not `undetermined`), `x_haploid_calls` asserted; (c) female-like ->
   `female`; (d) chrX rows present but all inside PAR (plus a variant with all no-call) ->
   `inferred == 'undetermined'`, `x_het_ratio is None`, note equal to the table's 'ambiguous'
   text; (e) no chrX rows -> `inferred is None`; (f) recorded `female` vs inferred `male` ->
   `consistent is False`. Reaching `y_calls >= Y_CALLS_MALE_MIN` (1000) in (a)/(b) is done by
   generating 1000 Y fixture rows in a loop; the constant-boundary tests instead patch the
   named module constants (`mock.patch.object`) to small values so they stay cheap.
2. `DegradationTests` (V4): remove each optional source in turn using `build_world` flags and
   by deleting files/tables, including the explicit case snpedia.db present with
   `genotype_attrs` dropped -> `GenomeSummaryOut`, `annotation.snpedia is None`, the exact note
   "SNPedia data is not available", no exception; assert `GenomeSummaryOut`, null section and exact fixed note;
   genome absent -> `ErrorOut`; simulated `sqlite3.OperationalError` raised out of the
   coroutine (`assertRaises`); subject `line` for all/no-name/only-age/only-name.
3. `StoredStatsTests` (V5, V6): script exit codes 0/1/2, one `meta` row after re-run, stored vs
   live equality, stale version / changed row count / unparsable JSON / absent key -> live path
   + exact note, no-`meta` genome, file bytes unchanged after a call, no module-level memo
   (switch `GENOME_DB`), scan count via `set_trace_callback` through a patched
   `config.connect_ro` (exactly one `GROUP BY chrom` statement on fallback, none on stored; PAR
   queries only for X/Y groups with the raw `chrom`).
4. `NextHookTests` (V9, D9): infer_ancestry gating case: `pop_freq` present but `genotype_attrs`
   dropped -> only the `polygenic_scores(population=..)` string is emitted when the precompute
   is present (and none of the `query_findings`/`discover` strings); null `superpopulation` ->
   `[]`. Every emitted `next` string executed through the local `_exec_hook` returns
   a non-`ErrorOut`; at most three; per-tool rule cases from spec 2.1 (queried rsID on
   position recovery, absent `genotype_attrs` row, absent first PMID then present later PMID,
   no `snpedia.db`, `prs_precomputed` missing/stale/absent `prs.db`, `population='European'`
   vs `' eur '`, offset past the end -> `[]`, >900 PMIDs chunking, pubmed without `articles`);
   first-item-only stability under `budget()`; D9: patch a presence helper's connection to
   raise `sqlite3.OperationalError` and assert result intact, string absent, one warning via
   `assertLogs("genoscope.tools")`, and that a plain `NotFound` logs nothing.
5. `HookContentTests` (V10): `rarity_phrase` equals `_rarity_phrase(freq,'EUR')` and is `None`
   when freq is 0; `evidence_label` equals `_TIER_LABEL[tier]` for 1..4, `None` without the
   tier column, present on `Article` for keyword, LIKE-fallback and by-PMID paths.
6. `WikitextToTextTests` (V11): table-driven per the spec list; one fixture page per kept
   family asserting the exact literal line; ClinVar mapping/raw fallback/multi-valued/no-CLNSIG
   cases; unknown template; `#REDIRECT`; template-only page -> `None`; idempotence; unbalanced
   openers never raise; a property-style loop that no output across all fixture SNPedia and
   genoset pages contains `{{`, `}}`, `[[`, `]]`; regression guard `len(plain) <= len(raw)`.

Existing tests: whole suite must stay green with only the D5 edit.

Commands:
- Full suite: `GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests -v` (baseline 255 OK
  plus new tests).
- Both run modes must be run to prove both import paths work: this command and the next one.
- New file alone: `GENOSCOPE_USAGE_LOG=off $PY -m unittest tests.test_summary_hooks -v`.
- Upload test: `GENOSCOPE_REQUIRE_AUTH=0 $PY tests/test_upload.py` (6/6).

## Verification (end to end)

Developer (in worktree, fixtures): full suite and upload test as above; then a REPL smoke:
`asyncio.run(genome_summary())` and each old tool on the discover `build_world` world,
printing `next`, `rarity_phrase`, `evidence_label` and a converted `content`.

Orchestrator-only, read-only on the production genome (record results in this section after
running; the implementer leaves them blank and reports they are pending):
- V7b sex check: `_genome_summary().sex_check` -> `inferred == 'male'`, `x_het_ratio` about
  0.276, `y_calls == 7673`. Result: ______
- V8 timing: (a) `build_genome_summary.py` wall time (expect about 12.5 s + 0.03 s); (b)
  `_genome_summary()` with stored stats (target about 5 s); (c) same with the `meta` key deleted
  on a copy (target under 20 s; report if over); (d) `callable_regions` rows (absent); (e) stored
  totals 4,870,614 rows, snv 3,776,601, ti 2,531,005, no-rsID 11,058. Results: ______
- V13 real-page spot check on production `snpedia.db`: confirm `ClinVar`, `PMID Auto GWAS`,
  `omim` argument names and the multi-valued `CLNSIG`/`CLNDBN`/`CLNREVSTAT`/`CLNACC` form parse
  as the converter expects on a handful of real `Rs` and `Gs` pages. If forms differ, correct
  the converter and spec before merge. Results: ______
- Rollout: run `build_genome_summary.py --genome <result.sqlite>` once per existing genome at
  deploy (new uploads get it from `webapp.py`).

## Risks

- **Converter mismatch with real wikitext** (largest risk; fixtures are tiny). Mitigation:
  total-by-construction scanner, allow-list (unknown dropped, never raw), the no-markup-leak
  test, and V13 real-page spot check before merge.
- **Whole-table scan cost**: 12.5 s live fallback. Mitigation: precompute (D4) and a test that
  stored stats issue no scan; fallback target under 20 s verified in V8.
- **Stale stored statistics**: guarded by `STATS_VERSION` and row count only (spec caveat);
  bump `STATS_VERSION` whenever the statistic set changes.
- **Merge conflicts**: with `fun-traits` (discover section and `Insight`) and the other
  session's `webapp.py` edits. Mitigation: new section placed before the discover header, no
  edits inside discover, `webapp.py` diff is one comment plus one call, new tests in a new file.
- **Behaviour change in `content`** (D1): clients that parsed wikitext change. Accepted by D1;
  existing assertions checked (spec list).
- **Hook checks adding latency or failures** to the five tools: each is a `sqlite_master`
  lookup plus at most one `LIMIT 1` read inside `_hint`, which never raises (D9). The one
  extra connection (`snpedia.db` for `infer_ancestry()` hints) is opened only for the check.
- **`next` strings that fail**: resolution test executes every emitted string against the
  fixtures.
- **Sex-check bands** rest on one male genome plus reasoning (D8); reported as inferred only.

## Open questions

None. D1 to D9 close all spec questions; the plan makes no further judgement calls that need
the user.

## Deviations

- Spec conflict (surfaced, not resolved by the user): spec 1.3 fixes `no_rsid_note` as "...so it
  is not a count of novel or private mutations", yet Verification 2 says no emitted string of the
  payload contains "novel" or "private mutation". The note is emitted verbatim as the spec
  fixes it; the test (`test_no_rsid_wording_rule_over_whole_payload`) exempts that one string and
  asserts every other string avoids both phrases.
- `_sex_check` compares the rounded (reported, 3 decimals) `x_het_ratio` against the band
  constants so a reader can reproduce the label from the output.
- A block-only list item (`# {{PMID Auto|...}}`) would leave a dangling `-` line after the block
  breaks out of the item; the whitespace step drops a line that is just `-` (not stated in the
  spec; harmless).
- `tests/test_discover.py` changed only by the D5 line. `specs/implemented/summary-hooks.spec.md`
  was not created (only on the orchestrator's request).
- Orchestrator-only checks V7b, V8, V13 and the deploy rollout are NOT run (results left blank above).
