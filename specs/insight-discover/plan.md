# Plan: `discover` tool + insight envelope

Implements `spec.md` in this directory exactly (decisions.md binding: no `requirements.txt`
change, proxy grade, default `min_evidence='B'`, infer ancestry by default, mismatch grades C,
`palindromic` alone grades B, `outside_reference_range` flag). Section references (`§n`)
are to the spec. Repo rules from `CLAUDE.md` apply: surgical changes (only the
`_query_findings` extraction touches existing code), reuse `_polygenic_scores`,
`_assign_clumps`, `_attach_genoset_content`, `_findings_pmids` as-is, match style, fail loud.

Worktree: `/home/robert/genex-wt/insight-discover`. Do not commit, push or deploy. Do not edit
`tests/test_tools.py` (unrelated pending merge in the main checkout); all new tests go in the new
`tests/test_discover.py`.

## Approach

Add the new Pydantic envelope to `mcp_server/schemas.py`, then in `mcp_server/tools.py`:

1. Extract the "carried genotypes" block of `_query_findings` into `_carried_genotypes`
   (the only touch on existing code), returning `(Finding, genome_row)` pairs so dp/gq/filter
   come from the matched row.
2. Add `_discover` as one blocking function run via `asyncio.to_thread`, built from small,
   separately unit-testable pure helpers (rarity phrase, titles/why, direction, grades, basis,
   trait key, ranking keys) plus thin DB-reading helpers (population resolution, rarity lookup,
   evidence lookup). Two pipelines: genotype/genoset lenses (§7) and `polygenic_extremes` (§8).
3. Register the `discover` tool over `tool_guard` with the §9 docstring.

Alternatives rejected: (a) calling `_query_findings` and re-deriving dp/gq with a second genome
query (loses the single-row guarantee of §3.3, pays wikitext attachment); (b) `_collapse_clumps`
(leads by magnitude, wrong for non-magnitude lenses, spec says no); (c) a new module for discover
code (existing tools all live in `tools.py`, Rule 10; the spec's Files in play says `tools.py`).
Internally a small private `@dataclass` (`_Cand`) carries one candidate through grade, clump and
rank before being rendered to `Insight`; it never leaves `tools.py`.

Deterministic-text rule: every string (`title`, `why`, `basis`, notes, caveats, `next`) is built
by code from the spec templates; tests assert the exact strings.

## Steps

Each step ends with the suite green: `GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests -v`,
where `$PY` is the interpreter from Step 0 (every command in this plan that says `python` means `$PY`).

### Step 0. Test environment precondition

In this worktree `python` is not on PATH and `/usr/bin/python3` lacks the `mcp` package
(`import mcp_server.app` fails with `ModuleNotFoundError`). Before Step 1, create a venv outside
the repo tree (e.g. `python3 -m venv /tmp/claude-1000/s/470482332199/scratchpad/venv`, or a path
the user prefers) and `pip install -r requirements.txt` into it (the file stays unmodified);
set `PY=<venv>/bin/python`. Confirm `$PY -c "import mcp_server.app"` and a green baseline run of the
existing suite before editing anything. `tests/test_upload.py` and `tests/test_e2e_ingest.py`
additionally need `bcftools`, `samtools` and `tabix` on PATH (per `.github/workflows/tests.yml`); if
absent, report those two as not runnable rather than skipping silently.

### Test helper and isolation rules for `tests/test_discover.py` (apply to Steps 2-8)

- The file is self-contained: it defines its own `run(coro)` (`asyncio.run`) and `budget(n)`
  helpers (copy of the `tests/test_tools.py` ones, lines 28-33). Never import from `test_tools`
  (breaks one of the two run modes: `unittest discover -s tests` imports `test_tools`,
  `python -m unittest tests.test_discover` imports `tests.test_tools`).
- Every test class saves and restores `GENOME_DB`, `SNPEDIA_DB`, `PUBMED_DB`, `PRS_DB` in
  `setUpClass`/`tearDownClass` (pattern at `tests/test_prs.py:100-110`) and sets ALL four
  explicitly; an intentionally absent source points at a nonexistent path in the temp dir (config
  falls back to `data/*.db` when a variable is unset, so never rely on unset meaning absent).
  Per-test degraded fixtures patch and restore the same four in `finally`.

### Step 1. Envelope models (`mcp_server/schemas.py`)

Append, after `PrsOut`, a section `# ─── discover ───` with `Rarity`, `Evidence`, `CallQuality`,
`Insight` (including `by_id_hint`), `BaseRate`, `DiscoverOut(Capped)` with
`LIST_FIELD: ClassVar[str | None] = "insights"`, exactly the §1 field names, types and defaults
(`list` defaults as `[]` are fine in Pydantic). No `content` field. No existing model changes.
`Capped.cap` reads `total_matches` generically, so no `COUNT_FIELD`.
Check: `$PY -c "from mcp_server.schemas import DiscoverOut; DiscoverOut.model_json_schema()"`
and the existing suite is unchanged.

### Step 2. Extract `_carried_genotypes` (`mcp_server/tools.py`) with regression tests

Pure refactor of `_query_findings` (tools.py ~1083-1170):

- New `_carried_genotypes(rsid, gene, chrom, min_mag, max_mag, repute) -> (pairs, blocks, n_candidates)`.
  Moves, verbatim, from the top of `_query_findings` through the `carried` loop: the `snpedia`
  connection (where-clause building, the `gene_lookup` NotFound, candidate query, `snpedia_loci`
  resolution, `_load_ld_blocks`), the genome position/rsID join, and the allele-match loop. It
  loads `blocks` inside the same `with` (harmless when empty) and returns `([], blocks, 0)` when
  `cand` is empty.
- Genome column list becomes `rsid,chrom,pos,ref,alt,gt,filter` plus `,dp,gq` only when
  `_has_columns(gn, "variants", "dp", "gq")` (open `gn` first, then build `cols`). The Row keeps
  its keys, so `discover` reads `v["dp"]` only when `"dp" in v.keys()`.
- `carried` entries become `(Finding(...), v)` pairs; the `break` (first allele-matching row wins)
  is unchanged. `Finding` construction is unchanged (no new fields).
- `_query_findings` calls the helper, returns `FindingsOut(total_matches=0, findings=[],
  clumped=clump)` when `n_candidates == 0` (keyed on candidates, not pairs), sets
  `carried = [f for f, _ in pairs]`, and computes `kw_snpedia` itself afterwards on its own short
  `with closing(config.connect_ro("snpedia")) as sn:` (`_snpedia_keyword_rsids(sn, keyword) if
  _terms(keyword) else None`). Everything after (`_pmid_findings`, genosets, clumps, paging) is
  untouched, using `blocks` from the helper.

Tests (new file `tests/test_discover.py`, class `CarriedGenotypesRegressionTests`, own fixtures,
per spec §6/§Verification 1): (a) early-return guard: fixture has a firing genoset that itself
passes the filter (genoset magnitude 100 with `min_magnitude=99`, or `repute='Good'` plus a magnitude
floor only the genoset clears) while no `genotype_attrs` row does; assert the response is exactly
`FindingsOut(total_matches=0, findings=[])` with the genoset NOT returned. This is what keys the
early return on `n_candidates == 0` (otherwise the genoset path would add a finding): the test must
fail if the early return is removed, and the implementer confirms that by temporarily deleting it;
(b) a `keyword` query returns the same snpedia/pmid split as an independent expectation computed
from the fixture (assert both a keyword-matching snpedia finding and a pmid finding are present,
guarding `kw_snpedia` ownership); (c) `FindingsOut`/`Finding` field sets equal the pre-change set
(`Finding.model_fields` has no `dp`/`gq`). Primary check: `tests/test_tools.py` and
`tests/test_prs.py` pass unmodified.

### Step 3. Constants and pure helpers (`mcp_server/tools.py`, new `# ─── discover ───` section after `polygenic_scores`)

Add constants `_DP_MIN=10`, `_GQ_MIN=20`, `_DISCOVER_RARE_FREQ=0.05`, `_DISCOVER_MIN_MAGNITUDE=1.0`,
`_DISCOVER_TAIL_PERCENT=5.0`, `_DISCOVER_LIMIT_MAX=25`, `_DISCOVER_LENSES`, a grade-order map
(`A=0..D=3`, null=4), and tier-label table. Add `from decimal import Decimal, ROUND_HALF_UP` and
`from dataclasses import dataclass` imports, plus the new schema names to the existing
`from .schemas import (...)`. Pure functions, no I/O:

- `_round_half_up(d: Decimal, places=0)`; `_sig2(d)` for 2 significant figures half-up.
- `_rarity_phrase(freq, pop)` per §3.4 (all via `Decimal(str(x))`; freq<0.1 -> `about 1 in N people
  of {POP} ancestry`, N = 1/freq to 2 s.f. half-up, plain digits; else `about P% of people of {POP}
  ancestry`); asserts/raises `ValueError` if freq<=0 (never called with it).
- `_prs_rarity_phrase(percentile, pop)` per §3.4 (q half-up integer; q>=50 `higher than about q% of
  {POP} reference individuals`, else `lower than about (100-q)% ...`).
- `_direction(repute)`: strip/lower, good/bad/else unknown.
- `_low_confidence(dp, gq, filt)` per §5 (single predicate, reusable by the backlog spec).
- `_genotype_title(gene, rsid, genotype, summary)`, `_genoset_title(summary, gsid)`,
  `_prs_title(trait_reported, trait_efo, score_id)`.
- `_why(lens, ...)`: the four lens strings incl. genoset variant for good_news/risks, and the PRS
  `why` with `Decimal(str(p))` arithmetic, boundary rule (`p<=0 or p>=100` -> `<0.1` plus the exact
  artifact sentence with leading space), `:g` formatting; never `top 0%`.
- `_grade_from_tiers(...)` and `_snpedia_basis(n, m, r, best_tier)` per the §4 template (singular
  `paper`, retracted clause, `none usable`, tier labels); NULL tier -> 1, NULL retracted -> False,
  coercion before any comparison.
- `_grade_prs(caveats, ancestry_flag)` per the §4 table + `_prs_basis(coverage, caveats, flag)`
  (clause order, unrecognised-caveat clause, `palindromic` adds none). Known caveat set:
  `{low_coverage, palindromic}` plus the ancestry flag; anything else (excluding
  `homref_sensitive`/`no_reference_distribution`, already removed upstream) -> D.
- `_trait_key(trait_efo, trait_reported, score_id)` per §8.3 (split on `,`, strip, upper, drop
  empties, sort, join; else lower-stripped `trait_reported`; else a unique key from `score_id`).
- Ranking key builders per §7 table (low_confidence first, then lens keys, ending in `id`), and the
  PRS key `(-abs(p-50), grade, id)`.

Unit tests (`tests/test_discover.py`, pure-function classes, no DB): every example in Verification
4 (0.025, 0.6, 0.08 -> 13, 0.0037 -> 270, 0.00037 -> 2700, 0.1, 0.099, 0.4, 0.125; PRS p=0/50/100),
14 (all title forms, exact `why` per lens incl. p=100/0/99.9/50, direction mapping), basis strings
verbatim from §4 (including the retracted-only and `best is an untyped paper (tier 1)` ones), PRS
grade table rows and exact PRS basis strings (B, both C causes, D), `_low_confidence` (dp=4,
dp None), `_trait_key` (`"B,A"` == `"A, B"`, `"A,B"` != `"A,C"`). Each asserts the reason (e.g. the
0.08 case names the `Decimal(float)` pitfall).

### Step 4. Population, rarity and evidence readers (`mcp_server/tools.py`)

DB-reading helpers (each opens its own `closing(config.connect_ro(...))`, chunks `IN` lists at 900
like neighbours):

- `_discover_population(population)` -> `(pop, source, notes, pop_freq_present)`. Given: `("EUR",
  "caller")`. Else try `_infer_ancestry()`; superpopulation set -> `"inferred"` plus a note naming
  the population and `confidence`; `GenoscopeError` or None -> `(None, None)` plus the §3.2 note.
  `pop_freq_present` is `_has_table(sn, 'pop_freq')` on a separate short snpedia connection, which
  MUST catch `NotFound` (`config.connect_ro('snpedia')` raises it when snpedia.db is absent,
  `config.py:294-301`) and treat it as `pop_freq` absent with the same notes: `discover(lens=
  'polygenic_extremes')` needs no SNPedia data and must not return `ErrorOut` for a missing
  snpedia.db (spec §3.2: inference `GenoscopeError` degrades to `population=None`). When False
  and `population` was given, add the exact §3.2 missing-table note and keep the caller's value.
  Note: when `_infer_ancestry` raises (absent table) the missing-table note is the one used.
- `_discover_rarity(rows_by_rsid, pop)`: for each pair read plus-strand genotype from the matched
  genome row via `";".join(sorted(a.upper() for a in _gt_alleles(gt, ref, alt)))` (skip when
  `_gt_alleles` is None; matched rows already have two alleles), query
  `pop_freq WHERE population=? AND rsid IN (...)`. Outcomes per §3.3: no rows for rsid -> no
  rarity, no caveat; rows exist and `gmap.get(g, 0.0) <= 0` -> no rarity + caveat
  `genotype_not_in_population_table`; else `Rarity(population, genotype_freq, _rarity_phrase)`.
  Does NOT call `_user_plus_genotypes` / `_attach_population_freq`.
- `_pubmed_tier_map(pmids)` -> `None` when degraded (catch `NotFound` from `connect_ro("pubmed")`;
  `_has_columns(pm, "articles", "evidence_tier", "retracted")` false) else
  `{pmid: (tier_or_1, retracted_bool)}` for the PMIDs found.
- `_discover_evidence(sn_pairs...)`: for genotypes `_findings_pmids(sn, rsids)` after
  `_has_table` checks for `snpedia_pages`/`snpedia_references`; for genosets check both tables
  first, then call `_attach_genoset_content` as-is and read `.pmids` (discard `content`). Returns
  `Evidence` per candidate (exact §4 grade/basis/pmids ordering: tier desc, then numeric PMID asc;
  `pmids[0]` is thus the drill-down choice). Degraded states: tier data missing -> grade None,
  the `evidence tiers unavailable ...` basis, `pmids=[]`; citation tables missing -> grade None,
  the `citation tables unavailable ...` basis, `pmids=[]`; each also adds one note and means
  `min_evidence` is not applied.

Tests: covered with the end-to-end fixtures in Step 6 (DB-backed), plus targeted degraded-fixture
tests listed there.

### Step 5. `_discover` skeleton and `polygenic_extremes` pipeline (`_discover_prs`)

Decision (ordering): Step 5 creates `_discover(lens, min_evidence, population, limit, offset) ->
DiscoverOut` itself, so every Step 5 test can assert a full `DiscoverOut` and the suite is green at
the end of the step. Step 5's `_discover` does: resolve the population (Step 4 helper), echo
`lens`/`min_evidence`/`population`/`population_source`, add the inferred-population and degradation
notes, dispatch on `lens`, and assemble `DiscoverOut`. For `lens == 'polygenic_extremes'` it calls
`_discover_prs`; for the three genotype/genoset lenses it raises `NotImplementedError` (replaced in
Step 6; no test reaches it before then). `_discover_prs(...)` returns a private dataclass
`_PrsResult(insights: list[Insight], total_matches: int, withheld_below_evidence: int,
base_rate: BaseRate, notes: list[str])`; it never builds `DiscoverOut` and never sees the
population-resolution notes. `_discover` copies the fields into `DiscoverOut` and prepends its own
notes.

Per §8: (1) `_polygenic_scores(None, None, None, 0.9, population, "coverage_desc", 10**9, 0)`
(let `GenoscopeError` propagate -> `ErrorOut`); (2) keep percentile-bearing scores, drop and count
`homref_sensitive` (note includes the slight-conservatism wording); (2b) grade every kept score
(`_grade_prs`); (3) collapse by `_trait_key`, choosing the kept score by `(grade, -coverage,
score_id)`, K = other scores, caveat `n_other_scores_for_this_trait=K`; (4) `base_rate` over
collapsed traits (always present, statement exactly per §8.5); (5) tail test
(`>= 100-5` or `<= 5`); (6) `min_evidence` on in-tail traits only, counting `withheld_below_evidence`;
(7) rank `(-abs(p-50), grade, id)`; (8) page. Insight fields per §8.6: `kind="polygenic_score"`,
`source="pgs_catalog"`, `id=score_id`, `direction=None`, `magnitude=None`, `percentile`, `raw_score`,
PRS rarity (reference_population), caveats = score caveats + `reference_population_mismatch` (when
`ancestry_flag`) + `outside_reference_range` (p<=0 or >=100) + `base_rate_applies`, `call=None`,
`evidence = Evidence(grade, basis, pmids=[])`. Note ownership for this lens (single source, no duplicates): `_discover_prs` is the ONLY emitter of
withheld notes and of the zero-result cause note for `polygenic_extremes`. It splits W into Wm
(kept score has the mismatch flag) and W-Wm and emits the exact mismatch note (when Wm > 0) and the
exact generic note with `n = W - Wm` (only when `W - Wm > 0`), each under the short-page rule
(`len(insights) < limit`, also true for an out-of-range page). It emits
`no candidates for lens 'polygenic_extremes': no trait in a tail` only when `total_matches == 0`
and W == 0 (so never when everything in a tail was withheld, and never on an out-of-range page with
`total_matches > 0`). The homref-dropped note is also its. `_discover`'s own generic withheld note
(Step 6) does NOT apply to this lens. When the resolved population is None, `_discover` (not
`_discover_prs`) adds the note `population could not be inferred; percentiles and rarity use each
score's most-populated reference panel`, and `DiscoverOut.population=None`.

`next` for PRS (built for paged items only): `polygenic_scores(score_id='PGS…'[, population='XXX'])`,
and, when K>0, `polygenic_scores(trait=<repr>[, population='XXX'])` where `trait` value is the kept
score's non-empty `trait_reported` via Python `repr`, else the first sorted id that is an exact
UNSTRIPPED token of the raw `trait_efo` (`raw.split(',')`, no strip, compared case-insensitively
against the sorted-set ids), else omit the entry. Reason: `_prs_candidates`
(`tools.py:1505-1507`) matches `(',' || trait_efo || ',') LIKE '%,{trait},%'`, so for raw
`'B, A'` the token `' A'` is not matchable and emitting `trait='A'` would return 0 rows; the
unstripped rule yields `B`. Emitted with no `limit`/`offset`.

Tests for this step (so the PRS pipeline is not left untested): Step 5 tests call
`_discover(...)` directly with already-normalised arguments and assert full `DiscoverOut` values
(the tool is registered only in Step 7). They may additionally call `_discover_prs(...)` for
`_PrsResult` unit checks; the Wm/W-Wm and no-candidates note assertions are made on both layers to
prove there is exactly one copy of each note (assert `notes.count(...) == 1`, and that the generic
note is absent in the all-mismatch case). Move the PRS fixture and cases from Step 8 here: Verification 10 and 16
cases (fixture prs.db via `build_prs_models.create_schema` + inserts and
`build_prs_precomputed.main`, same as `tests/test_prs.py`; several scores per trait, palindromic-only
multi-variant score, percentile 0 and 100 scores, `homref_sensitive` score, AFR request on an
EUR-only panel, low-coverage in-tail trait next to a mismatch one for the Wm vs W-Wm notes, no-hit
case with `base_rate` present, missing precompute -> `GenoscopeError`/`ErrorOut`, inference
failure -> `population=None` with the exact note), plus: a fixture trait with raw `trait_efo`
`'B, A'` and EMPTY `trait_reported` (the spec's `'B,A'`/`'A, B'` pair does not expose the strip
bug); assert the emitted `next` trait is `'B'` and execute the emitted string against
`polygenic_scores`, asserting the kept score is among the rows. Also: PRS fixture with `SNPEDIA_DB`
pointing at a nonexistent path, once with `population='EUR'` and once with no population (see
Step 4), asserting a `DiscoverOut` with insights and the documented note, not `ErrorOut`.

### Step 6. Genotype/genoset pipeline (`_discover_genotype_lenses`) and `_discover`

Per §7. Step 6 replaces the Step 5 `NotImplementedError` branch of `_discover` with
`_discover_genotype_lenses(...)`, which returns a private `_LensResult(insights, total_matches,
withheld_below_evidence, notes)` (same shape as `_PrsResult` minus `base_rate`).

- Candidates: `surprising` -> `_carried_genotypes(None, None, None, 1.0, None, None)` (no repute
  filter), compute rarity for all pairs, keep `0 < freq < 0.05`; `good_news`/`risks` ->
  `_carried_genotypes(None, None, None, 1.0, None, 'Good'|'Bad')` plus
  `_genoset_findings(1.0, None, 'Good'|'Bad', None)` (literal capitalised strings, no Python
  post-filter). Rarity is also computed for good_news/risks genotypes when population is available
  (`Insight.rarity` is part of the envelope), using the same helper; those lenses do not require it.
- Build `_Cand`s: `call = CallQuality(dp, gq, filter, low_confidence)` from the pair's row
  (`dp`/`gq` None when absent from the row keys); caveat `low_confidence_call`; genotype `genotype`
  is the Finding's SNPedia `(A;G)` string; genosets have `call=None`, no rarity, gene None.
- Grade (Step 4), drop below `min_evidence` unless grade is None (degraded), counting
  `withheld_below_evidence` before clumping; `_assign_clumps(genotype_findings, blocks)` (genotypes
  only); one lead per `clump_id` = first by the lens ordering; lead gets `clump_size` and caveat
  `correlated_with_{n-1}_other_findings` when > 1; sort (low_confidence last, then lens keys, id);
  `total_matches` = clump leads + eligible genosets (genosets are not clumped, spec §7), NOT just
the number of leads. The ordered list that is paged is the merged list of genotype leads and
genosets, sorted together by the lens ordering (low_confidence last, lens keys, id); page
`[offset:offset+limit]` of that merged list.
- `next` for genotype: `query_findings(rsid='rs…'[, population='XXX'])`; for a genotype or
  genoset, `search_literature(pmid='…')` from `evidence.pmids[0]` only when non-empty. Genosets have
  no by-id entry (only the literature one).
- `_discover` (created in Step 5) gains the genotype-lens branch. Notes for the THREE
  genotype/genoset lenses only (`surprising`, `good_news`, `risks`): the generic withheld note
  (`"{n} more candidates graded below {min_evidence} were withheld; pass min_evidence='C' to include
  them"`, n = `withheld_below_evidence`) when `withheld_below_evidence > 0` and `len(insights) <
  limit`; zero-result cause notes when `total_matches == 0` (precedence: missing `pop_freq` note
  replaces the `surprising` no-candidates text; the `surprising` no-population note; the withheld
  note; else `no candidates for lens '{lens}': {reason}` with the §10 reasons) and never the
  `no candidates` note when `total_matches > 0` and `offset` is out of range. These are guarded
  by `lens != 'polygenic_extremes'`: for `polygenic_extremes` the PRS pipeline (Step 5) is the sole
  source of withheld and no-candidates notes, so `_discover` adds none (this keeps spec §4's
  Wm/W-Wm split and the all-mismatch no-generic-note rule intact). Add a test that
  `polygenic_extremes` never gets a generic note with n = W.

Tests call `_discover(...)` directly with already-normalised arguments (the tool is registered
only in Step 7; tool-level tests, including all argument validation and clamping, move there; never pass a raw negative `offset` to `_discover`, it would slice `ordered[-3:...]`). Class `DiscoverToolTests` in `tests/test_discover.py` with a self-contained fixture set;
mirror the shapes of `tests/test_tools.py` `_build_genome/_build_snpedia/_build_pubmed` using the
same DDL, `build_pubtypes` for tier columns, and `pop_freq`/`genoset_attrs`/`ld_blocks` tables
copied from `tests/test_e2e_ingest.py`'s DDL): cover Verification items 2, 3, 5, 6, 7, 8, 9, 14
(DB-backed parts), 15, 17, 19. Verification 18 (`offset=-3`) and the spec §2 validation rules are NOT tested here: the clamp lives in the Step 7 tool body, so they are tested there through the registered `discover`. Fixtures include: a rare high-grade genotype vs a common
high-magnitude one; a freq-0.0 stored label and an rsid with no `pop_freq` rows; the ACTN3
position-matched row with a different genome rsID; PMID rows with tiers 4/3/2 and a retracted one, plus a row with NULL `evidence_tier` and NULL
`retracted` INSERTED/UPDATED AFTER `build_pubtypes.build(path)` runs (spec §4; `build` writes a
non-NULL tier and `retracted` for every row, `build_pubtypes.py:78-121`, so the NULL-coercion test
only exercises NULLs this way); a `dp=4` finding and a `dp=None` finding; three findings in one LD block; two
firing genosets (one with a null summary); an inferred-population genome fixture in a separate class so the default fixture can also run
with a caller `population`. `_score_ancestry` (tools.py:1007-1020) counts a marker only when (i)
`pop_freq` has rows for ALL FIVE superpopulations at that rsid, (ii) the user's sorted plus-strand
genotype label (e.g. `A;G`) is one of the genotype labels recorded for that rsid, and
(iii) the genome contains that rsID (`_user_plus_genotypes` looks the genome up by rsID, not
position). The fixture therefore needs >= 20 rsIDs each with `pop_freq` rows for AFR/AMR/EAS/EUR/SAS,
each present in `variants`, and each with the user's sorted label among the recorded labels, with
frequencies skewed so EUR wins, to yield `superpopulation='EUR'` instead of the too-few-markers
result. Complementary fixture (spec §3.2): `pop_freq` present but only 19 usable markers (e.g. one
rsid missing a superpopulation row, or one label unrecorded) -> `_infer_ancestry` returns
`superpopulation=None` -> `population=None` with the exact §3.2 note, and `surprising` returns 0
insights with the no-population note; this is distinct from the absent-`pop_freq` path, which
is also tested. A separate genome fixture whose `variants` table has NO `dp`/`gq`
columns (spec §5/§10): assert `call.dp is None`, `call.gq is None`, `low_confidence is False`, and
that `query_findings` still works on that genome (the `_has_columns`-guarded column list in
`_carried_genotypes` is shared code). Degraded fixtures built per test in a temp dir (pop_freq absent;
`evidence_tier` column absent; `evidence_tier` without `retracted`; pubmed file absent;
`snpedia_references` absent) with env vars patched and restored in `finally`.

### Step 7. Tool registration (`mcp_server/tools.py`)

```python
@mcp.tool()
@tool_guard
async def discover(lens: str = "surprising", min_evidence: str = "B",
                   population: str | None = None, limit: int = 5,
                   offset: int = 0) -> DiscoverOut | ErrorOut:
```

Docstring per §9 (< 1,500 chars, "Use when ..." line, the three example calls, lens list and
defaults, population-inferred, the load-bearing rules). Body: validate `lens`, `min_evidence`
(upper-case normalise), `population` (upper-case, in `_SUPERPOPS`), raising `GenoscopeError` with
valid values listed; `limit = max(1, min(int(limit), _DISCOVER_LIMIT_MAX))`; `offset =
max(0, int(offset))` (never rejected); `return await asyncio.to_thread(_discover, ...)`. Place after
`polygenic_scores` and before nothing else (module order: `_SUPERPOPS` is defined earlier at ~line
966, so it is in scope at call time). `usage.record` needs no change (generic `Capped`).

Tests: Verification 11 (Capped shedding with `truncated` via the file's own `budget(...)` helper, `ErrorOut` on a bad
lens, usage event written - follow the existing pattern in `tests/test_usage.py` for reading the
log, tool description contains the "use when" line and the three examples and is < 1,500 chars;
get it via `asyncio.run(mcp.list_tools())`), 12 (no `content` in `Insight.model_fields`; `next`
strings have the `by_id_hint` style).

Argument validation and clamping tests (spec §2, Verification 18), all through the registered `discover`
against the default fixture from Step 6:
(a) `discover(offset=-3)` returns the same insights (ids and order) as `offset=0` and is not an
`ErrorOut` (fails if the `max(0, int(offset))` clamp is removed, since the raw slice would be `ordered[-3:]`);
(b) invalid `min_evidence` (e.g. `'Z'`) and invalid `population` (e.g. `'XYZ'`) each return `ErrorOut`
whose text lists the valid values (`A, B, C, D` style list and the `_SUPERPOPS` values), as the bad-lens case does;
(c) lower-case `min_evidence='b'` and `population='eur'` are accepted and echoed normalised
(`DiscoverOut.min_evidence == 'B'`, `population == 'EUR'`, `population_source == 'caller'`);
(d) `limit=1000` is clamped to `_DISCOVER_LIMIT_MAX` (25) and `limit=0` is clamped to 1.
`DiscoverOut` has no `limit` field (spec §1), so assert through the page size, not an echo:
use a fixture with more than 25 eligible insights, assert `len(insights) == 25` and
`total_matches > 25` for `limit=1000`, and `len(insights) == 1` for `limit=0`. Do not add a
`limit` field to the model.

### Step 8. `next` resolvability and paging tests (tool-level, via the registered `discover`)

Verification 13: a helper in the test file parses each `next` string with `ast`
(`ast.parse(s, mode="eval")`, `Call` func name + keyword literals; no `eval`) and invokes the real
tool (`query_findings`, `polygenic_scores`, `search_literature`) with those kwargs against the
fixtures, asserting no `ErrorOut`/`NotFound`. Fixture needs: a trait with >25 matching scores where
the kept score is on a later page (assert page one may omit it, and paging by `offset` finds it); a
score with two reference panels (EUR + AFR) where `population` drives the drill-down percentile to
equal the insight's; a raw `trait_efo` `"B,A"` / `"A, B"` pair and an efo-only trait;
`population` present exactly when `DiscoverOut.population` is set; tie-break lowest numeric PMID;
cited PMID absent from corpus never emitted; `pubmed` absent -> no `search_literature` entry.
Paging (Verification 9): ties break on id, pages `[0:2]`+`[2:4]` equal `[0:4]` with no overlap/gap.
Include a case on `risks` or `good_news` where a genoset and genotype leads interleave across a page
boundary (e.g. order g1, gs1, g2, gs2 with limit 2): assert `total_matches` = leads + genosets, the
pages concatenate to the full merged order, and no clump member or genoset is dropped or duplicated.

PRS pipeline tests (Verification 10, 16) already exist from Step 5; here only add their
tool-level counterparts (missing precompute -> `ErrorOut` through the tool_guard, `next` execution
for every PRS insight using the Step 5 fixture).

### Step 9. Docs (after implementation is green)

- Copy the spec to `specs/implemented/insight-discover.spec.md` (status line updated to implemented).
- `specs/mcp.spec.md` §8: add a table row for `discover` and a short implementation note
  (envelope, lenses, proxy grade, degradation) consistent with the surrounding style; do not
  rewrite other rows.
- `specs/backlog/genotype-confidence.spec.md`: update only the status line to say `discover`
  carries the same signal and shares `_DP_MIN`/`_GQ_MIN`/`_low_confidence`.
- Do NOT touch `INSTRUCTIONS`, `GoodBasePrompt`, other tool descriptions or `requirements.txt`.

## Naming note (spec 'Files in play' vs code)

The spec lists `_grade_snpedia`, `_rank`, `_title_and_why`; the code uses `_grade_from_tiers` +
`_snpedia_basis`, the ranking-key builders, and `_genotype_title`/`_genoset_title`/`_prs_title`/`_why`.
Behaviour is identical; Step 9's copy to `specs/implemented/` corrects the 'Files in play' list to the
implemented names (`_discover`, `_rarity_phrase`, `_grade_from_tiers`, `_snpedia_basis`, `_grade_prs`,
ranking-key builders, `_genotype_title`, `_genoset_title`, `_prs_title`, `_why`, `_trait_key`).

## Testing

Existing coverage that must pass unmodified: `tests/test_tools.py` (all `query_findings`
behaviour, `_cap_response`, genosets, ancestry), `tests/test_prs.py` (`polygenic_scores`),
`tests/test_usage.py`, `tests/test_e2e_ingest.py`. New: `tests/test_discover.py` (Steps 2-8).

Commands (from `.github/workflows/tests.yml` / spec):

```
GENOSCOPE_USAGE_LOG=off $PY -m unittest discover -s tests -v
GENOSCOPE_REQUIRE_AUTH=0 $PY tests/test_upload.py
$PY -m unittest tests.test_discover -v        # fast loop while implementing
$PY -m unittest discover -s tests -p 'test_discover.py' -v   # the other import mode must also pass
```

Each new test states, in a comment or name, the reason it matters (Rule 8): e.g. the
`Decimal(str())` test would fail under `Decimal(float)`; the freq-0.0 test fails with
`ZeroDivisionError` if the guard is removed; the position-matched ACTN3 test fails if
`_user_plus_genotypes` were used.

## Verification

1. Run both CI commands above; all green, none skipped silently.
2. Throwaway end-to-end check against fixtures (not the user's real data) in a Python shell:
   `asyncio.run(discover())`, `discover(lens='good_news')`,
   `discover(lens='polygenic_extremes', min_evidence='C')`, `discover(lens='risks', limit=2, offset=2)`;
   inspect `insights[*].why/evidence.basis/next`, `notes`, `base_rate`.
3. Execute the emitted `next` strings (done in tests, Step 8).
4. Optional read-only smoke on a real genome only if the user supplies a local DB path via
   `GENOME_DB`/`SNPEDIA_DB`/`PUBMED_DB`/`PRS_DB`; compare against `decisions.md` Calibration
   (EUR/1.0; B-graded candidates per lens, 40 B / 4 C tail traits). Not touching Fly apps or
   `/home/robert/genex`.
5. Register-time check: start the module (`$PY -c "import mcp_server.tools"`) and list tools to
   confirm `discover` appears with a valid output schema.

## Risks

- **Refactor regression in `_query_findings`** (most important). Mitigation: Step 2 is its own
  step, run the full suite before anything else is built, keep the moved code byte-for-byte except
  for the `cols`/pairs/`blocks` changes, add the two targeted tests.
- **`sqlite3.Row` key access for dp/gq** when columns are absent: guard with `v.keys()`; test with a
  genome fixture lacking `dp`/`gq`.
- **Float handling** in rarity/percentile text: use `Decimal(str(x))` everywhere; tests pin the
  half-way cases.
- **Performance**: `_polygenic_scores(limit=10**9)` loads every distribution lattice (404-2k
  scores on the real genome, same work as a full `polygenic_scores` scan, but one call);
  `_infer_ancestry` reads all `pop_freq`. Acceptable (single to_thread call; tool is on-demand).
  `surprising` computes rarity for all magnitude>=1 pairs (hundreds) with chunked queries.
- **Merge friction** on `tests/test_tools.py`: not touched.
- **Genoset content load**: `_attach_genoset_content` loads wikitext just to read `pmids`
  (spec-mandated reuse); acceptable for tens of genosets.
- **`mcp` SDK version** (`mcp>=1.30,<2`, already committed): `@mcp.tool()` over a union return
  type is the existing pattern; no SDK-specific code added.
- **Spec subtleties easy to miss** (each has a test): `withheld_below_evidence` counted before
  clumping for genotype lenses but over in-tail traits for PRS; `base_rate` independent of
  `min_evidence`; no `no candidates` note on an out-of-range page; degraded grade None is never
  filtered and sorts last.

## Open questions

None. The spec is fully decided and `decisions.md` resolves the earlier judgement calls. Two
implementation-level choices made here without needing the user (objectively better or
spec-implied): rarity is also populated on `good_news`/`risks` genotype insights when a population
is available (the envelope field exists for every genotype insight, and the spec only restricts
*requiring* it to `surprising`); `_Cand` is a private dataclass in `tools.py` rather than a new
public model.

## Deviations

Implemented 2026-12-10. Behaviour follows spec.md + decisions.md; no spec/plan conflict found. Small
adaptations, none changing behaviour:

1. Step 0: reused the existing venv (`mcp` 1.30.0) instead of creating a new one.
2. Steps 5 and 6 were implemented in one pass, so the `NotImplementedError` placeholder for the
   genotype lenses never existed; tests for both pipelines were added together in `tests/test_discover.py`.
3. `_discover_population(population, lens)` takes `lens` so it can pick the PRS-specific "could not be
   inferred" note versus the genotype one; the inferred-population note text
   (`population inferred as XXX (confidence c); pass population= to override`) is wording chosen here,
   the spec only requires it to name the population and confidence.
4. Ranking uses one `_lens_key(lens, cand)` for the three genotype lenses; the PRS key is inline in
   `_discover_prs` (no separate key-builder functions). Step 9's implemented-spec copy lists the real
   helper names.
5. Fixture detail: the raw-`trait_efo` strip case uses `PGS010` = `"B, A"` (kept, lowest id) and `PGS011` =
   `"A,B"` so the kept score is the one whose raw column has the space; emitted `trait='B'`.
6. Docs (Step 9) done: `specs/implemented/insight-discover.spec.md` (status line + "Files in play" helper
   names), `specs/mcp.spec.md` §8 (table row 5 + implementation note), `genotype-confidence.spec.md` status line.
