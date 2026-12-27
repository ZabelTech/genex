# Spec: `lineage()` tool (maternal line, paternal line, archaic heritage, finer ancestry)

Status: **proposed.** Stream S4 of the insight surface v2 (`specs/plans/insight-surface-v2.plan.md`).
Additive: one new MCP tool in its own module, three bundled data files plus one
orchestrator-delivered panel, one development-time build script, one data-notice file.
No new run-time dependency, no network access at run time, no change to existing tools'
behaviour.

Binding inputs: `specs/lineage/brief.md`, `specs/lineage/decisions.md` (D1-D9),
`specs/lineage/research.md` (sources, licences, metric, pitfalls). Where this spec cites
"research §n" it cites that file. Conventions follow `specs/implemented/fun-traits.spec.md`
(panel schema, genotype determination, degradation notes) and
`specs/implemented/response-size-limit.spec.md` (`Capped`).

Files this stream creates: `mcp_server/lineage.py`, `mcp_server/lineage_mt.json`,
`mcp_server/lineage_y.json`, `mcp_server/LINEAGE_DATA.md`, `build_lineage_data.py` (repo
root), `tests/test_lineage.py`. Delivered by the orchestrator, not written here:
`mcp_server/archaic_panel.json` (this spec defines its schema and loader; until delivered
the tests use a fixture with the same schema). Edited surgically: `mcp_server/server.py`
(one import line), `specs/mcp.spec.md` (own subsection at the end of section 8). Nothing
else in `tools.py`/`schemas.py` is edited; helpers needed from `tools.py` are imported (see
"Reused helpers"). Not touched: `app.py` (`INSTRUCTIONS`), `prompts.py`, `skills/`, other
tools' docstrings (stream S8).

## Goal

Add one tool, `lineage()`, that tells the person the most entertaining well-established
things their genome says about deep ancestry: their maternal line (mitochondrial
haplogroup, for example "H1"), their paternal line (Y-chromosome haplogroup, worded as
"R-P312 or one of its sub-branches", only when the data has a Y), and which of a small
verified set of archaic-human (Neanderthal/Denisovan) alleles they carry, zero, one or
two copies each. Ancestry beyond the five continental groups is the fourth section, filled
by S4b (`specs/finer-ancestry/spec.md`): the closest of 13 merged 1000 Genomes reference
groups, or no answer when the evidence does not support one. Every section is independent: it
either has a result or says `available: false` with a plain reason, and one section
failing never fails the tool. Everything is computed locally from bundled data; the
output says what was measured, what was assumed and what could not be determined.

## Non-goals

- Finer-than-continental ancestry (D7): the section exists and returns `available: false`.
- Any count or percentage of archaic ancestry, "N of M" tallies, introgression maps (D6).
- Y subclades below the pruned tree (D4), STRs, mtDNA heteroplasmy quantification (the DB
  has no allele fraction; research 2.4), NUMT detection.
- Statements about the person's sex or gender (D8), or about where their ancestors lived,
  ethnicity or nationality. A haplogroup describes one line of descent, not the person's
  ancestry as a whole; the tool says so.
- Curating or verifying the archaic panel content (D6); the implementer does not edit it.
- Downloading anything at run time; new database tables or per-genome build steps (the
  tool reads `variants` only, live).
- Instructions, prompts, skill text, other tools' `next` lists (S8). In particular
  `infer_ancestry` gets **no** `next` entry for `lineage()` in this stream: its `next` list
  is built in `_infer_ancestry_hooked` and asserted exactly by `tests/test_summary_hooks.py`,
  so the change is not a one-line test-compatible edit. Left to S8.

## Current behaviour (grounded)

- Genome: `result.sqlite`, table `variants(chrom, pos, rsid, ref, alt, qual, filter, gt, dp,
  gq, info)`, GRCh37, production contigs `chr`-prefixed (`chrM`, `chrY`), test fixtures
  often unprefixed; non-reference PASS calls only; multi-allelics split, indels
  left-aligned. `tools._norm_chrom(c)` drops a `chr` prefix. The mitochondrial contig can
  be written `chrM`, `M`, `MT` or `chrMT`; the Y contig `chrY` or `Y`.
- `tools._gt_alleles(gt, ref, alt)` returns the called alleles or `None` for a no-call.
- `tools._low_confidence(dp, gq, filt)` is the single low-confidence predicate.
- Sex signal: `genome_summary` computes it in `_genome_summary` from stored stats
  (`meta.genome_summary_stats`, via `_stored_stats`) else live `_variant_stats`, folded by
  `_fold_stats` into `sx` and turned into a `SexCheck` by `_sex_check(sx, recorded)` with
  `inferred` in `male|female|undetermined|None`, `y_calls` (non-PAR chrY rows) and
  `Y_CALLS_MALE_MIN = 1000`.
- Whole-genome-like test: `tools._looks_like_wgs(conn)` (>= 2,000,000 rows and a row on
  every autosome). Coverage track: optional `callable_regions` table (1-based inclusive
  intervals, `status`), read through `tools._callable_status`.
- Fun-traits genotype determination, reusable as is: `_determine_genotype(gn, trait, ctx)`
  with `trait = {"id": ..., "snp": {rsid, chrom, pos, ref, alt, ...}}` and a `_FunCtx()`
  returns a `_Geno` with `cls` in `hom_ref|het|hom_alt` or `reason` in `no_call,
  unexpected_allele, ref_mismatch, conflicting_rows, no_coverage, not_wgs,
  implausible_reference`, plus `assumed`/`confirmed` flags. It implements: row
  classification by REF/ALT, the callable-regions track deciding when present, and
  "assumed reference" only on a WGS-like genome.
- Panel precedent: `traits_panel.json`, validated at load, never raises at import, bad
  entries skipped with a reason, cached module-level with a test reset hook
  (`tools._load_panel`, `_PANEL_CACHE`).
- `Capped` (schemas.py) with `LIST_FIELD = None` is a no-op for `cap()`; this tool bounds
  its own list sizes (below) rather than relying on shedding.
- `tests/test_steering_text.py` enforces: every tool description is at most 1,500
  characters after whitespace normalisation, and its `_CALL` regex
  (`\b([a-z][a-z_]*)\(([^()]*)\)`) matches **any** lowercase word immediately followed by
  parentheses, not only `name(arg=...)`; each match must be a real tool with real
  parameters (`test_every_called_tool_exists_with_the_named_parameters`). Text such as
  "sub-branch(es)" or "allele(s)" therefore fails.
- `mcp_server/server.py` registers tools by importing modules for their decorator side
  effects.
- Not available in the repo: any real genome or reference data. Tests are hermetic.

## Tool surface

```
lineage(population: str | None = None) -> LineageOut | ErrorOut
```

- `@mcp.tool()` over `@tool_guard`, `async`, work done in `asyncio.to_thread`.
- `population` (optional, one of `AFR AMR EAS EUR SAS`, case-insensitive) overrides the
  superpopulation used only for the archaic section's frequency line and
  informative-ancestry check. Absent: use the inferred superpopulation (see Section 3).
  An unrecognised value raises `GenoscopeError` listing the five codes. (Decision made
  here: mirrors `discover`/`polygenic_scores`, where the caller's value wins over the
  inference, and the inference can be wrong.)
- The genome database is opened once up front with `config.connect_ro("genome")`; a missing
  genome raises the standard `NotFound` -> `ErrorOut` (no section can run without it).
  After that point nothing raises across the tool boundary except `GenoscopeError`
  for the invalid `population`.
- Docstring: opens "Use when", at most 1,500 characters after whitespace normalisation,
  says what the four sections are, that each can be unavailable with a reason, that a
  haplogroup is one line of descent (not total ancestry) and that archaic results are
  specific alleles, not a percentage. It contains no lowercase word immediately followed by
  parentheses unless that is a real tool call with real parameters (write "sub-branches",
  "alleles", never "sub-branch(es)" or "allele(s)"). The module is imported with one line in `server.py`:
  `from . import lineage as _lineage  # noqa: E402,F401`.

### Result model (`mcp_server/lineage.py`, Pydantic, `LineageOut(Capped)`)

`LIST_FIELD = None`; sizes are bounded by constants and load-time checks (see "Response size
bound" below), and the module enforces the budget itself. Field names are fixed here; S4b
added the finer-ancestry section's own fields additively, leaving these unchanged.

```
LineageOut(Capped):
  maternal: MaternalSection
  paternal: PaternalSection
  archaic: ArchaicSection
  finer_ancestry: FinerAncestrySection
  population: str | None          # superpopulation used by the archaic section
  population_source: "caller" | "inferred" | None
  notes: list[str]                # tool-level degradations, never silent
  next: list[str]

Every section has:  available: bool,  reason: str | None (set iff available is false),
                    caveats: list[str]
```

All detail fields on a section default to `None`/`[]` and are present (null) when the
section is unavailable, so the schema is identical across outcomes, **except** the fields
listed here, which stay populated when `available` is false because they explain the
reason (this list is exhaustive; every other detail field is null/empty):

- Every section: `reason` (set), `caveats` (may be non-empty, e.g. a REF-mismatch count).
- `maternal`, when the bundle loaded and chrM rows were read (any outcome from step 1's
  filter onward: all rows failed the filter, REF mismatch, empty profile): `tree` and
  `profile` (the `ProfileStats` counters that were reached; counters for steps not reached
  are 0). For the **empty-profile** case (step 8) additionally `uncertain_heterozygous`
  (that case is most often all-heterozygous, and the list is what explains it). For the
  **REF-mismatch** case `uncertain_heterozygous` stays empty (genotype classes judged against
  the wrong reference are meaningless) and `profile` carries only `rows_read`, `failed_filter` and
  `unconvertible` (= the mismatching rows). For "no chrM rows" and for bundle missing/invalid
  or an exception, `profile` and `tree` are null.
- `paternal`, whenever the sex check completed: `y_check` (so every no-Y, too-few,
  in-mask-floor, nothing-supported **and bundle-missing** outcome carries it). `stats` is
  populated for the in-mask-floor and nothing-supported cases (the per-marker read ran;
  `nonhet_calls_in_mask` is the number that failed the floor) and null for the no-Y, too-few,
  bundle-missing and exception cases. `tree` is populated whenever the bundle loaded.
  `haplogroup`, `label`, `path`, `conflicting_markers`, `confidence`, `support` are null/empty
  whenever unavailable.
- `archaic`: `panel_version` and `population_used` when the panel loaded (including when
  every item was skipped); `items` stays empty when unavailable.
- `finer_ancestry`, for the usable-marker-floor cause only: `markers_in_panel`,
  `markers_used` and `markers_missed` (the three counts are the explanation; S4b's
  `specs/finer-ancestry/spec.md` section 6.2). Every other unavailable cause leaves all of
  its detail fields null/empty.
- When a section fails before the sex check completes (exception, or an exception inside the
  sex-check helpers), `paternal.y_check` is null; the reason is the generic
  "could not be computed" text. When a section function raises after the sex check, the
  exception handler does not try to salvage partial state: `y_check` is null there too.

**Precedence of paternal reasons** (first that applies wins; the sex check runs first because
it needs only the genome, so `y_check` is populated in 2-4): (1) sex check could not run
(exception) -> generic failure reason; (2) `lineage_y.json` missing/invalid -> the bundle
reason (a server-side fault must not be masked, and it is stated first even if the data also
has no Y; `y_check` still shows `y_detected: false`); (3) `y_calls < Y_CALLS_MALE_MIN` ->
no-Y / too-few reason; (4) in-mask floor; (5) nothing supported.

`MaternalSection` adds: `haplogroup`, `score` (float, 3 dp), `confidence`
(`high|moderate|low`), `path: list[str]` (rCRS root to the haplogroup, names only),
`runner_up: {haplogroup, score} | None`, `supporting: list[str]`, `supporting_total: int`,
`missing_expected: list[str]`, `missing_expected_total: int`, `private_mutations: list[str]`,
`private_mutations_total: int`, `profile: ProfileStats`,
`uncertain_heterozygous: list[{position, ref, alt, gt}]` (raw stored-row fields, no mutation
tokens; `ref` and `alt` each cut to 10 characters), `tree: "PhyloTree Build 17.3"`.
`ProfileStats`: `rows_read` (all chrM rows read), `failed_filter` (rows dropped by the row
predicate), `used` (mutations entering the score), `heterozygous_excluded`,
`ignored_positions` (dropped as unreliable), `unconvertible` (rows that could not be
expressed as a mutation, with count only), `skipped_unparseable` (no-call or out-of-range
genotype rows), `low_confidence_rows_used`.

`PaternalSection` adds: `haplogroup` (tree node name), `label` (exactly
`"<haplogroup> or one of its sub-branches"`), `path: list[YStep]`, `conflicting_markers:
list[{marker, haplogroup, position}]`, `conflicting_markers_total: int`, `confidence`, `y_check: {y_detected: bool,
y_calls, y_calls_min, x_het_ratio, x_het_ratio_basis}` (`y_detected = y_calls >=
y_calls_min`; `x_het_ratio_basis` is `"exact"` or `"sampled"`, D29; no raw
`SexCheck.inferred` value is emitted anywhere in the section, D8), `stats: {markers_in_bundle,
derived, ancestral, no_call, assumed_reference, heterozygous_sites_ignored, no_call_rows,
low_confidence_rows, nonhet_calls_in_mask}`, `support: {result_called, result_assumed,
path_called, path_assumed}` (derived markers on the result node and on the whole path,
split into observed in a stored row versus assumed reference), `tree: "YFull YTree
<version>"`.
`YStep`: `haplogroup`, `derived_markers: list[str]` (at most 5 names), `derived_count`,
`derived_called`, `derived_assumed`, `ancestral_count`, `no_call_count`.

`ArchaicSection` adds: `items: list[ArchaicItem]` (panel order), `population_used`,
`panel_version`. `ArchaicItem`: `id`, `title`, `source`
(`neanderthal|denisovan|archaic_unspecified`), `copies: 0|1|2|None`, `determined: bool`,
`basis` (`called|assumed_reference|coverage_confirmed|None`), `reason` (when not
determined), `sentence` (panel text), `status` (code-built phrase, below),
`allele_frequency: float | None` (frequency of the archaic allele in `population_used`),
`frequency_population: str | None`, `informative_in_population: bool | None`,
`evidence: {archaic_origin, phenotype, pmids}`, `caveats: list[str]`, `tag_snps:
list[{rsid, copies, determined}]`, `tags_disagree: bool`.

`FinerAncestrySection`: the common fields plus `method: str | None`, `resolution: str |
None`, `nearest_populations: list[{population, label, score}]`, `accuracy_note: str |
None`; all null/empty now.

### Truncated lists are never silent

Every list cut at a cap (`MT_LIST_MAX`, `Y_LIST_MAX`, both 50) has a `*_total` field with
the full size (`supporting_total`, `missing_expected_total`, `private_mutations_total`,
`conflicting_markers_total`; `uncertain_heterozygous` is covered by
`profile.heterozygous_excluded`). Whenever `len(list) < total` the section `caveats` gain one
sentence naming the list and "showing N of M".

### Response size bound

`LIST_FIELD = None` makes `Capped.cap()` a no-op, so the module owns the bound. The budget is
`config.max_response_chars` (50,000). Every variable-size list is bounded:

- Maternal: the four capped lists (`supporting`, `missing_expected`, `private_mutations`,
  `uncertain_heterozygous`) at 50 entries (token strings at most 20 chars;
  `uncertain_heterozygous` entries at most 70 chars serialised, keys included); `path` is the
  root-to-haplogroup name list (the deepest path in `lineage_mt.json` is measured by the loader
  and must be at most 80 names). Maternal budget 10,000 chars.
- Paternal: `conflicting_markers` at 50 entries (at most 90 chars each). `path` has one
  `YStep` per emitted tree level and is **not truncated** (truncating it would misstate the
  placement); it is bounded at build time instead: a `YStep` serialises to at most 212 chars
  (D12; `derived_markers` at most 5 names of at most 30 chars, trailing names dropped until
  the step fits; 212 is the longest real step in the shipped bundle, so none is shortened),
  and the build script computes the maximum number of emitted steps on any
  root-to-reportable-node path in the pruned bundle (`max_path_steps`, in provenance) and
  exits 1 if `max_path_steps * 212 > 10,600` (50 steps). The loader re-checks and, on
  violation, treats the bundle as invalid. Paternal worst case 18,264 chars (D18 and D26
  changed which caveats can co-occur: the assumed-only placement is now reported only below
  an observed ancestor, and the empty-branch caveat is new).
- Archaic: **no section budget and no load-time size admission (D27).** Every item that
  passes validation is loaded, and the per-item worst-case accounting that used to admit
  items up to `ARCHAIC_SECTION_MAX_CHARS` is gone with it. That bound decided *what existed*
  rather than *what fitted*: because the shipped panel's worst case sums to 18,364 characters
  of 20,000, any later section added to `lineage()` would have had to push the bound down —
  to about 12,500 for the finer-ancestry stream's 8,000 characters (measured at 8,824 once
  it was built, D34) — and that would have
  deleted 5 of the 13 items from **every** response, for everyone, not from a rare worst
  case. Size is now decided where it is actually known, at response time: the archaic items
  are the one sheddable part of the response (see below). Schema maxima (title 80,
  sentence 240, at most 5 panel caveats of 200, 6 snps, 8 pmids) are still validated per
  field at load; an item violating a field maximum is malformed and skipped (noted). Items
  are bounded individually by those maxima; the number of items is bounded only by the
  bundled panel file, which the maintainer controls, and the shed loop below costs one
  serialisation per dropped item.
- Tool level: `notes` at most 10 lines of at most 200 chars, `next` at most 3, finer ancestry
  bounded by its own `FINER_SECTION_MAX_CHARS` (S4b, measured worst case 8,824); 3,000 chars
  plus that section.

As a last guard, after assembling the result `lineage` serialises it; if it exceeds
`config.max_response_chars` it drops archaic items from the end, adds a `notes` line naming
the dropped ids and the count, and re-checks. Since D27 this is the *only* place the archaic
section is trimmed, so it is no longer only a bug path. It never returns an over-budget
result silently.

**What must fit (D27).** What the bounds have to prove is that the part shedding cannot reach
fits with room beside it, so that a response never arrives with the archaic list emptied or,
worse, as an error. Measured by `test_worst_case_response_fits_the_budget` on the constructed
worst case (every list at its maximum, every code-built caveat present with five-digit counts,
every archaic string at its longest variant): maternal 9,456 + paternal 18,264 + the archaic
frame and tool level = **30,530 characters of the 50,000 default, leaving 19,470**. The test
asserts that this leaves room for a future 8,000-character section **and** the largest archaic
item (2,838 characters in the worst case) beside it — 10,838 of the 19,470. For comparison, an
ordinary call with the shipped 13-item panel and nothing determined is 16,679 characters in
total, of which the archaic section is 15,232, so nothing sheds and all 13 items are returned;
a test asserts exactly that on the shipped panel.

**If it still does not fit, the tool errors (D22).** With a smaller configured budget the
review saw an 11,295-character result with all 13 archaic items dropped and `truncated: true`
set, as though it had fitted — over-budget output reported as fitting, with a truncation reason
that described only the items. When the shrink loop runs out of archaic items and the result is
still over budget, `_enforce_budget` returns
`ErrorOut(error_type="response_too_large")` naming the measured size and the budget instead,
and logs a WARNING. The remaining sections are the ones the loop cannot touch, so there is
nothing honest left to return. The tool is annotated `-> LineageOut | ErrorOut`, so the error
reaches the model as a structured error rather than a `ToolError`; a test drives it through
`mcp.call_tool`. The default budget stays as it is: measured 32,415 characters on a stress
genome, 16,679 on an ordinary call with the shipped panel, and 30,530 for the non-sheddable
part of the constructed worst case.

### Reused helpers (import, do not copy)

`tool_guard`, `GenoscopeError`, `_norm_chrom`, `_gt_alleles`, `_low_confidence`,
`_looks_like_wgs`, `_callable_status`, `_has_table`, `_has_columns`, `_stored_stats`,
`_variant_stats`, `_fold_stats`, `_sex_check`, `_meta_values`, `Y_CALLS_MALE_MIN`,
`_determine_genotype`, `_FunCtx`, `_infer_ancestry`, `_has_pop_freq` (availability of the
population-frequency table, gates the `infer_ancestry()` `next` entry), `_load_panel`
(`_load_panel().traits` non-empty gates the `discover(lens='fun')` `next` entry) (all in
`mcp_server/tools.py`),
`Capped` (schemas.py), `config.connect_ro`. Import from `.tools` inside functions or at
module top; `tools.py` must not import `lineage.py` (no cycle). If any name above is not
importable as written (it is a module-level `def` today), the only permitted edit to
`tools.py` is to make it importable, and the hand-back says so.

## Section isolation

Each of the four sections is computed by its own function `_section_x(conn, ctx) -> dict`
inside `try/except Exception`. On exception the section becomes `available: false`,
`reason: "this section could not be computed (<ExceptionClassName>)"`, the exception is
logged at WARNING on logger `genoscope.lineage` with class and message but **no** genome
rows, and the other sections are unaffected. A section that legitimately cannot run (no
chrM rows, no Y, panel file missing) returns its own plain reason without an exception.
Data-file load failures (missing, unparseable, wrong schema) are caught in the loader, cached
as a failure string and surface as that section's reason (never at import time, never a
crash; same pattern as `_load_panel`). A test makes each section function raise in turn
and asserts the other three still return results.

## Section 1: maternal line (mtDNA)

### Data: `mcp_server/lineage_mt.json`

Produced by `build_lineage_data.py` from HaploGrep's `phylotree-rcrs` 17.3 package (D1).

```
{ "schema_version": 1, "kind": "mtdna", "tree_name": "PhyloTree Build 17.3",
  "provenance": { ... see Build script ... },
  "rcrs": "<16569 bases, rCRS NC_012920>",
  "insertion_form": "per_base",            # canonical form, see below
  "ignored": ["315.1C","309.1C","309.2C", ...],  # the 13 hotspot tokens from tree.yaml, normalised
  "ignored_positions": [3107],             # any call at these positions is dropped
  "rules": [ [ ["302.1C","302.2C"], ["309.1C","309.2C"] ], ... ],   # 112 left-aligned -> PhyloTree, normalised
  "weights": { "263G": 8.8, "16189C": 2.0, ... },           # only mutations used in the tree
  "nodes": [ ["H2a2a1", -1, []], ["H2a2a", 0, ["263G"]], ... ] }  # preorder; [name, parent_idx, polys]
```

**Insertion token form (one canonical form).** Research 2.1 reports tokens as
`<pos>.<n><bases>`, which could be per-base (`524.1A`, `524.2C`) or compound (`524.1AC`);
research does not settle which the tree uses and the hotspot list (`309.1CC`, `524.1AC`,
`524.1ACAC`, `16193.1CC`) and rules clearly contain compound tokens. The build script
therefore **measures** and records the form(s) found in `tree.xml` polys, `weights.txt`, rules
and `tree.yaml` (counts of single-base versus multi-base insertion tokens, printed and in
provenance), and then **normalises every insertion token in all five inputs to the
canonical per-base form**: a token `p.nXY..` becomes `p.nX`, `p.(n+1)Y`, ... (rule sources
and targets and `ignored` expand to several tokens; `302.1CC` -> `302.1C`,`302.2C`;
`309.1CC` -> `309.1C`,`309.2C`; `524.1AC` -> `524.1A`,`524.2C`). `insertion_form` in the
file is `"per_base"`; the loader rejects any other value and any multi-base insertion token.
`!` suffixes and non-insertion tokens are kept verbatim (a `!`/`!!` token is expanded the
same way as its base token, suffix carried to each expanded token).

**Weights of expanded tokens (one rule).** Every per-base token produced by expanding a
multi-base insertion token in `weights.txt` **inherits the full weight of the original token**
(no division), so all weights stay in the researched range [1, 10]. This slightly raises the
influence of a k-base insertion (k tokens at weight w in both HW and SW) compared with
HaploGrep's single compound token; it is accepted because such tokens are rare, and the
effect is made visible: the build script prints and records in provenance the number of
weight rows expanded (and the tokens they produced), the number of tree polys expanded, and
the number of rule/ignored tokens expanded. If two original rows expand to the same per-base
token with different weights the larger is kept and the collision count is recorded. A
per-base token present in a tree poly but absent from the weights gets no weight row (weight
0 at scoring, as for any unweighted token). The 90% agreement check below is the validation
of this rule; if it fails, the likely-cause list there gains "insertion weight rule".

**Back-mutations.** `X!` names the same mutation token `X` that an earlier plain poly on the
root-to-node path added (research 2.1; the build script verifies this, below). Loader
semantics for the expected set, walking root-to-node in path order:
- plain `X`: add `X`;
- `X!`: remove `X`, which must be present (the build script guarantees it; if the loader
  meets an `X!` with no `X` present it treats the file as invalid);
- `X!!`: re-add `X` (a back-mutation that is itself reverted); no-op if `X` is present.
No other suffix form is defined; the loader rejects any other token shape.

Expected size about 1.5-2.2 MB. The loader validates: all node parent indexes precede the
node, exactly one root (`H2a2a1`, no polys), `rcrs` length 16,569 of `ACGTN`, weights numeric
in [1, 10], and **no node poly (with its `!`/`!!` suffix stripped) is in `ignored` or at an
`ignored_positions` position** (the build script filters them out, below, so expected sets are
filtered by them exactly as profiles are). It computes once, lazily and cached, each node's
expected set as above. Tests reset the cache.

### Building the profile from `chrM` rows

1. **Rows.** `SELECT chrom, pos, ref, alt, gt, filter, dp, gq FROM variants WHERE chrom IN
   ('chrM','M','MT','chrMT')`. **One row predicate for the whole tool**, a module function
   `_row_passes_filter(filter) -> bool`, true iff `filter` is NULL, empty, `.` or `PASS`
   (case-insensitive); the Y section uses the same function. Evaluation order:
   (a) no chrM rows stored at all: the section is unavailable, reason "no mitochondrial
   (chrM) calls in this genome" (an empty call set must not score as H2a2a1, research 2.5);
   (b) rows exist but `_row_passes_filter` keeps none: unavailable, reason "all N chrM calls
   in this genome failed the quality filter (FILTER is not PASS), so no haplogroup can be
   scored" (its own reason, never the step 8 text); rows dropped by the predicate are counted
   in `profile.failed_filter` and the kept rows are the only rows used below.
2. **Reference check, fail loud.** The bundled rCRS is the reference. The check runs over the
   **filter-kept rows only** (all of them, including `0/0` and no-call rows, since each states
   a `ref`). For every kept row the first base of `ref` must equal `rcrs[pos-1]` (position
   3107, which is `N` in rCRS, is exempt). A row with `pos` outside 1..16569 cannot be
   indexed and **counts as a reference mismatch** (never an exception; `pos > 16569` is itself
   strong evidence of the 16,571-bp hg19 chrM, and when any such row exists the unavailable
   reason adds "(positions beyond 16,569 were present)"). Let `m` = kept rows that fail and
   `n` = kept rows checked. If `m >= 3` or `m > 0.10*n`
   the section is unavailable: reason "the genome's chrM does not match the rCRS reference
   (16,569 bp) that the haplogroup tree uses; a haplogroup from it would be wrong". Named
   constants `MT_REF_MISMATCH_MAX = 2` and `MT_REF_MISMATCH_FRACTION = 0.10`. Fewer
   mismatching rows are dropped, counted in `profile.unconvertible`, and mentioned in
   `caveats`. No chrM contig length is available to check: ingestion stores only the
   caller-supplied meta plus `total_variants`, `variants_with_rsid` and `annotation_rate`
   (`webapp.py:339-346`), and `detect_chr_style` (`webapp.py:94`) reads contig IDs only, so
   `result.sqlite` holds no contig length. The REF check is therefore the only rCRS check
   (this stream does not edit `webapp.py`). It catches the 16,571-bp hg19 chrM, where almost
   every row after about position 310 mismatches.
3. **Genotype class.** `alleles = _gt_alleles(gt, ref, alt)`, which returns `None` for a
   missing/`.` genotype **and for any index outside `[ref] + alt.split(',')`**. Cases:
   - `alleles is None` (no-call, or an index beyond the row's ALT list, e.g. `1/2` or `2/2`
     on a single-ALT split row): not scored and not guessed; counted in
     `profile.skipped_unparseable` (new `ProfileStats` field, never silent) and mentioned
     in `caveats` when non-zero. These rows are not "uncertain" and are not listed.
   - Homozygous alternate: `alleles` non-empty, all equal and different from `ref` (covers
     `1/1`, `1|1`, haploid `1`, and `2/2` **only on an unsplit comma-ALT row** such as `A,G`
     where index 2 exists; the token is built from that allele, `G`, with `A` taken as that allele).
   - Everything else with an alternate allele in a resolvable genotype (`0/1`, `1/0`, and
     `1/2` on an unsplit `A,G` row, which `_gt_alleles` resolves to `[A,G]`) is
     **uncertain**: the **raw row** (`position`, `ref`, `alt`, `gt`) is listed in
     `uncertain_heterozygous` (at most `MT_LIST_MAX = 50` shown, the count in
     `profile.heterozygous_excluded`) and never scored (D2). Listing happens here, at step 3;
     steps 4-7 do not apply to these rows, so no tokens are built for them and a heterozygous
     row at a hotspot or insertion position (e.g. `310 T/TC`) is listed like any other.
   - `0/0` rows are skipped silently (they are reference, not a call to count).
   Hom-alt rows for which `_low_confidence` is true are still used and counted in
   `profile.low_confidence_rows_used`.
4. **Row to mutation token(s)**, for a hom-alt row with `R=ref`, `A=alt` (uppercase):
   - SNV (`len(R)==len(A)==1`): `"{pos}{A}"` (the tree writes the derived base only).
   - MNV (`len(R)==len(A)>1`): one SNV token per differing position `pos+i`.
   - Insertion (`len(R)==1`, `len(A)>1`, `A[0]==R`): `"{pos}.1{A[1:]}"` (a compound token at
     this step; step 5 expands it, so `302.1CC` becomes `302.1C`,`302.2C` and matches `rules`).
   - Deletion (`len(A)==1`, `len(R)>1`, `A==R[0]`): `"{p}d"` for `p` in `pos+1 .. pos+len(R)-1`.
   - Anything else: unconvertible, counted, not scored.
   Steps 4-7 run in this fixed order: convert rows to tokens (4), **expand to per-base
   form (5)**, apply rules (6), drop hotspots (7). Every token set from here on is in the
   canonical per-base form, matching the normalised `rules` and `ignored`.
5. **Expand** every multi-base insertion token `"{p}.{n}{XY..}"` produced by step 4 to
   `"{p}.{n}X"`, `"{p}.{n+1}Y"`, ... (same rule the build script applies to the bundle).
6. **Rules.** Apply `rules` to the token set: a rule fires when all its source tokens are
   present; they are removed and the target tokens added. Rules sorted by number of source
   tokens descending, then source order; each fires at most once. (HaploGrep's own matching is
   described only as a whole-string match, research 2.3; this is the equivalent for sets, and
   the agreement check below is what validates it.)
7. **Drop ignored.** Remove tokens in `ignored` (so a rule target such as `309.1C`,
   `309.2C` is dropped in full, both halves being in `ignored`) and any token at a position
   in `ignored_positions` (D2). Count them in `profile.ignored_positions`. Because `ignored`
   and rule targets are both normalised per-base, no hotspot token can survive by form
   mismatch.
8. If the resulting profile is empty although filter-kept chrM rows existed (all
   heterozygous, ignored or unconvertible) the section is unavailable: reason "the chrM calls in this genome were
   all heterozygous, in unreliable positions or could not be expressed as mutations, so no
   haplogroup can be scored". The empty-profile-scores-H2a2a1 behaviour is a property of the
   scoring function only (tested), not of the section.

### Scoring (HaploGrep's weighted Kulczynski; research 2.2)

For each node `h`: `E` = expected set, `S` = profile, `F = E ∩ S`, `w()` = weight (0 when
absent). `HW = Σw(F)/Σw(E)` (1 when `Σw(E)=0`), `SW = Σw(F)/Σw(S)` (0 when `Σw(S)=0`),
`score = 0.5*HW + 0.5*SW`. All nodes are scored. Ordering: score descending, then depth
descending (deeper wins ties), then name ascending (determinism). The scoring function is
pure `score_profile(profile_set, tree) -> ranked list` so it is unit-testable without a
genome.

The maternal section names a branch only if at least one mutation in the intersection of
the observed profile and the highest-scoring node's expected set has a positive weight.
Otherwise the section is unavailable, with the profile counts and a reason. This prevents
an unweighted mutation alone from yielding the reference lineage. The pure ranking
function still returns all scores.

Result fields: `haplogroup` = top node; `score` rounded to 3 dp; `supporting` = `F`
ordered by weight descending then position, truncated to `MT_LIST_MAX = 50` with the full
size in `supporting_total`; `missing_expected` = `E − S` (same order and cap, full size in `missing_expected_total`);
`private_mutations` = `S − E` (cap, full size in `private_mutations_total`); `path` = names root to node. `runner_up` is the
best-scoring node that is neither an ancestor nor a descendant of the top node (an
ancestor or child always scores close and would make the gap meaningless), with its score.
(Decision made here.) The text for `missing_expected` and `private_mutations` states in
`caveats` when `len(missing_expected) > 2` or `len(private_mutations) > 2` (HaploGrep's own
quality warnings, research 2.2) in plain words.

### Confidence band (D2)

Named module constants, documented as unvalidated heuristics derived from HaploGrep's
bands: `MT_SCORE_LOW = 0.80`, `MT_SCORE_HIGH = 0.90`, `MT_GAP_MIN = 0.02`.
`gap = score − runner_up.score` (gap = score when there is no runner-up).
`low` if `score < 0.80`; `high` if `score >= 0.90` and `gap >= 0.02`; otherwise
`moderate`. The `caveats` always include one sentence that the haplogroup describes the
maternal line only and that a profile of this size cannot separate sibling sub-branches
beyond what the listed mutations support.

**Unverified reference (D20).** The scorer treats chrM positions without a stored row as
matching the rCRS reference. An explicit `filtered`, `low_coverage` or `no_coverage` interval
covering a weighted marker caps confidence at `low` even on a whole-genome-like upload.
Check markers across all branches because absent mutations affect competing branches.
Whole-genome-like uploads retain their usual confidence bands in the absence of contrary
coverage evidence. Sparse uploads require measured callable coverage across all those
positions to lift the cap. Interpolated depth alone cannot establish that coverage.
`MT_UNVERIFIED_REFERENCE_CAVEAT` explains the cap. The score and mutation lists remain
unchanged.

### Agreement with HaploGrep's own examples (required check)

At least 20 published example profiles with known haplogroups from HaploGrep's test data
(for example the `haplogrep-core`/`haplogrep3` test resources, downloaded to the scratchpad
and cited) are scored with `score_profile`. **Eligibility:** only full-range examples are
used (HSD range covering the complete mitogenome, 1-16569, i.e. complete mitogenomes), whose
expected haplogroup was classified against PhyloTree 17 on rCRS. Control-region-only or
other partial-range examples are excluded, because `score_profile` scores against the full
1-16569 expected set and would disagree for reasons unrelated to the scorer. **Normalisation:**
HSD tokens are converted to the bundle's token form before scoring, with the same code path
as profile building: insertions expanded to per-base form, HSD deletion ranges (`523-524d`)
expanded to one `{p}d` token per position, back-mutations kept as written, then `rules`
applied and `ignored`/`ignored_positions` dropped. **Shortfall:** if fewer than 20 eligible
examples exist, the test uses all that do, the hand-back states the actual count, and the
90% threshold stays; the stream does not pad with partial-range examples or lower the bar
(rule 11). Agreement means the top hit equals HaploGrep's
stated expected haplogroup. The 20+ profiles and their expected labels are embedded in
`tests/test_lineage.py` as a literal (small; MIT/Apache attribution comment) and the test
asserts at least 90% exact agreement. The hand-back reports the exact figure and the
disagreements, plus the share where the result is an ancestor or descendant of the expected
node. If agreement is below 90%, stop and report it rather than loosening the test (rule
11); likely causes to check first are the `!` handling, the rules step and the tie-break.

## Section 2: paternal line (Y haplogroup)

### Data: `mcp_server/lineage_y.json`

```
{ "schema_version": 1, "kind": "ydna", "build": "GRCh37",
  "provenance": { ... },
  "callable_mask": [[2655001, 2674000], ...],      # 42 intervals, 1-based inclusive
  "nodes": [ {"id":0,"name":"Y-Adam","parent":-1,"reportable":false,"markers":[]}, ... ],
  "markers": [ {"name":"M269","aliases":["S21","PF6517"],"pos":22739367,"ref":"C",
                "anc":"T","der":"C","node":123,"confirmed_by":"poznik_branch"} ... ] }
```

`ref` is the GRCh37 base at `pos` (needed for the assumed-reference rule); `anc`/`der`
single bases A/C/G/T; `confirmed_by` is `poznik_branch` or `poznik_ancestral+reference`
(see D3 filters). Node names are YFull node names. Size at most 4,000,000 bytes (D10). Loader
validation (marker skipped with a counted reason, never a crash): single-base alleles that
differ; `ref` in `{anc, der}`; position inside `callable_mask` (defence in depth; a marker
outside the mask is dropped at load and counted); node index valid; positions unique per
`(pos)` across markers (two markers at one site with different alleles are both dropped).

**Pruning rule (D4, with a decision made here).** A node is `reportable` iff it keeps at
least three positioned, in-mask, confirmed markers. The tool only ever *reports* a
reportable node, so the answer is capped at nodes with at least three markers as D4
requires. Non-reportable nodes stay in the bundle as pass-through steps (their markers still
count as evidence) when they have a reportable descendant; nodes with no reportable
descendant-or-self are removed. (Read literally, "capped at nodes that keep >= 3 markers"
could be implemented by cutting every subtree under a thin node, which would lose well-supported
deep branches below sparsely marked intermediate nodes; research 3.2 shows depth 0-10 has
only 115 of 209 nodes with three markers.)

### Does the genome have a Y?

Reuse the sex check's numbers, never recompute them. Obtain `sx` from
`_stored_stats(gn, meta.genome_summary_stats)` through `_fold_stats` when `genome_summary`
has already stored the statistics, and otherwise from `_sex_inputs_bounded(gn)`
(**D28**, below), then `chk = _sex_check(sx, None)` (recorded value
deliberately not passed; it only affects the note). Reading `_sex_check`, `inferred ==
"male"` already requires `y_calls >= Y_CALLS_MALE_MIN`, `"female"` requires `y_calls <` it,
and `None`/`"undetermined"` carry no Y information of their own, so the gate **reduces to
`chk.y_calls >= Y_CALLS_MALE_MIN`** (1,000 non-PAR chrY rows, an existing heuristic that
research 3.3 marks unverified). The spec states it that way and does not consult
`chk.inferred`. A second gate follows the placement data read (below): the in-mask floor
`Y_INMASK_CALLS_MIN`.

**The gate must not read the whole genome to decide it (D28).** `_variant_stats` is one
grouped scan over every row of `variants`, reading columns no index covers; measured on the
deployment's real genome it was **14.6 s of a 17.4 s `lineage()` call**, and reproduced here
at 14–17 s on a 10-million-row synthetic genome. It was being paid to answer two questions
about two small contigs, while the 24,625 marker lookups it guards cost about 0.1 s. So when
nothing is precomputed, `_sex_inputs_bounded(gn)` builds the same `sx` dict from bounded
queries:

- `y_calls`, `x_rows` and `x_n` are **exact**, from `count(*) … WHERE chrom IN (?,?)` with the
  PAR blocks of `_PAR_GRCH37` excluded by range, which the `(chrom, pos)` index answers
  without touching the table (chrY: 1 ms at 7,673 rows; chrX: 50 ms at 510,987).
- the genotype shares (`x_het`, `x_homalt`, `x_hap`, `a_het`, `a_homalt`) come from at most
  `SEX_SAMPLE_ROWS = 5,000` rows **per contig** (chrX non-PAR, and each of the 22 autosomes),
  because `gt` is in no index and every row of it is a row read. Below that cap the counts are
  **exact**, which covers every genotyping array and every test fixture; above it they are a
  sample. That is sound here because `_sex_check` uses them only as a *share*: the X het share
  over the autosomal het share, against thresholds 0.4 and 0.7. A male genome measures about
  0.03 either way (sampled 0.027 against exact 0.032 on the synthetic genome), so the sampling
  error is two orders of magnitude from any decision. `x_het_ratio` is reported as it is
  computed: exact when the statistics were precomputed or the contig fits in the sample, a
  sampled estimate otherwise, **and `y_check.x_het_ratio_basis` says which** - `"exact"` or
  `"sampled"`, null when there is no ratio (D29). A figure that changes meaning depending on
  whether the `genome_summary` backfill has run, with nothing in the response saying so, is
  the drift this round removes; the field costs 30 characters of the worst case and is charged
  in it. "Exact" is claimed only when it is true: the precomputed path, or a bounded path in
  which no contig reached the cap (`_gt_counts` returns the rows it read, so the caller knows).
  The ratio remains a heuristic hint, never a label, and no section decision depends on it -
  the gate is `y_calls`, which is exact in every case.
- `_looks_like_wgs`'s row-count fallback is bounded at `_WGS_MIN_VARIANTS` too
  (`count(*) FROM (SELECT 1 FROM variants LIMIT 2,000,000)`): the predicate only asks whether
  the count reaches the threshold, so the answer is identical and the work stops there. A
  genome whose `meta.total_variants` is written by the uploader never runs it at all.
- The flag is computed **once per call** and shared: `_lineage` builds one `_FunCtx`, every
  section reads `ctx.looks_wgs(gn)`, and the underlying probe runs at most once (24,637
  `looks_wgs` calls to one `_looks_like_wgs` in the profile). A test asserts that bound.

Measured end to end on a 10-million-row, 787 MB synthetic WGS-like genome with no stored
statistics (four consecutive `_lineage()` calls, page cache dropped for the file first):

| | first call (cold) | warm |
|---|---|---|
| before | 23.09 s | 17.27 / 17.84 / 20.49 s |
| after | **1.05 s** | **0.25 / 0.32 / 0.26 s** |

Identical `y_calls` (7,290) and the same placement in both. Cold profile after the fix:
`_sex_inputs_bounded` 0.33 s, `_looks_like_wgs` 0.69 s (only without `meta.total_variants`),
the Y bundle load 0.21 s.

**The precomputed path is bounded too (D30).** `_stored_stats` validated the stored statistics
with `count(*) FROM variants`, an index scan over every row, so the *fast* path carried a
full-table count: the deployment has no stored statistics today, which means the backfill
would have **introduced** the cost this round removed. `tools._row_count_matches(gn, stored)`
answers the same question - does `variants` still hold the rows the statistics were computed
from - from bounded facts, in this order:

1. `meta.total_variants`, the count the uploader writes in the same transaction as the rows:
   free, and it catches a genome reloaded under the old statistics;
2. `max(rowid)`, one b-tree seek. Rows are inserted in one sequential pass and nothing in this
   codebase deletes a variant row, so `max(rowid) == count(*)` on every genome it writes:
   equal to the stored count means unchanged, below it proves rows are missing whatever the
   ids look like;
3. otherwise - ids with gaps, or rows added - a count bounded at `stored + 1`, which decides
   exactly as the full count did, at a cost bounded by the statistics' own claim.

Measured on the same 10-million-row genome, with real stored statistics present - the state
the deploy backfill creates - as four consecutive `_lineage()` calls after dropping the page
cache for the file:

| | first call (cold) | warm |
|---|---|---|
| before (full `count(*)`) | 1.14 / 1.69 s | 0.12 / 0.17 / 0.14 s |
| after (bounded) | **0.61 s** | **0.08 / 0.10 / 0.08 s** |

The statement itself: `count(*) FROM variants` 2.020 s cold / 0.0285 s warm, plan `SCAN
variants USING COVERING INDEX idx_rsid`; `max(rowid) FROM variants` 0.011 s cold / 0.00002 s
warm, plan `SEARCH variants`. Both return 9,999,988. Same `y_calls` (7,290), same ratio
(0.032), same `x_het_ratio_basis` (`exact`) before and after.

**The one narrowing, stated**: a row count equal to the greatest rowid is accepted without
counting, so statistics stored *before* a deletion that left the greatest rowid in place are
still accepted. Distinguishing that from a dense, fresh table needs the real count, and the
real count cannot be had without reading every row - which is the cost being removed; D30's
suggested form (`count(*) FROM (SELECT 1 FROM variants LIMIT stored + 1)`) closes it but is
**not** cheaper on a fresh genome, where `stored + 1` is the whole table: measured 0.047 s for
2,000,000 of 10,000,000 rows against 0.029 s for the optimised full `count(*)`, so it is
slower per row, not faster. Deleting a row *including* the greatest rowid is still detected,
as is any added row, any changed count, and any version mismatch; an in-place `UPDATE` of a
row was invisible to the full count too. A test is named for the narrowing so it is read
rather than discovered.

A test traces every SQL statement one whole call issues and fails on a
`GROUP BY` over `variants`, on an unbounded `count(*) FROM variants`, on any statement that
neither restricts by `chrom`/`pos`/`rsid` nor bounds with `LIMIT`, and on any `SUM` over rows
without a `LIMIT`; `max(rowid)` is allowed by name, because it reads one b-tree entry rather
than the table. Since D30 that trace runs over **both** paths: a genome with nothing
precomputed and one carrying real stored statistics, the path the backfill will create.

The section is unavailable (D8: a property of the data, never of the person), after the
precedence in "Result model" (a missing/invalid bundle outranks these two), with:
- `y_calls == 0`: "No Y chromosome was detected in this data (0 non-PAR chrY calls). This
  describes the data, not the person, so no paternal haplogroup is reported."
- `0 < y_calls < Y_CALLS_MALE_MIN`: "Too few chrY calls (N non-PAR chrY calls; at least
  1,000 are used here as the sign that this data contains a Y chromosome) to establish that
  this data covers a Y, so no paternal haplogroup is reported. This describes the data, not
  the person." A chip or exome upload can land here with a real Y, so it never says "no Y
  was detected".
- If `_looks_like_wgs(gn)` is false, both texts add one sentence: "This does not look like
  whole-genome data, so a missing Y signal may reflect what was tested." (The wording
  otherwise does not change.)

The reason, caveats and notes of the whole paternal section, and the entire serialized
section, **never** contain the words male, female, man, woman, sex or gender (case
insensitive, as whole words). `y_check` carries
`y_detected`, `y_calls`, `y_calls_min`, `x_het_ratio` and `x_het_ratio_basis` only; the
raw `SexCheck.inferred`
is not emitted. A test serialises the whole paternal section (every key and value, for the
no-Y, too-few and available cases) and asserts the forbidden words are absent.

**In-mask floor (named constant `Y_INMASK_CALLS_MIN = 20`, an unvalidated heuristic).** After
the per-marker read, let `nonhet_calls_in_mask` be the number of distinct positions inside
the callable mask that have at least one non-heterozygous, PASS-or-null chrY row (hom-alt or
haploid, any alt, whether or not it matches a bundle marker). If it is below the constant
the section is unavailable: "Too few usable Y calls inside the well-covered Y regions
(N; at least 20 are needed) to name a haplogroup from this data. Without them the result
would reflect only the reference genome, which is itself on one Y lineage." This stops a
genome that passes the 1,000-row gate on het/outside-mask rows from being walked down the
reference's own lineage by assumed markers alone. The count is in `stats`.

### Observed state per marker

One batch read instead of one query per marker: for each of the 42 mask intervals,
`SELECT rsid, chrom, pos, ref, alt, gt, filter, dp, gq FROM variants WHERE chrom IN
('chrY','Y') AND pos BETWEEN ? AND ?` (indexed on `(chrom, pos)`), grouped by position.
Markers outside the mask are never looked up, so a call there cannot influence the result.

For a marker with rows at its `pos` (all rows at the position considered together):

- Row filter: only rows for which `_row_passes_filter` (the single predicate defined in the
  mtDNA step 1: NULL, empty, `.` or `PASS`) is true are usable. A site whose rows all fail
  the filter is `no_call` (the caller saw something; no reference is assumed), counted in
  `stats.no_call_rows` (unit: sites, see "Counter units" below).
- Rows failing `_low_confidence` are **used** (as in the mtDNA step) and counted in
  `stats.low_confidence_rows`; the section caveat says so when non-zero.

Precedence for a marker's position, applied to the **usable** rows at it, first match wins
(rows at the position are never judged one at a time):

0. **A called deletion spans the marker base (D24).** A usable row at an earlier position
   whose `ref` covers the marker position and whose ALT is called (`genotypes.replaced_span`,
   the span rule every tool shares, mcp.spec.md section 7.2; it includes multi-base
   replacements) says the reference base is not there, so it cannot be an assumed reference:
   the marker is `no_call`, counted in `stats.no_call_rows` (a site the caller spoke about).
   Reporting `high` confidence for "I or one of its sub-branches" when every defining call was
   deleted is not acceptable at any incidence, and the fix is cheap. The spans are collected
   once from the batch-read rows (`_y_deleted_spans`) and merged into disjoint intervals; the
   rule applies only in the no-row case (1) — a marker that has rows of its own is judged by
   those rows. **Limit, stated plainly:** only deletions anchored inside the callable mask are
   seen, because the batch read is per mask interval; a deletion anchored before an interval's
   first base and reaching into it is not detected.
1. **No row at all** (not even a filtered one): the assumed-reference rule below.
2. Rows exist but none is usable: `no_call`.
3. Any usable row heterozygous or with two different alleles (`0/1`, `1/0`, `1/2`):
   **ignored** (one Y copy outside the PAR, so this is a diploid-caller artefact; research
   3.3); the site counts once in `stats.heterozygous_sites_ignored` (see "Counter units"); the marker is
   `no_call`.
4. Any usable row with `_gt_alleles` returning `None` (`./.`, missing, out-of-range index) or
   genotype `0/0`: the caller said something at this site, so the marker is `no_call`,
   counted in `stats.no_call_rows`; it does **not** fall to the assumed-reference rule.
5. Any usable row that is not a plain SNV (indel, MNV or spanning-deletion row, i.e. `len(ref)
   != 1` or `len(alt) != 1` or `alt` containing `*`), **including a hom-alt anchored indel
   whose anchor base is the marker position** (e.g. `ref A, alt AT` at the marker), or any
   SNV row whose `ref` differs from `marker.ref`, or whose `alt` is neither `anc` nor `der`:
   `no_call`. This deliberately voids an otherwise clean SNV call, and an
   assumed-reference call, at that site: a haplotype that carries an indel at the site is not
   shown to carry the bundle's base, and losing one marker is cheaper than a wrong one.
   Counted in `stats.no_call_rows`.
6. Otherwise every usable row is a hom-alt (or haploid) SNV with `ref == marker.ref`. If
   exactly one distinct alt allele is present (duplicate identical rows count once): `alt ==
   der` -> `derived` (called); `alt == anc` -> `ancestral` (called). Two different alts ->
   `no_call`.

- The assumed-reference rule (precedence 1, D5): If the genome
  has a `callable_regions` table, the track decides: status `callable` at the site (check both
  `Y` and `chrY` spellings as `_determine_genotype` does) -> the observed base is
  `marker.ref`; any other outcome -> `no_call`.
  **The track is read in bulk (D17).** One indexed probe per marker is not a slow path but a
  failure against the stream's own budget: measured on the shipped bundle (24,625 markers),
  one `lineage()` call took 20.35 s with a 20,000-interval track and 241.84 s with a
  200,000-interval one (0.10 s with no track at all), and 42.98 s / 531.93 s respectively
  without the index `build_callable_regions.py` creates. Instead `_y_track(gn, mask)` reads,
  **once per contig spelling**, every `callable_regions` row overlapping the mask's span, and
  keeps two merged interval lists per spelling (the union of `callable` intervals and the union
  of all of them). `_y_track_status(track, pos)` then answers in memory, in the spelling order
  `_callable_status` tries (`Y` before `chrY`) and with the same preference for a `callable`
  interval where several overlap, so the answer is identical to the per-site probe's: measured
  0.18 s and 0.76 s for the same two tracks (0.23 s / 1.09 s unindexed), with the same
  placement (I1 in all eight runs) and the same `assumed_reference` count (24,291 and 23,882),
  so the speed costs nothing in answers. A test traces the connection and asserts
  that at most one `callable_regions` query per contig spelling is issued, however many
  markers the bundle holds, and a second test compares `_y_track_status` with
  `tools._callable_status` site by site. With no track, if `_looks_like_wgs(gn)` the
  observed base is `marker.ref`; otherwise `no_call` (nothing is inferred). An observed base
  from this rule is classified `derived` if equal to `der`, `ancestral` if equal to `anc`,
  and is counted in `assumed_reference` (per step and in total) and as **assumed**, never as
  called. The section's caveats state once that markers with no stored row were assumed to
  match the reference genome (the reference Y carries derived alleles along its own lineage,
  so a missing row can mean derived), that this is an assumption, and which rule applied
  (track or whole-genome-like).

Each derived/ancestral marker therefore carries `called` or `assumed`; `YStep.derived_called`
and `derived_assumed` and `support` (result node and whole path) report the split.

### Counter units

- `stats.heterozygous_sites_ignored`: the number of distinct in-mask positions (from the batch
  read, whether or not a bundle marker sits there) with at least one usable heterozygous or
  two-allele row. Each position counts once. Heterozygous sites at marker positions are the
  subset that make a marker `no_call` (rule 3).
- `stats.no_call_rows`: despite the name, the unit is **sites** (positions), not rows: each
  position counts once however many rows it has, for rules 2, 4 and 5 (rule 3 is counted only
  in the heterozygous counter, not here). The name is kept for the schema; the field
  description says "sites".
- `stats.no_call` counts **markers** whose state is `no_call` from any cause: het (rule 3),
  rules 2/4/5, two different alts (rule 6), and the not-WGS-like no-row case. Several markers
  can share a position, so `no_call` need not equal the sum of the site counters.

### Placement

1. Compute for every node `d` (derived markers), `a` (ancestral), `n` (no-call).
2. Start at the root. At each step the candidate set is built from the current node's
   children `c`: if `c.d >= 1` and `c.d > c.a`, `c` is a candidate; else if `c.d == 0` and
   `c.a == 0` (**transparent**: no marker on it has an observed state, because it has no
   markers, or all are `no_call`) it is replaced by its own children, recursively, so a
   deeper node below a zero-marker or all-no-call node is reachable; any other child
   (`a >= 1` with `d <= a`) is a dead end and contributes nothing. Descend into the candidate
   with the largest `d − a`, ties by larger `d`, then by name; the transparent nodes passed
   through join the **walked path** (as nodes, with their `no_call_count`; the walked path is
   the full root-to-deepest-descent node list, including transparent nodes and any nodes below
   the eventual result). Stop when no candidate exists.
   The look-through is the single mechanism; the bundle is **not** collapsed at build time
   (non-reportable nodes stay as specified under pruning). A transparent node alone never
   becomes the result.
3. The result is the deepest *reportable* node on the walked path with `d >= Y_MIN_DERIVED`
   (2 independent derived markers) and `a <= y_allowed_ancestral(d, a)`, where

   ```
   y_allowed_ancestral(d, a, denom=Y_ANCESTRAL_DENOM) = max(Y_MAX_ANCESTRAL, (d + a) // denom)
   ```

   with `Y_MAX_ANCESTRAL = 0` and `Y_ANCESTRAL_DENOM = 20`: **a node may carry one ancestral
   marker per twenty markers that have a state at all** (D15). An absolute ceiling of zero
   rejected exactly the best-supported nodes — see "Error-rate sweep" below — because a node
   with 164 derived markers against 4 ancestral is better evidence than a three-marker node
   with 3 against 0, and the output has to say so. A node with fewer than 20 stated markers
   still needs `a == 0`, so the floor for thin nodes is unchanged. `d` counts called
   and assumed markers alike, and `support` records which. If the result node's derived
   markers are all assumed (`support.result_called == 0`), `confidence` is forced to `low`
   and a caveat says the placement rests on markers assumed from the reference genome, not on
   any observed call. If no node qualifies the section is unavailable, with a reason that
   names the rule and the counts it was applied to (`_paternal_reason_unsupported`): the
   thresholds, then the derived and ancestral marker totals read in this genome and the
   totals on the branches the walk followed. The old text ("no Y-chromosome marker in the
   bundled tree was supported strongly enough") claimed an absence that its own counts
   contradicted — the review saw it on a path holding about 160 derived markers — and a
   refusal may never do that (D15).
3a. **At least one observed derived call on the result path (`Y_MIN_PATH_CALLED = 1`, D18).**
   Even with the in-mask floor met, a placement whose every supporting marker was assumed from
   the reference genome is the reference's own lineage read back: the review produced
   `available: true` and "R-L151 or one of its sub-branches" from a genome with no marker
   observed at all. The reference places at R-L151, so **every** marker from the root down to
   it has `ref == der` and can never be observed in a stored row — which is why the hom-alt
   in-mask floor does not catch this case (those calls can all sit at non-marker positions).
   If `support.path_called == 0` the section is unavailable, with
   `_paternal_reason_no_observed_call`: how many supporting markers were assumed, how many
   bundled markers had no usable call, and the floor's own sentence that without an observed
   call the result would reflect only the reference genome, which is itself on one Y lineage.
   `stats` and the caveats computed so far are kept.
4. The **result path** is the walked path truncated at the result node (root to result
   inclusive). The emitted `path` is the result path with **only nodes that have zero markers
   in the bundle omitted** (such a node has `d = a = n = 0` and cannot contribute to any
   total). A node whose markers are all `no_call` **is** emitted (it has bundle markers; its
   `derived_count`/`ancestral_count` are 0 and `no_call_count` is its marker count). Nodes
   below the result on the walked path are not emitted. The result rule (step 3), the
   confidence totals, `support.path_*` and `conflicting_markers` are all computed over the
   result path (equivalently over the emitted path, since the omitted nodes contribute
   nothing; step 3's "deepest reportable node" search runs over the whole walked path). Each
   `YStep` has the derived markers seen (names, at most 5), counts, and the `no_call_count`.
   `conflicting_markers` lists every ancestral call on a node of the result path, capped at
   `Y_LIST_MAX = 50` with the full count in `conflicting_markers_total`, with the node name
   and position.
5. The label is the literal string `"{haplogroup} or one of its sub-branches"`; the tool never
   names a leaf.

### Confidence band

Named constants `Y_CONF_HIGH_DERIVED = 3`, `Y_CONF_HIGH_TOTAL_DERIVED = 10`,
`Y_CONF_LOW_TOTAL_DERIVED = 4`, and — proportional, as D15 requires — the denominators
`Y_CONF_HIGH_ANCESTRAL_DENOM = 50` and `Y_CONF_LOW_ANCESTRAL_DENOM = 10`, used through the
same `y_allowed_ancestral`. With `path_d` the derived markers on the result path and
`path_a = len(conflicting_markers)`:

- `low`: `path_a > y_allowed_ancestral(path_d, path_a, 10)` (more than one conflicting marker
  in ten on the path) or `path_d < 4`;
- `high`: the result node has `d >= 3`, `path_a <= y_allowed_ancestral(path_d, path_a, 50)`
  (at most one in fifty) and `path_d >= 10`;
- otherwise `moderate`.

An absolute "more than one conflicting marker is `low`" put 207 of 211 simulated genomes in
`low` at a 2% marker error rate (see the sweep below): a long path collects a few contradicting
calls however good it is, so an absolute count measures path length, not quality. The two
denominators are chosen so the rules cannot disagree with each other: the result rule's own
1-in-20 keeps the **reported** node's ancestral share below the band's 1-in-10, so the tool can
never name a node whose own markers would put it in `low`. Conflicts that do reach `low` are
therefore conflicts on nodes the walk passed through. Documented as unvalidated
heuristics; the caveat says depth is limited by what the bundled marker set and this
genome's coverage can show.

**When the branch below the result is empty (D26).** If the bundle holds no marker strictly
below the result node (`_markers_below`), the caveats gain one sentence saying so: no narrower
branch could have been named from this bundle however well the genome was read, which is a
limit of the marker set and not a statement about the person. Telling an M-haplogroup genome
"K or one of its sub-branches" is true but unhelpful without it — the 1000 Genomes Y call set
has no M samples, so D3 confirms none of M's markers and the bundle stops at K. The condition
is exact: when the walk went below the result, markers below it exist by construction, so the
sentence can only appear where it is true.

### Error-rate sweep (D15, measured)

The review's sweep, re-run on the shipped bundle (24,625 markers, 1,469 reportable nodes) for
a sample of 211 true reportable nodes, one synthetic genome each, the same genomes before and
after. A genome for true node N has every bundled marker on the root-to-N path derived and
every other marker ancestral, then each marker's state flipped with probability p. Counts are
`exact / ancestor / unavailable` placements and the confidence-band histogram:

| p | rule | exact | ancestor | unavailable | bands |
|---|---|---|---|---|---|
| 0.5% | before, `a == 0` | 188 | 23 | 0 | 10 high, 33 moderate, 168 low |
| 0.5% | after, `a <= (d+a)//20` | 193 | 18 | 0 | 210 high, 1 moderate, 0 low |
| 2% | before, `a == 0` | 141 | 70 | 0 | 2 high, 1 moderate, 208 low |
| 2% | after, `a <= (d+a)//20` | 156 | 55 | 0 | 112 high, 99 moderate, 0 low |

Second genome model, a variant-only upload (only the markers the person carries have a stored
row, so every off-path marker is a `no_call`), same sample:

| p | rule | exact | ancestor | unavailable | bands |
|---|---|---|---|---|---|
| 0.5% | before | 190 | 21 | 0 | 7 high, 23 moderate, 181 low |
| 0.5% | after | 198 | 13 | 0 | 210 high, 1 moderate, 0 low |
| 2% | before | 139 | 71 | 1 | 1 high, 2 moderate, 207 low |
| 2% | after | 157 | 53 | 1 | 109 high, 101 moderate, 0 low |

The decision's own example, a genome truly on E-M2 (164 bundled markers on that node), 200
seeds: at p = 2% the absolute rule reached E-M2 in **14** of 200 runs (144 stopped at E-V38,
37 collapsed to A1b/A1 near the root); the proportional rule reaches it in **194** of 200. At
p = 0.5%: 92 of 200 before, 200 of 200 after.

**Why 1 in 20 and not looser.** Measured alternatives at p = 2% give 169 exact (`//10`) and
174 (`//5`) in the first model. Neither buys safety: in this model and in a correlated-error
model (a contiguous block of 5%, 10% or 20% of the marker list flipped, simulating a
mis-mapped segment) **no** tolerance ever produced a wrong branch — the walk's own `d > a`
candidate rule prevents that, and the result rule only decides how deep on an already-correct
path to stop. What a looser tolerance does buy is reporting a node more of whose own defining
markers contradict it, and at 1 in 5 the result rule would accept nodes that the confidence
band itself calls `low`. 1 in 20 is 2.5x the 2% error rate it has to absorb and stays strictly
inside the band's 1-in-10, so the two rules agree by construction. The sweep is not shipped as
a test (it needs a few minutes on the real bundle); the thresholds it chose are asserted
directly by unit tests on `y_allowed_ancestral` and on both bands.

## Section 3: archaic heritage

### Data: `mcp_server/archaic_panel.json` (schema and loader owned here, content delivered)

```
{ "schema_version": 1, "panel_version": "<tag>", "build": "GRCh37",
  "items": [ <item>, ... ] }
```

Item (all required unless marked optional):

| key | rule |
|---|---|
| `id` | slug `^[a-z][a-z0-9_]{2,40}$`, unique |
| `title` | 1-80 chars, a noun phrase |
| `source` | `neanderthal`, `denisovan` or `archaic_unspecified` |
| `gene` | optional non-empty string, display only |
| `snps` | non-empty list, in priority order; each `{rsid, chrom, pos, ref, alt, strand, archaic_allele}` |
| `sentence` | one plain sentence ending `.`, 1-240 chars: what the haplotype is or does |
| `frequency` | `{AFR, AMR, EAS, EUR, SAS}` each float in [0,1]: frequency of the archaic allele of the **first** snp in that superpopulation |
| `informative_populations` | non-empty unique list of superpopulation codes where the allele is evidence of introgression (for an allele that is also common in Africa, the non-African codes only) |
| `evidence` | `{archaic_origin: strong\|moderate\|contested, phenotype: strong\|moderate\|weak\|none, pmids: [digit strings, non-empty, unique]}` |
| `caveats` | non-empty list of at most 5 non-empty strings, each at most 200 chars |
| `curator_note` | optional, maintainers only, never emitted |

`snps` has at most 6 entries and `pmids` at most 8 (size bound, see "Response size bound").
`snps[*]`: `rsid ^rs[0-9]+$`; `chrom` `1`..`22` without prefix; `pos` positive int
(GRCh37); `ref`, `alt` single bases A/C/G/T, different, plus strand; `strand` the literal
`"+"`; `archaic_allele` the literal `"ref"` or `"alt"` (the panel states which allele is the
archaic one, because it can be the GRCh37 reference base; research 4.2). Panel level: ids
unique, `(chrom,pos)` unique across all snps of all items, `build == "GRCh37"`. **An item is
one haplotype, however many tag SNPs it lists**; this is how "haplotypes count once" is
enforced (the three SCN9A substitutions and the two chr3 COVID tags are each one item). A
malformed item is skipped with a reason token and mentioned in `notes`; an unreadable,
invalid or missing file makes the section unavailable ("the archaic-allele panel is not
available on this server"), never a crash; never raises at import; cached; reset hook for
tests. `contested` origin items are emitted with that grade and an added caveat; excluding
them is the orchestrator's panel decision (D6), not the loader's.

### Determination

- Population: resolved at tool level (see Tool-level behaviour) and read from the context;
  when `None`, a note says frequencies and the informative-population check are omitted.
- `_FunCtx.ref_freq` is **deliberately left empty**: its role in `_determine_genotype` is
  the genotype-frequency plausibility check for fun-traits, whose panel frequencies are of the
  `(ref;ref)` genotype; the archaic panel's `frequency` is the frequency of the archaic allele,
  a different quantity, so populating it would misfire. The `implausible_reference` reason
  therefore cannot occur here, and a test asserts it never appears in archaic output.
- For each item, in snp order, `_determine_genotype(gn, {"id": f"{item.id}:{rsid}",
  "snp": snp}, _FunCtx())` (one shared `_FunCtx` per call). `cls` maps to copies of the
  archaic allele: `archaic_allele == "alt"`: `hom_ref 0`, `het 1`, `hom_alt 2`;
  `archaic_allele == "ref"`: `hom_ref 2`, `het 1`, `hom_alt 0`. This is the
  reference-is-archaic inversion: a missing row on a WGS-like genome (assumed reference) means
  two copies for such an item, labelled as an assumption.
- `copies` comes from one tag, so a haplotype yields one number, chosen by `_archaic_decide`
  (D16: **a called tag outranks an assumed one**):
  - the first determined snp in priority order whose genotype is **observed** (a stored row) or
    **coverage-confirmed** decides;
  - if the panel's first determined snp would be an **assumed reference** and any observed or
    coverage-confirmed tag implies a different copy number, the item reports
    `determined: false`, `copies: null`, `status = _ARCH_TAG_CONFLICT_STATUS` ("Not determined:
    the tag variants of this haplotype do not agree in this genome.") and
    `reason = _ARCH_TAG_CONFLICT_REASON` — never a carrier status in either direction;
  - otherwise (every determined tag assumed, and they agree) the first determined tag decides,
    as before.

  Reporting "You do not carry the Neanderthal-origin allele (inferred from no variant being
  recorded at this site)" while a tag SNP in near-perfect linkage carries an observed `1/1`
  call is a confident denial of an observed fact, the worst error this tool can make, and the
  absence of a row is the weakest evidence in the tool. Every snp's own result is still listed
  in `tag_snps`; if two determined snps imply different copy numbers, `tags_disagree` is true
  and a caveat says the tags disagree (recombination or a tag that is not perfectly linked)
  and — where a carrier status is still reported — that the first tag decides. The two new
  strings are charged to the worst-case accounting only for items with more than one snp, the
  only items that can receive them (D12's rule).
- `basis`: `called` (a stored row), `coverage_confirmed` (track says callable),
  `assumed_reference` (`_Geno.assumed`). If no snp is determined: `determined: false`,
  `copies: null`, `reason` the first snp's `_Geno.reason` mapped to a plain sentence; `status` is the fixed
  string "Not determined: this site could not be read in this genome." (the reason carries
  the specific cause); the item is still listed (nothing silently dropped).
- `status` text built by code from copies and source, never free text from the panel:
  0 -> "You do not carry the archaic-origin allele."; 1 -> "You carry one copy of the
  archaic-origin allele."; 2 -> "You carry two copies of the archaic-origin allele."
  (`archaic_origin` words such as "Neanderthal" come from `source`, e.g. "the
  Neanderthal-origin allele"). Assumed items append "(inferred from no variant being
  recorded at this site)".
- `allele_frequency`: `frequency[population]` of the first snp's archaic allele;
  `informative_in_population` is `population in informative_populations`. When `False`, a
  caveat is added (D13): "For this population the item says little: the link between this
  allele and archaic ancestry, and the associations described, were established in other
  populations."
- No aggregate anywhere: no total copies, no percentage, no "N of M" (D6); a test walks the
  serialized output for the keys/words `percent`, `%`, `total_copies`, `of_`/"of N" patterns
  in the archaic section.
- Item `caveats` always include the panel's caveats first; the section `caveats` add one
  sentence that these are specific alleles on single haplotypes and say nothing about the
  proportion of a genome that is archaic.

## Section 4: finer ancestry

Filled by S4b: see `specs/finer-ancestry/spec.md`, which owns the rule, the fields, the
wording and the accuracy figures. Here only the hook is fixed: `_section_finer_ancestry(gn,
ctx)` takes the genome connection and the tool context, passes the two genome facts the
section needs (`looks_wgs`, `has_track`) to `finer_ancestry.compute()`, and turns the
returned fields into `FinerAncestrySection`. It reads its panel path only through
`config.finer_ancestry_db_path()`, and with no panel installed the section is
`available: false` with that reason, all detail fields null/empty (D7/D14).

## Tool-level behaviour

- `notes`: panel skips, population-inference failure, any section failure summarised in
  one line each; never empty explanations.
- Population is resolved at **tool level**, once, before the sections run (so
  `LineageOut.population` and `population_source` are set even when the archaic section fails
  or its panel is missing): caller value if given (`"caller"`), else `_infer_ancestry()`
  inside `try/except` (`"inferred"` when its `superpopulation` is not `None`), else `None`
  with a note. The archaic section receives the resolved value through the per-call context.
- `next` (at most 3, never failing the tool, in this order; each entry is a real tool call
  string and each helper call is wrapped so that an exception drops the entry):
  1. `"infer_ancestry()"` iff `population_source != "caller"` **and** `_has_pop_freq()` is
     true (the population was not given by the caller and the inference is available to run
     or re-run). It is not conditioned on whether the archaic section ran.
  2. `"genome_summary()"` iff `paternal.y_check` is present and `y_check.y_detected` is false
     (it shows the numbers), whatever the section's own reason.
  3. `"discover(lens='fun')"` iff `_load_panel().traits` is non-empty.
- Order of work: open the genome; run the four sections (exceptions isolated); assemble.
  Sections do not share mutable state except the read-only connection and the per-call
  context.
- Performance budget (informational, measured once by the implementer on a synthetic 5M-row
  fixture is not required): the mtDNA scoring is 5,435 set operations after a cached
  one-time tree load; the Y read is at most 42 indexed range queries plus at most a few
  thousand indexed coverage probes only when a track exists; the sex check uses the stored
  stats in the common case.

## Build script: `build_lineage_data.py` (repo root, development time)

Style as `build_pop_freq.py`/`build_genome_summary.py`: argparse, idempotent (same inputs
give byte-identical outputs: sorted keys, fixed separators), prints what it did, exit codes
0 success, 1 failure of a source/filter/validation, 2 usage error. Requires
`--download-dir` (must exist or be creatable; **refused if inside the repository**); downloads
only with `--download` (otherwise reads what is already there and exits 1 with a message
naming the missing file). The tool at run time never imports it and never downloads
anything. All source choices (URLs, pinned versions, expected sha256 values, licence strings)
live in one `SOURCES` table at the top, so the owner can swap a source (D3).

Outputs: `mcp_server/lineage_mt.json`, `mcp_server/lineage_y.json`, each with a
`provenance` object: per source `{name, url, version, sha256, licence,
licence_note, records_in, records_out}` (no retrieval timestamp: it would differ on every
run and break byte-identical output; the retrieval date, if wanted, is a fixed string in the
`SOURCES` table, edited by hand when a source is re-pinned), plus the counts below and the script's git-less
version string. `mcp_server/LINEAGE_DATA.md` is hand-written once and checked in (the
script verifies that every source it lists in provenance is named in that file and fails
with exit 1 otherwise, so the two cannot drift).

**mtDNA part.** Fetch the `phylotree-rcrs` 17.3 release zip (pinned URL in research 2.1);
read `tree.xml`, `weights.txt`, `rules.csv`, `tree.yaml` (hotspots), `rcrs.fasta`. Convert
to the compact schema above. Checks (exit 1 on failure, numbers printed): 5,435 nodes, 13,384
polys, root `H2a2a1`, rcrs length 16,569, every rule token and weight key well-formed, the
number of rules (112) and ignored tokens (13) as researched; the six common rCRS
polymorphisms (263G 750G 1438G 4769G 8860G 15326G) present on the H path. Further checks,
in this order, after insertion normalisation:
- **Back-mutations.** Count `!` tokens (research measured 386 polys with a `!` suffix; the
  original PhyloTree has 69 `!!` tokens), `!!` tokens, and **unmatched `!` tokens** (an `X!`
  with no plain `X` (or `X!!`) earlier on its root-to-node path). Record all three counts in
  provenance and print them. Exit 1 if any unmatched `!` exists, or any token has a `!` form
  the loader does not define (anything other than a single `!` or `!!` suffix); the implementer
  stops and reports it, with the offending tokens, rather than guessing semantics. (If the
  measured `!` form turns out to name the reverted-to base rather than the cancelled
  mutation, this check is what exposes it.) `!!` tokens are expected and are kept, with the
  loader semantics above.
- **Ignored tokens in the tree.** Remove from every node's polys (after the check above, with
  or without `!`/`!!` suffix) and from `weights` any token in `ignored` or at an
  `ignored_positions` position, so a tree poly can never be permanently `missing_expected`.
  Print and record the number of polys and weight rows removed; then assert none remain.
- **Expansion visibility.** Print and record the weight-row, tree-poly, rule-token and
  ignored-token expansion counts and the weight-collision count (see "Weights of expanded
  tokens"). The 5,435 / 13,384 counts above are measured **before** expansion and filtering;
  the post-expansion poly count is recorded separately.

**Y part (D3, D4).**
1. Tree and names: YFull `current_tree.json` at the pinned version (14.06.0 per research;
   the script records the exact version and sha256); node names, parent links, SNP names and
   aliases per node.
2. Positions and alleles: YBrowse `snps_hg19.csv` (the CSV, not the VCF; research 3.2),
   SNV rows only. Join to YFull SNP names on **every alias** (research pitfall 8).
3. Callable mask: Poznik `chrY_callable_regions.20130802.bed`; verify its sha256
   (`f065040f...7f6bfd`) and 42 intervals, convert 0-based half-open to 1-based inclusive.
4. Confirmation: Poznik `1000Y.Supplementary.Data.File.20160224.tar.gz`. **The source's own
   compatibility flag and ancestral-allele list are honoured (D21).** Column 5 of
   `snps.unpolarized.{GROUP}.txt` is, per the package's `0.README.txt`, "Dot (.) if compatible,
   otherwise x", and the same README adds that assignments are made to *unrooted* subtrees and
   that root-splitting SNPs are assigned "regardless of polarity". The reader therefore
   (a) **reads only `.` rows** — 4,425 of the 84,682 rows are `x`, and a row the source marks
   incompatible with its own tree confirms nothing — and (b) tier A additionally requires
   `snps.global.ancestral.alleles.txt` to give the same ancestral allele
   (`ancestral[pos] == anc`), without which the *derived* allele is not confirmed by Poznik at
   all. Before this, 295 shipped markers rested on an `x` row and 42 had a global ancestral
   allele of `.`, which `LINEAGE_DATA.md` nevertheless described as Poznik-confirmed. A branch
   row that agrees on the alleles but whose polarity the ancestral list does not confirm is
   dropped as `poznik_polarity_unconfirmed`. A position whose only branch rows were `x` has, as
   far as the build is concerned, **no branch row**: tier B may still confirm it, because tier
   B's two facts (the GRCh37 base is one of the two alleles; Poznik's global ancestral list
   gives the same ancestral allele) are independent of the branch assignment the `x` flags.
   An `x` row is neither confirmation nor contradiction. A marker enters the
   bundle only if (A, `confirmed_by: "poznik_branch"`) its position, ancestral and derived
   allele all appear in a compatible `snps.unpolarized.*.txt` row, agree with the YBrowse
   record and agree with the global ancestral allele, or
   (B, `"poznik_ancestral+reference"`) **applies only when Poznik has no branch row
   (no `snps.unpolarized.*.txt` row) at the position**, the GRCh37 base (from Ensembl release-75
   `Homo_sapiens.GRCh37.75.dna.chromosome.Y.fa.gz`, uppercased) equals one of the YBrowse
   alleles and `snps.global.ancestral.alleles.txt` lists the position with an ancestral allele
   equal to the YBrowse `allele_anc`. What tier B confirms: the **ancestral** allele
   (Poznik's list) and that the reference base is one of the two alleles; the **derived**
   allele is confirmed only as "the other allele of a site whose ancestral allele and
   reference base are independently confirmed", and the bundle records that weaker basis in
   `confirmed_by`. A marker whose position has a Poznik branch row that disagrees with
   YBrowse (pos, anc or der) fails A and is dropped as `poznik_disagrees`, never passed to B. ISOGG, yhaplo and the YBrowse hg19 VCF are not read.
5. Filters, applied in this order, each with its dropped count printed and recorded in
   provenance: `no_ybrowse_record`; `ambiguous_alias_or_position` (one name at several
   positions, or one position with conflicting alleles); `not_snv`; `outside_mask`;
   `reference_base_matches_neither_allele`; `poznik_disagrees` (a compatible Poznik branch row exists at the position and contradicts YBrowse);
   `poznik_polarity_unconfirmed` (D21: the branch row agrees but the global ancestral-allele
   list does not confirm which allele is ancestral);
   `not_confirmed` (neither A nor B, no compatible Poznik row);
   `reference_path_inconsistent` (see next point); `node_too_thin` (markers lost because their
   node and subtree were pruned by D4).
6. Reference-path consistency: treat the GRCh37 reference as a sample (observed = `ref` at
   every surviving marker), run the placement of Section 2, and drop each marker on the
   resulting path for which the reference shows the ancestral allele (the research's M173
   anomaly). The script prints the node the reference places at (expected on the R1b line).
7. Pruning per D4 (as specified in Section 2), then write. Compute `max_path_steps` (the
   largest number of emitted `YStep`s on any root-to-reportable-node path) into provenance;
   exit 1 if `max_path_steps * 212 > 10,600` (see "Response size bound").

The script prints and records: node and marker counts (mt: nodes, polys, weights, rules;
Y: nodes, reportable nodes, markers, by `confirmed_by`), file sizes in bytes, the per-filter
drop counts, and the **cross-check agreement rate**: among candidate Y markers inside the mask
that have a Poznik position entry, the fraction for which pos, anc and der all agree with
YBrowse, and separately the fraction of all in-mask candidates confirmed by A or B. Downloads
go under the given directory in the scratchpad (never in the repo); the implementer deletes
files over 5 MB afterwards. The script is run once for real; the hand-back reports the numbers
above. Named constants in the script: `Y_BUILD_MIN_REPORTABLE_NODES = 100`,
`Y_BUILD_MIN_MARKERS = 600` (unvalidated; chosen so that research 3.2's 115 of 209 nodes at
depth 0-10 with three markers is comfortably cleared, and reported with the actual counts),
`Y_BUNDLE_MAX_BYTES = 4,000,000` (D10: a guard that must not trigger on the pinned
sources; `size_pruned` is reported and must be 0). After filtering and pruning, if reportable nodes or
markers fall below its minimum the script exits 1 and writes no `lineage_y.json`. If the
file exceeds `Y_BUNDLE_MAX_BYTES` the script applies one defined extra pruning step, removing
whole reportable leaf nodes (those with no reportable descendant) in ascending marker-count
order, then re-prunes pass-through nodes, until it fits or a minimum above would be crossed
(then exit 1); the dropped count is recorded as `size_pruned`. If the Y bundle cannot be built
(a source unreachable or the above exit 1), the stream reports that and ships an
unavailable-with-reason Y section rather than a thin tree presented as a result (the loader
treats a missing/invalid `lineage_y.json` exactly like a missing panel). In that case no
`lineage_y.json` exists and the shipped-file test is replaced by one asserting the paternal
section returns the bundle reason (with `y_check` populated); every other Y test uses the
miniature bundle and is unaffected. If the mtDNA bundle cannot be built, the stream stops and
reports: the real-tree and 20-profile agreement tests cannot exist without it, and no
degraded maternal section is shipped.

## `mcp_server/LINEAGE_DATA.md`

Checked-in notice, one heading per bundled file, each with: source name, URL, version/date,
sha256 of the source file(s), licence text as quoted in research 6, what we changed
(re-rooting is HaploGrep's, pruning and filtering are ours), counts, and the required
attribution/citation:

- `lineage_mt.json`: PhyloTree Build 17 (van Oven & Kayser 2009, Hum Mutat 30:E386, doi
  10.1002/humu.20921; van Oven 2015, FSI Genetics Suppl 5) as repackaged by HaploGrep's
  `phylotree-rcrs-17` 17.3 under the MIT notice ("Copyright (c) 2022 Institute of Genetic
  Epidemiology", reproduced in full), HaploGrep 2 (Weissensteiner et al. 2016, PMID
  27084951). States plainly, as D1 requires, that **PhyloTree itself publishes no licence
  statement** and that redistribution rests on HaploGrep's MIT package.
- `lineage_y.json`: YFull YTree (CC BY 4.0, attribution, version), YBrowse positions with the
  licence situation recorded as found (VCF header "CC-BY-SA Thomas Krahn (2016)"; a
  third-party site's claim that YBrowse retains full rights) and a note that the owner can swap
  the source, Poznik et al. 2013 (callable mask) and 2016 (PMID 27111036) from the 1000
  Genomes data under IGSR's citation terms, Ensembl GRCh37 reference. Records that ISOGG,
  yhaplo and the YBrowse hg19 VCF are deliberately not used and why. Notes that the repository
  has no LICENSE file and that the derived marker table carries the share-alike obligation of
  its YBrowse inputs.
- `archaic_panel.json`: points to the panel's own `evidence.pmids` and the verification record;
  states the content is orchestrator-delivered and independently verified (D6).
- A "how to regenerate" paragraph (`build_lineage_data.py --download-dir ... --download`).

## `specs/mcp.spec.md`

Add one subsection at the end of section 8 (own section only): tool name, signature, the
four-section result with their `available`/`reason` contract, data files and their regeneration
script, the degradation rules, and a pointer to this spec. After implementation this spec is
copied to `specs/implemented/lineage.spec.md` per repo practice (orchestrator's step).

## Error handling and degradation summary

| Situation | Result |
|---|---|
| no genome database | standard `ErrorOut` (NotFound) |
| invalid `population` | `GenoscopeError` listing the five codes |
| no chrM rows | maternal unavailable, plain reason |
| chrM rows exist but all fail the filter | maternal unavailable, own "failed the quality filter" reason |
| chrM row with `pos` outside 1..16569 | counts as a REF mismatch (not an exception) |
| paternal bundle missing and no Y detected | bundle reason wins; `y_check` still populated |
| list truncated at its cap | `*_total` field plus a "showing N of M" caveat |
| archaic panel over the size budget | items beyond the budget skipped, ids named in `notes` |
| result still over budget after the shrink loop | `ErrorOut(error_type="response_too_large")` (D22) |
| sparse upload lacking measured chrM coverage or explicit evidence of unreliable coverage at a weighted chrM marker | maternal confidence capped at `low` plus a caveat (D20) |
| no positively weighted mutation supports the highest-scoring maternal branch | maternal unavailable, no label |
| a called deletion spans a Y marker base | marker `no_call`, never an assumed reference (D24) |
| no observed derived call on the result path | paternal unavailable, reference-lineage wording (D18) |
| the bundle has no marker below the result node | caveat naming that limit of the marker set (D26) |
| an assumed tag and an observed tag disagree | item `determined: false` with the disagreement, no carrier status (D16) |
| chrM not rCRS (REF check; no length is stored) | maternal unavailable, plain reason |
| chrM rows but empty usable profile | maternal unavailable, plain reason |
| `lineage_mt.json` missing/invalid | maternal unavailable, plain reason |
| heterozygous chrM calls | excluded, listed under `uncertain_heterozygous`, counted |
| no Y detected (`y_calls == 0`) | paternal unavailable, data-property wording (D8), numbers in `y_check` |
| `0 < y_calls < 1000` | paternal unavailable, "too few chrY calls to establish a Y" wording, not "no Y detected" |
| fewer than `Y_INMASK_CALLS_MIN` non-het in-mask calls | paternal unavailable, plain reason |
| Y present, nothing supported | paternal unavailable, plain reason |
| `lineage_y.json` missing/invalid | paternal unavailable, plain reason |
| heterozygous Y site | ignored and counted |
| no chrY row at a mask marker | reference assumed on WGS-like genome / track decides; labelled, counted as assumed |
| `0/0`, `./.` or failing-filter chrY row at a marker | marker `no_call`, counted |
| `archaic_panel.json` missing/invalid | archaic unavailable, plain reason, no crash |
| malformed panel item | item skipped, noted |
| item site undetermined | item listed with `determined: false` and a reason |
| ancestry inference fails | frequencies omitted, noted; section still runs |
| any section raises | that section unavailable, others unaffected, logged |

## Tests (`tests/test_lineage.py`, hermetic, no skips; each docstring says why)

Fixtures: small SQLite genomes in the style of `tests/test_fun_traits.py` /
`tests/test_summary_hooks.py` (own helper to write `variants`, optional `meta`,
`callable_regions`), a **miniature mtDNA bundle and Y bundle written to temp files** and
injected through module-level path variables (reset the caches), plus tests against the shipped
`lineage_mt.json` (for the real-tree cases) and `lineage_y.json` (structure only; only if that file was built, see the build section for the
unbuildable case). The archaic
tests use a temp panel.

mtDNA (shipped tree): scorer on an empty profile returns H2a2a1 (score 0.5); synthetic profiles
built from the expected set of several haplogroups across the tree (for example H1, U5a1,
L0a1, B4, A2, J1c, K1a, T2b) classify to that haplogroup; one profile needing the rule
conversion (a left-aligned insertion row such as `chrM 302 A AC` ending as the PhyloTree form
and being dropped as a hotspot, and a non-hotspot case from `rules` that changes the result if
the rule step is removed); hotspot noise (extra 309.1C, 315.1C, 16519C, 3107 calls) does not
change the haplogroup and is counted in `ignored_positions`; one expected mutation removed ->
same haplogroup, the mutation under `missing_expected`, lower score; one extra private
mutation -> under `private_mutations`; a `!` back-mutation path (L0-line node) computes the
right expected set; a `0/1` chrM row is excluded, listed and counted, and does not enter the
score (the same profile with that row as `1/1` scores differently); `1/2` on an unsplit row `chrM 8860 A A,G` is uncertain (listed, not scored), while `chrM 8860 A G` with `1/2` and `2/2` (index beyond the ALT list) are counted in `profile.skipped_unparseable` and neither scored nor listed; hotspot/insertion forms: rows `chrM 513 G GCA`, `chrM 524 A AAC`, `chrM 302 A ACC` all end fully dropped (nothing at positions 302, 309, 513, 524 or 16193 in `private_mutations`, and the `ignored_positions` count reflects them) and a compound rule target (`309.1C 309.2C`) leaves no residue; a build-script test that the measured insertion form is recorded and every bundled insertion token is per-base; build-script tests on tiny inputs that a multi-base insertion weight row expands to per-base tokens each with the full weight (all within [1, 10]) and the expansion counts are printed and recorded, that `!!` tokens are counted and kept (loader re-adds `X`), that an unmatched `X!` makes the script exit 1, that an ignored/hotspot token or `ignored_positions` token in a node poly is removed and counted and none remain, and a loader test that rejects a bundle with an ignored poly or an unmatched `X!`; truncation tests: more than 50 missing/private mutations give `*_total` and a "showing 50 of M" caveat; chrM rows all failing the filter -> its own reason (not the step 8 text) with `profile.failed_filter` set; a row at `pos` 16570 and a row at `pos` 0 count as REF mismatches without raising, and the REF check `n` excludes filtered rows; an empty-profile (all heterozygous) genome returns `available: false` with `uncertain_heterozygous` and `profile` populated;
no chrM rows -> unavailable with reason (and never H2a2a1); chrM rows with a wrong REF
(simulated hg19 shift) -> unavailable; one or two mismatching rows tolerated and counted;
tie-break prefers the deeper node; runner-up is not an ancestor/descendant; confidence band
boundaries written out as numbers (0.79/0.80/0.90 with gap 0.01/0.02) with the constants
asserted to equal them, so moving an edge fails the test (D23); the 20+ HaploGrep
example profiles agree at least 90%; loader rejects a malformed tree file without raising at
import.

Y (miniature bundle): a male genome with hom-alt rows along one path places at the intended
deepest reportable node and the label reads "... or one of its sub-branches"; a marker whose
derived allele equals the reference base and has no row is counted derived under the WGS-like
rule and appears in `assumed_reference`, and the same genome that is not WGS-like and has no
track leaves it `no_call` (nothing inferred); with a `callable_regions` track the track
decides in both directions; one ancestral call on the path appears in `conflicting_markers`
and lowers confidence; heterozygous Y rows are ignored and counted and never change the
placement; a row at a position outside the mask does not affect the result and a bundle
marker outside the mask is dropped at load; a node with fewer than three markers is never
reported but a deeper reportable node below a thin node is reachable, including below (a) a
zero-marker intermediate node and (b) an intermediate node whose single marker is `no_call`
(a het row), via the look-through; a dead-end child (`a >= 1`, `d <= a`) still stops the
walk; a WGS-like genome (2M+ rows, every autosome) with 1,000+ chrY rows that are het or
outside the mask, no in-mask hom-alt row, passes the 1,000-row gate but returns
unavailable (floor `Y_INMASK_CALLS_MIN`) and never the reference lineage; a placement whose
derived markers are all assumed has `confidence == "low"`, the assumed-only caveat, and
`support.result_called == 0`; `0/0`, `./.` and failing-filter rows at a marker are `no_call`
and not assumed reference; a low-confidence row is used and counted; per-marker precedence: a hom-alt anchored indel (`ref A, alt AT`) at a marker whose other row is a clean hom-alt SNV `der` makes the marker `no_call`, the same indel row at a marker with no other row is `no_call` and not assumed reference, a het row plus a hom-alt SNV row is `no_call`, two different hom-alt SNV alts are `no_call`, and duplicate identical hom-alt rows give one `derived`; a node whose markers are all `no_call` appears in `path` with `no_call_count` set while a zero-marker node does not, and `conflicting_markers_total` exceeds the list when more than 50 conflicts exist; with the bundle missing and no Y in the data the reason is the bundle reason and `y_check.y_detected` is false; `y_calls == 0` and
`y_calls == 500` produce different reasons, the latter never saying "no Y chromosome was
detected", and a not-WGS-like genome adds the extra sentence; female-pattern genome
(few chrY rows, X ratio high) -> unavailable, the whole serialized paternal section free of
the forbidden words, `y_check` has `y_detected` and no `inferred`, call counts present; undetermined sex with at least 1,000 chrY rows (and the in-mask floor met) proceeds; reference-as-sample
check in the build script's filter function places on the reference node; D3 filter functions
(alias join, mask, confirmation tiers A and B, unconfirmed drop, and a marker with a disagreeing Poznik branch row dropped as `poznik_disagrees` and never admitted by tier B); D21: a branch row whose polarity the global ancestral-allele list does not confirm is dropped as `poznik_polarity_unconfirmed` while tier B still confirms the same position, and a row the source marks `x` is not read at all (it neither confirms nor blocks, and the incompatible-row count is reported); the build output is byte-identical across two runs on the same inputs; the Y size/minimum constants exit 1 and prune as specified tested on tiny inputs; the
build script refuses a download directory inside the repo and exits 2 on bad usage.

Archaic (temp panel): zero, one and two copies for an `alt`-archaic item; a `ref`-archaic item
(inversion): `hom_ref` assumed -> 2 copies labelled `assumed_reference`, `hom_alt` -> 0;
a two-tag haplotype counts once (one `copies`, `tag_snps` has both), tags disagreeing flagged;
an undetermined item is listed with a reason and the fixed `status` string, `copies: null`; `implausible_reference` never appears; the population is set in `LineageOut` when the archaic panel is missing; a not-WGS-like genome with no row is
undetermined not zero; frequency and informative flag for the given population, and the
extra caveat when the population is not informative; no aggregate or percentage keys anywhere
in the serialized section; a malformed item skipped and noted; a missing panel file ->
section unavailable, other sections intact, no exception; `population` caller value wins over
inference, an invalid code raises `GenoscopeError`.

Review round two (D15-D27): the result rule admits a node with 100 derived and 4 ancestral
markers and still refuses 3-against-1 (D15); the bands are proportional, with `high` at 100
derived against 2 conflicts and `low` where the ancestral share on the walked path passes
1 in 10 (D15); the refusal reason contains the rule and the genome's own derived/ancestral
counts and never the old "no Y-chromosome marker" wording (D15); a path whose every supporting
marker is assumed is refused with the reference-lineage reason, while an assumed-only node
below an observed ancestor is still reported at `low` (D18); the coverage track is read in
bulk - a SQL trace asserts at most one `callable_regions` query per contig spelling for a
24,625-marker bundle - and `_y_track_status` is compared site by site with
`tools._callable_status`, including its spelling order and its preference for a `callable`
interval (D17); a called deletion spanning a marker base makes it `no_call`, not an assumed
reference (D24); a result with no bundled marker below it carries the caveat that says so, and
one with markers below it does not (D26); the shipped bundle's two anchor markers (M253 at
15,022,707 C>T on I1, M269 at 22,739,367 T>C on R-M269) are compared with the published
values, and a synthetic genome built from the shipped bundle's own I1 path places at I1, with
`derived_called` falling by exactly one when the literal M253 row is dropped (D19).
The maternal section caps confidence when the coverage evidence contradicts the inference
and withholds a label without weighted support (D20). A called tag outranks an assumed one and a coverage-confirmed
tag counts as observed, and an assumed first tag contradicted by an observed one leaves the
item undetermined with the disagreement reason (D16); every shipped archaic item is compared
field by field with `specs/lineage/archaic.verified.json` - site, alleles, archaic allele,
frequencies, PMID order - with D14's source and D25's title as the only permitted divergences,
both named in the test (D19, D25); the no-aggregate and forbidden-word scans run over the
shipped panel's serialised section and over every refusal and caveat string the module can
produce, not only over fixtures (D23); the `genome_summary()` `next` entry is absent when the
Y was detected (D23). D28: `_sex_inputs_bounded` returns, field for field, the same `sx` the
full-table aggregate returns on a fixture, and the same `_sex_check` verdict, while the
aggregate itself is unreachable from the module and raises if anything on the path calls it;
stored statistics are used where they exist (the sampled path raises if reached); the genotype
sample stops at `SEX_SAMPLE_ROWS` on a contig holding more, keeps the het share it is sampling
for, and leaves the row counts exact; one whole call issues no `GROUP BY` over `variants`, no
statement that neither restricts by contig/position/rsid nor bounds with `LIMIT`, and no `SUM`
over rows without a `LIMIT`; and the whole-genome flag is derived at most once per call.

Tool level: with no panel installed finer ancestry is `available: false` with the
not-installed reason and every detail field null/empty, and installing a panel changes
nothing else in the response (S4b's own tests cover the section's behaviour); each of the
four section functions made to raise in turn leaves the other three
intact and the tool returns `LineageOut`; no genome -> `ErrorOut`; `next` entries follow the stated conditions (`infer_ancestry()` absent when the caller gave a population or `_has_pop_freq()` is false; `discover(lens='fun')` absent when the panel has no traits) and are real
tools (the existing steering-text test also covers the docstring); response is under
`config.max_response_chars` for a concrete worst case built from the bounds in "Response size
bound": all capped lists at 50 with maximal-length entries, a `path` of 50 maximal
`YStep`s (the 10,600/212 build-time ceiling, independent of the shipped file), and archaic
items with maximal field lengths and every code-added string at its longest variant,
serialised: the non-sheddable part must leave room for an 8,000-char future section and the
largest item (D27), and shedding that worst case must return a result, not an error. An
oversize panel is admitted whole and shed at response time, items dropped from the end and
named in `notes`, while an ordinary call on the shipped panel returns all 13 items untrimmed
(D27); an inventory test asserts that the longest archaic string of each kind is the one the
worst case charges and that no new code-built archaic string has appeared unmeasured; the
result is a `response_too_large` error when shedding every item is still not enough (D22,
driven through `mcp.call_tool`); a docstring check that no lowercase word is immediately followed by parentheses except real tool calls; the tool is registered
(`lineage` in `mcp.list_tools()`) with a description of at most 1,500 characters opening
"Use when".

Verification commands (both pass, zero skips):
`GENOSCOPE_USAGE_LOG=off <venv>/bin/python -m unittest discover -s tests` (baseline 425
tests OK) and `GENOSCOPE_REQUIRE_AUTH=0 <venv>/bin/python tests/test_upload.py` (baseline 6/6).

## Observability

Usage logging comes with `tool_guard`. Section failures log WARNING on `genoscope.lineage`
(class and message, no genome rows). The build script prints its full report. No new metrics.

## Hand-back must report

Node and marker counts, bundle sizes, Y markers dropped by each filter, the D3 cross-check
agreement rate, the HaploGrep example agreement (count, rate, disagreements), the node the
reference Y places at, any helper made importable in `tools.py`, the count and rate of eligible HaploGrep examples, any deviation from this spec, and the schema of the delivered
`archaic_panel.json` if it differed from the one defined here.

## Choices made in this spec (not escalated, per D9)

- Optional `population` parameter on `lineage()`.
- chrM reference check by rCRS base comparison, with named thresholds (no contig length is stored).
- Insertion tokens normalised to one per-base form at build time; Y look-through walk over transparent nodes; Y in-mask floor `Y_INMASK_CALLS_MIN = 20` and build minimums (unvalidated heuristics, reversible).
- Hom-alt defined through `_gt_alleles` (includes haploid `1`); `1/2` is uncertain.
- Runner-up excludes ancestors and descendants.
- Expanded multi-base insertion tokens inherit the full original weight; `!!` re-adds; an
  unmatched `X!` fails the build; ignored tokens are filtered out of tree polys at build time.
- Y per-marker precedence is conservative (an anchored indel at the marker voids the call);
  emitted `path` omits only zero-marker nodes.
- Paternal bundle-missing reason outranks no-Y; `y_check` populated whenever the sex check ran.
- Size bound by build/load-time maxima plus a last-guard trim, not by truncating `path`.
- Thin Y nodes kept as pass-through; only the reported node is capped at three markers.
- Second D3 confirmation source is Poznik's global ancestral-allele list (tier B).
- No `infer_ancestry` `next` change in this stream.
- Archaic panel schema, one item per haplotype, explicit `archaic_allele`, per-population
  frequency and informative populations carried in the panel.

Review round two (D15-D27), the values and readings chosen where a decision left them open:

- `Y_ANCESTRAL_DENOM = 20` for the result rule and `50` / `10` for the `high` / `low` bands,
  chosen from the measured sweep above, not from taste: 20 recovers most of the exactness the
  absolute rule lost, is 2.5x the error rate it absorbs, and stays strictly inside the band's
  1-in-10 so the two rules cannot contradict each other.
- D21's reading of an `x` (incompatible) branch row: the row is **not read**, so it neither
  confirms (tier A) nor blocks (tier B). An `x` says the assignment is incompatible with
  Poznik's tree, which is a statement about the branch assignment; tier B's two facts (the
  GRCh37 base is one of the two alleles, and Poznik's global ancestral-allele list agrees on
  which is ancestral) do not depend on it. Measured both ways: this reading drops **no**
  previously reportable node below the three-marker floor and adds one (D-M174); the stricter
  reading, where an `x` row also blocks tier B, drops 11 nodes (E-CTS3380, E-M4005, E-Y178966,
  E-Z37465, E-Z6007, H-Z5860, J-Z515, J-Z7706, O-Z24091, Q-Y11654, R-BY2922) and 147 markers
  for no gain in correctness. D21 predicted about 13 nodes would fall below the floor; with
  the shipped reading none did, which is reported rather than left as a surprise.
- D24's deletion scope: spans are taken from the rows the section already batch-reads inside
  the callable mask, so a deletion anchored outside the mask and reaching in is not seen. The
  alternative is a second query per marker, which is what D17 removed.
- D26's caveat fires on the exact condition (no marker anywhere below the result node), not on
  a heuristic such as "the result is shallow".
- D27: no section budget at all, rather than a smaller one. A section budget is a bound on the
  wrong thing - it decides what exists, not what fits - and the response budget already bounds
  the response.
- D28: `SEX_SAMPLE_ROWS = 5,000` rows per contig, from measurement: 20,000 was 0.94 s of the
  cold call and 5,000 is 0.33 s, while the het share a sample of 5,000 gives is accurate to
  well under a percentage point against thresholds of 0.4 and 0.7. The exact autosomal
  denominator the aggregate computed cannot be had cheaply at all - it is 82 million rows of a
  column no index covers - so the choice is between a sampled share and no ratio; the sample
  keeps the field informative and is exact for every upload small enough to fit in it.
  `x_het_ratio` therefore changes from exact to estimated on large genomes with nothing
  precomputed. That was escalated rather than decided here, and D29 settled it: the response
  now carries `x_het_ratio_basis`.
- D30: the staleness check keeps the full count's verdict for every state these statistics can
  reach except one, and buys that with `max(rowid)` plus the uploader's own recorded count
  instead of reading 85 million rows on the path that exists to be fast. The alternative
  readings were measured, not weighed by taste: the suggested bounded count is slower per row
  than the optimised `count(*)` and bounded only by the statistics' own claim, so on a fresh
  genome it saves nothing; an exact count cannot be bounded on SQLite at all. The narrowing is
  named in the spec and in a test rather than left to be found.

## Open questions

None outstanding. The owner asked for this batch to run without check-ins (D9), and every
judgement call in research section 9 is settled by D1-D8. The choices listed above are
objectively-better or conservative defaults inside those decisions and can be reversed in
review.
