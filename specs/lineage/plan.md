# Plan: `lineage()` tool (stream S4)

Implements `specs/lineage/spec.md` exactly; `decisions.md` (D1-D9) binding; repo `CLAUDE.md`
rules 1-11 apply (surgical edits, fail loud, no skipped tests, each test docstring says why).
Worktree `/home/robert/genex-wt/lineage`, branch `feat/lineage`. Venv python:
`PY=/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`. Downloads go under
`/tmp/claude-1000/s/470482332199/scratchpad/dl/lineage/` (never in the repo). Downloads are kept
through every build run (steps 2, 6, 9, which re-read them without `--download`) and files over
5 MB are deleted only in step 10, after the last build run. No push, no PR, never touch `/home/robert/genex`.

## Approach

Build bottom-up so each step is green on its own: (1) pure build-script functions with tiny-input
tests, (2) run the mtDNA half for real and check in `lineage_mt.json` plus the first version of
`LINEAGE_DATA.md`, (3) the runtime module `mcp_server/lineage.py` grown section by section
(maternal first, because it can be validated against the real tree and the 20+ HaploGrep example
profiles, which is the make-or-break check), (4) HaploGrep agreement, (5) pure `place_y` plus the
Y half of the build script, (6) the Y section and the real Y run, (7) archaic section (against a
fixture panel; the real `archaic_panel.json` is delivered by the orchestrator), (8) tool assembly,
registration, size guard, (9) final notice wording and spec, (10) full verification.

All runtime code lives in one new module `mcp_server/lineage.py` (spec: own module with its
Pydantic models). Pure functions (`score_profile`, token conversion, Y placement) take plain data so
they unit-test without a genome. Genome access reuses helpers imported from `mcp_server/tools.py`
(all verified module-level `def`s today: `_norm_chrom` L49, `_gt_alleles` L100, `tool_guard` L117,
`_has_table` L185, `_has_columns` L190, `_callable_status` L305, `_infer_ancestry` L1045,
`_has_pop_freq` L1828, `Y_CALLS_MALE_MIN` L2224, `_variant_stats` L2236, `_fold_stats` L2275,
`_sex_check` L2330, `_meta_values` L2393, `_stored_stats` L2403, `_low_confidence` L2627,
`_load_panel` L3214, `_looks_like_wgs` L3272, `_FunCtx` L3323, `_determine_genotype` L3350, and
`_hint` L1802 for the `next` checks). Import at module top of `lineage.py` (`tools.py` never
imports `lineage.py`, so no cycle). No edit to `tools.py` or `schemas.py` is expected; if an import
fails, the only permitted edit is making it importable and the hand-back says so.

Alternatives rejected: a per-genome build step / new SQLite tables (spec: live read only, a few
indexed queries); collapsing thin Y nodes at build time (spec: look-through in the walk instead);
copying `_determine_genotype` for archaic (spec: reuse it as is, with `_FunCtx.ref_freq` empty).

Note on `_determine_genotype`: it logs once per trait id on `ref_mismatch` into
`_REF_MISMATCH_LOGGED`; archaic uses ids `"<item>:<rsid>"`, so tests must not rely on a clean set
(clear it in `setUp`).

## Steps

### Step 1. Build script skeleton and mtDNA conversion functions
Files: new `/home/robert/genex-wt/lineage/build_lineage_data.py`, new
`/home/robert/genex-wt/lineage/tests/test_lineage.py` (build-script section only so far).

- `SOURCES` table at top (name, url, pinned version, expected sha256, licence, licence_note, fixed
  retrieval date string) for: phylotree-rcrs 17.3 zip, YFull tree 14.06.0, YBrowse
  `snps_hg19.csv`, Poznik `chrY_callable_regions.20130802.bed`, Poznik
  `1000Y.Supplementary.Data.File.20160224.tar.gz`, Ensembl `Homo_sapiens.GRCh37.75.dna.chromosome.Y.fa.gz`.
  URLs from research.md section 2.1/3.1.
- **Pinned, not latest.** No `SOURCES` URL may be a moving "current" URL. The YFull entry is a
  commit-pinned raw URL of the YFullTeam/YTree GitHub repository
  (`https://raw.githubusercontent.com/YFullTeam/YTree/<commit-sha>/...`), the commit SHA recorded in
  `SOURCES` next to the version (research pitfall 13: the site tree updates monthly and already
  shows v14.07.00, so a "current" URL would silently pin a different tree). The implementer finds
  the commit whose tree is 14.06.0 (git history/tags of that repo); if none is found, do not fall
  back to `current_tree.json`: treat the Y bundle as unbuildable and follow the unbuildable-Y path in
  step 6 (ship no `lineage_y.json`, report it in the hand-back, everything else continues). Only a
  failure to build the mtDNA bundle is a full stop. The phylotree-rcrs entry is the pinned 17.3
  release asset URL (version in the path), not a "latest" URL. The YFull reader extracts the tree
  version from the downloaded file (or from the pinned commit's metadata, whichever the file
  carries) and **exits 1 when it differs from the `SOURCES` version**, so the recorded version is
  measured, not hand-typed. `--record-hashes` for the mtDNA part additionally checks the inner
  `tree.xml` and `weights.txt` digests against the prefix/suffix pairs recorded in research 2.1
  (`5490d375...d85b1` and `d0962699...ab92a`), enforced like the Poznik mask pair, and exits 1 on
  disagreement.
- Hash policy (spec: a mismatch is exit 1). Every source has an expected sha256 in `SOURCES`.
  After download or read, the computed sha256 is compared: mismatch exits 1 naming the file. An
  **empty** expected hash also exits 1, printing the computed value, so a run can never pass
  with an unverified source. The only way past an empty hash is the explicit `--record-hashes`
  flag: it downloads (or reads), prints `name sha256` for every source in the selected part, and
  exits 0 **without writing any output file**; the implementer pastes the values into `SOURCES`
  and the notice file, then reruns normally. The Poznik mask hash is known from research
  (`f065040f...7f6bfd`; research.md records only the prefix and suffix, not the full digest), so
  its `SOURCES` entry is pinned from step 1 as a prefix/suffix pair (`f065040f`, `7f6bfd`) that is
  enforced like a full hash; the full digest is printed by the first real Y run and then
  substituted. The phylotree hash is recorded in step 2; the YFull, YBrowse, Poznik tarball and
  Ensembl hashes in step 6 via `--record-hashes --only y`.
- argparse: required `--download-dir` (refused if `os.path.realpath` is inside the repo; exit 2),
  `--download`, `--only mt|y|both`, output dir default `mcp_server/`. Exit codes 0/1/2. Without
  `--download` the script reads what is already in `--download-dir`; if a needed file is missing it
  exits 1 with a message naming that file and writes no output (steps 6 and 9 rely on this path). Same
  structure/style as `build_pop_freq.py`/`build_genome_summary.py`.
- Pure functions (each unit-tested on tiny inputs): `expand_insertion(token)` (compound `p.nXY` to
  per-base, `!`/`!!` suffix carried), `normalise_tokens`, `parse_tree_xml` (preorder
  `[name, parent_idx, polys]`), `parse_weights` (expansion inherits full weight, collisions keep
  larger and are counted, all in [1,10]), `parse_rules`, `parse_hotspots`, `measure_insertion_form`
  (counts single- vs multi-base insertion tokens in the five inputs), `check_back_mutations`
  (counts `!`, `!!`, unmatched `X!`; exit 1 on unmatched or other suffix forms),
  `strip_ignored` (removes tokens in `ignored` or at `ignored_positions` from polys and weights,
  counts, asserts none remain), `write_json` (sorted keys, fixed separators, byte-identical).
- Provenance writer plus notice check: every source in the part being built must have its name
  and sha256 appear in `mcp_server/LINEAGE_DATA.md` (path is a module variable so tests use a temp
  file). With `--only mt` only the mtDNA sources are checked, with `--only y` only the Y sources,
  with `both` all. The check runs after the build's own validation and **before any output file
  is written**: a failure exits 1 and writes nothing. `LINEAGE_DATA.md` is created in step 2
  and extended in step 6, so the check is live in every real run (not skipped); step 9 only
  finalises wording.

Check: `$PY -m unittest tests.test_lineage.BuildMtTests` green: insertion expansion (`302.1CC`,
`309.1CC`, `524.1AC`), weight expansion with full weight and collision count, `!!` kept and
counted, unmatched `X!` exits 1, ignored poly removed and counted, byte-identical double run,
refuses repo-internal download dir and bad usage with exit 2; empty expected hash exits 1 and
prints the computed value; `--record-hashes` exits 0 and writes no output; hash mismatch exits 1;
prefix/suffix-pinned hash accepts a matching file and rejects a different one; the YFull reader
exits 1 when the version found in a tiny input differs from the `SOURCES` version and passes when
equal (tiny-input test in `BuildYTests`, step 5); the `tree.xml`/`weights.txt` prefix/suffix digest
check rejects a tiny zip with different inner files; **measured insertion form**: on a tiny input
the provenance carries the single-base and multi-base insertion token counts and the output
contains no multi-base insertion token (every bundled insertion token is per-base); notice check exits
1 and writes no output when a source is missing from the temp notice file, and `--only mt` ignores
missing Y sources; **no `--download`** with an empty download dir exits 1, the message names the
missing file, and no output file is written (tiny-input test in `BuildMtTests`).

### Step 2. Real mtDNA run; check in `lineage_mt.json`
Files: `mcp_server/lineage_mt.json` (generated), `build_lineage_data.py` (hash pinned), new `mcp_server/LINEAGE_DATA.md` (mtDNA part).

- `$PY build_lineage_data.py --download-dir <scratch>/dl/lineage --download --record-hashes --only mt`
  (no output written). Paste the phylotree sha256 into `SOURCES`. Create `mcp_server/LINEAGE_DATA.md`
  now with the mtDNA section (source name, URL, version, real sha256, MIT notice text, citations,
  what we changed, counts to be filled from this run, regeneration command). Then run
  `--download --only mt` for real (hash verifies, notice check passes, output written) and run it
  again to confirm the output is byte-identical.
- Required checks print and pass: 5,435 nodes and 13,384 polys before expansion, root `H2a2a1`
  without polys, rcrs length 16,569, 112 rules, 13 ignored tokens, the six common polymorphisms on
  the H path, back-mutation counts, insertion form measurement, expansion counts, ignored polys
  removed. If any check fails (notably an unmatched `X!` or a `!` form that names a base), stop and
  report it, do not guess semantics (spec). If the mtDNA bundle cannot be built, stop and report.
- Keep the downloaded files; they are deleted in step 10 (later `--only both` runs re-read them
  without `--download`).

Check: file size about 1.5-2.2 MB; counts captured for the hand-back.

### Step 3. `lineage.py`: models, loader, maternal section
Files: new `/home/robert/genex-wt/lineage/mcp_server/lineage.py`; extend `tests/test_lineage.py`.

- Module constants as named in spec: `MT_LIST_MAX=50`, `Y_LIST_MAX=50`, `MT_REF_MISMATCH_MAX=2`,
  `MT_REF_MISMATCH_FRACTION=0.10`, `MT_SCORE_LOW/HIGH/GAP_MIN`, plus module-level path variables
  `_MT_PATH`, `_Y_PATH`, `_ARCHAIC_PATH` and caches with a `_reset_caches()` test hook; logger
  `logging.getLogger("genoscope.lineage")`.
- Pydantic models: `LineageOut(Capped)` (`LIST_FIELD=None`), `MaternalSection`, `ProfileStats`,
  `PaternalSection`, `YStep`, `ArchaicSection`, `ArchaicItem`, `FinerAncestrySection`, shared
  section base (`available`, `reason`, `caveats`). Field names exactly as in the spec result model.
- `_load_mt()` returns a tree object or a failure string; never raises; never at import.
  Validates schema (single root, parent indexes precede nodes, rcrs 16,569 of ACGTN, weights in
  [1,10], `insertion_form == "per_base"`, no multi-base insertion token, no ignored poly, deepest
  path <= 80 names, unmatched `X!` makes it invalid). Lazily computes and caches each node's
  expected frozenset (plain add, `X!` remove, `X!!` re-add) and depth.
- `_row_passes_filter(filter)`; `_mt_profile(rows)` implementing steps 1-8 of the spec in fixed
  order (filter, REF check over kept rows with `pos` outside 1..16569 counted as mismatch and
  3107 exempt, genotype class via `_gt_alleles`, token conversion SNV/MNV/insertion/deletion,
  per-base expansion, rules sorted by source length desc, hotspot drop, empty-profile reason).
  Heterozygous rows listed with `ref`/`alt` cut to 10 chars, count in `heterozygous_excluded`.
- `score_profile(profile_set, tree) -> ranked list` pure; order score desc, depth desc, name asc.
  Runner-up = best node that is neither ancestor nor descendant of top (parent-index walk).
  Confidence from the three constants; `*_total` fields and "showing N of M" caveats; the two
  HaploGrep quality caveats when more than 2 missing/private; the standing "maternal line only"
  caveat.
- `_section_maternal(conn, ctx)` wired with the "populated when unavailable" field rules from the
  result-model section (profile/tree for filter/REF/empty cases; `uncertain_heterozygous` only in
  the empty case; null for no-chrM and bundle failure).

Tests (shipped tree, hermetic genomes built with a local `_genome()` helper in the style of
`tests/test_fun_traits.py`, rows `(chrom,pos,ref,alt,gt,dp,gq,filter)`): empty profile scores
H2a2a1 at 0.5 in `score_profile` but the section with no chrM rows is unavailable and never
H2a2a1; synthetic profiles from expected sets of H1, U5a1, L0a1, B4, A2, J1c, K1a, T2b classify
correctly, built by a test helper `_rows_from_tokens(tokens, rcrs)` (see below); insertion rule case (`302 A AC` dropped as hotspot; one non-hotspot rule that
changes the result when the rules step is disabled); hotspot noise (309.1C, 315.1C, 16519C, 3107)
unchanged and counted; missing expected mutation; one private mutation; `!` back-mutation path on
an L0-line node; miniature-bundle loader test with a path `X`, `X!`, `X!!` asserting the node's
expected set contains `X` again (`X!!` re-adds; also a no-op case where `X` is already present), and
one asserting that a bundle with an undefined suffix form (for example `X!!!` or `X!?`) is rejected
by the loader without raising; `0/1` excluded, listed, counted, and `1/1` variant differs; `1/2` on unsplit
`A,G` uncertain vs `1/2`, `2/2` on single ALT counted in `skipped_unparseable`; `513 G GCA`,
`524 A AAC`, `302 A ACC` fully dropped; truncation over 50 with `*_total` and caveat; all rows
failing the filter gives its own reason and `failed_filter`; pos 16570 and pos 0 are REF
mismatches without raising and the REF `n` excludes filtered rows; hg19-shift genome unavailable;
one or two mismatches tolerated; tie-break prefers the deeper node; runner-up not an
ancestor/descendant; confidence boundaries via constants (0.79/0.80/0.90, gap 0.01/0.02); empty
all-heterozygous genome unavailable with `uncertain_heterozygous` and `profile`; malformed bundle
and bundle with an ignored poly or unmatched `X!` rejected by the loader without raising at import.

Fixture helper `_rows_from_tokens(tokens, rcrs)` (in `tests/test_lineage.py`, `rcrs` is the
bundled string from `lineage_mt.json`, so every row's REF equals the bundled base and the REF
check cannot trip). Token to row: SNV `{p}{B}` to `(chrM, p, rcrs[p-1], B, "1/1")`; a maximal run of
consecutive `{p}d` tokens `p..q` to one anchored deletion row at `p-1` with REF `rcrs[p-2:q]`,
ALT `rcrs[p-2]` (for example `8281d`..`8289d` on B4, `249d`, `523d`/`524d`); an insertion token run
`{p}.1X`, `{p}.2Y` to one anchored insertion row at `p` with REF `rcrs[p-1]`, ALT `rcrs[p-1]+XY`
(the per-base expansion in the module then reproduces the tokens). Back-mutation tokens `X!` are
not rows (they are tree structure, not observations). Only haplogroups whose expected sets are
reproducible this way are used: the helper asserts, for each chosen haplogroup, that converting
the produced rows back through the module's own `_mt_profile` yields the original token set
(minus ignored positions and hotspots, which the helper first removes) and that `rules` do not
rewrite any token of that set; a haplogroup failing the assertion is replaced in the list by
another from the same major clade. Tokens that exist only through rules (PhyloTree placement
forms) are not exercised through rows; instead `score_profile` is asserted directly on a token
set containing the rule's PhyloTree-side target tokens, and one rule case goes through rows via
the rule's left-aligned source tokens.

Check: `$PY -m unittest tests.test_lineage` green for these classes.

### Step 4. HaploGrep example agreement (required check)
Files: `tests/test_lineage.py` (literal raw data plus conversion at test time), scratch-only helper
script (not checked in, selection of eligible samples only).

- Download HaploGrep test resources (haplogrep3 / haplogrep-core test data) into scratch, cite the
  URL and licence in a test-file comment. The scratch script only selects eligible
  examples: full-range (1-16569 HSD range), classified against PhyloTree 17 on rCRS; it does no
  conversion. Embed 20+ pairs in `tests/test_lineage.py` as **raw HSD token lists** (as in the
  source, e.g. `["73G","249d","523-524d","309.1C","16519C"]`) with the expected haplogroup. At
  test time a small in-test helper handles only the HSD-specific parts (range deletions such as
  `523-524d` expanded to one `{p}d` per position, sample and range columns stripped); everything
  else goes through the module's own token functions (`expand_insertion` / the profile-building
  per-base expansion, `rules`, `ignored`/hotspot handling) called on the token set, so the test
  proves the same code path as profile building and a conversion error cannot be frozen into a
  literal.
- Test asserts at least 90% exact top-hit agreement and also computes (printed, not asserted) the
  share that is an ancestor/descendant of the expected node. If fewer than 20 eligible examples
  exist, use all, state the count, keep 90% (no padding with partial-range data).
- If agreement is below 90%, stop and report; check first `!` handling, the rules step, the
  tie-break, then "insertion weight rule" (spec's likely-cause list). Do not loosen the test.

Check: agreement figure, disagreements and eligible count recorded for the hand-back.

### Step 5. Pure `place_y`, and the Y half of the build script
Files: `mcp_server/lineage.py`, `build_lineage_data.py`, `tests/test_lineage.py`.

- First, `place_y(nodes, marker_states)` in `lineage.py` (pure, no genome, no I/O): per-node `d/a/n`
  counting, descent with transparent look-through, walked path, deepest reportable node on it with
  `d >= 2`, `a == 0` (spec Section 2 rules). `nodes` is the bundle node list
  (`name`, parent, `reportable`, markers) and `marker_states` maps marker pos to
  `derived|ancestral|no_call|assumed_*`. Direct unit tests in a `PlaceYTests` class on a miniature
  node list (deepest reportable node, look-through of zero-marker and all-no-call nodes, thin node
  never reported, dead-end child stops the walk, a single ancestral call blocks `a == 0`). The
  Section-level behaviour (genome reading, confidence, caveats) comes in step 6.
- Reportable flags before pruning do not exist yet when the build script runs the reference check.
  Rule: the script computes **provisional reportable flags** from the markers surviving the filters
  up to `not_confirmed` (a node is provisionally reportable when it has at least 3 confirmed in-mask
  markers, the same rule as D4 pruning) and passes those to `place_y`; the pass-through rule is not
  applied (look-through handles non-reportable nodes). "The resulting path" in spec build step 6
  means the walked path of the reference sample (every node the walk visited from the root to where
  it stops, including look-through nodes), and the markers dropped are those on that walked path
  whose `ref` equals the ancestral allele (reference shows ancestral); the reference-placement node
  is printed.

- Pure, unit-tested functions: YFull tree reader (nodes, parents, SNP names with aliases), YBrowse
  CSV reader (SNV rows only), alias join on every alias, mask parse (BED 0-based half-open to
  1-based inclusive, 42 intervals, sha256 check), Poznik readers (`snps.unpolarized.*.txt` branch
  rows, `snps.global.ancestral.alleles.txt`), confirmation tiers A and B with the
  `poznik_disagrees` rule (a disagreeing Poznik branch row never reaches tier B), the filters in
  the spec order with per-filter drop counts (`no_ybrowse_record`, `ambiguous_alias_or_position`,
  `not_snv`, `outside_mask`, `reference_base_matches_neither_allele`, `poznik_disagrees`,
  `not_confirmed`, `reference_path_inconsistent`, `node_too_thin`), reference-as-sample path
  consistency (calls `place_y` imported at module top from `mcp_server.lineage`, which now exists,
  so build and runtime cannot drift; the script imports the package, the package never imports
  the script; `lineage.py` already exists since step 3, so no import breaks at any step boundary), pruning (reportable = at least 3 in-mask confirmed markers; pass-through kept only
  with a reportable descendant), `max_path_steps` with the `* 300 > 15,000` exit-1 rule, the
  `Y_BUILD_MIN_REPORTABLE_NODES=100`, `Y_BUILD_MIN_MARKERS=600`, `Y_BUNDLE_MAX_BYTES=4,000,000` (D10)
  constants, and the size-pruning of whole reportable leaf nodes (`size_pruned`).
- The real Y run is done at the end of step 6 (it needs the Section wiring only for the tests, not
  for the build, but is kept with the shipped-file test). The `reference_path_inconsistent` filter
  and its miniature test (a bundle whose reference-as-sample walk shows one ancestral marker on the
  path, dropped and counted) are in this step.
- Cross-check agreement rate printed and recorded: among in-mask candidates with a Poznik position
  entry, fraction where pos/anc/der all agree, and fraction of all in-mask candidates confirmed by
  A or B.

Check: `$PY -m unittest tests.test_lineage.BuildYTests` green on tiny inputs (alias join, mask,
tiers A/B, unconfirmed drop, `poznik_disagrees`, `reference_path_inconsistent`, size/min-constant
exits, byte-identical output). `BuildYTests` for the minimum and size constants patch
`Y_BUILD_MIN_REPORTABLE_NODES`, `Y_BUILD_MIN_MARKERS` and `Y_BUNDLE_MAX_BYTES` on the script
module (tiny inputs can never reach 100 nodes or 600 markers or 4 MB); one test with the real
constants asserts the exit-1 on a tiny input. `PlaceYTests` also green.

### Step 6. Y section in `lineage.py`; real Y run
Files: `mcp_server/lineage.py`, `tests/test_lineage.py`, `mcp_server/lineage_y.json`, `mcp_server/LINEAGE_DATA.md` (Y part), `build_lineage_data.py` (hashes).

- `_load_y()` loader (never raises; failure string cached): validates per marker (single-base
  distinct alleles, `ref` in `{anc, der}`, position in `callable_mask`, valid node, unique `pos`;
  skipped with counted reasons), rejects the bundle if `max_path_steps*300 > 15000`.
- `_sex_signal(gn)`: `meta = _meta_values(gn)`, `sx` from `_stored_stats(gn, meta.get("genome_summary_stats"))`
  else `_variant_stats(gn)`, then `_fold_stats`, `_sex_check(sx, None)`; the gate uses
  `chk.y_calls >= Y_CALLS_MALE_MIN` only; emit `y_check {y_detected, y_calls, y_calls_min,
  x_het_ratio}`, never `inferred`. Reason text per spec; precedence: sex-check exception, bundle
  reason, no-Y/too-few, in-mask floor (`Y_INMASK_CALLS_MIN=20`), nothing supported. Not-WGS-like
  sentence appended. No forbidden words (male, female, man, woman, sex, gender) anywhere in the
  serialized section (every key and value), checked in tests by one shared helper (see Tests).
- Assumed-reference caveat (decision D5, spec 'assumed-reference rule'): when any marker was resolved
  by the assumed-reference rule, the paternal `caveats` gets exactly one entry stating that
  reference calls were assumed rather than observed and which rule applied (coverage track, or
  whole-genome-like). It is separate from the all-assumed 'low confidence' caveat and absent when no
  marker was assumed.
- Batch read: one query per mask interval over `chrom IN ('chrY','Y')`, grouped by position;
  per-marker state by the spec's precedence 1-6, assumed-reference rule via `callable_regions`
  (both `Y`/`chrY` spellings through `_callable_status`) or `_looks_like_wgs`; counters with the
  documented units (sites vs markers).
- Placement: per-node `d/a/n`, descent with transparent look-through, walked path, result = deepest
  reportable node on it with `d >= 2`, `a == 0`; emitted path omits only zero-marker nodes;
  `conflicting_markers` capped with `_total`; confidence constants; assumed-only forces `low` plus
  caveat; label literal `"{haplogroup} or one of its sub-branches"`. Placement calls the
  already-written pure `place_y` (step 5).
- Real run: first `$PY build_lineage_data.py --download-dir <scratch> --download --record-hashes --only y`
  (the version check against the pinned YFull commit applies here too);
  paste YFull, YBrowse, Poznik tarball, Ensembl sha256 and the full Poznik mask digest into
  `SOURCES`; **extend `LINEAGE_DATA.md`** with the Y sources (names, URLs, versions, real sha256,
  licence texts, counts filled after the run); then `--download --only y` (notice check for the Y
  sources passes before `lineage_y.json` is written), then `--only both` **without `--download`**
  (reads the retained mtDNA and Y downloads; none is deleted before step 10) and `cmp` for
  byte-identical output.
  Report node/marker counts by `confirmed_by`, per-filter drops, cross-check rates (both), the node the
  GRCh37 reference places at (expected on the R1b line), size, `max_path_steps`. If the Y bundle
  cannot be built (source unreachable or an exit-1 minimum), ship no `lineage_y.json`; the loader
  returns the bundle reason and the shipped-file test is replaced by the bundle-missing test.

Fixture helper `_y_genome(path_markers, filler=True)`: every positive paternal test must pass both
gates, so the helper writes bundle-marker rows as the test needs. **Fixture rule:** an ancestral call
is produced either by a hom-alt SNV row whose alt equals `anc` on a marker with `ref == der`, or by
the assumed-reference rule on a marker with `ref == anc` and no row. A `0/0` row makes the marker
`no_call` (spec precedence rule 4), never ancestral, so `0/0` rows are used only for the `no_call`
tests. The miniature Y bundle therefore contains markers of both orientations (`ref == anc` and
`ref == der`). When `filler=True` the helper also adds at least 1,000 non-PAR chrY hom-alt rows (counted by
`tools._fold_stats` as `y_calls`, i.e. `Y_CALLS_MALE_MIN`) of which at least 20 sit at in-mask,
non-marker, non-heterozygous positions (`Y_INMASK_CALLS_MIN`); the miniature bundle's
`callable_mask` is made wide enough to contain them and filler positions are chosen outside every
marker position and outside the PAR. Tests for the gates themselves (floor failures, `y_calls`
500 vs 0) call it with `filler=False` or custom counts.

Tests (miniature bundle written to a temp file and injected via `_Y_PATH`, caches reset): male
genome along one path places at the deepest reportable node with the sub-branch label; reference-is
-derived marker under WGS-like (2M-row fixture via `meta.total_variants` plus a row on every
autosome) counted assumed; same genome not WGS-like leaves `no_call`; `callable_regions` track
decides both ways; one ancestral call listed in `conflicting_markers` and lowers confidence;
heterozygous rows ignored and counted; out-of-mask row ignored and out-of-mask bundle marker
dropped at load; thin node never reported but a deeper node reachable below (a) zero-marker and
(b) all-no-call intermediates (`place_y` cases themselves live in `PlaceYTests`); dead-end child stops the walk; 1,000+ het/out-of-mask chrY rows on a
WGS-like genome fail the floor; all-assumed placement forced `low` with `support.result_called == 0`;
`0/0`, `./.`, failing-filter rows at a marker are `no_call` not assumed; low-confidence row used
and counted; per-marker precedence cases (anchored indel at marker, het plus hom-alt, two alts,
duplicate rows); all-no-call node appears in `path` while zero-marker node does not; more than 50
conflicts give `conflicting_markers_total`; bundle missing plus no Y gives the bundle reason with
`y_check.y_detected` false; `y_calls == 0` vs `500` different reasons and not-WGS sentence;
female-pattern genome unavailable, `y_check` has no `inferred`; **forbidden-word check (D8)**: one
shared helper `_assert_no_forbidden_words(section)` serializes the whole paternal section
(`model_dump_json`, so every key and value) and asserts no whole-word, case-insensitive match of
male, female, man, woman, sex, gender; it is called for three cases: no-Y genome, too-few
(`0 < y_calls < 1000`) genome, and a genome with an available placement; **assumed-reference caveat
(D5)**: present exactly once in both variants (coverage-track and WGS-like) naming the assumption
and the applicable rule, and absent when no marker was assumed; undetermined sex with >= 1,000 chrY rows and floor met proceeds; reference-as-sample
check places on the reference node (miniature, using `place_y` as in step 5); shipped `lineage_y.json` structure test (if
built).

Check: `$PY -m unittest tests.test_lineage` green.

### Step 7. Archaic section
Files: `mcp_server/lineage.py`, `tests/test_lineage.py` (fixture panel written to a temp file and
injected via `_ARCHAIC_PATH`; `archaic_panel.json` itself is not created or edited).

- `_load_archaic()` validator per the schema table (slug id, title <= 80, source enum, snps 1-6 with
  `^rs[0-9]+$`, chrom `1`..`22`, plus strand, `archaic_allele` `ref|alt`, sentence <= 240 ending `.`,
  frequency over the five codes in [0,1], informative populations, evidence enums, pmids <= 8,
  caveats <= 5 of <= 200, optional `curator_note` never emitted); item skipped with a reason token
  (noted); `(chrom,pos)` unique across the panel; missing/invalid file gives the "panel is not
  available on this server" reason; cached with reset; never raises at import.
- Admission by measured serialized size up to `ARCHAIC_SECTION_MAX_CHARS=20,000` (D12); surplus ids named
  in `notes`.
- `_section_archaic(conn, ctx)`: one `_FunCtx()` (empty `ref_freq`), per snp
  `_determine_genotype(gn, {"id": f"{item}:{rsid}", "snp": snp_without_archaic_allele_key}, ctx)`,
  map class to copies with the reference-is-archaic inversion, first determined snp decides,
  `tag_snps` for all, `tags_disagree` plus caveat, `basis`, code-built `status` strings, `reason`
  mapped to a plain sentence, frequency and `informative_in_population` plus not-informative
  caveat, contested-origin caveat, panel caveats first, one section caveat about proportion, no
  aggregates anywhere. `population_used`/`panel_version` populated when the panel loaded.

Tests: zero/one/two copies for an `alt`-archaic item; `ref`-archaic inversion (`hom_ref` assumed
gives 2 labelled `assumed_reference`; `hom_alt` gives 0); two-tag haplotype counts once and
disagreement flagged; undetermined item listed with fixed `status` and `copies None`;
`implausible_reference` never appears; not-WGS-like genome with no row is undetermined; frequency
and informative flag, and extra caveat; serialized section contains no `percent`, `%`,
`total_copies`, "of N" patterns; malformed item skipped and noted; missing panel file gives
unavailable with no crash; oversize panel skips surplus items and names them.

Check: `$PY -m unittest tests.test_lineage` green.

### Step 8. Finer-ancestry stub, tool, registration, size guard
Files: `mcp_server/lineage.py`, `mcp_server/server.py` (add exactly
`from . import lineage as _lineage  # noqa: E402,F401` after the prompts import),
`tests/test_lineage.py`.

- `_section_finer_ancestry(conn, ctx)`: always unavailable with the D7 sentence (verbatim from the
  spec), full field set null/empty.
- `_lineage(population)` blocking worker: validate `population` (case-insensitive against
  AFR/AMR/EAS/EUR/SAS else `GenoscopeError` listing the five); open `config.connect_ro("genome")`
  (NotFound becomes `ErrorOut` through `tool_guard`); resolve population once at tool level
  (caller, else `_infer_ancestry()` in try/except, else None plus note); run each section through a
  `_isolated(name, fn)` wrapper (exception becomes `available:false`, reason "this section could not
  be computed (<ExceptionClassName>)", WARNING log with class and message only, **and one line in
  `notes`**: "<section> section failed: <ExceptionClassName>"); the archaic loader's malformed-item
  skips each add one `notes` line ("panel item <id or index> skipped: <reason token>") and the
  population-inference failure adds one line ("population could not be inferred; archaic
  frequencies not shown" or equivalent); the size-related surplus/trim lines are as specified; assemble; `next`
  in the stated order and at most 3, each check wrapped with `tools._hint` semantics
  (`infer_ancestry()` iff `population_source != "caller"` and `_has_pop_freq()`;
  `genome_summary()` iff `paternal.y_check` present and not `y_detected`;
  `discover(lens='fun')` iff `_load_panel().traits`); `notes` overflow rule (never silent, within the 3,000-char tool-level budget): the notes are
  collected as lines, malformed panel items are aggregated into one line ("panel items skipped: <id1>,
  <id2>, ... (<reason tokens>)") and size-skipped ids into one line; an id list that does not fit in
  200 characters is shortened to "first k ids and N more" (the total count always stated); any line
  still over 200 characters is cut to 199 characters plus an ellipsis; when more than 10 lines remain,
  the first 9 are kept and the tenth is "N further notes omitted". So `notes` is at most 10 lines of
  at most 200 characters and the skipped total is still stated; last
  guard serialising the result and dropping archaic items from the end with a note if over
  `config.max_response_chars()`.
- Public tool: `@mcp.tool()` over `@tool_guard`, `async def lineage(population: str | None = None)
  -> LineageOut | ErrorOut`, `asyncio.to_thread`. Docstring opens "Use when", at most 1,500
  characters normalised, names the four sections, per-section unavailability, haplogroup is one
  line of descent not total ancestry, archaic = specific alleles not a percentage; no lowercase word
  immediately followed by parentheses other than real tool calls (write "sub-branches", "alleles").
  Do not edit `app.py`, `prompts.py`, `skills/`, or other tools' text.

Tests: finer ancestry always unavailable with the D7 sentence and stable field set; each of the four
section functions patched to raise in turn leaves the other three intact, returns `LineageOut`, and
`notes` contains the section-failure line naming that section and the exception class;
population-inference failure (patched `_infer_ancestry` raising) leaves `population` None and
`notes` has the inference line;
no genome gives `ErrorOut`; invalid `population` gives `GenoscopeError`/`ErrorOut`; caller value wins
over inference; population is set in the result when the archaic panel is missing; `more than 10 malformed panel items` gives at most 10 notes lines, each at most 200 characters,
with the total skipped count still stated; `next` conditions (each entry executed through
`tests/test_lineage.py`'s own small `_exec_hook` and tool dict (`lineage`, `infer_ancestry`,
`genome_summary`, `discover`), which parses the keyword call the same way; `tests/test_summary_hooks.py`
is not edited, its private `_TOOLS` dict and `set(_TOOLS)` assertion stay untouched; the world that
makes `infer_ancestry()` and `discover(lens='fun')` executable comes from `build_world`/`use`
imported from `tests/test_discover.py` with the same try/except import `tests/test_fun_traits.py`
uses (`import test_discover as td` falling back to `from tests import test_discover as td`)); worst-case size under `config.max_response_chars()`
built from the bounds (50 maximal entries per list, a 50-step maximal `YStep` path, maximal archaic
items); over-budget panel skips items and names them; forced over-budget result trimmed by the last
guard with a note; docstring check; `lineage` in `mcp.list_tools()` with description <= 1,500 and
opening "Use when".

Check: `$PY -m unittest tests.test_lineage tests.test_steering_text` green (the steering test
scans every description for `name(...)` patterns, so a bad docstring fails here).

### Step 9. Final notice wording and spec
Files: `mcp_server/LINEAGE_DATA.md` (already exists from steps 2 and 6), `specs/mcp.spec.md` (one subsection appended at the end of
section 8, after the "Result hooks on the other tools" bullet, before "## 9. Resources").

- `LINEAGE_DATA.md` (finalise): one heading per bundled file with source name, URL, version, sha256 values
  (from the real runs), licence text quoted from research section 6, what we changed, counts,
  attribution/citations (van Oven & Kayser 2009; van Oven 2015; Weissensteiner 2016 PMID 27084951;
  YFull CC BY 4.0; YBrowse licence situation as found; Poznik 2013/2016; Ensembl), plain statement
  that PhyloTree publishes no licence and redistribution rests on HaploGrep's MIT package, that
  ISOGG/yhaplo/YBrowse hg19 VCF are not used, that the repo has no LICENSE file and the marker table
  carries YBrowse's share-alike obligation, `archaic_panel.json` pointer (orchestrator-delivered,
  verified, D6), and the regeneration command. Rerun `--only both` so the notice check passes against the final file and `cmp` confirms
  outputs unchanged (idempotence; the sha256 and counts the check relies on were present since
  steps 2 and 6, so wording changes cannot break it).
- `specs/mcp.spec.md`: the subsection per the spec (tool name, signature, four sections and the
  `available`/`reason` contract, data files, regeneration script, degradation rules, pointer to
  `specs/lineage/spec.md`). No other section touched. Do not copy to `specs/implemented/` (orchestrator).

Check: `grep -n lineage specs/mcp.spec.md`; build script exits 0 with the notice check; `LINEAGE_DATA.md`
names the archaic pointer and every source name and sha256 in both bundles' provenance.

### Step 10. Full verification
Run both commands (below), confirm zero skips and counts (baseline 425 tests OK and upload 6/6;
expect 425 plus the new tests). Delete scratch downloads over 5 MB here, as the last action after step 9's final build run (the
YBrowse CSV, YFull tree, Poznik tarball, Ensembl FASTA, phylotree zip). Confirm `git status` shows only
the permitted files: `mcp_server/lineage.py`, `lineage_mt.json`, `lineage_y.json` (if built),
`LINEAGE_DATA.md`, `build_lineage_data.py`, `tests/test_lineage.py`, `mcp_server/server.py`,
`specs/mcp.spec.md`, `specs/lineage/plan.md`.

## Testing

- Existing coverage touched indirectly: `tests/test_steering_text.py` (description length and
  `name(...)` call check; `lineage` is a new tool in `mcp.list_tools()`), `tests/test_summary_hooks.py`
  (unchanged; `infer_ancestry` `next` untouched), `tests/test_fun_traits.py` (fixture style, and
  `_determine_genotype` behaviour that archaic relies on).
- New: `tests/test_lineage.py` with classes `BuildMtTests`, `BuildYTests`, `MaternalTests`,
  `HaploGrepAgreementTests`, `PaternalTests`, `ArchaicTests`, `ToolTests`. Hermetic: temp bundle and
  panel files injected through module-level path variables, caches reset in `setUp`/`tearDown`,
  `GENOME_DB` set per test (as `tests/test_discover.py` `use`). The shipped `lineage_mt.json` is used
  for real-tree and agreement tests. Every docstring states why the behaviour matters. No skips.
- Commands (zero skips both):
  - `GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests`
  - `GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py`
  - during work: `... -m unittest tests.test_lineage`.

## Verification

1. Run `build_lineage_data.py` for real (steps 2 and 6): capture node/polys/weights/rules counts,
   Y nodes/reportable/markers by `confirmed_by`, file sizes, per-filter drops, `max_path_steps`, both
   cross-check rates (pos/anc/der agreement among Poznik-matched candidates; share of in-mask
   candidates confirmed by A or B), the reference Y placement node; rerun and `cmp` the outputs byte-for-byte.
2. HaploGrep example agreement figure (count, rate, disagreements, ancestor/descendant share).
3. End-to-end with a synthetic genome: write a small SQLite with chrM rows for a known haplogroup, a
   chrY set along a path, and fixture-panel genotypes; set `GENOME_DB`; call
   `asyncio.run(lineage())` and `lineage(population='EUR')`; confirm four sections, per-section
   reasons when inputs are removed, `next` entries execute, serialized size under 50,000.
4. Confirm the tool appears in `mcp.list_tools()` with a "Use when" description under 1,500
   characters.
5. Hand-back lists everything the spec's "Hand-back must report" requires, including any helper made
   importable in `tools.py` (expected: none) and the actual archaic panel schema if it differs.

## Risks

- **Real-data checks may fail** (agreement below 90%, an unmatched `X!`, Y minimums not met).
  Mitigation: the spec's stop-and-report rules; do not loosen thresholds (rule 11). Ship Y as
  bundle-missing unavailable rather than a thin tree; stop entirely if mtDNA cannot be built.
- **Insertion-token form unknown until measured.** The build script measures and normalises to
  per-base; the loader rejects anything else; the weight-inheritance rule is validated only by the
  agreement test.
- **HaploGrep example data location.** Eligible full-range profiles must be found in
  haplogrep3/haplogrep-core test resources; if fewer than 20 qualify, report the actual count and
  keep 90%. Mitigation: look at both repos early (start of step 4), before depending on it.
- **Network or source drift** (YFull 14.06.0, YBrowse CSV frozen 2017, sha256 pins). Mitigation: all
  pins in `SOURCES`; mismatch exits 1 with the file named.
- **Circular dependency risk** if the build script and `lineage.py` share placement code. Mitigation:
  the script imports `mcp_server.lineage`; the package never imports the script.
- **Response size.** `Capped.cap()` is a no-op here; mitigated by per-list caps, load-time
  maxima, the 20,000-char archaic admission rule (D12) and the last-guard trim, all tested with a worst
  case.
- **`_REF_MISMATCH_LOGGED` global state** in `tools.py` makes the ref-mismatch log fire once per
  process; tests clear it and never assert on log presence beyond the first.
- **Parallel streams edit `server.py`/`specs/mcp.spec.md`.** One-line import and an appended
  subsection keep merge conflicts trivial.
- **Test fixtures at WGS scale.** `_looks_like_wgs` reads `meta.total_variants`, so WGS-like tests
  set that meta value plus one row per autosome instead of inserting 2M rows.

## Open questions

None. The spec records no open questions and D9 asks for no check-ins; the choices it lists are
settled defaults.

## Deviations

Recorded by the implementer. Each is the smallest adaptation that keeps the spec's behaviour.

1. **rules.csv has 121 rows, not 112.** 118 are used; 3 malformed rows are skipped and listed
   in provenance (`56.1TC 65d 66d,...` with the shapeless token `65`; `3106N 3107C,3107d`
   with `N`; `315.1CG, 316C,317.1C` with three fields). Two duplicate sources (`5894.1C`,
   `516d 517d`): the first rule wins. `MT_EXPECTED` pins 121.
2. **Variable-length insertion tokens `p.XB`** (56 tree polys, e.g. `573.XC`) exist in the tree.
   The spec's token grammar does not define them; build and loader keep them verbatim (they
   are not expandable per base). No profile can contain them, so they only lower the score
   of nodes carrying them. Haplogroups carrying them (I1) are not used in the row-built
   fixtures.
3. **Weight rows for `X!` are dropped** (123 rows): a profile never contains a `!` token.
4. **Reference walk repair loop** (`reference_walk` in the build script). On the real data a
   single confirmed A0-T marker shows the GRCh37 reference ancestral, so a plain walk stops
   at the root and the `reference_path_inconsistent` filter never reaches anything. The
   loop masks a dead-end child's reference-ancestral markers when the subtree below it holds
   more reference-derived markers, and reruns `place_y`. 21 markers dropped. Tested on a
   miniature tree.
5. **`reference_placement` in the Y report** is the reference's placement after the
   inconsistent markers are dropped (before size pruning; R-L151); a second value
   `reference_placement_in_bundle` (also R-L151) is the placement on the shipped file.
6. **Y size cap raised to 4,000,000 bytes (decision D10).** At 1.5 MB the size rule removed
   1,256 of 1,468 reportable nodes. With the new cap nothing is pruned (`size_pruned` 0,
   asserted by the shipped-file test, and the build prints a warning if it ever is): 2,742
   nodes, 1,468 reportable, 24,648 markers, 3,406,182 bytes, longest path 50 steps (exactly
   the loader's limit of 50 steps, now 50 x 212 = 10,600 chars after D12; a future source with a deeper path would
   make the build exit 1). First load of the bundle measured at about 0.1 s. Haplogroup M has
   no reportable node: none of its markers is confirmed, as the Poznik call set has no M
   samples.
7. **Tier B never fires.** Poznik's ancestral-allele list covers exactly the positions of
   its branch rows (60,555 each), and tier B applies only where no branch row exists. All
   11,273 markers are `poznik_branch`.
8. **Recurrent positions** (one position on several tree nodes, same or different alleles)
   are dropped as `ambiguous_alias_or_position` (spec filter 2 read as "position used by more
   than one candidate"): 17,352 same-allele and 1,391 different-allele cases.
9. **YFull version check** uses the pinned commit's `current_version.txt`, listed as its own
   source (`yfull_version`) with its own sha256.
10. **`_low_confidence` is called with `filt=None`** after the module's own FILTER predicate,
    so FILTER is judged once (by the spec's rule) and only DP/GQ count as low confidence.
11. **`lineage_mt.json` is 285 KB**, well below the research estimate of 1.5-2.2 MB.
12. **Hotspot expansion side effect.** Per-base expansion of `309.1CC` and `524.1AC` puts
    `309.1C`, `309.2C`, `524.1A`, `524.2C` in `ignored` individually, so a lone `524.1A` or
    `309.2C` is also dropped; a three-C insertion at 309 leaves `309.3C` as a private mutation.
13. **YStep bound.** The spec's "at most 5 names of at most 30 chars, at most 300 chars" cannot
    hold at the maxima (a maximal step serialises to 337). The loader now also rejects node
    names over 30 characters, and a step drops trailing names until it fits 300 (shipped
    maxima: node names 15, marker names 13, so no step is shortened in practice). The
    `ConflictingMarker` "90 chars" estimate can likewise reach about 99 at the maxima; the
    worst-case total test covers the response budget instead.
14. **Test fixture corrections.** The spec's row `chrM 524 A AAC` has an invalid REF (rCRS 524
    is C); the test uses `524 C CAC`. `ignored_positions` counts distinct dropped tokens, so
    the three compound rows give 4, not 6. The `!` test uses L0d1 (263G reverted at L0) and
    L0a1 (263G re-acquired at L0a'b'f'g). No haplogroup is defined only by a rule-target
    token, so the rules test shows the change as a lower score with `2156.1A` missing and
    `2150.1A` private when rules are disabled (the haplogroup stays H3at1).
15. **`_mt_profile` split out** of `maternal_from_rows` (the plan's helper assertion names it).
16. **Empty archaic panel** (the shipped placeholder) gives `available: false` with "the
    archaic-allele panel on this server has no usable items". Unknown item keys are rejected
    as `unknown_key`; extra top-level keys such as `notes` are allowed.
17. **Last guard** sets `truncated`/`truncation` before measuring, so the flags are inside
    the budget.
18. **Archaic schema mismatch to flag**: `specs/lineage/archaic.verified.json` (still
    changing, not read as final) uses per-outcome sentences, a `tag` object with
    `archaic_allele` as a base letter and `reference_is_archaic`, plus `other_tags`, `verdict`,
    `candidates`, `not_tabled`. The loader implements the spec's schema; the content must be
    mapped to it when `mcp_server/archaic_panel.json` is filled.
19. **Per-section budgets vs the 50-step Y path (after D10).** With the shipped
    `max_path_steps` of 50, the worst-case paternal section (50 steps at 300 chars, 50
    maximal conflicting markers, every caveat) is 22,493 chars, above the spec's paternal
    budget of 21,000; the maternal worst case is 9,231 and archaic 13,882. The whole
    response still fits: 48,198 of 50,000 in the worst-case test, which is now built from
    the real bounds (the shipped trees' longest paths, every code-built caveat produced by
    the code with five-digit counts) instead of invented caveat sizes. The last guard remains
    for anything beyond that.
20. **D12-D14 (after the archaic content was delivered).** The worst-case accounting charged
    all three code-added caveats to every item, so 4 of the 13 shipped items were
    size-skipped. Now each caveat is charged only to items that can receive it (13 items
    need 18,295), `ARCHAIC_SECTION_MAX_CHARS` is 20,000, and the room comes from the Y path:
    `Y_STEP_MAX_CHARS` 212 and `Y_PATH_MAX_CHARS` 10,600 (50 steps), in both the loader and
    the build script. 212 is the longest possible real step in the shipped bundle (five
    longest names, every count at the node's marker total; nodes `D-IMS-JST022457` and
    `O-IMS-JST002611`), so no real step is shortened; at 200, 35 of 2,247 nodes could lose
    a name. The shipped bundle needed no rebuild (the limits are not in it). Worst case now
    49,411 of 50,000 (maternal 9,231, paternal 18,093, archaic 19,495). The not-informative
    caveat text is replaced per D13. New tests: the shipped panel loads exactly the 13 ids
    with nothing size-skipped; the accounting charges only receivable caveats; no real step
    exceeds the limit.
21. **D15-D27 (second review round).** All implemented as written, with these adaptations and
    measured choices:
    - **D15** chose `Y_ANCESTRAL_DENOM = 20` for the result rule and `50` / `10` for the
      `high` / `low` bands, from a re-run of the reviewer's sweep on the shipped bundle (two
      genome models, 211 nodes, plus a 200-seed E-M2 check; numbers in the spec). No model
      produced a wrong-branch placement at any tolerance, so the choice is about how much
      contradiction a *reported* node may carry, not about safety; 20 keeps the result rule
      strictly inside the band's 1-in-10 so the two cannot disagree.
    - **D18** needed the new `Y_MIN_PATH_CALLED` gate placed after the walk and before the
      confidence band, and the all-assumed-placement case the old
      `test_all_assumed_placement_is_low_confidence` asserted is now *refused*, so that test
      was split: one for an assumed-only **result node** below an observed ancestor (still
      `low`, still reported) and one for the refusal. The caveat about assumed markers is
      therefore only reachable in the first shape, which the worst-case accounting now uses.
    - **D21** reads an `x` (incompatible) branch row as *absent* rather than as a
      contradiction, so tier B can still confirm such a position; measured both ways (see the
      spec's "Choices made"). D21 expected about 13 nodes to fall below the three-marker
      floor; with this reading **none** did, one node was gained (`D-M174`, 0 -> 3 markers),
      42 markers were removed and 19 added. The stricter reading drops 11 nodes. The rebuild
      is byte-reproducible from the pinned sources, and the pre-change bundle was reproduced
      byte-identically first to prove the download set and the determinism.
    - **D17** is a bulk read per contig spelling, with a parity test against
      `tools._callable_status` rather than a reimplementation of it. Timings in the spec.
    - **D24** sees only deletions anchored inside the callable mask, because that is what the
      section already reads; catching the rest would need the per-marker query D17 removed.
      Stated in the spec as a limit.
    - **D23** named four tests that cannot fail; the fifth was identified as
      `test_confidence_band_boundaries`, which fed the band constants back in as their own
      inputs, so moving an edge could not fail it. It now writes the edges out.
    - **D27** (added during the work) removed the archaic section budget rather than lowering
      it: `ARCHAIC_SECTION_MAX_CHARS`, `_archaic_worst_case` and `_ArchaicPanel.size_skipped`
      are gone, with D12's per-item accounting test, which had no subject left. Two tests
      replace it: an inventory that fails when a new code-built archaic string appears or when
      the longest string of a kind changes, and the worst case re-expressed as what shedding
      cannot reach (30,530 of 50,000, with room for an 8,000-char future section and the
      largest item). The `notes` line for load-time size skipping is gone; the response-time
      line ("N archaic items dropped to fit the response size limit") is unchanged.
    - The worst case grew from 49,411 to 49,807 characters before D27 re-expressed it; the two
      new caveats (D20, D26) were shortened to keep the margin, and both are now charged.
22. **D28 (added after the first deployment profile).** The 14.6-second statement was
    `_variant_stats`, reached from `_y_check` for the **sex check's** numbers, not for the
    whole-genome-likeness flag as D28's wording has it: `_looks_like_wgs` is a separate,
    already-cheap function whose only unbounded step was its `count(*)` fallback. Both are
    fixed, which is what the decision asks for in substance:
    - `_y_check` keeps the precomputed statistics when they exist and otherwise calls the new
      `_sex_inputs_bounded`, which gets `y_calls`/`x_rows`/`x_n` exactly from indexed counts
      and the genotype shares from at most `SEX_SAMPLE_ROWS = 5,000` rows per contig.
      `SEX_SAMPLE_ROWS` was 20,000 first; measurement (0.94 s of the cold call) brought it to
      5,000 (0.33 s) with no effect on any decision the numbers feed.
    - `_looks_like_wgs`'s fallback count is bounded at `_WGS_MIN_VARIANTS`. Same boolean,
      bounded work; it lives in `tools.py` and is shared with the fun-traits path, which gets
      the same speedup. This is the one edit outside `lineage.py`.
    - "Compute it once per call and share it between the sections" was **already true** -
      `_lineage` builds a single `_FunCtx` and all four sections read it - so the change there
      is a test that pins it (the probe runs at most once per call), which passed before the
      fix as well and is honest about that.
    - `x_het_ratio` is now a sampled estimate on large genomes with nothing precomputed, where
      it used to be exact. No new output field was added to say so (the number is documented
      as a heuristic hint and no decision reads it); the spec states exactly when it is exact
      and when it is sampled. Flagged as the judgement call in this step. (Decided as D29 and
      fixed in step 23: the response now carries `x_het_ratio_basis`.)
    - Not changed: `_stored_stats`'s `row_count` staleness check still runs one
      `count(*) FROM variants` (0.03 s warm, 2.0 s cold at 10 million rows) on genomes that
      *do* have stored statistics. It belongs to `genome_summary`'s contract, not this tool's.
      (Decided as D30 and fixed in step 23.)
23. **D29 and D30 (the two judgement calls handed back after D28).**
    - **D29** adds `y_check.x_het_ratio_basis` (`"exact"` / `"sampled"` / null when there is
      no ratio). "Exact" is only claimed where it is true: the precomputed path, or a bounded
      path in which no contig reached the cap - so `_gt_counts` now also returns the number of
      rows it read, which is how the caller knows. The field costs 30 characters of the
      worst case (30,530 -> 30,560 non-sheddable, 19,440 still free) and is charged in it.
    - **D30** replaces the staleness check's `count(*) FROM variants` with
      `tools._row_count_matches`: `meta.total_variants` (free), then `max(rowid)` (one b-tree
      seek: measured **0.011 s cold** against **2.020 s cold** for the count on the same
      10-million-row genome, plan `SEARCH variants` against `SCAN variants USING COVERING
      INDEX idx_rsid`), then a count bounded at `stored + 1` for a table whose ids have gaps.
      Whole-call effect on the precomputed path, which is what the deployment backfill will
      create: cold 1.14-1.69 s -> **0.61 s**, warm 0.12-0.17 s -> **0.08-0.10 s**.
    - **D30's suggested form was measured and not taken.**
      `count(*) FROM (SELECT 1 FROM variants LIMIT stored + 1)` is bounded by the statistics'
      own claim, which on a *fresh* genome is the whole table, and it is slower per row than
      the optimised full count (0.047 s for 2,000,000 rows against 0.029 s for all
      10,000,000). It is kept as the fallback for gapped tables, where it is genuinely
      bounded, and the cheap facts decide the common case.
    - **One narrowing of the contract, named rather than buried**: a stored row count equal to
      `max(rowid)` is accepted without counting, so statistics stored before a deletion that
      left the greatest rowid in place are still accepted. An exact row count cannot be
      bounded on SQLite, so no bounded check can see that state; nothing in this codebase
      deletes a variant row, and an in-place `UPDATE` was invisible to the full count too.
      `test_the_one_stale_state_the_bounded_check_cannot_see` states it and also shows that
      deleting the greatest rowid, adding a row, changing the count either way, a mismatching
      `meta.total_variants` and a version bump are all still detected.
    - The SQL guard now runs over both paths (D30's request): the genome with nothing
      precomputed and a genome carrying real stored statistics, plus a fourth rule (no
      unbounded `count(*) FROM variants`) and an allowance for `max(rowid)`, which reads one
      b-tree entry rather than the table.
    - `_row_count_matches` lives in `tools.py`, so `genome_summary` and `clinical` - the other
      two callers of `_stored_stats` - get the same bounded check.
