# Brief: lineage (stream S4 of insight surface v2)

Worktree: `/home/robert/genex-wt/lineage`, branch `feat/lineage`. All paths below are
relative to that worktree. Feature directory: `specs/lineage/`. Read `research.md` in
this directory first: it holds the verified sources, licences, the HaploGrep metric,
the positions to ignore, the Y-chromosome method and mask, and the pitfalls.
`decisions.md` is binding.

## Problem
The most entertaining well-established things a genome can say — the maternal line,
the paternal line, traces of archaic humans — are missing from the server. Ancestry
today is one of five superpopulations.

## What to build
One tool `lineage()` in the new module `mcp_server/lineage.py` returning four
sections. Each section is independent: it either has a result or says
`available: false` with a plain reason, and one failing section never fails the tool.

1. **Maternal line (mtDNA haplogroup).** From the genome's `chrM` rows against the
   rCRS: build the mutation profile (homozygous-alternate calls only; heterozygous
   calls listed as uncertain and left out; left-aligned indels converted with the
   bundled rules; the unreliable hotspot positions dropped), score it against the
   PhyloTree 17 tree with HaploGrep's weighted Kulczynski measure, and return the
   best haplogroup, its score, the runner-up, the mutations found that support it,
   expected mutations that are missing, private mutations left over, and a
   confidence band. Fail loud when there are no `chrM` rows or `chrM` is not the
   16,569-bp rCRS.
2. **Paternal line (Y haplogroup).** Only when the genome has a Y (reuse the sex
   check that `genome_summary` computes; an explicit reason otherwise). Walk a
   pruned Y tree using markers inside the callable mask; a marker is derived when
   the stored row (or the assumed reference, per decisions D5) shows the derived
   allele; heterozygous Y calls are ignored and counted. Return the deepest node
   that is supported, worded as "<haplogroup> or one of its sub-branches", with the
   path from the root, the derived markers seen per step, conflicting markers, and
   a confidence band.
3. **Archaic heritage.** From the bundled, independently verified panel
   `mcp_server/archaic_panel.json` (delivered by the orchestrator, like the traits
   panel; do not write its content): for each item whether the person carries zero,
   one or two copies of the archaic allele, the plain-language sentence, how common
   that allele is in the person's superpopulation, the evidence, and caveats.
   Haplotypes count once. No "percent Neanderthal" and no "N of M" count.
4. **Finer ancestry.** Not built in this stream. The section returns
   `available: false` with the reason from decisions D7 and must be shaped so a
   later stream can fill it without changing the tool's schema.

Also:
- **`build_lineage_data.py`** (development-time, repo root): downloads the sources
  named in the research, produces the bundled files `mcp_server/lineage_mt.json`
  (tree, weights, indel rules, ignored positions) and `mcp_server/lineage_y.json`
  (pruned tree, markers with GRCh37 position, ancestral and derived allele, the
  callable mask intervals), and writes their provenance (source URLs, versions,
  licences, counts). The outputs are checked in; the tool never downloads anything.
- **`mcp_server/LINEAGE_DATA.md`**: attribution and licence notes for each bundled
  file.
- `next` calls from `lineage()` (for example to `infer_ancestry()`), and a `next`
  entry pointing to `lineage()` from `infer_ancestry` only if that is a one-line,
  test-compatible change; otherwise leave it to stream S8.

## Files this stream may edit
- New: `mcp_server/lineage.py`, `mcp_server/lineage_mt.json`,
  `mcp_server/lineage_y.json`, `mcp_server/archaic_panel.json` (schema and loader;
  the content file itself comes from the orchestrator — until it is delivered, work
  against a fixture with the same schema), `mcp_server/LINEAGE_DATA.md`,
  `build_lineage_data.py`, `tests/test_lineage.py`.
- `mcp_server/server.py` (one import), `specs/mcp.spec.md` (own section).
- Nothing else in `mcp_server/tools.py` or `schemas.py` except making an existing
  helper importable if unavoidable (say so in the hand-back).

## Out of scope
- Finer-than-continental ancestry (a later stream, gated on an accuracy study).
- Any count or percentage of archaic ancestry; genome-wide introgression maps.
- Deep Y subclades beyond the pruned tree; STRs; mtDNA heteroplasmy quantification.
- Instructions, prompts, skill text (stream S8).

## Success criteria
- Hermetic tests: synthetic chrM profiles built from tree paths classify to the
  intended haplogroup (several haplogroups across the tree, including H2a2a1 for an
  empty profile, one with an insertion needing rule conversion, one with hotspot
  noise, one with a missing expected mutation and one extra private mutation); a
  heterozygous chrM call is excluded and reported; no chrM rows → section
  unavailable with reason; Y: a synthetic male profile along one tree path, a
  reference-is-derived marker, a conflicting marker, heterozygous noise ignored, a
  female genome (no Y) → unavailable with reason, markers outside the mask ignored;
  archaic: zero/one/two copies, reference-is-archaic inversion, haplotype counted
  once, missing panel file → section unavailable, no crash; one section raising
  does not fail the tool.
- `build_lineage_data.py` is run for real; the hand-back reports node and marker
  counts, bundle sizes, how many Y markers were dropped by each filter, and the
  cross-check agreement rate of decisions D3.
- The mtDNA scorer is checked against published example profiles with known
  haplogroups from HaploGrep's own test data (at least 20, agreement reported).
- Full suite and upload test pass with zero skips.

## Shared rules for every v2 stream (binding)

Context: this is one of eight streams in `specs/plans/insight-surface-v2.plan.md`
(read it). Streams run in parallel in separate worktrees and are merged by the
orchestrator, so staying inside your own files matters.

**Where code goes**
- A new MCP tool lives in its **own module** under `mcp_server/` together with its
  Pydantic models (subclass `Capped` from `mcp_server/schemas.py` for the top-level
  result so the response-size limit applies). Register it by adding one import line
  to `mcp_server/server.py`. This deliberately departs from "everything in
  `tools.py` / `schemas.py`" because six streams edit in parallel; do not move
  existing code.
- Reuse helpers from `mcp_server/tools.py` by importing them (`tool_guard`,
  `GenoscopeError`, `_alleles_match`, `_looks_like_wgs`, `_low_confidence`, the
  read-only connection helpers in `mcp_server/config.py`, ...). Read their callers
  first. Do not copy them.
- Edits to existing files are surgical and confined to the sections this brief
  names. Do not touch `mcp_server/app.py` (`INSTRUCTIONS`), `mcp_server/prompts.py`,
  `skills/`, or other tools' docstrings: stream S8 rewrites all model-facing text at
  the end. The four new tool names are already named in `INSTRUCTIONS`.
- A catalog built from public data is a SQLite file under `data/` produced by a
  `build_<name>.py` script in the repo root (style: `build_pop_freq.py`,
  `build_genome_summary.py`; exit codes 0/1/2; idempotent; prints what it did), with
  a path function in `mcp_server/config.py` and an env override, opened read-only.
  A missing catalog must degrade to a clear `notes`/error message, never a crash.
- Small curated data ships as versioned JSON inside `mcp_server/` (precedent:
  `mcp_server/traits_panel.json`, validated at load, never raises at import).
- Per-genome derived data is written by a build step into the genome's own
  `result.sqlite` (precedent: `build_genome_summary.py`, hooked into `webapp.py`
  with `_safe_step` after the `genome_summary` step) and must have a live fallback
  or a clear "not built yet" message for genomes ingested before the step existed.

**Tool conventions**
- `@mcp.tool()` over `@tool_guard`; structured errors through `GenoscopeError`;
  results carry `notes` and `next` (ready-to-call follow-ups; a failing `next` check
  never fails the tool); usage logging comes with `tool_guard`.
- The tool docstring is the description clients see: open with "Use when ...",
  at most 1,500 characters after whitespace normalisation
  (`tests/test_steering_text.py` enforces this and that every `name(arg=...)`
  written in any description is a real tool and parameter).
- Honest output: say what was measured, what was assumed and what could not be
  determined. On this product a site with no row is "assumed reference" only on a
  WGS-like genome (`_looks_like_wgs`) and is labelled as an assumption; with a
  coverage track, use it.

**The genome**
- `result.sqlite`, table `variants(chrom, pos, rsid, ref, alt, qual, filter, gt, dp,
  gq, info)`; GRCh37, `chr`-prefixed contigs, plus strand; only non-reference PASS
  calls are stored; unphased `gt` (`0/1`, `1/1`, `1/0`); multi-allelics split and
  indels left-aligned (`bcftools norm -f ref -m -any`); `info` is `.`; `rsid` can be
  missing or a newer merged id, so join by position and alleles, not by rsID alone.
  The production WGS genome has 4.87M rows, no coverage track, and its ancestry is
  inferred by `infer_ancestry` (superpopulations AFR/AMR/EAS/EUR/SAS).
- There is **no real genome and no reference data on this machine**. Tests are
  hermetic with small fixtures (see `tests/test_fun_traits.py`,
  `tests/test_summary_hooks.py` for the fixture style). The orchestrator runs the
  real-data checks; implementers must not access any deployment or credentials and
  must never send genome data to an outside service.

**Tests and verification**
- New tests in `tests/test_<stream>.py`; each test's docstring says why the
  behaviour matters (repo `CLAUDE.md` rule 8). No skipped tests.
- Commands (both must pass, zero skips):
  `GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests`
  and
  `GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py`.
  Baseline before this stream: 425 tests OK, upload 6/6.
- Any build script that reads public data must be run once for real against the
  real public source (downloads under
  `/tmp/claude-1000/s/470482332199/scratchpad/dl/<stream>/`, never inside the repo;
  delete files over 5 MB afterwards) and the outcome reported with counts.
- Update `specs/mcp.spec.md` only for this stream's own tool/section.
- No git push, no PR, no deploy. Never touch `/home/robert/genex`.
