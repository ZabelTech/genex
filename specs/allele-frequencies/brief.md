# Brief: allele-frequencies (stream S1 of insight surface v2)

Worktree: `/home/robert/genex-wt/allele-frequencies`, branch `feat/allele-frequencies`.
All paths below are relative to that worktree. Feature directory:
`specs/allele-frequencies/`. Read `research.md` in this directory first: it holds the
verified source facts, measurements and pitfalls. `decisions.md` is binding.

## Problem
Rarity today exists only for SNPedia rsIDs (HapMap genotype frequencies in
`pop_freq`). For the other ~98% of the person's variants the server cannot say how
common they are, `genome_summary` cannot count rare variants, and later streams
(ClinVar, insight ranking) have no frequency to lean on.

## What to build
1. **One-time reference prep** (a new step in `setup.sh`, same style as the dbSNP
   cache step): from the 1000 Genomes phase 3 GRCh37 sites VCF produce a prepared,
   bgzipped, tabix-indexed file under `ref/` that keeps only AC/AN/AF and the five
   superpopulation AFs, has `chr`-prefixed contigs, no structural variants, and is
   left-aligned and split against the project reference.
2. **Per-genome build step** `build_allele_freq.py --genome result.sqlite
   [--sites <prepared file>]`: pure Python, streams the prepared file per contig
   against that contig's variants and writes a table `variant_freq` in the genome's
   `result.sqlite` (global AF and AFR/AMR/EAS/EUR/SAS AF for each variant seen in
   the reference set), plus `meta` keys recording source, version, counts and when
   it ran. Idempotent; exit codes 0/1/2 like `build_genome_summary.py`. Hooked into
   `webapp.py` with `_safe_step` **before** the `genome_summary` step.
3. **`query_variant`** returns, per record, a `frequency` object (global and
   per-superpopulation allele frequency, source label) or an explicit status:
   `not_seen` (contig covered by the reference set, variant absent), `no_reference`
   (contig not covered, e.g. chrM/chrY as research finds), or `not_built`.
4. **`genome_summary`** gains a `frequency` section: how many of the person's
   variants are common / low-frequency / rare / very rare / not seen, globally and
   in the person's inferred superpopulation when known, with honest wording
   ("not seen among 2,504 people in the 1000 Genomes reference set", never
   "novel"), split SNV vs indel because unseen indels are often call artefacts.
   Stored by `build_genome_summary.py` alongside the existing stats (bump its
   stats version so stale stored stats are recomputed); `null` with a note when
   the frequency table has not been built.
5. A small importable helper (in the new module `mcp_server/frequencies.py`) that
   other streams will call: given a connection and (chrom, pos, ref, alt), return
   the frequency record or status. Keep it minimal.

## Files this stream may edit
- New: `build_allele_freq.py`, `mcp_server/frequencies.py`, `tests/test_allele_frequencies.py`.
- `setup.sh` (one new step), `webapp.py` (one `_safe_step` line), `DEPLOY.md`
  (seed/backfill note), `build_genome_summary.py`.
- `mcp_server/tools.py`: only the `query_variant` and `genome_summary` sections
  and their two docstrings. `mcp_server/schemas.py`: `Variant`/`VariantsOut` and
  the genome_summary models only.
- `specs/mcp.spec.md` (own sections); existing tests only where a pinned field set
  changes (list each edit in the hand-back).

## Out of scope
- Using these frequencies inside `discover`, `query_findings` or ranking (stream S7).
- dbSNP `FREQ`, gnomAD (see decisions). Any change to `annotate_vcf.sh`.
- Instructions, prompts, skill text (stream S8).

## Success criteria
- Hermetic tests with a tiny prepared sites fixture cover: SNV, indel, split
  multi-allelic, duplicate reference records, AC=0 records, a variant absent from
  the set, a contig the set does not cover, rerun idempotence, a genome without the
  table (`not_built`), and the genome_summary counts adding up to the row count.
- The prep step and the build step are run for real on at least one whole
  chromosome of the real 1000 Genomes file (chr22; region fetch or the smallest
  practical download, within a 400 MB budget) against a synthetic genome made from
  a sample of that file's own sites plus fabricated absent ones; measured rates and
  counts reported.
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
