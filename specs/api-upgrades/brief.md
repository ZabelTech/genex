# Brief: api-upgrades (stream S6 of insight surface v2)

Worktree: `/home/robert/genex-wt/api-upgrades`, branch `feat/api-upgrades`. All paths
below are relative to that worktree. Feature directory: `specs/api-upgrades/`.
Read `research.md` in this directory first: it maps the code (with file:line) and the
PGS Catalog metadata, and lists pitfalls. `decisions.md` is binding.

## What to build (three small parts)

**Part 1 — polygenic score upgrades**
- `polygenic_scores(best_per_trait=False)`: when true, keep one score per trait,
  using the same trait key and tie-break that the `polygenic_extremes` lens of
  `discover` already uses (one shared helper, so the two cannot disagree). Collapse
  before sorting and paging; `total_matches` counts collapsed results.
- A per-score `validation` block from PGS Catalog performance metadata: how many
  published evaluations exist, in which ancestries, whether any is by a publication
  other than the score's own, and one headline evaluation (metric label verbatim,
  value, interval if given, sample size, ancestry). Built by a new
  `build_prs_performance.py` into a small separate SQLite file.
- The validation signal informs the polygenic evidence grade (`_grade_prs`) as
  decided in `decisions.md`; metric values never set the grade.

**Part 2 — vocabulary through a tool**
- `list_vocabulary(kind, contains=None, limit, offset)` in a new module
  `mcp_server/vocabulary.py`: the polygenic topics and the MeSH descriptors that the
  resources `genome://prs/topics` and `genome://mesh` expose, searchable and paged,
  for clients whose model cannot read resources. The resources stay unchanged.

**Part 3 — call confidence on findings**
- `query_findings` results of type `snpedia` carry `call` (depth, genotype quality,
  filter, low-confidence flag) the way `discover` insights do. Supersedes
  `specs/backlog/genotype-confidence.spec.md` (stale in 11 places per research §5);
  move that backlog file to `specs/implemented/` with a note pointing to this spec.

## Files this stream may edit
- New: `build_prs_performance.py`, `mcp_server/vocabulary.py`, `tests/test_api_upgrades.py`.
- `mcp_server/tools.py`: only the `polygenic_scores` section, the `_query_findings`
  code that builds snpedia findings, `_grade_prs` / the collapse helper in the
  discover section (minimal, behaviour-preserving for `discover` except the grade
  rule in decisions.md), and the two tool docstrings concerned.
- `mcp_server/schemas.py`: `RiskFactor` (+`validation`), `Finding` (+`call`), moving
  `CallQuality` above `Finding` if needed, new small models.
- `mcp_server/config.py`: path function for the new file. `mcp_server/server.py`: one import.
- `specs/mcp.spec.md` (own sections), existing tests only where a pinned field set
  or description changes (list each edit in the hand-back).

## Out of scope
- Any change to `prs.db` or its build scripts (see decisions D1).
- Filter parameters for call quality; configurable thresholds.
- Instructions, prompts, skill text (stream S8).

## Success criteria
- Hermetic tests cover: collapse equals discover's choice for the same inputs;
  validation block present/absent/ancestry-mismatch cases; grade rule; missing
  performance file degrades to `validation: null` with unchanged grades;
  `list_vocabulary` paging and filtering for both kinds, unknown kind error;
  `call` on findings with and without `dp`/`gq` columns.
- `build_prs_performance.py` run once against the real PGS Catalog metadata; row
  counts reported and compared with research §3 (24,088 evaluations expected at
  the time of research).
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
