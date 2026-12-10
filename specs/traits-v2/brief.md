# Brief: traits-v2 (stream S5 of insight surface v2)

Worktree: `/home/robert/genex-wt/traits-v2`, branch `feat/traits-v2`. All paths below
are relative to that worktree. Feature directory: `specs/traits-v2/`. Read first:
`verification.md` and `panel.verified.json` (the independently verified entries:
five multi-site models and one single-SNP trait, plus one held), then `research.md`
for background. The first round is in `specs/fun-traits/` (spec, decisions) and
`specs/implemented/fun-traits.spec.md`; its rules stay in force unless
`decisions.md` here says otherwise. `decisions.md` is binding.

## Problem
The fun lens of `discover` knows only single-SNP traits. The two traits people ask
about most — blood group and red hair — and correct answers for lactase
persistence, bitter taste and secretor status outside the simplest case need
several sites read together.

## What to build
1. **A multi-site model type in the traits panel.** `mcp_server/traits_panel.json`
   moves to schema version 2 and gains a `models` list next to `traits`. A model
   has sites, named allele counters over those sites, a rule from a small closed
   set of rule types, pre-checks from a small closed set, outcomes, a no-call
   policy and, where needed, an ancestry gate. The spec must define this schema
   **machine-readably and minimally**: `panel.verified.json` describes the rules
   partly in prose (`inputs`, `pre_checks`), and those have to become data the
   loader can validate. Three rule types cover everything verified: a lookup table
   over counter tuples (ABO, TAS2R38, FUT2), a summed allele count with thresholds
   (MC1R), and "any listed allele present" (lactase).
2. **Engine in the fun lens** (`_discover_fun` section of `mcp_server/tools.py`):
   evaluate models alongside single-SNP traits and emit the same insight envelope
   (`outcome`, `self_check`, `category`, evidence, caveats, `call`, `rarity` where
   meaningful). Exact allele matching including indels; any row overlapping a model
   site that is not the exact expected REF/ALT makes the model "not determined";
   reference-assumed sites keep the existing WGS-only rule and caveat; a model
   whose result is "not determined" / indeterminate is still returned, sorted
   after determined ones, with the reason.
3. **Panel content** is delivered by the orchestrator from `panel.verified.json`
   once the spec fixes the schema (same arrangement as the first round: no
   converter script). Until then the implementer works against the schema with
   fixtures. Three models replace shipped single-SNP traits (lactase persistence,
   PTC bitter taste, secretor status): the old entries are removed in the same
   panel version, keeping their ids so nothing else needs renaming.
4. **Tests use the verified tables as the oracle:** every row of every rule table
   in `panel.verified.json` must reproduce through the real engine and the real
   panel, plus the reference-allele traps the verifier lists (ABO: the reference
   is O; TAS2R38: one counter counts the reference allele; photic sneeze: the
   reference is the more-sneezing allele).

## Files this stream may edit
- `mcp_server/traits_panel.json` (schema bump; content from the orchestrator),
  `mcp_server/tools.py` (only the fun-lens section and the panel loader),
  `mcp_server/schemas.py` (only if the insight envelope needs a field; prefer not),
  `tests/test_fun_traits.py` (existing tests that pin the 18-trait panel),
  new `tests/test_traits_v2.py`, `specs/mcp.spec.md` (fun-lens paragraph).

## Out of scope
- Eye- and hair-colour prediction models, Rh(D), the held Galaxolide trait.
- Any new single-SNP trait other than photic sneeze.
- Instructions, prompts, skill text (stream S8); ranking across lenses (stream S7).

## Success criteria
- Oracle tests as above for all five models; the six ABO conditions of
  `verification.md` J1 each have a test; the ancestry gate, the indel-evidence
  gate and the no-call policy each have a test; a non-WGS genome never gets an
  assumed-reference model result; a malformed model entry is skipped with a log
  line and never breaks the lens (existing loader behaviour).
- The existing fun-lens behaviour for the unchanged single-SNP traits is
  unchanged (existing tests still pass, edited only where they pin trait counts
  or the replaced ids' internals — list every edit).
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
