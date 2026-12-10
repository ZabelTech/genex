# Brief: clinical-variants (stream S2 of insight surface v2)

Worktree: `/home/robert/genex-wt/clinical-variants`, branch `feat/clinical-variants`.
All paths below are relative to that worktree. Feature directory:
`specs/clinical-variants/`. Read `research.md` in this directory first: it holds the
verified ClinVar facts and counts, the star mapping, the full ACMG SF v3.3 table,
the GenCC facts, and the traps. `decisions.md` is binding.

## Problem
The server cannot say which clinically classified variants the person carries. The
only ClinVar information is a stale text snapshot inside some SNPedia pages. This is
the highest-value and the most sensitive part of the product, so it is a separate
tool that is used only when the person asks.

## What to build
1. **`build_clinvar.py`** → `data/clinvar.db` from the ClinVar GRCh37 VCF (local
   path or download): the pathogenic / likely pathogenic records and their
   low-penetrance variants (decisions D2), with `chr`-prefixed contigs (`MT` →
   `chrM`), position, ref, alt, variation id, allele id, rsID when present,
   significance, review status and stars, conditions with their MONDO/MedGen ids,
   genes, molecular consequence, origin, the ClinVar-supplied allele frequencies,
   and the release date. Also loads GenCC gene–disease inheritance into the same
   file. Path function + env override in `mcp_server/config.py`.
2. **`mcp_server/acmg_sf.json`**: the ACMG SF v3.3 list (84 genes: gene, phenotype,
   inheritance, reporting rule, version added, citation), validated at load.
3. **Tool `clinical_variants`** in the new module `mcp_server/clinical.py`. It joins
   the genome to the catalog by chrom, position and alleles (never by rsID alone)
   and returns findings with: gene(s), condition(s), significance, stars and the
   review status in words, zygosity as called, call quality (the same `call`
   object and low-confidence rule `discover` uses), ClinVar ids and a ClinVar URL,
   inheritance for the matched condition when known, an `interpretation` field
   from a small closed vocabulary (for example `carrier`, `consistent_with_affected`,
   `single_variant_recessive_or_dominant_unclear`, `risk_allele_low_penetrance`),
   whether the gene is on the ACMG list and whether the ACMG reporting rule is met,
   caveats, and `next` calls. Parameters: `min_stars`, `gene`, `acmg_only`,
   `include_sensitive`, paging. Every response states the ClinVar release, that
   this is research-grade sequencing which needs confirmation in a clinical lab
   before any decision, how many findings were held back by each default, and what
   the tool cannot see (decisions D3, D9).
4. **Ordering:** ACMG reportable first, then by stars, then homozygous before
   heterozygous, then by call quality.

## Files this stream may edit
- New: `build_clinvar.py`, `mcp_server/clinical.py`, `mcp_server/acmg_sf.json`,
  `tests/test_clinical_variants.py`.
- `mcp_server/config.py` (path function), `mcp_server/server.py` (one import),
  `DEPLOY.md` (catalog build note), `specs/mcp.spec.md` (own section).
- Nothing in `mcp_server/tools.py` or `schemas.py` except, if unavoidable, making an
  existing helper importable (say so in the hand-back).

## Out of scope
- Showing ClinVar findings in `discover`, grades, `actionability`/`sensitivity`
  fields (stream S7 reads this stream's output).
- Benign / uncertain / conflicting records; somatic and oncogenicity fields;
  copy-number and structural variants; repeat expansions; risk-factor-only alleles
  such as APOE ε4.
- Instructions, prompts, skill text (stream S8).

## Success criteria
- Hermetic tests with a small fixture catalog cover at least: a 2-star pathogenic
  heterozygote in a recessive gene (carrier wording), a homozygote in a recessive
  gene, a heterozygote in a dominant ACMG gene, a gene with both dominant and
  recessive conditions (no "carrier only" wording), HFE C282Y heterozygous versus
  homozygous against the ACMG rule, a 1-star finding held back by default and
  counted, a sensitive-gene finding hidden by default and counted, an indel match,
  an allele mismatch at the same position (no finding), a low-confidence call, a
  somatic-only record (never reported), chrX in a genome inferred male, a chrM
  record, missing catalog (clear message, no crash), and the star mapping for
  every review-status string in research §3.
- `build_clinvar.py` is run for real once against the current ClinVar GRCh37 VCF
  (about 200 MB, within a 600 MB scratch budget) and GenCC; counts by
  significance and stars are reported and compared with research §2; the built
  file's size is reported.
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
