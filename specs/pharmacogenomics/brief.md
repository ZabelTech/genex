# Brief: pharmacogenomics (stream S3 of insight surface v2)

Worktree: `/home/robert/genex-wt/pharmacogenomics`, branch `feat/pharmacogenomics`.
All paths below are relative to that worktree. Feature directory:
`specs/pharmacogenomics/`. Read `research.md` in this directory first: it holds the
verified CPIC facts, the coordinate method, the gene table, the calling algorithm,
the inverted sites, and the pitfalls. `decisions.md` is binding. The older sketch
`specs/backlog/pgx-star-alleles.spec.md` is superseded by this stream (move it to
`specs/implemented/` with a pointer to the new spec when done).

## Problem
Drug-response genetics is the most actionable thing a genome can tell a healthy
person, and nearly everyone carries at least one relevant variant. The answer is a
pair of star alleles per gene, not a single SNP, so reading SNPedia pages one
variant at a time (what the server does today) gives the wrong picture.

## What to build
1. **`build_pgx_data.py`** (development-time, repo root): pulls allele
   definitions, allele function and activity values, the function-pair → phenotype
   lookup and the gene–drug pairs with CPIC level and guideline URL from the CPIC
   API; takes normalised GRCh38 REF/ALT from PharmCAT's positions VCF; lifts every
   site to GRCh37 plus strand; verifies each reference base against GRCh37 (a local
   FASTA when given, otherwise the public Ensembl GRCh37 sequence endpoint); marks
   the sites where the GRCh37 reference base is itself the star-allele base; and
   writes the versioned bundle `mcp_server/pgx_panel.json` (about 90 KB) with
   provenance (CPIC version, date accessed, counts). The output is checked in; the
   tool never calls an outside service.
2. **Tool `pharmacogenomics(gene=None)`** in the new module `mcp_server/pgx.py`,
   returning one result per gene:
   - the defining sites with the person's call at each (genotype, call quality,
     or "assumed reference" / "not covered"), and how many were assumed;
   - **all diplotypes consistent with the unphased calls**, each with its
     function pair, activity score where the gene uses one, and phenotype;
   - one `phenotype` only when every consistent diplotype gives the same one;
     otherwise `phenotype: null`, the distinct candidates listed, and a plain
     explanation of the ambiguity;
   - the drugs affected (drug, CPIC level, guideline URL, and the CPIC
     classification word when bundled) for the called phenotype;
   - `confidence` from a small closed vocabulary, caveats, and `next`.
   Genes that cannot be called from this kind of data are listed in the same
   response under `not_callable` with the reason each.
3. **Single-variant genes** (VKORC1, ABCG2, CYP4F2) are reported as the genotype at
   their one site with CPIC's wording for it, not as star-allele diplotypes.
4. **DPYD and SLCO1B1** follow their guideline-specific paths (research §Calling
   algorithm): DPYD an activity score from the variants found with the phase
   caveat; SLCO1B1 falls back to the rs4149056 genotype when no star call survives.

## Files this stream may edit
- New: `build_pgx_data.py`, `mcp_server/pgx.py`, `mcp_server/pgx_panel.json`,
  `mcp_server/PGX_DATA.md` (attribution, versions, licence note),
  `tests/test_pharmacogenomics.py`.
- `mcp_server/server.py` (one import), `specs/mcp.spec.md` (own section; §17's
  deferral of guideline prose stays), the backlog spec move.
- Nothing in `mcp_server/tools.py` or `schemas.py` except making an existing helper
  importable if unavoidable (say so in the hand-back).

## Out of scope
- CYP2D6, G6PD, HLA genes, and any gene needing copy-number, structural or HLA
  typing (reported as not callable, see decisions).
- Guideline recommendation prose and dosing advice (links only).
- Reading the raw DeepVariant VCF's RefCall records to confirm reference sites
  (named as the first follow-up).
- Showing results in `discover` (stream S7 reads this stream's output).
- Instructions, prompts, skill text (stream S8).

## Success criteria
- Hermetic tests against the real bundle (not a toy one) cover at least:
  an all-reference genome on each diplotype gene gives the expected reference
  diplotype, **including the inverted sites** (a WGS-like genome with no row at
  CYP3A5 rs776746 is `*3/*3`, not `*1/*1`; the CYP2C19 and DPYD inverted sites
  likewise); CYP2C19 `*1/*2`, `*2/*2`, `*2/*17`, `*1/*17`; the TPMT `*1/*3A`
  versus `*3B/*3C` ambiguity returns both and `phenotype: null` with both
  candidates; CYP2C9 `*1/*3`; SLCO1B1 fallback; a DPYD decreased-function variant;
  a UGT1A1 repeat genotype; each single-variant gene; a defining site with a
  low-confidence call; a non-WGS genome (no assumed reference → confidence drops
  and nothing is called normal by default); `gene=` filter and unknown gene error;
  CYP2D6 appears under `not_callable`; missing/invalid bundle → clear message.
- A bundle-integrity test: every defining site has GRCh37 chrom/pos/ref/alt,
  every allele of every v1 gene has a function, and the inverted-site list matches
  research §Reference-assumed sites.
- `build_pgx_data.py` is run for real; site counts, lifted and REF-verified
  counts and the bundle size are reported and compared with the research (595 SNV
  sites and 13 indel/repeat sites lifted and verified at research time).
- Phenotype frequencies implied by 1000 Genomes allele frequencies are not
  required; but the hand-back lists, per gene, the diplotype an all-reference
  genome receives, for the orchestrator to check against CPIC.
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

**Two pitfalls found in review of a sibling stream (binding for every new tool)**
- Annotate the tool function `-> <YourOut> | ErrorOut`. FastMCP validates the return
  value against the annotation; with `-> <YourOut>` alone every structured error
  from `tool_guard` becomes a `ToolError` and the model never sees the message.
  At least one test must call the tool through `mcp.call_tool(...)` on an error
  path and expect the structured error.
- If the result model overrides `cap()` or rebuilds `next`/notes after
  `super().cap()` measured the payload, the response can exceed the budget.
  Account for anything added before measuring, and assert
  `len(out.model_dump_json()) <= budget` in the truncation test.
