# Brief: `genome_summary` tool + result hooks on the older tools

## Feature description

Two related additions that make the genex MCP server easier for an agent to turn into
interesting, well-grounded answers:

1. A small new tool, `genome_summary`, that gives an opening overview of the genome in
   one cheap call: how many variants, what kinds, how many are not matched to dbSNP,
   a sex check, call-quality and coverage summary, how much annotated material exists,
   and which calls to make next.
2. "Result hooks" on the five older tools (`query_variant`, `query_findings`,
   `infer_ancestry`, `search_literature`, `polygenic_scores`): small deterministic
   additions to their results that tell the agent why a result is notable and what to
   call next, and SNPedia page content as plain text instead of raw wikitext.

The user's goal for the whole product: the agent should find "interesting and valuable
facts about the user's genome ... both entertaining, interesting, as well as proven in
science", and do so "more easily".

## Where to work

- Worktree: `/home/robert/genex-wt/summary-hooks` (local branch `feat/summary-hooks`,
  created from the local `integration` branch at `1b03f9a`). Read code and write
  documents here only.
- Do NOT read from or write to `/home/robert/genex` (the main checkout has another
  session's uncommitted work) or the other worktrees under `/home/robert/genex-wt/`.
- Do not commit, push, deploy, or run `fly`. The orchestrator commits and merges.
- A parallel feature (`fun-traits`, a new `fun` lens inside the `discover` section of
  `mcp_server/tools.py` plus a small field on the `Insight` model) is being built in
  another worktree at the same time and will be merged with this one. To keep that
  merge clean: do not modify the `# ─── discover ───` section of `tools.py` or the
  discover models in `schemas.py` (`Insight`, `DiscoverOut`, `Rarity`, `Evidence`,
  `CallQuality`, `BaseRate`). Reuse discover's pure helpers by calling them. Put new
  tests in a new file (`tests/test_summary_hooks.py`); do not edit
  `tests/test_tools.py` or `tests/test_discover.py`.

## Context from conversation

### Why

A review of all model-facing text and results found:

- Tool results carry only technical caveats. Nothing in a result says why it is
  notable or what to call next. The repo's own research
  (`research/mcp-client-steering.md`) concludes that tool descriptions and tool results
  are the most reliable steering channel, because some clients drop server
  `instructions`. Results are currently used for steering only on errors (`suggestion`).
- `Finding.content` for SNPedia findings is raw MediaWiki wikitext (`_wikitext`,
  tools.py:62): templates such as `{{Rsnum|...}}` and `{{ population diversity ...}}`,
  `[[links]]`, `{{PMID|123|OA=1}}`. The model has to translate it, and it costs
  response budget (`max_response_chars`, default 100,000).
- A new session has no cheap "what is in this genome" call. A user faces a blank chat
  box; an agent's first call is a guess.

The `discover` tool (already on this branch; spec at
`specs/implemented/insight-discover.spec.md`) introduced the pattern to follow: every
user-facing string is built deterministically by code from templates, each insight
carries `next` drill-down calls as strings, and degradations are reported in `notes`
(repo `CLAUDE.md` Rule 5: code for deterministic work, the model only narrates; Rule
11: fail loud).

### Proposed design (recommendations; ground them in the code)

**`genome_summary()`**: no required parameters. Candidate content, all from local
data, every part optional with graceful degradation and a note when a source is absent:

- Subject line from the genome `meta` table (`subject_name`, `subject_sex`,
  `subject_age`; see `config.genome_demographics`).
- Variant counts from the genome `variants` table (columns: chrom, pos, rsid, ref, alt,
  qual, filter, gt, dp, gq, info): total, SNV vs indel, heterozygous vs homozygous-alt,
  transition/transversion ratio, per-chromosome-class counts (autosomes, X, Y, M).
- Variants with no rsID. Word this carefully: it means "not matched to a dbSNP record
  by the annotation step", which includes genuinely uncatalogued variants and
  annotation misses. Do not call them novel or private mutations.
- Sex check from chrX heterozygosity and chrY call count, reported as an inferred value
  next to the recorded `subject_sex`, with a note when they disagree. Never a hard label.
- Call quality: median or mean `dp` and `gq`.
- Coverage: a summary of the optional `callable_regions` table when present; when it is
  absent say that homozygous-reference cannot be distinguished from "not sequenced".
- How much annotated material exists: number of carried SNPedia genotypes (by repute),
  number of polygenic scores evaluated, size of the literature corpus, inferred
  ancestry. Reuse existing internals (`_carried_genotypes`, `_infer_ancestry`,
  `_polygenic_scores` or cheaper counts) rather than new queries where practical.
- `next`: the calls worth making next, e.g. `discover()`,
  `discover(lens='good_news')`, `infer_ancestry()`.

Performance matters: the production genome has about 4.9 million variant rows in a
roughly 500 MB SQLite file, so whole-table aggregates take seconds. The spec must set
a budget and say how it is met (for example one pass that computes all aggregates,
memoised in-process per genome file path + size + mtime, the same signature idea as
`config.catalog_sig`). The orchestrator can time a query read-only on the real genome
if the spec needs a number.

Out of scope for the summary: anything needing allele frequencies ("how many rare
variants"), functional consequence, ClinVar, haplogroups. Those need data the server
does not have.

**Result hooks on the older tools** (additive fields unless stated):

1. `next: list[str]` on each tool's top-level output (`VariantsOut`, `FindingsOut`,
   `AncestryOut`, `LiteratureOut`, `PrsOut`): at most three deterministic follow-up
   calls as strings, in the `by_id_hint()` / discover `next` style. Examples: after
   `infer_ancestry`, `query_findings(population='EUR')` and `discover()`; after a
   `query_variant` hit, `query_findings(rsid='rs…')`. Every emitted string must be a
   call that resolves against the fixtures (discover has such a test; mirror it).
2. Plain-text SNPedia content: convert wikitext to readable text for
   `Finding.content` (snpedia and genoset findings). Keep the prose; turn
   `{{PMID|123|…}}` into `PMID 123`, `[[target|label]]` into `label`; drop
   infobox-style templates whose data is already exposed in structured fields.
3. A human rarity phrase on `Finding` when `population_geno_freq` is present, reusing
   discover's `_rarity_phrase` (e.g. "about 1 in 40 people of EUR ancestry").
4. A plain evidence label next to `evidence_tier` on pmid findings and `Article`,
   reusing discover's tier labels ("a meta-analysis, systematic review or guideline").

### Judgement calls to surface (do not silently decide)

1. **Plain-text content: replace or add?** Options: (a) `content` becomes cleaned text
   (smaller, more useful to a model; changes what existing clients receive); (b) keep
   `content` as wikitext and add a new plain-text field (no behaviour change, but
   doubles payload); (c) a `content_format` parameter defaulting to plain text. The
   conversation's recommendation is (a), because no known client parses the wikitext
   and the response cap makes the smaller payload valuable. Note that the
   `{{ population diversity }}` and genotype tables are dropped under (a); their data is
   available through `population=` and structured fields.
2. **Should `genome_summary` be memoised in-process**, or computed at ingest into the
   genome's `meta` table? Recommendation: in-process memo keyed by the genome file
   signature; no ingest change, existing genomes work unchanged.
3. Anything else that is a product tradeoff rather than an engineering choice.

### Facts verified in this conversation

- Layout: tools in `mcp_server/tools.py`, output models in `mcp_server/schemas.py`,
  the FastMCP instance and `INSTRUCTIONS` in `mcp_server/app.py`, prompts in
  `mcp_server/prompts.py`, resources in `mcp_server/resources.py` (resources wrap the
  tools, so tool output changes flow through them). As-built spec: `specs/mcp.spec.md`.
- Plumbing every tool follows: `@mcp.tool()` over `@tool_guard`; blocking SQLite work
  via `asyncio.to_thread`; errors via `GenoscopeError` -> `ErrorOut`; list outputs
  subclass `Capped` (`specs/implemented/response-size-limit.spec.md`); usage logging via
  `tool_guard` (`specs/implemented/usage-logging.spec.md`); every data source optional.
- No in-process caching exists in `mcp_server/` today; config paths are resolved per
  call so a new upload is picked up without a restart. A memo must respect that.
- On the real production genome (measured read-only on 2026-12-10): 1,445 carried
  SNPedia genotype findings (431 with magnitude >= 1; 93 Good, 267 Bad), no firing
  genosets, 2,051 polygenic scores with coverage >= 0.9, 157,908 articles in the
  per-genome corpus, ancestry EUR at confidence 1.0. The raw VCF behind it had about
  4.7 million PASS records including chrY (7,451) and chrM (10).
- The ingest pipeline PASS-filters and splits multi-allelic records
  (`annotate_vcf.sh`), so `filter` is PASS on every stored row.
- The MCP SDK pin on this branch is `mcp>=1.30,<2`; write against the existing
  `FastMCP` 1.x API as the current tools do. Do not touch `requirements.txt`.
- Test baseline on this branch: `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s
  tests -v` runs 255 tests OK; `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py`
  is 6/6. A working interpreter with the requirements installed is
  `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` (run from the worktree
  root).

## Constraints

- Local data only: no external calls, no new data files. One new per-genome precompute
  step is allowed and decided (decisions.md D4, revised after timing): the earlier
  in-process-memo recommendation in this brief is superseded.
- Non-goals (separate work): rewriting `INSTRUCTIONS`, prompts or tool descriptions
  beyond the minimal docstring mention of new fields (a text pass follows this feature);
  the `fun` lens / traits panel; adding `dp`/`gq`/filters to `Finding`
  (`specs/backlog/genotype-confidence.spec.md` stays in backlog); default ancestry
  inference inside `query_findings`; SDK 2.x.
- Existing tests must pass unmodified unless a decided behaviour change (the content
  format) requires updating an assertion; list every such assertion in the spec.
- Follow the repo `CLAUDE.md`.

## Repo conventions

- No spec template; neighbouring specs are the style guide
  (`specs/implemented/insight-discover.spec.md` is the most recent).
- Working directory for this feature: `specs/summary-hooks/` (brief, spec, plan,
  decisions). After implementation the spec is copied to
  `specs/implemented/summary-hooks.spec.md` and `specs/mcp.spec.md` §8 is updated.
