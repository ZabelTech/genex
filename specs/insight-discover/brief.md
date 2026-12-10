# Brief: Insight envelope + `discover` tool

## Feature description

Add one new MCP tool, `discover`, that returns a ranked, mixed list of "insights"
about the user's genome in a single shared envelope, so an agent can find
interesting, valuable and well-supported facts without already knowing what to
ask. Version 1 uses only data the server already has (SNPedia genotype findings,
genosets, polygenic scores). The user's words for the goal: the API surface should
enable the agent "to find interesting and valuable facts about the user's genome.
It should be both entertaining, interesting, as well as proven in science."

## Where to work

- Worktree: `/home/robert/genex-wt/insight-discover` (local branch `integration`,
  created from `main` at `4e74d75`; all changes for the next release collect here
  and ship later as one pull request). Read code from here and write documents here.
- Do NOT read from or write to `/home/robert/genex` (the main checkout). Another
  session has unrelated uncommitted edits there (`tests/test_tools.py`,
  `tests/test_upload.py`, `webapp.py`, `templates/index.html`,
  `build_callable_regions.py`). Expect a merge on `tests/test_tools.py` later; keep
  new tests in a clearly separated block or a new test file to make that easy.
- Do not commit, push, deploy, or touch the Fly apps. `main` auto-deploys on push.

## Context from conversation

### Why this feature (review of the current surface)

The server has five tools (`query_variant`, `query_findings`, `infer_ancestry`,
`search_literature`, `polygenic_scores`), six `genome://` resources, three prompts.
It is a good retrieval API but weak for discovery:

1. The agent has to already know what to ask. The only browse path is
   `query_findings(min_magnitude=3, order_by='magnitude_desc')` (what the
   `genome_overview` prompt uses). SNPedia magnitude is a wiki editor's subjective
   score: it leads with alarming findings and hides low-magnitude but entertaining
   traits and good news.
2. "Proven" is graded on papers, not on claims. `evidence_tier` (1..4, see
   `specs/implemented/evidence-tier.spec.md`) describes a publication type. Nothing
   tells the agent how well supported a genotype-to-trait claim is.
3. Rarity is opt-in. `population_geno_freq` / `frequency_flag` only appear when the
   caller passes `population` to `query_findings`, although the server can infer it
   (`infer_ancestry`).
4. Call quality (`dp`, `gq`) is not on findings
   (`specs/backlog/genotype-confidence.spec.md` is the unbuilt proposal).
5. Polygenic scores come back as a flat list of up to ~2,700 scores with several
   scores per trait and no notion of "which of these are unusual for this person".
6. Tool results carry only technical caveats. The repo's own research
   (`research/mcp-client-steering.md`) concludes tool descriptions and tool results
   are the most reliable steering channel, because some clients drop server
   `instructions`. Results currently say nothing about why an item is notable or
   what to call next.

### Proposed design (recommendations from the conversation; ground them in the code)

**Additive only.** New tool + new output models. No change to the output of the
five existing tools, so existing clients are unaffected.

**Insight envelope** (new Pydantic model in `mcp_server/schemas.py`), one shape for
every source:

- `id` (rsid, `gsNNN`, or PGS score id) and `kind`
  (`genotype` | `genoset` | `polygenic_score`), `source` (`snpedia` | `pgs_catalog`).
- `title`: short structured label (gene + SNPedia summary, or the PRS trait label).
  No full wikitext / abstract in the envelope: `content` stays out to keep the
  payload small; drill-down fetches it.
- `gene`, `genotype` where applicable.
- `direction`: good / bad / neutral-or-unknown, from SNPedia `repute`; null for PRS.
- Rarity: the genotype frequency in the user's own superpopulation, plus a
  deterministic human phrase (e.g. "about 1 in 40 people of EUR ancestry"). Default
  population = the server's own ancestry inference when the caller passes none; if
  ancestry cannot be inferred, rarity is null, never invented. For PRS the
  equivalent is the percentile.
- Evidence: a grade (A to D) plus a `basis` string that says exactly what the grade
  rests on, plus the PMIDs. See the judgement call below.
- Effect size where available (SNPedia `magnitude`; PRS percentile / raw score).
- Call confidence: `dp`, `gq`, `filter`, and a single `low_confidence` flag, per the
  design in `specs/backlog/genotype-confidence.spec.md`. State how this feature
  relates to that backlog spec (supersedes it for `discover` only, or leaves it).
  Note the ingest pipeline PASS-filters, so `filter` is PASS for every stored row.
- `caveats`: list (reuse the PRS caveats; add `clump` / correlation notes, ancestry
  mismatch, low confidence).
- `next`: the drill-down call(s) as strings, in the style of the existing
  `by_id_hint()` methods (e.g. `query_findings(rsid='rs…')`,
  `polygenic_scores(score_id='PGS…')`).

**`discover` tool**: roughly
`discover(lens='surprising', min_evidence='B', population=None, limit=5, offset=0)`.

Lenses for v1, all computable from existing data:

- `surprising`: genotypes that are rare in the user's ancestry and adequately
  supported.
- `good_news`: protective / favourable findings (`repute='Good'`).
- `risks`: unfavourable findings (`repute='Bad'`), highest effect first.
- `polygenic_extremes`: polygenic scores where the user is in the top or bottom tail
  of the reference distribution. Must return the base rate alongside, e.g. "N scores
  in the top/bottom 5%; about X expected for anyone", so the agent does not present
  being extreme on some of ~2,700 scores as remarkable in itself. Several scores
  exist per trait and there is no best-per-trait collapse yet
  (`specs/implemented/prs-scoring.spec.md`, "Potential improvements"); the spec must
  say how duplicates per trait are handled.

Small default `limit` on purpose: the product goal is three to five well-chosen
findings, not a list of everything.

**Ranking is deterministic code** (repo CLAUDE.md Rule 5: code for deterministic
transforms, the model only for judgement). The model narrates; it does not rank.

**Correlated findings**: reuse the LD clump logic (`_assign_clumps`,
`_collapse_clumps`) so a lens does not return five findings from one LD block.

**Tool description**: open with one "use this when…" line and two or three example
calls, then parameters. Keep it short (the existing descriptions total ~6,900 chars
and read like implementation notes; `query_findings` alone is ~2,500). Repeat in the
description any rule that is load-bearing for correctness, since `instructions` may
be dropped by the client.

**Fits the existing plumbing**: `@mcp.tool()` + `@tool_guard`; output model
subclasses `Capped` with `LIST_FIELD` (`specs/implemented/response-size-limit.spec.md`);
usage logging via `tool_guard` (`specs/implemented/usage-logging.spec.md`);
structured errors via `GenoscopeError`; every data source optional with graceful
degradation (a missing `prs.db` or `pop_freq` table must degrade, not crash, and
must say so: Rule 11); blocking SQLite work off the event loop (`asyncio.to_thread`).

### Judgement calls to surface (do not silently decide)

1. **What the evidence grade means in v1.** The real target is a claim-level grade
   (ClinVar review stars, CPIC levels, replicated GWAS), but none of that data is in
   the server yet. With local data only, a grade can be derived from (a) the PMIDs a
   SNPedia page cites (`snpedia_references`) joined to the local corpus
   `evidence_tier`, and (b) for PRS, that the score is a published PGS Catalog score
   with adequate `coverage`, a reference distribution and no caveats. That is a
   proxy. Options: ship the proxy with an honest `basis` string; ship without a
   grade until claim-level data exists; or ship a coarser two-level label. The
   conversation's recommendation: ship the proxy, named and described honestly, with
   `basis` spelling out what it rests on, and keep the field shape stable so
   ClinVar/CPIC can upgrade it later.
2. **Default `min_evidence`.** Recommendation: `B`, so weak findings are opt-in.
   Check against real data shape that this does not make the default call return
   nothing (the local PubMed corpus is per-genome and may not hold every cited PMID).
3. **Whether `discover` infers ancestry itself by default** (recommended) or requires
   `population` to be passed, as `query_findings` does today.

### Facts verified in this conversation

- Repo layout and the as-built spec: `specs/mcp.spec.md` (see §6 schema strategy,
  §7.2 local sources, §8 tools). Tools live in `mcp_server/tools.py`, models in
  `mcp_server/schemas.py`, the FastMCP instance and `INSTRUCTIONS` in
  `mcp_server/app.py`, prompts in `mcp_server/prompts.py`.
- Rarity source today is `pop_freq(rsid, population, genotype, freq)` in
  `data/snpedia.db`, built from SNPedia's HapMap population-diversity tables
  (`build_pop_freq.py`), attached by `_attach_population_freq`.
- dbSNP `FREQ` exists in the upstream dbSNP file, but it is not ingested
  (`annotate_vcf.sh` copies only the ID column) and its allele mapping is lost on
  the multi-allelic records the cache splits. So dbSNP frequencies are out of scope
  here; v1 rarity is limited to rsIDs that have SNPedia HapMap frequencies. Say so in
  the spec.
- The genome DB `variants` table has `dp`, `gq`, `qual`, `filter` (see `DDL` in
  `webapp.py`).
- `prs_scores` has no validation-metric column (AUC / R² are not stored).
- No data files are present locally (`data/`, `ref/`, `uploads/` are empty or
  absent); tests are hermetic over fixture DBs built in `tests/`.
- The MCP SDK pin is `mcp>=1.30,<2` on this branch (bumped from `1.27.*`, commit
  `68d0fd7`). Write against the existing `FastMCP` 1.x API exactly as the
  current tools do; do not touch `requirements.txt`.

## Constraints

- Local data only: no external API calls, no new build steps or data downloads.
- Non-goals for this feature (each is a later, separate feature): a curated
  fun-traits panel / `fun` lens, pharmacogenomic star alleles, ClinVar / carrier
  status, haplogroups / lineage, dbSNP or gnomAD frequencies, PRS best-per-trait
  collapse as a general `polygenic_scores` option, rewriting server `INSTRUCTIONS`,
  `GoodBasePrompt` or the existing tool descriptions, any SDK 2.x work.
- Follow the repo `CLAUDE.md`: simplicity first, surgical changes, fail loud, tests
  that encode why behaviour matters, match existing conventions.
- Tests must be runnable the way CI runs them (`.github/workflows/tests.yml`):
  `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v`, plus
  `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py`.

## Repo conventions

- No spec template file exists. Neighbouring specs are the style guide:
  `specs/implemented/*.spec.md` and `specs/backlog/*.spec.md` (status line, Motivation,
  "Current behaviour (grounded)", Design, schema/API changes, files in play,
  verification, caveats / non-goals).
- Lifecycle folders: `specs/backlog/` → `specs/implemented/`. This feature's working
  directory is `specs/insight-discover/` (brief, spec, plan, decisions); after
  implementation the spec is copied to `specs/implemented/insight-discover.spec.md`
  and `specs/mcp.spec.md` gets its tool entry.
- Specs cross-reference each other as `[[spec-name]]`.
