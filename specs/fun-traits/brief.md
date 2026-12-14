# Brief: curated fun-traits panel + `fun` lens in `discover`

## Feature description

Add a small, curated panel of well-replicated, tangible, self-checkable traits
(lactose tolerance, caffeine metabolism, earwax type, bitter taste and the like) and a
new `fun` lens in the existing `discover` tool that reports what the user's genome
says about each, in the same insight envelope as the other lenses. This is the
"entertaining" half of the product goal: the agent should find "interesting and
valuable facts about the user's genome ... both entertaining, interesting, as well as
proven in science". The entertainment hook is that the genome makes predictions the
user can check against their own life, which also builds trust in everything else.

## Where to work

- Worktree: `/home/robert/genex-wt/fun-traits` (local branch `feat/fun-traits`, created
  from the local `integration` branch at `1b03f9a`). Read code and write documents here
  only.
- Do NOT read from or write to `/home/robert/genex` (the main checkout has another
  session's uncommitted work) or the other worktrees under `/home/robert/genex-wt/`.
- Do not commit, push, deploy, or run `fly`. The orchestrator commits and merges.
- A parallel feature (`summary-hooks`: a new `genome_summary` tool plus small additive
  fields on the five older tools' outputs) is being built in another worktree and will
  be merged with this one. To keep that merge clean: confine code changes to the
  `# ─── discover ───` section of `mcp_server/tools.py`, the discover models in
  `mcp_server/schemas.py`, the new panel data file and a new test file
  (`tests/test_fun_traits.py`). Do not edit the older tools, `tests/test_tools.py` or
  `tests/test_discover.py` (if a discover test must change because the lens list
  changed, name the exact assertion in the spec).

## Context from conversation

### What exists

`discover(lens, min_evidence, population, limit, offset)` is implemented on this branch
(spec: `specs/implemented/insight-discover.spec.md`; code: the `# ─── discover ───`
section at the end of `mcp_server/tools.py`; models `Insight`, `Evidence`, `Rarity`,
`CallQuality`, `DiscoverOut` in `mcp_server/schemas.py`). Lenses today: `surprising`,
`good_news`, `risks`, `polygenic_extremes`. Its conventions are binding here too: all
ranking and every user-facing string is deterministic code from templates; each
insight has `title`, `why`, `rarity`, `evidence {grade, basis, pmids}`, `call`,
`caveats`, `next`; degradations go in `notes`; nothing is silently dropped.

Why a panel is needed: the SNPedia-based lenses only see genotypes where the user
carries a non-reference allele and SNPedia has an entry, ranked by an editor's
"magnitude". Fun traits typically have magnitude below the level those lenses lead
with, and the interesting answer is often the reference genotype, which a
variants-only VCF does not contain at all.

### Proposed design (recommendations; ground them in the code)

**Panel data file**, versioned in git inside the Python package (for example
`mcp_server/traits_panel.json`). It must NOT live under `data/`: on the deployment
`data/` is a symlink to a volume, so a repo file there would never ship. One entry per
trait; suggested fields:

- `id`, `title`, `category` (taste and food, senses, sleep, sport, appearance,
  metabolism, immunity).
- The variant(s): rsID, GRCh37 chromosome and position, reference and alternate allele
  on the plus strand (the genome is GRCh37, plus strand). Position is the join key, as
  everywhere else in this codebase; rsIDs can differ between the genome and the source.
- The model: single SNP with an outcome per genotype (hom-ref, het, hom-alt). Keep v1
  to single-SNP traits and, only if clearly specified and testable without phasing,
  a very small multi-SNP rule. No CNVs, repeats or HLA typing.
- Per genotype: a short outcome label and one plain sentence.
- `self_check`: a question the user can answer from their own experience.
- Claim-level evidence, curated: grade (A or B only; anything weaker is not in the
  panel), a `basis` sentence (what kind of evidence: replicated GWAS, functional
  variant, sample sizes), and verified PMIDs.
- Ancestry applicability: populations where the association holds or was established,
  so the lens can caveat or skip a trait outside them.
- Caveats: effect size / how predictive it is (many of these shift odds, not destiny).

A curated panel is the first place in this server where the evidence grade is
claim-level rather than the publication-type proxy the other lenses use. The `basis`
string must make that visible.

**Genotype determination, including the reference genotype.** The genome DB holds
variants only. For a panel site with no variant row there are three cases:
homozygous reference, not sequenced, or filtered out. `query_variant` already
distinguishes them when the optional `callable_regions` table exists
(`_callable_status`, tools.py:294; statuses `homozygous_reference` / `no_coverage`).
That table is usually absent today. The polygenic-score code handles the same problem
by treating an uncalled site as homozygous reference. The spec must define the rule;
see the judgement call below.

**`fun` lens.** `discover(lens='fun')` returns panel traits as `Insight`s: kind
`trait`, source `curated_panel`; `title` and `why` from templates; `genotype`;
`rarity` from `pop_freq` when the rsID has a row (else null); `evidence` from the
panel; `call` quality from the genome row when there is one (null for an assumed
reference call); `caveats`; `next` (for example `query_variant(rsid='rs…')` and
`search_literature(pmid='…')` only when that PMID is in the local corpus, as the
other lenses do). An optional new `Insight` field for the self-check question is
acceptable if additive. Ordering is deterministic (curated order or a stated key);
paging and `total_matches` behave as in the other lenses. `min_evidence` applies as
usual. Traits whose genotype cannot be determined are not returned as insights and
are counted in a note.

The lens must degrade gracefully and say so when the panel file is missing or an
entry is malformed (fail loud at load, not a crash per call).

### The curated content is being researched separately

A research agent is compiling the candidate panel in parallel, and a second agent
will verify every entry independently (coordinates, alleles, strand, direction of
effect, citations). Their output will be at
`specs/fun-traits/research.md` and `specs/fun-traits/panel.candidate.json` in this
worktree. The spec should define the schema, the inclusion rules, the loader and the
lens, and treat the entries themselves as data delivered by that research: do not
invent trait entries in the spec. For fixtures, tests may use two or three
obviously synthetic entries plus one real, well-known one.

Inclusion rules given to the research (repeat them in the spec so the panel can be
maintained): tangible and self-checkable; non-medical or low stakes; a common variant
so both outcomes occur in practice; replicated (genome-wide significant in at least
two independent cohorts, or a functional variant with textbook status); callable as
an SNV or small indel from short-read data; single SNP or a tiny rule. Popular but
unreplicated claims (for example the "warrior gene", oxytocin-receptor empathy
claims) are excluded and listed as excluded with the reason.

### Judgement calls to surface (do not silently decide)

1. **A panel site with no variant row and no coverage track.** Options: (a) assume
   homozygous reference and return the trait with a caveat such as
   `assumed_reference_no_coverage_track` (pragmatic: this is whole-genome data at about
   30x and the polygenic-score code already makes the same assumption; without it most
   reference-genotype answers, such as lactose intolerance for a European, can never
   be reported); (b) return such traits only when `callable_regions` confirms the
   site; (c) return them in a separate "undetermined" list. The conversation's
   recommendation is (a), flagged on each insight.
2. **Ancestry outside a trait's established populations**: skip the trait, or return
   it with a caveat. Recommendation: return with a caveat and lower nothing silently.
3. **Is `fun` only a lens, or also the default first page?** Recommendation: a lens
   only; the default stays `surprising`. (A later text pass will point prompts at it.)

### Facts verified in this conversation

- Genome build GRCh37, plus strand; `variants` columns chrom (with `chr` prefix), pos,
  rsid, ref, alt, qual, filter, gt, dp, gq, info. Ingest PASS-filters and splits
  multi-allelic records, so `filter` is PASS on every stored row and one site can have
  several rows.
- Rarity source: `pop_freq(rsid, population, genotype, freq)` in `data/snpedia.db`
  (SNPedia HapMap tables, superpopulations), read by discover's rarity helpers.
- The production genome (read-only check on 2026-12-10): ancestry EUR at confidence
  1.0; no `callable_regions` table is assumed to be present yet.
- Example of why strand and reference matter: for lactase persistence (rs4988235) the
  literature usually names alleles on the opposite strand from GRCh37 plus. A wrong
  strand or direction silently inverts the answer, so every panel entry needs alleles
  stated explicitly on GRCh37 plus and a test that the loader rejects an entry whose
  ref allele is not A/C/G/T-consistent.
- SDK pin on this branch is `mcp>=1.30,<2`; write against the existing `FastMCP` 1.x
  API. Do not touch `requirements.txt`.
- Test baseline on this branch: `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s
  tests -v` runs 255 tests OK; `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py`
  is 6/6. A working interpreter with the requirements installed is
  `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` (run from the worktree
  root).

## Constraints

- Runtime is local data only: the panel is a static file; no external calls at run time.
- Non-goals: a separate `trait_report` tool; polygenic traits (height, chronotype) in
  the panel; multi-SNP prediction models such as eye-colour classifiers; anything
  medical (disease risk, drug response, carrier status); rewriting `INSTRUCTIONS`,
  prompts or the older tool descriptions (the `discover` description gets the minimal
  mention of the new lens); SDK 2.x.
- Follow the repo `CLAUDE.md`.

## Repo conventions

- No spec template; `specs/implemented/insight-discover.spec.md` is the style guide and
  the parent spec.
- Working directory for this feature: `specs/fun-traits/` (brief, spec, plan,
  decisions, research). After implementation the spec is copied to
  `specs/implemented/fun-traits.spec.md` and `specs/mcp.spec.md` §8 is updated.
