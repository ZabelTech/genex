# Plan: insight surface v2 — the remaining open points

Date: 2026-12-10. Branch: local `integration` (no push, no PR, no deploy until the
owner says so). Base: `6ff9653`.

This plan closes every point of the original product-design proposal that the first
batch (SDK pin, `discover`, fun lens, `genome_summary`, text pass, skill) left open.

## 1. What is open, and which stream closes it

| Open point | Stream |
|---|---|
| Allele frequencies; real rarity; rare-variant counts in `genome_summary` | S1 `allele-frequencies` |
| `clinical_variants` tool on a ClinVar mirror | S2 `clinical-variants` |
| `pharmacogenomics` tool (star alleles, metabolizer phenotype, drugs) | S3 `pharmacogenomics` |
| `lineage` tool (mtDNA and Y haplogroups, Neanderthal-derived alleles, finer ancestry) | S4 `lineage` |
| Larger traits panel, multi-SNP models (red hair MC1R, ABO blood group) | S5 `traits-v2` |
| `polygenic_scores` best-per-trait collapse and per-score validation metrics; vocabulary through a tool; call confidence on findings | S6 `api-upgrades` |
| Claim-level evidence grade (ClinVar stars, CPIC level, replicated GWAS); `actionability` and `sensitivity` fields; `actionable` lens; mixed deck | S7 `claim-evidence` |
| Instructions, prompts, tool descriptions, skill, `specs/mcp.spec.md` for all of the above | S8 `steering-v2` |

Not a build item: the SNPedia licence caution (CC BY-NC-SA). SNPedia stays the
backbone of `query_findings`; S2, S3 and S7 add open sources next to it.

## 2. Decisions taken for this batch (owner can veto any of them)

1. **One module per new tool.** `mcp_server/pgx.py`, `clinical.py`, `lineage.py`,
   `frequencies.py`, each with its own Pydantic models, registered by one import line
   in `server.py`. This departs from "all tools in `tools.py`, all models in
   `schemas.py`" (3,610 lines today) because six streams edit in parallel. Existing
   tools stay where they are.
2. **Tool names are fixed now:** `pharmacogenomics`, `clinical_variants`, `lineage`,
   `list_vocabulary`.
3. **Frequencies come from 1000 Genomes phase 3 sites (GRCh37)**, which carry the
   same five superpopulations the server already uses. dbSNP `FREQ` (already on the
   box) may add a larger global study where it is cleanly usable; it has no
   per-ancestry numbers and its allele lists are multi-allelic.
4. **`clinical_variants` is opt-in.** No other tool or lens returns pathogenic
   findings unless the caller asks (`include_clinical=True`).
5. **CYP2D6 and other structure-dependent genes are reported as not callable**, never
   guessed. Unphased ambiguity is reported, not resolved silently.
6. **No evidence-bar lowering for traits.** The first panel found 21 candidates that
   meet the rules, not 60. v2 adds multi-SNP models and a second search; the target
   is "everything that passes", not a number.
7. **`discover()` default becomes the mixed deck** (`lens='highlights'`); `surprising`
   stays as a named lens. Nothing is deployed yet, so no client depends on the old
   default.
8. **Lineage content with a licence problem is left out and named** (for example a Y
   tree that forbids redistribution).
9. **Real-data checks** run read-only against `genoscope-rz` from temporary copies
   under `/tmp` that are removed afterwards, by the orchestrator only. Subagents get
   no deployment access and send no genome data to any outside service.

## 3. Per-stream pipeline and who does what

Every stream runs in its own worktree `/home/robert/genex-wt/<stream>` on
`feat/<stream>`, cut from `integration`, with a feature directory
`specs/<stream>/` holding `research.md`, `brief.md`, `decisions.md`, `spec.md`,
`plan.md`.

| Step | Agent | Model | Effort |
|---|---|---|---|
| 1. Data-source research (formats, URLs, licences, sizes, sample rows actually fetched) | general-purpose | opus | high |
| 2. Verification of curated content (S3 gene table, S4 Neanderthal panel, S5 traits) | general-purpose | fable | high |
| 3. Spec | spec-writer | sonnet | medium |
| 4. Spec review loop (max 3 rounds) | spec-reviewer | fable | medium |
| 5. Plan | planner | sonnet | medium |
| 6. Plan review loop (max 3 rounds) | plan-reviewer | fable | medium |
| 7a. Implementation: S2, S3, S4, S7 | implementer | opus | high |
| 7b. Implementation: S1, S5, S6 | implementer | sonnet | medium |
| 8. Independent review of each stream's diff | general-purpose | fable | high |
| 9. Text, prompts, skill, spec refresh (S8) | general-purpose | opus | high |

The orchestrator (this session, fable) writes the briefs, settles judgement calls in
`decisions.md`, reruns every test suite itself, reads every diff before merging,
merges, and runs the real-data checks.

## 4. Order

- **Prep (orchestrator):** name the four new tools in the server instructions so the
  "instructions name every tool" test holds in each stream; cut six worktrees.
- **Wave 1, parallel:** S1, S2, S3, S4, S5, S6 — steps 1 to 8 each. S7's research
  (GWAS Catalog) also runs now.
- **Wave 2:** merge wave 1 into `integration`, full suite, then S7 on top of it
  (it reads the outputs of S1, S2, S3, S5).
- **Wave 3:** S8, then the final checks.

## 5. Stream scopes

**S1 allele-frequencies.** Per-genome build step that records, for each stored
variant, its 1000 Genomes global and superpopulation allele frequency (or "not
seen"). `genome_summary` gains rare and not-seen counts. `query_variant` returns the
frequency. Ingest hook in `webapp.py` plus a backfill script.

**S2 clinical-variants.** `build_clinvar.py` builds `data/clinvar.db` from the
ClinVar GRCh37 VCF. `clinical_variants(min_stars, significance, gene, ...)` joins the
genome to it by position and alleles and returns significance, review stars,
conditions, zygosity, call quality and what a carrier finding does and does not mean.
Includes the ACMG secondary-findings gene list as a filter.

**S3 pharmacogenomics.** Bundled CPIC allele definitions and diplotype-to-phenotype
tables. `pharmacogenomics(gene=None)` returns diplotype, phenotype, activity score,
the defining sites with their calls, affected drugs with CPIC level, confidence and
caveats.

**S4 lineage.** `lineage()` returns the mtDNA haplogroup, the Y haplogroup when the
genome has a Y, a curated panel of well-documented Neanderthal-derived variants the
person carries, and, if a redistributable reference exists, a finer-than-continental
ancestry estimate.

**S4b finer-ancestry (added after the S4 research, wave 2).** The research found no
small published panel that resolves below continents. This stream derives
per-population frequencies from the open 1000 Genomes phase 3 genotypes, builds a
nearest-reference-population estimate, and measures it on held-out reference
samples. It ships (filling the `finer_ancestry` section of `lineage()`) only at the
resolution the accuracy study supports; otherwise it is reported as not shipped,
with the numbers. Research: general-purpose, opus, high. Implementation:
implementer, opus, high.

**S5 traits-v2.** Second research and verification round for single-SNP traits, plus
a multi-SNP model type in the panel (ABO, MC1R, and any other that verifies).

**S6 api-upgrades.** `polygenic_scores(best_per_trait=True)` and a `validation`
block per score from PGS Catalog performance metadata; `list_vocabulary` tool over
the two vocabulary resources; `call` confidence on `query_findings` results
(backlog spec `genotype-confidence`).

**S7 claim-evidence.** GWAS Catalog mirror; claim-level grade where ClinVar, CPIC or
replicated GWAS support exists, paper-type proxy otherwise, with `basis` saying
which; `actionability` and `sensitivity` on every insight; `actionable` lens;
`highlights` mixed deck as the default.

**S8 steering-v2.** Server instructions, prompts, tool descriptions, the Claude
skill and `specs/mcp.spec.md` brought in line with the final surface.

## 6. Done means

- Every stream: its tests plus the full suite pass with no skips; diff confined to
  its scope; build scripts run on real public data at least once.
- Merged branch: full suite, upload test, tool list and schemas checked; every tool
  run against the real genome on rz, read-only.
- A deploy checklist listing each data download and per-genome backfill.
- A plain list of what was not built or not verified, with the reason.
