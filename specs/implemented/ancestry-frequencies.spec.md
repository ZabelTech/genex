# Spec: Ancestry-aware allele frequencies

Status: **implemented.** Source: `improvements.spec.md` B. Two parts (infer ancestry;
apply ancestry-matched frequencies). Underpins mcp.spec.md §7.2 (LD clumping) and
[[prs-scoring]] correctness.

> **As-built (deviates from the sketch below).** No external panel was bundled — the
> frequencies come from SNPedia's own `{{population diversity}}` blocks already in the
> mirror (the "newly cheap" path). Concretely:
> - **`build_pop_freq.py`** parses those blocks into `pop_freq(rsid, population,
>   genotype, freq)` — **plus-strand** (genotype labels reverse-complemented when the
>   page's StabilizedOrientation is `minus`, so the genome matches directly), keyed by
>   **rsID** (not chrom/pos), with the 12 HapMap cohorts aggregated into the five 1000G
>   superpopulations (AFR/AMR/EAS/EUR/SAS) by mean. Wired into `build_snpedia_db.py`.
>   Real corpus: ~373k rows over ~28k rsIDs.
> - **`infer_ancestry()`** (new tool → `AncestryOut`) does naive-Bayes over `pop_freq`,
>   using only markers with data for **all five** superpops (so coverage doesn't bias
>   the result); returns top superpop + `confidence` + `runner_up` + all `posteriors` +
>   `markers_used`, or "uncertain" below a marker floor. Markers are LD-correlated, so
>   the confidence is overstated — reported as approximate (Rule 11), never a hard label.
> - **`query_findings(..., population=...)`** annotates each snpedia finding with
>   `population_geno_freq` (frequency of the user's *genotype* in that superpopulation —
>   not an allele AF) + `frequency_flag` (`rare_in_population` <1% / `absent_in_population`).
>   Auto-defaulting to the inferred population was **not** done — the caller passes
>   `population` (e.g. from `infer_ancestry`), keeping `query_findings` free of hidden
>   inference. The external gnomAD lookup stays deferred (§17).

## Motivation

SNPedia odds ratios and risk-allele framing are usually derived in **European**
cohorts, and allele frequencies vary enormously by population — e.g. IL6 −174 is
effectively **monomorphic** in East Asian / African populations. Presenting a
European-derived odds ratio without the user's population frequency can be
meaningless or misleading: a "risk allele" that the user's population never carries,
or carries at a wholly different baseline, doesn't transfer. Tying every
interpretation to the user's **inferred ancestry** sharpens (or correctly
discounts) each finding.

## Relationship to existing scope (§17)

§17.A defers `get_gnomad_frequency` as an **external** tool. This spec is the
**local** counterpart: bundle per-population allele frequencies into `data/` and
attach them at query time, plus a lightweight local **ancestry inference** from the
genome. The live gnomAD lookup stays deferred; this tool reads a shipped frequency
table.

## Design

Two independent pieces; either is useful alone.

### A. Ancestry inference (local)

1. **AIM-panel approach (v1-simple).** Bundle a small set of
   ancestry-informative markers with per-population reference frequencies; compute
   the genome's genotypes at those positions (position join) and assign a
   most-likely **superpopulation** (AFR/AMR/EAS/EUR/SAS) with a confidence, or
   "admixed/uncertain." Cheap, no reference-genotype matrix needed.
2. **(Later) PCA/ADMIXTURE** against a 1000G reference panel for finer/admixed
   estimates — heavier (needs reference genotypes + projection); deferred.

Expose as `infer_ancestry()` → `{ superpopulation, confidence, runner_up,
markers_used }`, and let other tools read the inferred population.

### B. Ancestry-matched frequencies

1. **Bundle per-population frequencies.** Load 1000G / gnomAD per-population AFs for
   the SNPedia/PRS variant universe into

   ```sql
   CREATE TABLE pop_freq (
     chrom TEXT, pos INTEGER, allele TEXT,    -- GRCh37
     population TEXT, af REAL,
     PRIMARY KEY (chrom, pos, allele, population)
   );
   ```

2. **Annotate findings.** Add the user's ancestry-matched allele frequency to each
   `Finding`, and a `frequency_flag` when the risk allele is rare/absent
   (e.g. AF < 0.01) or near-monomorphic in the user's population — i.e. when the
   European-derived odds ratio likely doesn't transfer. Default population = the
   inferred superpopulation, overridable per call.

## Schema / API changes

- New tool `infer_ancestry()` → `AncestryOut`.
- `query_findings(..., population: str | None = None)` — when set (or via inferred
  ancestry), each `Finding` gains `population_af: float | None` and
  `frequency_flag: str | None` ("rare_in_population" / "monomorphic" / null).
- New table `pop_freq`; ancestry tools may share the AIM data.

## Files in play

- `build_pop_freq.py` / `build_aim_panel.py` (new) — ingest per-population AFs and
  the AIM reference frequencies into `data/`.
- `mcp_server/tools.py` registers `infer_ancestry`. Its worker in `mcp_server/ancestry.py`
  adds follow-up calls to the estimate from `mcp_server/ancestry_inference.py`.
  `mcp_server/findings.py` adds frequency annotations using the position join.
- `mcp_server/schemas.py` — `AncestryOut`, `Finding.population_af`/`frequency_flag`.
- `mcp.spec.md` §8/§17 — add local ancestry + frequency tools; keep external gnomAD
  deferred.

## Verification

- A genome with clear EUR AIM genotypes → `infer_ancestry()` returns EUR with high
  confidence; a deliberately admixed fixture → "uncertain/admixed."
- A finding whose risk allele is monomorphic in the inferred population →
  `frequency_flag="monomorphic"`, `population_af≈0`, with a note that the
  European-derived odds ratio may not transfer.
- `population` override changes the attached `population_af` accordingly.

## Caveats / non-goals

- Ancestry inference from a consumer VCF is **approximate** and superpopulation-
  level; report confidence and admixture, never a hard label (Rule 11). Real
  individuals are admixed; a single superpopulation is a simplification.
- This **sharpens** interpretation; it does not turn an association into a
  population-specific effect size (that needs population-specific studies).
- LD blocks (mcp.spec.md §7.2 (LD clumping)) and PRS distributions ([[prs-scoring]]) are
  **also** population-specific — the inferred ancestry should drive the population
  choice in all three, consistently.
