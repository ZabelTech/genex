# Spec: Pharmacogenomics star-allele (diplotype) calling

**Historical sketch.** The [current specification](../pharmacogenomics/spec.md)
and [D18](../pharmacogenomics/decisions.md) supersede the design below.
`pharmacogenomics` evaluates consistent pairs, shows up to 20 with totals
and reports a shared known phenotype or a unique best match subject to
withholding. It separates direct calls from supplied and assumed reference.
Missing evidence cannot establish a default allele or a normal phenotype.

Status: **proposed — v2 design sketch.** Source: `improvements.spec.md` B
("highest clinical value-per-effort"). New build step + a new tool. Relates to the
§17 deferral below.

## Motivation

The genuinely **actionable** findings are pharmacogenomic — CYP2C9 (NSAID/warfarin
metabolism), CYP2C19, CYP2D6, etc. But PGx phenotype is a function of a
**diplotype** (a pair of **star alleles**, each defined by a *combination* of
variants), not any single SNP. Reporting individual CYP2C9 SNPs with SNPedia
magnitudes (what `query_findings` does today) misses the actual call: e.g.
`CYP2C9 *1/*3 → intermediate metabolizer`. Star-allele calling is the
highest-value addition.

## Relationship to existing scope (§17)

§17.A defers `lookup_pharmgkb` as an **external** tool (PharmGKB guideline text).
This spec is the **local calling** half: determine the user's diplotype and
metabolizer **phenotype** from local genotype data + bundled allele definitions.
The external piece — fetching the **CPIC/PharmGKB dosing guideline prose** for that
phenotype — stays deferred to §17.A; this tool returns the phenotype and a
guideline **reference**, not live guideline text.

## Design

1. **Bundle allele definitions (PharmVar / CPIC).** For a fixed set of PGx genes,
   load the defining variants and the diplotype→phenotype map:

   ```sql
   CREATE TABLE star_allele_defs (
     gene TEXT, allele TEXT,              -- e.g. 'CYP2C9', '*3'
     rsid TEXT, chrom TEXT, pos INTEGER,  -- GRCh37
     ref_allele TEXT, var_allele TEXT,
     PRIMARY KEY (gene, allele, chrom, pos)
   );
   CREATE TABLE star_allele_phenotypes (
     gene TEXT, diplotype TEXT, phenotype TEXT, activity_score REAL,
     guideline_ref TEXT,                  -- CPIC URL/id (text fetched externally)
     PRIMARY KEY (gene, diplotype)
   );
   ```

2. **Call the diplotype.** For each gene: pull the user's genotypes at the defining
   positions (position join + strand handling, as in `_query_findings`); determine
   which star alleles' defining variants are present; resolve to a diplotype.
   Start with the **simple, defensible** rule — match the highest-priority allele
   whose defining variants are all carried, default the rest to `*1` (reference) —
   and **flag ambiguity** rather than guessing when phase or overlapping definitions
   make the call uncertain.

3. **Map to phenotype.** Look the diplotype up in `star_allele_phenotypes` →
   metabolizer status (+ activity score) + a CPIC guideline reference.

4. **Surface coverage + limitations per gene.** Report which defining positions were
   callable (ties to mcp.spec.md §7.2 (coverage track) — an uncalled defining variant can change the
   star allele); never silently assume reference at a no-coverage site.

## Schema / API changes

- New tool `pgx_report(gene: str | None = None)` → list of
  `PgxResult { gene, diplotype, phenotype, activity_score|null, confidence,
  defining_variants:[{rsid,pos,genotype,callable}], guideline_ref, caveats }`.
- New tables `star_allele_defs`, `star_allele_phenotypes`; a `build_pgx_defs.py`
  to load them from PharmVar/CPIC releases.

## Files in play

- `build_pgx_defs.py` (new) — ingest PharmVar allele definitions + CPIC
  diplotype→phenotype tables.
- `mcp_server/tools.py` — `pgx_report`; reuse position join + `_alleles_match`.
- `mcp_server/schemas.py` — `PgxResult`.
- `mcp.spec.md` §8/§17 — add local `pgx_report`; keep external guideline text
  (`lookup_pharmgkb`) deferred.

## Verification

- Fixture genome carrying CYP2C9 `*3` (rs1057910) heterozygous → `*1/*3`,
  `intermediate metabolizer`, correct `guideline_ref`.
- A defining position with no coverage → diplotype flagged `confidence: uncertain`,
  the uncalled variant marked `callable:false` — **not** silently called `*1`.
- A gene with no carried defining variants → `*1/*1`, `normal metabolizer`.

## Caveats / non-goals

- **CYP2D6 is special:** copy-number variants, gene deletions, and hybrids can't be
  called from an SNV-only VCF (no dosage/CNV signal). Mark CNV-dependent genes as
  **partial** and say which alleles can't be resolved (Rule 11) — don't emit a
  falsely confident diplotype.
- Phase is generally unknown from an unphased VCF; trans/cis ambiguity must be
  flagged, not assumed.
- **Not clinical** (§17.C). Returns a phenotype + reference; dosing decisions are a
  clinician's, and the guideline prose itself is the external `lookup_pharmgkb`.
