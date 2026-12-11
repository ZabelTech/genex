# Spec: High-coverage reference panel for PRS percentiles

Status: **proposed** (2026-12-11). Touches `build_prs_distributions.py`, a new panel
build script (replacing `panel_build_eur.sh`), `mcp_server/tools.py`
(`_PRS_PLATFORM_REF_FRAC` / `platform_sensitive`), `prs_models.effect_allele_freq`
provenance. Related: [[prs-scoring]] (implemented).

## Motivation

PRS percentiles compare the user's genome with a 1000 Genomes reference distribution.
The panel today is **1000G phase 3** (`release/20130502`, GRCh37): 4–8x low-coverage
sequencing with genotypes refined statistically (shapeit2/mvncall). User genomes are
typically **30x WGS** (e.g. DeepVariant). Systematic genotype differences between the
two platforms shift percentiles for some score types.

Evidence from the 2026-12-10/11 calibration work (30x DeepVariant WGS, rz genome):
- Ancestry is not the cause: PCA places the genome inside EUR (nearest IBS/TSI, distance
  to the EUR centroid 1.70 vs EUR median 1.82), ML admixture 94% EUR, genome-wide
  non-ref call count vs EUR expectation O/E 0.996–0.998.
- **Reference-allele-dominated scores** (effect allele == REF at ≥95% of sites;
  368/2,697 catalog scores, e.g. the PGS0024xx UKB-array family and the PGS000088–113
  blood-cell scores) are extreme 37% of the time vs 18% for the rest, almost all at the
  low end. They are effectively ALT-allele counts.
- On those site sets the genome carries fewer ALT alleles than EUR panel samples
  (unit-weight ALT-burden z −5 to −7), from a ~4% heterozygote deficit at common sites
  — while on genome-wide site sets heterozygosity is normal or high (0.297 vs EUR median
  0.280). Random-sign weights over the same sites give z ~ N(0,1), so the genome is not
  globally miscalibrated; the shift is specific to that site class.
- Excluding panel sites failing HWE (het excess, n·F² ≥ 15) does not help (|Δz| ≤ 0.06),
  so it is not a handful of paralog miscalls but a broad platform difference.

Interim mitigation (implemented with this work): an extreme percentile on a
ref-dominated score carries a `platform_sensitive` caveat; the percentile is unchanged.

## Goal

Replace the phase-3 panel with the **1000G 30x high-coverage panel** (NYGC; Byrska-Bishop
et al., Cell 2022): 3,202 samples (2,504 unrelated + 698 relatives), GRCh38, phased
SNV/INDEL/SV calls. Source (verified 2026-12-11):
`http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{N}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`
(chr1 2.39 GB, chr22 0.45 GB → ~30 GB for chr1–22, plus chrX).

Success = ref-dominated scores are extreme at the same rate as other scores, and the
`platform_sensitive` caveat can be retired (or its threshold justified anew).

## Key decision: genome build

The stack is GRCh37 end to end: PGS Catalog `hmPOS_GRCh37` files
(`prs_catalog_build.py`), `prs_models` positions, the genome pipeline's default reference
(`annotate_vcf.sh`: `GRCh37_chr.fa.gz`, dbSNP GRCh37). The 30x panel exists only on
GRCh38.

- **Option A — lift the panel over to GRCh37 (recommended first).** Contained to the
  distributions build; no change to genomes, catalog or annotation. Use
  `bcftools +liftover` (handles REF/ALT swaps and indel normalisation) with the UCSC
  hg38→hg19 chain and both references. Drop sites that fail liftover, change
  chromosome, or have an unresolved REF mismatch; report per-chromosome loss (expect
  ~1–2%). Positions missing after liftover are imputed on both sides, as today.
- **Option B — migrate the whole stack to GRCh38.** Catalog `hmPOS_GRCh38`, GRCh38
  references for annotation, re-annotation of every stored genome. Larger and riskier;
  the right long-term direction because new uploads are increasingly GRCh38, but a
  separate project. Do not block this spec on it.

## Prerequisite: EAF provenance — done (2026-12-11)

`--fill-eaf` now writes the panel's frequency to a separate `prs_models.panel_eaf`
column, which is cleared and refreshed on every fill run, never touching catalog values.
A successful run stamps `prs_meta.distributions_version`. So a panel swap is one
`--fill-eaf` rebuild: no stale frequencies survive, and code/data mismatches withhold
percentiles instead of miscalibrating them.

## Plan

1. **Download** chr1–22 (+chrX) of the 30x panel to rz1 (`/srv/genex/panel30x/`),
   parallel per chromosome (EBI serves ~1 MB/s per stream; ~9 MB/s with 6 streams →
   ~1 h). Verify gzip integrity and index.
2. **Normalise and subset**: keep the 2,504 unrelated samples (relatives would
   double-count families in the distribution); `bcftools norm -m-any` (split
   multi-allelics) and left-align against GRCh38; drop SVs (PRS sites are SNV/indel).
3. **Lift over to GRCh37** (Option A), with the loss report above. Re-index.
4. **Panel reader**: `_parse_site` keeps only the *last* record per position — fine for
   phase 3 but wrong for split multi-allelics. Key panel sites by
   (chrom, pos, ref, alt) or merge per position, and match model alleles against all
   records at the position on both the panel side and the genome side. Add tests.
5. **Rebuild distributions** for **all** scores (including the 524 newer ones, which
   today have neither distributions nor `ref_allele` backfill), per superpopulation, with
   `--fill-eaf` (refreshes `panel_eaf` and the `prs_meta` stamp). On rz1 this mirrors the current
   build; time it on a 200-score sample first.
6. **Validate on rz1** before touching production (re-use the eval harness in
   `/srv/genex`: `eval4.py`, `diag4.py`, `diag_null.py`, `diag_gtclass.py`):
   - extreme rate, random 200 scores, ref-dominated vs other: should converge;
   - unit-weight ALT-burden z on PGS002491/002498/002514 site sets: |z| < 3;
   - genome heterozygosity O/E on common sites of those sets: ~1.0;
   - genuine extremes stay (APOE/PCSK9 LDL, KLK3/8q24/MSMB prostate, LPA/9p21 CAD,
     CUBN microalbumin, ABCG5/8 gallstones);
   - no regression for mid-range scores (≤1% pushed to an extreme).
7. **Retire or retune `platform_sensitive`**: if step 6 passes, remove the caveat and
   `_PRS_PLATFORM_REF_FRAC` (and its test), or keep it with a new evidence-based
   threshold. Update `prs-scoring.spec.md`.
8. **Roll out** (needs explicit go-ahead): ship code, replace `prs.db` distributions,
   re-run `build_prs_precomputed.py` per genome (never `build_inc.py`), deploy rz (CI)
   and cz (manual).

## Risks / open questions

- Liftover artefacts at GRCh37/38 differences (REF swaps, collapsed duplications): keep
  the loss report and re-run the null and ALT-burden tests on lifted sites only.
- The 30x panel is GATK-called while users are often DeepVariant: smaller but non-zero
  platform differences may remain. Step 6 measures this.
- Non-autosomal sites: the 30x panel has chrX. Decide then whether to score chrX on the
  panel side (currently imputed; left as is by decision 2026-12-10).
- Disk: ~30 GB download + subset/lifted copies (~2×) on rz1; production volumes only
  receive the rebuilt `prs.db`.
