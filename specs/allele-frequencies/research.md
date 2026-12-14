# Research: per-variant allele frequencies (allele-frequencies feature)

Fetched 2026-12-10 from the URLs cited. Measurements were taken on the dev machine
(i9-10885H, bcftools/htslib 1.19, Python 3.12.3), not on the production box. All
downloads were public reference data. No genome data was used or sent anywhere: the
"genome" in the benchmarks is synthetic (sampled from 1000G sites plus random SNVs).

## 1. Summary and recommendation

**Use the 1000 Genomes phase 3 whole-genome sites VCF (EBI, `v5c`, GRCh37, 1.46 GB) as
the only frequency source in v1.** It is the only source that meets all of these at once:
GRCh37, the same five superpopulations as `pop_freq` (AFR/AMR/EAS/EUR/SAS), a
`Number=A` per-ALT layout that `bcftools norm -m -any` splits correctly, a size the box
can hold (about 1 GB once stripped and normalised), and no use restrictions
("available without embargo"). gnomAD v2.1.1 genomes is GRCh37 but 495 GB and has no SAS.
gnomAD v4.x and ALFA are GRCh38. dbSNP `FREQ` is already on the box, but it has no
superpopulation strata, and in the split cache it cannot be tied to the right ALT (§3).

Shape of the build:
1. **One-time reference prep** (a new step in `setup.sh`, same style as the dbSNP cache).
   Download the sites file and its `.tbi`. Then `bcftools view -v snps,indels,mnps` (drops
   SVs and `<CN…>` alleles), then `annotate -x '^INFO/AC,INFO/AN,INFO/AF,INFO/{EAS,AMR,AFR,EUR,SAS}_AF'`,
   then `annotate --rename-chrs` (1→chr1 … X→chrX, Y→chrY), then
   `norm -f ref/GRCh37_chr.fa.gz -m -any -c w`, then bgzip and tabix. On chr22 this took
   2.0 s per 1.10 M records. Extrapolated to the full file: about 3 min CPU plus the download.
   Output is about 1 GB (chr22 shrank from 17.6 to 11.8 MB).
2. **Per-genome step** `build_allele_freq.py --genome result.sqlite`, modelled on
   `build_genome_summary.py` and run through `_safe_step`. Pure Python: for each contig,
   load that contig's `variants` rows (`id, pos, ref, alt`) into a dict, stream the
   prepared sites file, and look up `(pos, ref, alt)`. Write a new table
   `variant_freq(variant_id PRIMARY KEY → variants.id, ac, an, af, afr_af, amr_af, eas_af, eur_af, sas_af)`
   plus a `meta` stamp naming the source and version. Measured 0.72 M site lines/s, so
   about 2 min for the whole file (extrapolated). Memory is bounded by the largest contig's
   variants. The table costs about 67 B per row, so about 290 MB for about 4.3 M matched rows.
3. **Semantics.** A variant on a covered contig (chr1–22, chrX, chrY) with no matching row,
   or with a matching row where `AC=0`, means "not seen in 1000 Genomes phase 3
   (2,504 people)". chrM and decoy/GL contigs are **not covered** and must say so; they
   must not say "not seen". Tell the two apart in the output.
4. `genome_summary` gets counts: seen / not seen / not covered, and AF bins
   <0.1 %, 0.1–1 %, 1–5 %, ≥5 % (global, plus optionally the user's inferred superpopulation).

## 2. Source 1: 1000 Genomes phase 3 sites VCF (recommended)

**URLs (HTTP HEAD 2026-12-10)**

| file | size | last-modified |
|---|---|---|
| `http(s)://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz` | 1,458,224,240 B | 2021-03-16 |
| same + `.tbi` | 2,432,246 B | 2021-03-16 |
| NCBI mirror `https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz` (+`.tbi`, 2,463,880 B) | 1,980,074,620 B | 2015-08-18 |
| `…/20130502/ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz` | 206,142 B | 2016-05-05 |
| `…/20130502/integrated_call_samples_v3.20130502.ALL.panel` | small | |

- The NCBI mirror has **no `v5c`** (HTTP 404); it only has `v5b`. The 1000G
  `changelog_details_20210317_withdrawn` lists the `v5b` sites file as withdrawn at EBI.
  `README_phase3_callset_20150220` (v5a→v5b note, dated March 2021) says: "dbSNP rsIDs
  change over time in relation to genomic location. As such, rsIDs have been removed."
  So the EBI v5c has `ID=.` and the NCBI v5b still carries rsIDs (`rs17822931`,
  `rs546819240;rs560704932`). AF values were identical in the rows compared. We join on
  position and alleles, so the missing IDs don't matter. **Use EBI v5c.**
- **Contigs: no `chr` prefix.** Header `##contig` = 1..22, X, Y, MT, GL000191.1…, NC_007605,
  hs37d5 (reference hs37d5). `tabix -l` lists records only for `1..22 X Y`. **No MT.**
  The hs37d5 primary contig lengths match our b37 reference (chr1 249,250,621;
  MT 16,569 rCRS). The README describes hs37d5 as "GRCh37 primary assembly … the rCRS
  mitochondrial sequence … and the concatenated decoy sequences".
- **INFO fields (header, verbatim IDs):** `AC` (Number=A), `AF` (Number=A,
  "Estimated allele frequency in the range (0,1)"), `NS`, `AN` (Number=1),
  `EAS_AF EUR_AF AFR_AF AMR_AF SAS_AF` (Number=A, "calculated from AC and AN"), `DP`, `AA`,
  `VT` (Number=., SNP/INDEL/SV/…), `EX_TARGET` (Flag), `MULTI_ALLELIC` (Flag),
  `OLD_VARIANT`, plus SV fields (`SVTYPE`, `END`, `CIPOS`, `CIEND`, `CS`, `MC`, `MEINFO`, `SVLEN`, …).
  There is **no per-superpopulation AC/AN**. Superpopulation AFs are rounded to 4 decimals;
  global AF has 6 significant digits.
- **Multi-allelic sites are one record with comma lists**, flagged `MULTI_ALLELIC`.
  README_vcf_info_annotation: "AF for multi-allelic variants are reported for each allele
  independently, separated by ','". Because the fields are `Number=A`, `bcftools norm -m -any`
  subsets them correctly (verified in bcftools 1.19 source: `split_info_numeric` handles
  `BCF_VL_A`). **Indels are not all left-aligned:** on chr22, `norm -f` realigned 1,520 of
  1,102,756 records and split 6,280, so the norm step is required. SVs use symbolic ALTs
  (`<CN0>`, `<CN2>`, `<INS:ME:ALU>` …), and `view -v snps,indels,mnps` drops them.
- **Sex chromosomes:** chrX and chrY are inside the wgs sites file. chrX non-PAR has
  `AN=3775` (1,271 females × 2 + 1,233 males × 1). chrX PAR1 has `AN=5008`. chrY covers
  males only (`AN`≈1,178–1,233) and was called by a separate process.
  `README_known_issues_20200731`: "The super-population level allele frequency is
  over-estimated for chrX and chrY … Fixed 20150813 … the whole genome site VCF file v5b
  version now have correct super-population AF".
- **chrMT is a separate genotypes file with no frequencies:** 3,892 records, 2,534 haploid
  samples, `INFO` only `VT` and `AC`, FILTER `fa` ("Genotypes called from fasta file"),
  no AN/AF/superpopulation AF. Known issue: "Sample NA19159 is missing from the MT VCF."
- **Sample sizes** (panel file, counted): AFR 661, AMR 347, EAS 504, EUR 503, SAS 489 =
  2,504 (1,271 female, 1,233 male). Allele counts are twice that: EUR 1,006 alleles.
- **AC=0 alleles exist.** README_phase3_callset: genotypes of 31 related individuals were
  removed, "This has resulted in a small number of AC=0 sites". chr22 after splitting:
  3,186 of 1,109,359 rows (0.29 %) have `AC=0`.
- **Duplicate allele records exist.** chr22 has two records for `22:17996285 A>ATCTC`,
  one biallelic (`AF=0.00239617`) and one inside a multi-allelic record (`AF=0.6877`).
  Splitting yields 1 duplicate key out of 1.11 M. This is what broke a naive
  `PRIMARY KEY(variant_id)` insert in the benchmark (§5).
- **Licence / terms:** https://www.internationalgenome.org/IGSR_disclaimer says "the 'Terms
  of Use for EMBL-EBI Services' apply" and "Data from the 1000 Genomes Project is now
  available without embargo, following the final publication from the project. Use of the
  data should be cited in the usual way". Cite Auton et al. 2015 *Nature* 526:68
  (PMC4750478).
- **Accessibility mask** (`release/20130502/supporting/accessible_genome_masks/`, README
  fetched): the pilot mask passes "89.4% … corresponding to 95.9% of non-N bases". The
  strict mask passes "71.7% … 76.9% of the non-N bases". Outside these regions 1000G calls
  are less reliable, so "not seen" there carries less weight. The whole-genome BED is
  15.3 MB (`20141020.pilot_mask.whole_genome.bed`). Not needed for v1.

**Sample rows (remote `tabix` against EBI v5c):**
```
16  48258198  .  C  T  100 PASS AC=1507;AF=0.300919;AN=5008;NS=2504;DP=22437;EAS_AF=0.7798;AMR_AF=0.1398;AFR_AF=0.0121;EUR_AF=0.1362;SAS_AF=0.4816;AA=C|||;VT=SNP;EX_TARGET
2   136608646 .  G  A  100 PASS AC=808;AF=0.161342;AN=5008;NS=2504;DP=21221;EAS_AF=0;AMR_AF=0.2161;AFR_AF=0.0272;EUR_AF=0.508;SAS_AF=0.1135;AA=G|||;VT=SNP
12  112241766 .  G  A  100 PASS AC=179;AF=0.0357428;AN=5008;NS=2504;DP=11471;EAS_AF=0.1736;AMR_AF=0.0029;AFR_AF=0.0015;EUR_AF=0;SAS_AF=0;AA=G|||;VT=SNP;EX_TARGET
  (12:112241766 query also returned two overlapping SV records, e.g. 12 112180758 . A <CN2> … SVTYPE=DUP;…;VT=SV)
7   117199644 .  ATCT A  100 PASS AC=20;AF=0.00399361;AN=5008;NS=2504;DP=18625;EAS_AF=0;AMR_AF=0.0101;AFR_AF=0;EUR_AF=0.0089;SAS_AF=0.0041;VT=INDEL;EX_TARGET   (CFTR F508del)
1   1000156   .  C  G,T  100 PASS AC=198,3542;AF=0.0395367,0.707268;AN=5008;…;EUR_AF=0.002,0.7425;SAS_AF=0,0.8108;AA=c|||;VT=SNP;MULTI_ALLELIC
1   1000405   .  T  G,TG 100 PASS AC=29,14;AF=0.00579073,0.00279553;AN=5008;…;AFR_AF=0.0204,0.0106;…;VT=SNP,INDEL;MULTI_ALLELIC
X   153760039 .  G  A  100 PASS AC=1;AF=0.000264901;AN=3775;NS=2504;DP=7011;AMR_AF=0;AFR_AF=0;EUR_AF=0;SAS_AF=0.0014;EAS_AF=0;AA=G|||;VT=SNP
Y   2700523   .  G  GA 100 PASS AA=G;AC=10;AF=0.00848896;AN=1178;DP=3306;NS=1178;AMR_AF=0.0176;…;VT=INDEL
```
Remote tabix of 3 positions took about 9 s (the index has to be fetched first). Fine for
spot checks, useless for 4.9 M lookups.

**Callset size** (README_phase3_callset_20150220): autosomes 81,271,745 sites
(78,136,341 SNPs, 3,135,424 indels, 58,671 others, 416,023 multi-allelic). chrX 3,468,087
records. After dropping SVs and splitting, chr22 has 1,109,359 rows
(44,857 indels; AF <0.1 %: 707,664; 0.1–1 %: 205,246; 1–5 %: 80,866; ≥5 %: 115,583).

## 3. Source 2: dbSNP `FREQ` (already on the box; not recommended as primary)

- File: `https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz`,
  28,194,800,139 B (last-modified 2025-01-16), `.tbi` 3,007,808 B. Header:
  `##dbSNP_BUILD_ID=157`, `##reference=GRCh37.p13`, RefSeq contig names (`NC_000016.9`),
  no `##contig` lines in the remote header.
- **Authoritative definition (VCF header, verbatim):**
  `##INFO=<ID=FREQ,Number=.,Type=String,Description="An ordered list of allele frequencies as reported by various genomic studies, starting with the reference allele followed by alternate alleles as ordered in the ALT column. When not already in the dbSNP allele set, alleles from the studies are added to the ALT column. The minor allele, which was previously reported in VCF as the GMAF, is the second largest value in the list. ...">`
  Format: `Study:f_ref,f_alt1,f_alt2,…|Study2:…`. NCBI's VCF doc
  (https://www.ncbi.nlm.nih.gov/variation/docs/human_variation_vcf/) says "a dot ' . '
  … represents the value of the INFO tag for that allele" when missing, i.e. that study did
  not report that allele.
- **No ancestry stratification (confirmed):** each `Study:` entry is one cohort-level
  frequency. The RefSNP JSON (`https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/17822931`)
  lists, for rs17822931 C>T, per-study `allele_count/total_count`: 1000Genomes 1507/5008
  (= phase-3 global AF, the same value as Source 1), 1000Genomes_30X 1820/6404,
  GnomAD_genomes 20998/149176, TOPMED 34345/264690, ALFA as `dbGaP_PopFreq` 48006/363574,
  ExAC 27269/121138, ALSPAC 506/3854, TWINSUK 456/3708, GoNL 134/998, Estonian 838/4480,
  KOREAN 2896/2930, Korea4K 7130/7232, TOMMO 67581/77444, Vietnamese 416/611,
  HapMap 520/1778, PAGE_STUDY 14514/78696, plus small cohorts (GENOME_DK 40, Siberian 36,
  PRJEB36033 16, …). Some cohorts are single-ancestry (Korean, Japanese TOMMO, Vietnamese),
  but none gives AFR/AMR/EAS/EUR/SAS. Denominators vary per variant, and the VCF
  `FREQ` carries no denominators at all.
- **What `norm -m -any` does to it (verified):** `bcftools norm` (1.19 `vcfnorm.c`,
  `split_info_string`) subsets a String INFO tag only if its Number is A, R or G, and
  otherwise copies it verbatim. `FREQ` is `Number=.`, so every split row keeps the full
  original list. Experiment on real dbSNP records:
  ```
  NC_000016.9 48258198 rs17822931 C A  FREQ=1000Genomes:0.6991,.,.,0.3009|…
  NC_000016.9 48258198 rs17822931 C G  FREQ=1000Genomes:0.6991,.,.,0.3009|…
  NC_000016.9 48258198 rs17822931 C T  FREQ=1000Genomes:0.6991,.,.,0.3009|…
  ```
  The original ALT was `A,G,T`, so the T frequency is the **4th** value. In the split row
  nothing records which index belongs to which row. dbSNP adds study alleles to ALT, so
  originally multi-allelic records are common, even at sites that are biallelic in practice
  (rs17822931, rs11584349). Even `Number=R` would not help, because the value is a
  `|`-joined list of comma lists.
- **Recovering the ALT's frequency:**
  (a) The FREQ lists have 2 values → unambiguous (originally biallelic).
  (b) Otherwise it is impossible from the current cache. You would have to re-run
  `setup.sh` step 4 with `bcftools norm … --old-rec-tag ORIG`. That option exists in 1.19
  and writes `CHROM|POS|REF|ALT|USED_ALT_IDX`, e.g. `ORIG=NC_000016.9|48258198|C|A,G,T|3`.
  Then take value `USED_ALT_IDX` (0 = ref) from each study. This costs the 60–90 min
  normalise from the raw download, which `setup.sh` says it keeps. Whether the raw file
  still exists on prod is UNVERIFIED.
  (c) Grouping sibling rows by ID and position is fragile, because left-alignment can move
  indel siblings apart.
- **Terms:** https://www.ncbi.nlm.nih.gov/home/about/policies/ says "NCBI itself places no
  restrictions on the use or distribution of the data contained therein".

## 4. Sources 3–5: alternatives and why not

- **gnomAD v2.1.1 (GRCh37).** Genomes `…/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz`
  is 494,919,055,754 B (per-chromosome files too: chr16 16.6 GB, chrX 19.1 GB). Exomes
  `…/exomes/gnomad.exomes.r2.1.1.sites.vcf.bgz` is 63,145,056,967 B (bucket
  `https://storage.googleapis.com/gcp-public-data--gnomad`). Contigs have no chr prefix,
  `assembly=gnomAD_GRCh37`, 568 INFO fields. Population AFs: `AF_afr AF_amr AF_asj AF_eas
  AF_fin AF_nfe AF_oth AF_popmax`. The **genomes have no SAS**: the v2.1 announcement
  gives 15,708 genomes (AFR 4,359, AMR 424, ASJ 145, EAS 780, FIN 1,738, NFE 7,718,
  SAS 0, OTH 544) and 125,748 exomes. The exomes cover the exome only. Row:
  `16 48258198 rs17822931 C T … AC=5034;AN=31384;AF=0.1604;AF_afr=0.0302;AF_amr=0.156;AF_eas=0.871;AF_nfe=0.142;AF_fin=0.244;…`.
  Licence (gnomAD `terms.md`): "available free of restrictions under the Creative Commons
  Zero Public Domain Dedication". Why not: you would have to stream about 0.5 TB to strip
  it, and you still get no SAS and no AFR/EUR labels matching `pop_freq`. It is the natural
  v2 upgrade for depth (6× the samples) if "not seen in 2,504" proves too coarse.
- **gnomAD v4.1.** GRCh38 only (header `##contig=<ID=chr1,length=248956422,assembly=gnomAD_GRCh38>`).
  Genome VCFs total 563.0 GB in 24 files, "joint" 876.9 GB. No GRCh37 files in the
  `release/4.1/` listing. AF fields `AF_afr AF_ami AF_amr AF_asj AF_eas AF_fin AF_mid AF_nfe AF_remaining AF_sas AF_grpmax`.
  730,947 exomes (v4.1 news); 76,215 genomes is the v4.0 figure (v4.1 genome count
  UNVERIFIED). Using it would need a liftover. Not v1.
- **ALFA** (`https://ftp.ncbi.nih.gov/snp/population_frequency/latest_release/freq.vcf.gz`,
  19,721,864,743 B, modified 2026-03-06). FORMAT `AN:AC:HWEP:GR:GV:GA` per 12 BioSample
  "population" columns (SAMN10492695…). The docs say "Variants reported on GRCh38", and the
  rs17822931 row exists only at `NC_000016.10:48224287`, not at the GRCh37 position.
  Release 5, "over 1 million subjects" in dbGaP. Terms: "Terms of Use applied to dbGaP
  frequency data". Why not: GRCh38 and 20 GB. It is already present in dbSNP FREQ as
  `dbGaP_PopFreq`, unstratified.
- **1000 Genomes 30x (NYGC, 3,202 samples)** `…/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/`:
  GRCh38 (`chr1 length=248956422`), per-chromosome genotype VCFs of about 2 GB each, with
  `AF_EAS/AF_AMR/AF_EUR/AF_AFR/AF_SAS` and `_unrel` variants. It has better indel recall,
  but it is GRCh38 and would need a liftover. Its global AF is already in dbSNP `FREQ` as
  `1000Genomes_30X`.

## 5. Lookup approach comparison (measured on chr22, extrapolated ×77)

Setup: chr22 from the EBI v5c sites file (1,103,547 records, 17.6 MB), normalised as in
§1 to 1,109,359 rows (11.8 MB). Synthetic genome: 57,544 chr22 variants (sites drawn with
p = 1−(1−EUR_AF)², plus 4 % random SNVs). Scale factor ≈ 85 M / 1.11 M ≈ 77, because the
sites-file side dominates.

| approach | chr22 measured | full genome (extrapolated) | notes |
|---|---|---|---|
| prep: view+annotate -x+norm+rename+bgzip+tabix | 2.0 s wall, 4.4 s CPU | ≈3 min + download | one-time, ≈1 GB output |
| (a) `bcftools annotate -a sites -c INFO/KG_AF:=INFO/AF,… --pair-logic exact` on the job's VCF | 1.1 s, 5.6 MB RSS; 55,378 / 57,544 annotated | ≈85 s single, ≈30 s with 4 per-contig workers, **plus** `bcftools query` and parse back into SQLite | needs the job's `input.rsid.vcf.gz` (kept in the job dir by `webapp.py`; whether the prod job dir still has it is UNVERIFIED) or a VCF regenerated from SQLite |
| (b) Python stream sites + dict of the contig's variants from SQLite | 1.53 s (0.72 M lines/s); 55,379 hits (one duplicate key, see §2) | ≈2 min single process; RSS ≈ tens of MB per contig | no subprocess, reads `result.sqlite` directly, writes `variant_freq` in one transaction (55 k rows 0.14 s) |
| (c) prebuilt SQLite catalog `kg(chrom,pos,ref,alt,…)` + indexed join | build 5.8 s + index 0.5 s, **87.8 MB** | ≈8 min build, **≈6.8 GB** on disk; join 55 k in 0.03 s | 7× the disk of (b)'s input for a step that runs once per genome |

Default `--pair-logic` in 1.19 is `some`. Pass `exact` explicitly for (a).

**Recommendation: (b).** It has the fewest moving parts, matches the existing
`build_*.py --genome` pattern, and needs no VCF on disk. Its speed is in the same range
as (a). (c) only pays off for random lookups of variants the person does *not* carry,
which this feature does not need.

**Where results live:** a new table in `result.sqlite`,
`variant_freq(variant_id INTEGER PRIMARY KEY REFERENCES variants(id), ac INTEGER, an INTEGER, af REAL, afr_af REAL, amr_af REAL, eas_af REAL, eur_af REAL, sas_af REAL)`
(≈67 B/row measured → ≈290 MB for ≈4.3 M rows), plus `meta` keys for source, version and
row counts. Prefer this to new columns in `variants`: `variants` is created by `webapp.py`'s
DDL, and the frequency table can be rebuilt or dropped independently.

## 6. Definitions and wording

- **Frequency bins in use:**
  - 1000 Genomes 2015 (PMC4750478): "rare (defined as having frequency <0.5%)", with
    0.5–5 % and >5 % bins (low-frequency, common).
  - 1000G 30x paper (Byrska-Bishop 2022, PMC9439720): "rare (allele frequency [AF] ≤ 1%)",
    "common (AF > 1%)".
  - ACMG/AMP 2015 (Richards et al., PMC4544753): "a polymorphism is defined as a variant
    with a frequency above 1%". BA1 = "Allele frequency is above 5% in Exome Sequencing
    Project, 1000 Genomes, or ExAC" (stand-alone benign). PM2 = "Absent from controls … in
    Exome Sequencing Project, 1000 Genomes or ExAC", with the caveat "Population data for
    indels may be poorly called by next generation sequencing".
  - dbSNP `COMMON` flag (header): "at least one 1000Genomes population with a minor allele
    of frequency >= 1%".
  - Proposal: **common ≥5 %, low-frequency 1–5 %, rare <1 %, very rare <0.1 %, not seen**.
    This matches ACMG and dbSNP. 1000G's own 0.5 % cut is not used.
- **What "absent from 1000G phase 3" means.** 2,504 people = 5,008 chromosomes, so the
  smallest non-zero AF is 1/5008 ≈ 0.02 %. Assuming perfect detection, absence bounds the
  true AF below about 3/5008 ≈ 0.06 % (95 %, rule of three; derived here, not quoted).
  Within one superpopulation the bound is much looser (EUR 1,006 alleles → ≈0.3 %).
  Detection was not perfect. The paper reports power ">95% and >80%" for SNPs and indels
  at ≥0.5 % frequency and "75% power to detect SNPs with frequency of 0.1%". Phase 3 was
  ~7–8× coverage (Table 1). Indels were under-called: the 30x re-sequencing found a
  "1.47-fold increase in the number of INDELs" per sample (1.05-fold for SNVs). Errors run
  the other way too: in the 30x callset, estimated FDR was "0.3% for SNVs and 1.15% for
  INDELs", about 10× higher in difficult regions. **"Not seen" is therefore a mix of truly
  rare or private variants, indels 1000G missed, representation mismatches, calls in
  regions 1000G masked, and the person's own call errors.**
- **Honest consumer wording:** "Not seen among the 2,504 people in the 1000 Genomes
  reference set." For SNVs, optionally add "so probably rarer than about 1 in 1,000
  chromosomes". For indels add "this reference set misses many insertions/deletions".
  **Do not say "novel".** Novel conventionally means absent from dbSNP (the 30x paper:
  "novel alleles, defined here as not reported in SNP database (dbSNP) build 155"). Many
  variants not seen in 1000G do have an rsID (dbSNP holds 1.17 billion live RS, release
  notes b157). A truthful combination is "catalogued in dbSNP (rsID) but not seen in the
  1000 Genomes reference set".

## 7. Sanity targets (for verification of the production genome)

Literature anchors:
- A typical genome "differs from the reference human genome at 4.1 million to 5.0 million
  sites". EUR median autosomal sites per genome: 3.53 M SNPs, 546 k indels, 11.4 k
  singletons (1000G 2015, Table 1).
- "just 40,000 to 200,000 of the variants in a typical genome (1–4%) have a frequency <0.5%"
  (same source; that is for genomes *inside* the panel).
- Each new 30–40× genome adds on average 8,579 variants novel relative to 10,545 genomes,
  "7,215 in Europeans" (Telenti 2016 PNAS, PMC5081584).
- 30x vs phase 3 per sample: 1.05× SNVs, 1.47× indels. 98.3 % of phase-3 small variants
  were recalled (PMC9439720).

Derived targets for this genome (4.87 M rows: 3.78 M SNVs, ≈1.09 M indels). These are my
estimates, not quoted. Treat them as alarm thresholds, not expected values:

| metric | expected range | alarm if |
|---|---|---|
| SNVs found in 1000G (AC>0) | ≈90–97 % | <85 % (build, naming or normalisation bug) |
| indels found in 1000G | ≈45–75 % (≈1.09 M called vs ≈0.55 M in a 1000G EUR genome) | <30 % (left-alignment mismatch) |
| all variants not seen | ≈0.3–0.7 M | >1 M |
| AF <1 % among seen | ≈2–6 % of seen | >15 % |
| AF <0.1 % among seen | ≈0.5–2 % | >5 % |
| known common SNPs | rs17822931 → AF 0.3009, rs671 → 0.0357, rs4988235 (2:136608646) → 0.1613 | any mismatch |

Report SNVs and indels separately in `genome_summary`. The indel "not seen" fraction will
dominate the totals and is mostly a reference-set limitation.

## 8. Pitfalls

1. **Contig naming:** 1000G uses `1..22,X,Y` and the genome uses `chr…`. Rename before norm,
   with the same map as `setup.sh` (MT→chrM is irrelevant, since there is no MT).
2. **Normalisation is mandatory:** 1,520 of 1.10 M chr22 records were realigned. Use the
   same `ref/GRCh37_chr.fa.gz` and flags (`-m -any -c w`) as `annotate_vcf.sh`.
3. **SV records** (`<CN0>`, `<INS:ME:…>`, VT=SV) overlap SNVs (the rs671 query returned
   two DUPs). Drop them with `view -v snps,indels,mnps`.
4. **`AC=0` rows (0.29 %)** must count as "not seen", not as "AF 0 observed".
5. **Duplicate allele keys after splitting** (≈1 per 1.1 M rows): decide a rule (§10)
   instead of crashing on the PK.
6. **chrX is hemizygous in males:** `AN=3775` off PAR. Use the file's AF, never 2×2504.
   chrY has males only, with sparse coverage.
7. **chrM and GL/decoy contigs are not covered.** They must be "no reference data", not
   "not seen".
8. **Superpopulation AFs are 4-decimal rounded**, with no superpopulation AN. For counts,
   use the panel sizes (autosomes only).
9. **dbSNP FREQ on split rows is the whole original list.** Never read it by position
   1 in a split row.
10. **Remote tabix is slow** (≈3 s per query plus the index fetch). Download once.
11. The NCBI mirror only has the withdrawn v5b (2.0 GB, with rsIDs). Pin the EBI v5c URL
    and check size and md5 in `setup.sh`. md5 was not fetched; see §9.

## 9. Unverified items

- **Production runtime and memory.** Everything was measured on a 16-thread dev laptop and
  extrapolated ×77 from chr22. The 4-CPU prod box was not touched (by rule).
- **Real hit rates for this genome.** §7 targets are derived estimates. No real genome
  data was used.
- **Full-file duplicate and `AC=0` counts.** Extrapolated from chr22 only.
- **Whether prod still has `ref/dbsnp_GRCh37_chr.raw.vcf.gz`** (needed for an
  `--old-rec-tag` rebuild) **and the job's `input.rsid.vcf.gz`.** Not checked (no prod
  access).
- **gnomAD v4.1 genome sample count.** The v4.1 news page didn't state it; 76,215 is the
  v4.0 figure.
- **md5 of the v5c file.** No md5 file sits beside it in the listing, so none was fetched.
- **ALFA's 12 population names.** The docs page didn't list them; only the BioSample IDs
  in the header were seen.

## 10. Judgement calls

1. **Source.** Options: (A) 1000G phase 3 only; (B) 1000G plus dbSNP FREQ
   `GnomAD_genomes` as a global secondary for 1000G-absent variants (needs a 60–90 min
   `--old-rec-tag` re-norm of the dbSNP cache); (C) gnomAD v2.1.1 genomes (0.5 TB stream,
   no SAS). **Recommend A.** B is a clean follow-up if "not seen" turns out too common.
2. **Lookup.** (a) bcftools annotate; (b) Python stream join; (c) SQLite catalog.
   **Recommend (b).**
3. **Storage.** Options: a row only for seen variants, with absence = no row; or a row for
   every variant with a `status` (seen / not_seen / not_covered). **Recommend rows only for
   seen variants (AC>0), and derive not_covered from contig** (chr1–22/X/Y covered). This
   is smaller and easy to explain, but the tool must not treat a missing row on chrM as
   "not seen".
4. **Duplicate keys.** Options: keep first (`norm -d exact`), keep max AC, or fail.
   **Recommend keep max AC**. It never overstates rarity, and log the count.
5. **Rarity thresholds.** Options: 1000G's <0.5 %, or <1 % / <0.1 %. **Recommend
   <1 % rare and <0.1 % very rare**, to align with ACMG and dbSNP and with the sanity bins.
   Rarity should be judged on global AF *and* on the person's superpopulation AF when
   `infer_ancestry` is confident. Which one is the headline is a product decision.
6. **chrMT.** Options: compute AF from the MT genotypes file (2,534 haploid samples, AC
   only, no superpopulation without a panel join), or declare it not covered.
   **Recommend not covered in v1.**
7. **Wording.** **Recommend** "not seen among 2,504 people in the 1000 Genomes reference
   set" (with the indel caveat). Never "novel".
