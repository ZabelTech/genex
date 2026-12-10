# clinical_variants — data-source research

Researched 2026-12-10. Every number below was measured today on files downloaded today, or quoted from a page fetched today. Anything I could not fetch is marked **UNVERIFIED**, with the reason.
Scratch scripts were run with `python3 -I` on untrusted downloads. No genome data left this machine.

## 1. Summary and recommendation

**Source.** Use the ClinVar GRCh37 VCF:
`https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar_YYYYMMDD.vcf.gz` (+ `.md5`, `.tbi`).
Today's file is `clinvar_20261208.vcf.gz`: 201,849,467 bytes, 4,621,954 records, md5 checked.
- The file is US-government public data. It has one ALT per line, indels are left-aligned, and it needs no normalisation.
- It matches the genome table on `(chrom without "chr", pos, ref, alt)`, with `MT` mapped to `chrM`. ClinVar MT is NC_012920.1, which is the rCRS, the same as the genome.
- Do **not** join on rsID. 27% of P/LP records have no `RS`.

**Build.** Add a small catalog `data/clinvar.db` built by `build_clinvar.py`, in the style of `build_pop_freq.py`.
- Keep only records whose aggregate germline CLNSIG is P/LP, including the `low_penetrance` and `risk_allele` variants (about 368.6k rows).
- Store CLNSIG, stars, CLNREVSTAT, CLNSIGCONF, CLNDN, MONDO IDs, gene(s), MC, ORIGIN and ALLELEID/VariationID.
- Record the release date in a `meta` table.
- Fail loud if the md5 or the header INFO set differs from what the builder expects.

**Default report filter** (judgement call J1):
- Primary CLNSIG term set ⊆ {Pathogenic, Likely_pathogenic, Pathogenic,_low_penetrance, Likely_pathogenic,_low_penetrance}.
- At least 1 star. Conflicting records cannot pass, because conflicting is never P/LP.
- Exclude ORIGIN=2 (somatic only) and records with ALT `.`.
- Always show the stars and the `low_penetrance` flag.

**ACMG filter.** Apply ACMG SF **v3.3**: 84 genes, Lee et al., Genet Med 2025, PMID 40568962. Encode its per-gene reporting rule in a bundled JSON:
- AD: any P/LP.
- AR: 2 P/LP variants.
- HFE: p.C282Y homozygotes only.
- XL: hemi/hom, plus heterozygous females for GLA and OTC.
- ABCD1: no single heterozygote.
- TTN: truncating only.

**Inheritance for carrier wording.** Use the GenCC submissions export (CC0). Join on gene plus the MONDO ID in ClinVar CLNDISDB.
- 65% of single-gene P/LP ≥1★ records get a disease-level mode of inheritance (MOI) this way.
- Otherwise use the gene's single MOI if unambiguous, else say "inheritance not determined".
- ClinGen gene validity (also CC0) is the higher-quality, smaller alternative. OMIM is excluded.

**Biggest traps found in today's data:**
1. **F5 Leiden.** The GRCh37 reference base *is* the Leiden allele. ClinVar VCV 642 has `REF=T ALT=.` and HGVS `g.169519049=`. A Leiden homozygote has **no row** in `variants`; a non-carrier shows a hom-alt `T>C`.
2. **HFE C282Y** has CLNSIG `Pathogenic/Pathogenic,_low_penetrance|risk_factor`. A naive 3-value P/LP set drops it, even though it is on the ACMG list.
3. **CFTR 5T** (rs1805177) is a poly-T microsatellite with 6+ ClinVar records, one of which is P/LP ★★.
4. **Gene-level MOI is ambiguous for many genes.** BRCA1/2, PALB2, MLH1/MSH2/MSH6/PMS2 are AD for cancer and AR for Fanconi anaemia or CMMRD. "Carrier" wording must come from disease-level MOI.

## 2. ClinVar GRCh37 VCF

### 2.1 Files and cadence (FTP listing fetched 2026-12-10)

| What | URL | Size |
|---|---|---|
| Latest (moving name) | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz` | 192M listing |
| Dated, today's | `.../vcf_GRCh37/clinvar_20261208.vcf.gz` (also under `weekly/`) | 201,849,467 B |
| md5 | `...clinvar_20261208.vcf.gz.md5` | 132 B |
| tabix index | `...clinvar_20261208.vcf.gz.tbi` | 599K (613,162 B for `clinvar.vcf.gz.tbi`) |
| PAR-Y / alt / patch / unplaced loci | `...clinvar_20261208_papu.vcf.gz` | 74K |
| Build errors | `...clinvar_20261208.vcf.error.txt` | 1.7K |
| Archive | `.../vcf_GRCh37/archive_2.0/2026/` | |

- md5 of my download was `5086a44b061d80336bc151936e773905`. It matches both the dated `.md5` and `clinvar.vcf.gz.md5`, so `clinvar.vcf.gz` today is byte-identical to `clinvar_20261208`.
- **Cadence.** `README_VCF.txt` (last updated 2024-01-30) says: "Files are generated weekly, in the weekly sub-directory. Only the monthly release (first Thursday of the month, in each VCF directory) is archived."
- `README.txt` says: "Monthly: usually the first Thursday of the month … Weekly: usually on Mondays."
- **Observed:** `archive_2.0/2026/` holds *every weekly* file (20260104, 20260114, … 20261129). There is no separately named "monthly" VCF, so in practice there is just a stream of dated weekly files. Pin a dated file.
- **Size trend:** 174M (2026-01-04) to 192M (2026-12-08).
- **Scope** (README_VCF): "simple allele … precise endpoints … mapped to GRCh37 … <10 kb". CNVs, imprecise and >10 kb variants are excluded.
- `error.txt` today lists 12 `duplicate_location` cases: the same chrom/pos/ref/alt under two or three VariationIDs, e.g. `12|122064783|CCA|C` with 3 IDs. Do not make `(chrom,pos,ref,alt)` a UNIQUE key.

### 2.2 Format facts (measured)

- Header: `##fileformat=VCFv4.1`, `##fileDate=2026-12-08`, `##source=ClinVar`, `##reference=GRCh37`. There are **no `##contig` lines**.
- **ID column** is the ClinVar VariationID. QUAL and FILTER are always `.`.
- **Contigs:** `1`–`22`, `X`, `Y`, `MT`, plus 8 records on NT_/NW_ accessions, all without the `chr` prefix. The genome uses `chr1…chrM`, so the builder or the query must map `MT↔chrM` and add or strip `chr`.
- **MT:** 3,136 records, HGVS `NC_012920.1:m.…`. That accession is the rCRS, consistent with the genome's 16,569 bp chrM.
- **Multi-allelic:** 0 of 4,621,954 records have a comma in ALT, so it is one ALT per line.
- **ALT = `.`:** 982 records. These are "reference-is-variant" records with HGVS `g.N=`.
  - CLNSIG breakdown: Benign 535, Likely_benign 264, VUS 45, risk_factor 13, Pathogenic 11, drug_response 10, …
  - The 16 P/LP ones are all ≤1★ (7 single submitter, 9 no assertion criteria).
- **Left alignment.** Of 317,776 length-changing records, 0 could shift left by one base. That is a necessary-condition test that needs no reference: the deleted or inserted sequence's last base equal to the anchor base. Also 0 records have REF and ALT sharing a trailing base, so they are trimmed.
  - README.txt says the VCF positions are "left-shifted" (`PositionVCF … left-shifted`).
  - A full `bcftools norm --check-ref` was **not** run: no GRCh37 FASTA is on disk, and the one used by `prepare_reference.sh` is about 830 MB, over budget. The genome itself is normalised with `bcftools norm -f ref -m -any`, so exact `(pos,ref,alt)` matching is expected to work.
- **CLNREVSTAT and CLNSIG** use underscores for spaces, e.g. `criteria_provided,_single_submitter`.
- **CLNSIG grammar:** `/` joins terms of one aggregate and `|` appends non-pathogenicity terms, e.g. `Pathogenic/Likely_pathogenic|risk_factor`. There are 105 distinct strings.

### 2.3 INFO fields (header text, verbatim except trimmed)

| ID | Present in N records | Header description |
|---|---|---|
| ALLELEID | 4,621,954 | the ClinVar Allele ID |
| CLNSIG | 4,378,882 | Aggregate germline classification for this single variant; multiple values are separated by a vertical bar |
| CLNREVSTAT | 4,378,882 | ClinVar review status of germline classification for the Variation ID |
| CLNSIGCONF | 184,266 | Conflicting germline classification for this single variant; multiple values … vertical bar (format `Pathogenic_(41)\|Uncertain_significance_(2)`) |
| CLNSIGINCL | 1,879 | Germline classification for a haplotype or genotype that includes this variant. Reported as pairs of VariationID:classification |
| CLNSIGSCV | 4,378,221 | SCV accession numbers for the submissions that contribute to the aggregate germline classification (**not in README_VCF**) |
| CLNDN | 4,378,221 | ClinVar's preferred disease name for the concept specified by disease identifiers in CLNDISDB |
| CLNDISDB | 4,378,221 | Tag-value pairs of disease database name and identifier submitted for germline classifications, e.g. OMIM:NNNNNN (MONDO appears as `MONDO:MONDO:0012041`) |
| CLNDNINCL / CLNDISDBINCL | 1,879 | the same, for included variants |
| CLNHGVS | 4,621,761 | Top-level (primary assembly, alt, or patch) HGVS expression |
| CLNVC / CLNVCSO | 4,621,954 | Variant type / Sequence Ontology id for variant type |
| CLNVI | 2,884,105 | the variant's clinical sources reported as tag-value pairs |
| GENEINFO | 4,620,951 | Gene(s) for the variant reported as gene symbol:gene id … each pair is delimited by a vertical bar |
| MC | 4,600,524 | comma separated list of molecular consequence in the form of Sequence Ontology ID\|molecular_consequence |
| ORIGIN | 4,619,889 | Allele origin. One or more of: 0 unknown; 1 germline; 2 somatic; 4 inherited; 8 paternal; 16 maternal; 32 de-novo; 64 biparental; 128 uniparental; 256 not-tested; 512 tested-inconclusive; 1073741824 other (a bit-sum, e.g. 33 = germline+de novo) |
| RS | 2,896,631 | dbSNP ID (i.e. rs number) (README_VCF: "from dbSNP build 155") |
| AF_ESP / AF_EXAC / AF_TGP | 412,052 / 953,295 / 445,650 | allele frequencies from GO-ESP / ExAC / TGP (old; no gnomAD) |
| DBVARID | 153 | nsv accessions from dbVar |
| ONC, ONCREVSTAT, ONCDN, ONCDISDB, ONCSCV, ONCCONF, ONCINCL, ONCDNINCL, ONCDISDBINCL | ONC 3,066 | Aggregate oncogenicity classification … (somatic) |
| SCI, SCIREVSTAT, SCIDN, SCIDISDB, SCISCV, SCIINCL, … | SCI 1,973 | Aggregate somatic clinical impact … |

There are 243,072 records with **no CLNSIG**. 241,210 of them have no classification of any kind; 1,861 carry only ONC and/or SCI. The ONC values are Likely_oncogenic 1,299, Oncogenic 472, and so on. The SCI values are Tier_I_-_Strong 753, Tier_II 424, and so on. Ignore ONC and SCI for a germline tool.

### 2.4 Counts (clinvar_20261208, GRCh37)

- **Total records:** 4,621,954. With `RS`: 2,896,631 (62.7%).
- **By chromosome:** chrX 200,205; chrY 701; MT 3,136; autosomes 4,417,904; NT/NW 8.
- **CLNSIG, top values:**

| CLNSIG (full string) | n |
|---|---|
| Uncertain_significance | 2,392,540 |
| Likely_benign | 1,143,468 |
| *(absent)* | 243,072 |
| Benign | 193,082 |
| Pathogenic | 190,142 |
| Conflicting_classifications_of_pathogenicity | 184,213 |
| Likely_pathogenic | 132,263 |
| Benign/Likely_benign | 84,570 |
| Pathogenic/Likely_pathogenic | 45,821 |
| not_provided | 6,633 |
| drug_response | 1,882 |
| other | 1,515 |
| no_classification_for_the_single_variant | 661 |
| risk_factor | 346 |
| association | 328 |
| no_classifications_from_unflagged_records | 140 |
| Affects 133 · Likely_risk_allele 86 · VUS-high 82 · VUS-mid 86 · VUS-low 31 · Pathogenic,_low_penetrance 78 · Likely_pathogenic,_low_penetrance 58 · protective 40 · Uncertain_risk_allele 35 · confers_sensitivity 10 · Established_risk_allele (as a term) 7 | |

- **CLNREVSTAT:**

| CLNREVSTAT | n |
|---|---|
| criteria provided, single submitter | 3,296,401 |
| criteria provided, multiple submitters, no conflicts | 768,194 |
| *(absent)* | 243,072 |
| criteria provided, conflicting classifications | 183,921 |
| no assertion criteria provided | 99,897 |
| reviewed by expert panel | 22,985 |
| no classification provided | 6,632 |
| no classification for the single variant | 661 |
| no classifications from unflagged records | 140 |
| practice guideline | 51 |

- **P/LP by stars.** "P/LP" here means the first `|`-segment is exactly Pathogenic, Likely_pathogenic or Pathogenic/Likely_pathogenic. The strict count requires the whole string to be one of those three.

| Stars | P/LP (primary) | P/LP (strict) | of which in ACMG SF v3.3 genes |
|---|---|---|---|
| 0 | 29,623 | 29,513 | 2,516 |
| 1 | 232,819 | 232,819 | 31,526 |
| 2 | 92,939 | 92,919 | 17,788 |
| 3 | 13,003 | 12,952 | 7,854 |
| 4 | 23 | 23 | 0 |
| total | 368,407 | 368,226 | 59,684 |

- Allowing `low_penetrance` terms too (term set ⊆ {P, LP, P low-pen, LP low-pen}) gives 368,574 records.
- P/LP with `RS`: 269,679 of 368,407 (73.2%).
- P/LP on chrX 26,543; chrY 56; MT 190.
- P/LP with ORIGIN=2 (somatic only): 1,126.
- P/LP spanning more than one gene in GENEINFO: 42,308.
- 8,077 gene symbols carry at least one P/LP record. All 84 ACMG genes have P/LP records.
- **Common "P/LP":** 32 P/LP records have max(AF_EXAC, AF_TGP, AF_ESP) > 1%. Examples:
  - CFH rs1061170, ALT `.`, AF 0.33.
  - UGT1A1 rs3755319, ALT `.`, AF 0.45.
  - HFE C282Y, AF 0.032.
  - BCHE rs1799807, AF 0.012.
  - DYSF rs750356247, ★★★, AF 0.036.

### 2.5 Representative lines (CLNDISDB/CLNDN/SCV/CLNVI trimmed with `…`)

```
17	41258504	17661	A	C	.	.	AF_EXAC=0.00007;ALLELEID=32700;CLNDISDB=<trimmed>;CLNDN=Inherited_ovarian_cancer_(without_breast_cancer)|…;CLNHGVS=NC_000017.10:g.41258504A>C;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Pathogenic;CLNSIGSCV=SCV000244308|…;CLNVC=single_nucleotide_variant;CLNVCSO=SO:0001483;GENEINFO=BRCA1:672;MC=SO:0001583|missense_variant,SO:0001619|non-coding_transcript_variant;ORIGIN=19;RS=28897672
7	117199644	7105	ATCT	A	.	.	ALLELEID=22144;CLNDISDB=<trimmed>;CLNDN=…|Cystic_fibrosis|…;CLNHGVS=NC_000007.13:g.117199646_117199648del;CLNREVSTAT=practice_guideline;CLNSIG=Pathogenic;…;CLNVC=Deletion;GENEINFO=CFTR:1080|CFTR-AS1:111082987;MC=SO:0001822|inframe_deletion;ORIGIN=61;RS=113993960;CLNSIGINCL=634837:Pathogenic
6	26091179	10	C	G	.	.	AF_EXAC=0.10660;AF_TGP=0.07308;ALLELEID=15049;CLNDN=Hemochromatosis_type_1|…;CLNREVSTAT=criteria_provided,_conflicting_classifications;CLNSIG=Conflicting_classifications_of_pathogenicity|other;CLNSIGCONF=Pathogenic_(41)|Likely_pathogenic_(2)|Pathogenic,_low_penetrance_(1)|Uncertain_significance_(2);…;GENEINFO=HFE:3077|HFE-AS1:108783645;ORIGIN=69;RS=1799945
X	18525275	918032	G	T	.	.	ALLELEID=906351;CLNDN=CDKL5_disorder|…;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Pathogenic;…;GENEINFO=CDKL5:6792;MC=SO:0001583|missense_variant;ORIGIN=1;RS=786204962
MT	8356	9580	T	C	.	.	ALLELEID=24619;CLNDN=Mitochondrial_disease|…MERRF…;CLNHGVS=NC_012920.1:m.8356T>C;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Likely_pathogenic;…;GENEINFO=MT-TK:4566;ORIGIN=17;RS=118192099
1	169519049	642	T	.	.	.	ALLELEID=15681;CLNDN=Budd-Chiari_syndrome|…|Thrombophilia_due_to_activated_protein_C_resista…;CLNHGVS=NC_000001.10:g.169519049%3D;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=drug_response;…;GENEINFO=F5:2153;ORIGIN=17;RS=6025
1	27023903	2442347	TG	T	.	.	…;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNSIG=Pathogenic;…;GENEINFO=ARID1A:8289|LOC129929837:129929837;MC=SO:0001589|frameshift_variant;ONC=Oncogenic;ONCDN=Neoplasm;ONCREVSTAT=criteria_provided,_single_submitter;ORIGIN=35;RS=1232964733
1	139320	4506524	C	G	.	.	ALLELEID=4614711;CLNHGVS=NC_000001.10:g.139320C>G;CLNVC=single_nucleotide_variant;CLNVCSO=SO:0001483;GENEINFO=LOC729737:729737;MC=SO:0001619|non-coding_transcript_variant;ORIGIN=0
```
The last line shows one of the 241k records that have no classification at all.

## 3. Review status to stars

The authoritative page `https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/` is **UNVERIFIED**: every NCBI web page returned a browser-check (CAPTCHA) page, and I did not try to get around it.

What I verified instead:
1. **Enumerations:** from the official schema `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xsd_public/ClinVar_VCV_2.6.xsd` (2026-02-26), types `typeAggregateGermlineReviewStatusValue`, `…SomaticClinicalImpactReviewStatusValue` and `…OncogenicityReviewStatusValue`.
2. **Star numbers:** from two production codebases fetched with `gh api`:
   - the gnomAD browser `data-pipeline/src/data_pipeline/datasets/clinvar.py`;
   - Exomiser `ClinVarData.java`, which maps "no classification provided" and "no classifications from unflagged records" to the same zero-star bucket as "no assertion criteria provided".
3. **Supporting text:** ClinVar NAR 2018 (PMC5753237): "a filter to get all records that have 'at least one star'; in other words, all records where assertion criteria were provided".

| CLNREVSTAT (germline; VCF uses `_` for spaces) | Stars | Count today |
|---|---|---|
| practice guideline | 4 | 51 |
| reviewed by expert panel | 3 | 22,985 |
| criteria provided, multiple submitters, no conflicts | 2 | 768,194 |
| criteria provided, conflicting classifications | 1 | 183,921 |
| criteria provided, single submitter | 1 | 3,296,401 |
| no assertion criteria provided | 0 | 99,897 |
| no classification provided | 0 | 6,632 |
| no classifications from unflagged records (all submissions flagged) | 0 | 140 |
| no classification for the single variant (classified only as part of a haplotype or genotype) | 0 (not a classification) | 661 |

- The somatic clinical impact enumeration has "criteria provided, multiple submitters" with **no** "no conflicts" suffix.
- Older strings also appear in gnomAD's map, e.g. "criteria provided, conflicting interpretations" and "no interpretation for the single variant". None occur in today's VCF. The builder should still fail loud on any unknown string.

## 4. ACMG SF v3.3 (current)

- **Citation:** Lee K, Abul-Husn NS, Amendola LM, et al. *ACMG SF v3.3 list for reporting of secondary findings in clinical exome and genome sequencing: A policy statement of the ACMG.* Genet Med 2025;27(8):101454. doi:10.1016/j.gim.2025.101454, PMID 40568962, PMC12318660.
- The table was taken from the PMC full text via E-utilities.
- v3.3 adds ABCD1, CYP27A1 and PLN. GCK, RUNX1 and SLC4A1 were not added; ADA2 was deferred.
- **84 genes.** I counted them, and they match a third-party list that says 84.
- No v3.4 was found by web search today. That is a negative finding, not proof of absence.
- The acmg.net PDF was blocked by Cloudflare.

Footnote rules (paraphrased from Table 1 footnote a):
- AD genes: any P or LP is reportable.
- AR genes: "would need two likely pathogenic and/or pathogenic variants … even when phase is undetermined".
- XL genes: apparently hemizygous, compound-heterozygous or homozygous P/LP are reportable. Heterozygous females are also reported for GLA and OTC.
- "Variants of uncertain significance should not be reported in any gene."

| Category | Phenotype | Gene | Inh | Reportable | Since |
|---|---|---|---|---|---|
| Cancer | Familial adenomatous polyposis | APC | AD | All P/LP | 1.0 |
| Cancer | Familial medullary thyroid cancer / MEN2 | RET | AD | All P/LP | 1.0 |
| Cancer | Hereditary breast/ovarian cancer | BRCA1, BRCA2, PALB2 | AD | All P/LP | 1.0, 1.0, 3.0 |
| Cancer | Hereditary paraganglioma–pheochromocytoma | SDHD, SDHAF2, SDHC, SDHB, MAX, TMEM127 | AD | All P/LP | 1.0 ×4, 3.0 ×2 |
| Cancer | Juvenile polyposis | BMPR1A | AD | All P/LP | 2.0 |
| Cancer | JPS / HHT | SMAD4 | AD | All P/LP | 2.0 |
| Cancer | Li-Fraumeni | TP53 | AD | All P/LP | 1.0 |
| Cancer | Lynch syndrome | MLH1, MSH2, MSH6, PMS2 | AD | All P/LP | 1.0 |
| Cancer | MEN1 | MEN1 | AD | All P/LP | 1.0 |
| Cancer | MUTYH-associated polyposis | MUTYH | AR | P/LP (2 variants) | 1.0 |
| Cancer | NF2-related schwannomatosis | NF2 | AD | All P/LP | 1.0 |
| Cancer | Peutz-Jeghers | STK11 | AD | All P/LP | 1.0 |
| Cancer | PTEN hamartoma tumor syndrome | PTEN | AD | All P/LP | 1.0 |
| Cancer | Retinoblastoma | RB1 | AD | All P/LP | 1.0 |
| Cancer | Tuberous sclerosis complex | TSC1, TSC2 | AD | All P/LP | 1.0 |
| Cancer | von Hippel-Lindau | VHL | AD | All P/LP | 1.0 |
| Cancer | WT1-related Wilms tumor | WT1 | AD | All P/LP | 1.0 |
| CV | Aortopathies | FBN1, TGFBR1, TGFBR2, SMAD3, ACTA2, MYH11 | AD | All P/LP | 1.0 |
| CV | Arrhythmogenic RV cardiomyopathy | PKP2, DSP, DSC2, TMEM43, DSG2 | AD | All P/LP | 1.0 |
| CV | CPVT | RYR2 | AD | All P/LP | 1.0 |
| CV | CPVT | CASQ2, TRDN | AR | P/LP (2 variants) | 3.0 |
| CV | Dilated cardiomyopathy | TNNT2, LMNA, FLNC, TTN, BAG3, DES, RBM20, TNNC1, PLN | AD | All P/LP; **TTN truncating only**; LMNA missense only with cardiac evidence | 1.0, 1.0, 3.0, 3.0, 3.1 ×4, 3.3 |
| CV | Vascular Ehlers-Danlos | COL3A1 | AD | All P/LP | 1.0 |
| CV | Familial hypercholesterolemia | LDLR (SD), APOB (AD), PCSK9 (AD) | SD/AD | All P/LP | 1.0 |
| CV | Hypertrophic cardiomyopathy | MYH7, MYBPC3, TNNI3, TPM1, MYL3, ACTC1, PRKAG2, MYL2 | AD | All P/LP | 1.0 |
| CV | Long QT 1, 2 | KCNQ1, KCNH2 | AD | All P/LP | 1.0 |
| CV | Long QT 3 / Brugada | SCN5A | AD | All P/LP | 1.0 |
| CV | Long QT 14–16 | CALM1, CALM2, CALM3 | AD | All P/LP | 3.2 (XML cell reads "32") |
| Metabolism | Biotinidase deficiency | BTD | AR | P/LP (2 variants) | 3.0 |
| Metabolism | Cerebrotendinous xanthomatosis | CYP27A1 | AR | P/LP (2 variants) | 3.3 |
| Metabolism | Fabry disease | GLA | XL | All hemi, het, hom P/LP | 1.0 |
| Metabolism | Hereditary hemochromatosis | HFE | AR | **p.C282Y homozygotes only** (NM_000410.3) | 3.0 |
| Metabolism | OTC deficiency | OTC | XL | All hemi, het, hom P/LP | 2.0 |
| Metabolism | Pompe disease | GAA | AR | P/LP (2 variants) | 3.0 |
| Metabolism | X-linked adrenoleukodystrophy | ABCD1 | XL | Hemi, hom or two het P/LP; **a single het is not reported** | 3.3 |
| Other | Hereditary hemorrhagic telangiectasia | ACVRL1, ENG | AD | All P/LP | 3.0 |
| Other | Hereditary TTR amyloidosis | TTR | AD | All P/LP | 3.1 |
| Other | Malignant hyperthermia | RYR1, CACNA1S | AD | All P/LP | 1.0 |
| Other | MODY | HNF1A | AD | All P/LP | 3.0 |
| Other | RPE65-related retinopathy | RPE65 | AR | P/LP (2 variants) | 3.0 |
| Other | Wilson disease | ATP7B | AR | P/LP (2 variants) | 2.0 |

**Licence position.**
- The PMC copy's `<permissions>` says: "This file is available for text mining. It may also be used consistent with the principles of fair use under the copyright law."
- The list itself (gene symbols, inheritance, reportable rule) is factual. A JSON holding only those fields plus the citation and DOI, with none of the paper's prose, is in my judgement low-risk. **This is not legal advice.**
- The full-text statement also says SF reporting "should be considered neither a replacement for indication-based diagnostic clinical genetic testing nor a form of population screening". Reuse that framing in the tool output, quoting it with the citation.

## 5. Inheritance sources

| Source | URL (fetched) | Format | Licence (quoted) | Size today |
|---|---|---|---|---|
| **GenCC** | `https://search.thegencc.org/download/action/submissions-export-tsv?format=new` (also xlsx/csv; the legacy no-`format` export is "deprecated … unavailable after September 30, 2026") | TSV, 31 columns | "The GenCC data are available free of restriction under a CC0 1.0 Universal (CC0 1.0) Public Domain Dedication." and "Due to licensing restrictions, a GenCC download does not include OMIM data." (https://thegencc.org/download/) | 26,036,344 B; 31,868 rows; 6,146 genes |
| **ClinGen gene–disease validity** | `https://search.clinicalgenome.org/kb/gene-validity/download` | CSV, 6 header/banner lines, then 10 columns | "available free of restriction under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication" (https://clinicalgenome.org/docs/terms-of-use/) | 1,144,266 B; 3,747 curations; 3,094 genes |
| ClinVar | the VCF has no MOI field | — | — | ModeOfInheritance exists only in the XML (`ClinVar_VCV_2.6.xsd`, line 1047) |
| OMIM | https://www.omim.org/help/agreement and /downloads | — | **UNVERIFIED** (HTTP 403). GenCC's note above confirms OMIM is licence-restricted. **Exclude.** | — |

**GenCC columns:** `sgc_id, version_number, gene_curie, gene_symbol, disease_curie, disease_title, disease_original_curie, disease_original_title, classification_curie, classification_title, moi_curie, moi_title, submitter_curie, submitter_title, submitted_as_hgnc_id, submitted_as_hgnc_symbol, submitted_as_disease_id, submitted_as_disease_name, submitted_as_moi_id, submitted_as_moi_name, submitted_as_submitter_id, submitted_as_submitter_name, submitted_as_classification_id, submitted_as_classification_name, submitted_as_date, submitted_as_public_report_url, submitted_as_notes, submitted_as_pmids, submitted_as_assertion_criteria_url, submitted_as_submission_id, submitted_run_date`.

- `classification_title` counts: Strong 11,315; Supportive 6,538; Definitive 5,817; Limited 4,413; Moderate 3,161; Disputed 307; No Known Disease Relationship 258; Refuted 59.
- `moi_title` counts: AR 15,856; AD 13,008; X-linked 1,522; Unknown 1,008; Semidominant 286; Mitochondrial 126; X-linked recessive 59; Y-linked 2; Digenic 1.
- There are 19 submitters, led by Orphanet, Labcorp/Invitae, PanelApp Australia, Ambry and ClinGen.

Sample GenCC rows (selected columns):
```
sgc_id      gene_curie  gene_symbol disease_curie  disease_title                            classification moi                 submitter date
SGC-104832  HGNC:1101   BRCA2       MONDO:0011584  Fanconi anemia complementation group D1  Definitive     Autosomal recessive ClinGen   2019-04-19
SGC-106882  HGNC:1101   BRCA2       MONDO:0700269  BRCA2-related cancer predisposition      Definitive     Autosomal dominant  ClinGen   2024-08-29
SGC-104991  HGNC:7527   MUTYH       MONDO:0012041  familial adenomatous polyposis 2         Definitive     Autosomal recessive ClinGen   2022-06-20
```
ClinGen CSV columns: `GENE SYMBOL, GENE ID (HGNC), DISEASE LABEL, DISEASE ID (MONDO), MOI (AD/AR/XL/SD/MT/UD), SOP, CLASSIFICATION, ONLINE REPORT, CLASSIFICATION DATE, GCEP`. Sample row:
```
"HFE","HGNC:4886","hemochromatosis type 1","MONDO:0021001","AR","SOP11","Definitive","https://search.clinicalgenome.org/kb/gene-validity/CGGV:assertion_5e84…","2025-06-27T19:00…"
```

**Coverage measured against today's ClinVar.** The set is P/LP ≥1★ records whose GENEINFO names a single gene: 300,025 records in 4,549 genes. MOI was taken from Definitive, Strong or Moderate curations, with Unknown excluded.

| Method | Records with an MOI | of which a single MOI |
|---|---|---|
| GenCC, gene level | 298,969 (4,019 genes) | 205,892 (3,399 genes) |
| ClinGen, gene level | 256,217 (2,364 genes) | 213,957 (2,237 genes) |
| **GenCC, disease level** (gene + MONDO from CLNDISDB) | 195,165 (65%) | 168,397 |

- Gene-level MOI is mixed for 665 of the 4,887 GenCC genes that have a Definitive, Strong or Moderate curation.
- Within the ACMG list, GenCC gives mixed AD+AR for BRCA1, BRCA2, PALB2, MLH1, MSH2, MSH6, PMS2, TTN, RYR1, KCNQ1, CASQ2, RPE65 and others.
- So the **simplest redistributable source is GenCC**, because it is CC0, has one TSV and covers most genes. But carrier wording must use disease-level MOI where it exists. When MOI is ambiguous, say nothing about carrier status, rather than guess.

## 6. Practice and traps

**Filters used by reputable pipelines (fetched):**
- **ACMG SF v3.3** reports only P/LP, never VUS, with the per-gene rules in §4.
- **UK Biobank, Van Hout et al., Nature 2020** (PMID 33087929, PMC7759458) used a "'strict' set … those with at least two stars in ClinVar and no conflicting interpretations", plus LP LOF in genes where truncation is known to cause disease. Result: "2.0% of the sequenced individuals carry a reportable pathogenic or likely pathogenic variant in at least one gene from the 59 gene set of ACMG59".
- A Maltese ACMG SF v3.2 study (PMC12447238, 2025) did its own ACMG classification and used ClinVar only as cross-reference: "Only variants classified as P/LP were retained, while variants of uncertain significance were excluded."

**Burden in a healthy person:**
- Fridman et al., AJHG 2021 (PMID 33740458): "every individual is a carrier of at least 2 pathogenic variants in currently known autosomal-recessive (AR) genes" (6,447 European exomes).
- Bell et al., Sci Transl Med 2011 (PMID 21228398): "the average genomic carrier burden for severe pediatric recessive mutations was 2.8 and ranged from 0 to 7". The same paper found "Twenty-seven percent of mutations cited in the literature were found to be common polymorphisms or misannotated".
- Actionable (ACMG59) burden is about 2% of people (Van Hout).

**False positives without confirmation:**
- Tandy-Connor et al., Genet Med 2018 (PMID 29565420): "40% of variants in a variety of genes reported in DTC raw data were false positives". These were array-based data.
- Mu et al., J Mol Diagn 2016 (PMID 27720647): among 7,845 non-polymorphic variants from 20,000 NGS panels, "1.3% were identified as NGS false-positives, located mainly in complex genomic regions (A/T-rich …, homopolymer stretches, and pseudogene regions)".
- Lincoln et al., Genet Med 2021 (PMID 34007000): 13.8% of pathogenic variants in 450,000 patients were "technically challenging" (large indels, small CNVs, complex, low-complexity or segmental-duplication regions).

**Required or recommended wording:**
- ACMG NGS standards (Rehm et al., Genet Med 2013, PMID 23887774, PMC4098820): "Result confirmation is essential when the analytic FP rate is high or not yet well established, particularly as in ES and GS approaches." Their model sentence:
  > "The following results have not been confirmed by an alternate method or replicate test, and the reported accuracy of variants included in this report is ~ x % … If these results will be used in the care of a patient, the need for requesting confirmation must be weighed against the risk of an erroneous result."
- FDA special controls for DTC genetic health risk tests (DEN170046 decision summary, 23andMe BRCA1/BRCA2): "The test does not diagnose cancer or any other health condition and should not be used to make medical decisions. Results should be confirmed in a clinical setting before taking any medical action." Users must also be told "how to obtain access to a genetic counselor … or an equivalent professional".
- The ACMG 2016 DTC position statement (PMID 26681314) and ACGS guidance are **UNVERIFIED**: paywalled or not fetched. The ACGS 2024 document covers variant *classification*, not result wording.

**Trap alleles, as they appear in today's VCF:**

| Allele | ClinVar record(s) | Consequence for the tool |
|---|---|---|
| F5 Leiden rs6025 | VCV 642: `1:169519049 T>.`, `g.169519049=`, **drug_response**, ★★★. VCV 226007: `T>C`, Conflicting (Pathogenic 2, Benign 3). hg19 ref base = `T` (UCSC API). | The GRCh37 reference *is* Leiden. A homozygote has no row, a heterozygote shows `T>C` 0/1, a non-carrier shows `T>C` 1/1. A naive join reports non-carriers as "conflicting". Exclude, or special-case and document. |
| HFE C282Y rs1800562 | `Pathogenic/Pathogenic,_low_penetrance\|risk_factor`, ★★, AF_EXAC 0.032 | Missed by a strict 3-value P/LP set. ACMG reports homozygotes only. A heterozygote is a carrier of a low-penetrance AR condition. |
| HFE H63D rs1799945 | Conflicting\|other, CLNSIGCONF `Pathogenic_(41)…`, AF_EXAC 0.107 | Not reported (conflicting). |
| SERPINA1 Z rs28929474 | P/LP\|risk_factor ★★ (VCV 17967), plus a separate C>G record LP ★ | Reported. AR, so heterozygotes are carriers. |
| SERPINA1 S rs17580 | `Pathogenic/Pathogenic,_low_penetrance\|other` ★★, AF 0.02 | Low-penetrance flag must be shown. |
| CFTR 5T rs1805177 | 7:117188682-3 poly-T, 7 records: GTT>G P/LP ★★ (VCV 242535), GTTTT>G P ★, GT>G VUS, G>GT B/LB, G>GTT B/LB, G>GTTTT LB, TTTTTTT>`.` Benign | Microsatellite: short-read genotype is unreliable and penetrance depends on TG repeat in cis. Show a caveat or exclude. |
| CFTR F508del rs113993960 | Pathogenic, practice guideline (4★) | Standard carrier finding. |
| APOE ε4 rs429358 | Conflicting\|other\|risk_factor | **Not P/LP.** It will not appear unless risk_factor is opted into. Its CLNSIGINCL has haplotype "Pathogenic" entries; ignore CLNSIGINCL. |
| APOE ε2 rs7412 | drug_response ★★★ | Not P/LP. |
| LRRK2 G2019S rs34637584 | P/LP\|risk_factor ★★ | Will appear. Sensitive (Parkinson's). |
| GBA1 N370S rs76763715 | P/LP\|risk_factor ★★ (VCV 4290) | Will appear. AR Gaucher carrier and Parkinson's risk. Sensitive. |
| MTHFR C677T rs1801133 | drug_response ★★★ | Not P/LP. |
| BRCA1 c.68_69delAG rs80357906 | Pathogenic ★★★ | Sensitive (BRCA). |

**Classes to keep out of a P/LP report:** risk_factor (432 term uses), drug_response (1,973), association (371), protective (53), Affects (148), confers_sensitivity, other, not_provided, VUS-low/mid/high. VUS-low/mid/high are new sub-tiers that always appear with or instead of Uncertain_significance.

## 7. Sensitive categories (consumer precedent)

| Category | Callable here? | Precedent | Source / status |
|---|---|---|---|
| BRCA1/BRCA2 | yes | 23andMe BRCA report "locked by default, and will never be shown to users unless they have specifically chosen to receive the report" | FDA DEN170046 decision summary (fetched, quoted) |
| Late-onset Alzheimer's (APOE ε4) | yes (not P/LP in ClinVar) | 23andMe requires an extra opt-in "meant to ensure that customers consider carefully whether or not they want to know" | 23andMe blog 2017 and help page. **Partly UNVERIFIED**: pages returned 403/301 to the fetcher; the text came from search-result excerpts only. |
| Parkinson's (LRRK2 G2019S, GBA1 N370S) | yes | the same 23andMe extra opt-in. The FDA DEN160026 authorization covers Parkinson's and Gaucher type 1. | DEN160026 fetched (scope confirmed). Opt-in wording is as in the Alzheimer's row (partly UNVERIFIED). |
| MUTYH-associated polyposis | yes | the 23andMe help page lists MAP among the reports that need extra opt-in | search excerpt only, **UNVERIFIED** |
| Huntington's (HTT CAG) | **no**: a repeat expansion, not representable in a SNV/indel VCF | none checked | n/a |
| Prion disease (PRNP) | SNVs yes (e.g. E200K, if in ClinVar P/LP) | no consumer precedent found | **UNVERIFIED** |

## 8. Licence summary

| Source | Position | Evidence fetched today |
|---|---|---|
| ClinVar VCF | US-government public data. Redistributing a derived SQLite looks fine. Cite ClinVar and the release date. | `ftp.ncbi.nlm.nih.gov/README.ftp`: "ALL DATA HERE IS PUBLIC, NON-SENSITIVE, UNRESTRICTED SCIENTIFIC DATA SHARING". NLM web policies: "Works produced by the U.S. government are not subject to copyright protection in the United States." ClinVar NAR 2016 (PMC4702865): "freely accessible … for programmatic access for incorporation into local pipelines and workflows". Azure mirror: "Data is available without restrictions." **ClinVar's own `docs/maintenance_use/` is UNVERIFIED (CAPTCHA).** |
| ClinVar citation | Landrum MJ et al. *ClinVar: updates to support classifications of both germline and somatic variants.* NAR 2025;53(D1):D1313–21, PMID 39578691. Or NAR 2018, PMID 29165669. Plus "ClinVar release 2026-12-08". | Europe PMC and E-utilities metadata |
| ACMG SF v3.3 | Copyrighted paper; the gene list is factual. Bundle a minimal JSON with citation (J6). | PMC permissions text, §4 |
| GenCC | CC0; attribution requested | thegencc.org/download |
| ClinGen | CC0; "ClinGen requests that you give attribution … and provide the date accessed". Also says the data are "not intended for direct diagnostic use or medical decision-making without review by a genetics professional". | clinicalgenome.org/docs/terms-of-use |
| OMIM | Licence-restricted; excluded | GenCC statement. omim.org itself returned 403 (**UNVERIFIED** directly). |
| UCSC API | used once to check two hg19 bases, nothing personal sent | api.genome.ucsc.edu |

## 9. Unverified items

1. The ClinVar review-status page, data-use page and ACMG page on ncbi.nlm.nih.gov returned a CAPTCHA. Instead I used the star mapping from the XSD, gnomAD and Exomiser, and the data-use position from the FTP README, NLM policy and NAR papers.
2. The OMIM licence text returned 403. The restriction is confirmed only through GenCC's statement.
3. The 23andMe opt-in wording for APOE, Parkinson's and MAP comes from search-result excerpts only, because the pages returned 403. The BRCA opt-in is verified via FDA DEN170046.
4. ACMG 2016 DTC position statement (PMID 26681314): only the disclaimer abstract was fetchable. ACGS wording on unconfirmed findings: not found.
5. Exact left-alignment against the FASTA was not run (no reference on disk, over budget). The necessary-condition check passed for all 317,776 indels.
6. "Monthly" ClinVar VCF: no distinct monthly file exists in the listing today; the archive holds weekly files. The README's "first Thursday" rule therefore cannot be mapped to a filename.
7. Whether an ACMG SF v3.4 exists: none found by search on 2026-12-10.
8. Prion and Huntington's consumer precedent: not found.
9. Typical number of ClinVar P/LP matches in *this* WGS: not measured, by design, because I did not touch the genome. Measure it during implementation on the local test genome.

## 10. Judgement calls

**J1 — Minimum review status for the default report.**
(a) ≥1★: 338,784 P/LP records; includes single-submitter claims.
(b) ≥2★: 105,965; the UK Biobank "strict" precedent.
(c) Any stars.
**Recommend (a)**, with the stars printed on every finding and a `min_stars` parameter. Use (b) wherever wording is strongest, e.g. a summary headline. 0★ never.

**J2 — Which CLNSIG terms count.**
(a) Exactly {P, LP, P/LP}.
(b) Also `Pathogenic,_low_penetrance`, `Likely_pathogenic,_low_penetrance` and combinations of these with P/LP.
(c) Also risk alleles and `risk_factor`.
**Recommend (b)**, with a visible `low_penetrance` flag. (a) silently drops HFE C282Y, which is on the ACMG list. Leave out `|risk_factor` and `|drug_response` suffix terms when deciding inclusion, but show them. Exclude (c) from this tool.

**J3 — Records with ALT `.` (reference-is-variant, 982 records, including F5 Leiden).**
(a) Exclude and document.
(b) Interpret "no row in `variants`" as hom-variant, which needs the `callable_regions` track to tell hom-ref from no coverage.
**Recommend (a)** for v1. Add an explicit F5 Leiden note so a non-carrier is not shown "conflicting" from VCV 226007, or exclude rs6025 by position.

**J4 — Source of inheritance.**
(a) GenCC only: disease-level via MONDO, else gene-level when unambiguous, else "not determined".
(b) ClinGen only: expert, CC0, but 2,364 vs 4,019 genes.
(c) ClinGen first, then GenCC.
**Recommend (a)** for simplicity (one CC0 file). For ACMG genes, the bundled ACMG JSON's inheritance and reportable rule override it.

**J5 — Wording for a single heterozygous P/LP in a gene with mixed AD/AR (e.g. BRCA2, MLH1).**
Never say "carrier only" unless the matched disease's MOI is AR and no AD disease for that gene is in GenCC at Moderate or above. Otherwise report the P/LP with both MOIs listed.

**J6 — Bundle the ACMG list as JSON in the repo.**
(a) Yes: 84 rows of gene, phenotype, inheritance, rule, version_added, plus the citation and DOI.
(b) Fetch at build time. There is no stable machine-readable source; ClinVar's variant_summary `Guidelines` column only knows ACMG2013/2016.
**Recommend (a)**, with a test that fails if the count is not 84.

**J7 — Second opt-in for sensitive genes** (BRCA1/2, LRRK2, GBA1, PRNP, APOE if risk alleles are ever added, MUTYH?).
(a) A `include_sensitive=false` default that hides these genes and says how many were hidden.
(b) A single opt-in covering everything.
**Recommend (a)**, following the 23andMe and FDA precedent. The tool as a whole is already opt-in, so this is a second gate. Decide the list with the user.

**J8 — What to store.**
(a) P/LP plus low-penetrance only: about 369k rows.
(b) Everything classified: 4.38M rows, which is about the size of the genome itself.
**Recommend (a)** now. (b) only becomes necessary when claim-level grading needs "ClinVar says benign".

**J9 — Somatic-only (ORIGIN=2) and ONC/SCI.**
Exclude both. That is 1,126 P/LP germline-tool rows, plus all oncogenicity and somatic-impact fields.

**J10 — Multi-gene records** (42,308 P/LP span more than one gene).
Report all GENEINFO genes. Apply ACMG and MOI per gene. Large deletions spanning many genes are rare in a short-read SNV/indel VCF anyway.

**J11 — ClinVar update cadence.**
Pin a dated weekly file in the build script, store `clinvar_release` in `meta`, and show it in every response. Do not auto-update.
