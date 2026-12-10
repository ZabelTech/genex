# Archaic panel: independent verification

Verified 2026-12-10. Input: `research.md` section 4 (26 candidate rows). Output data file: `archaic.verified.json` (13 kept items, each one haplotype; 13 rows for candidates that are not items of their own; 3 notes on loci that were never tabled).

## Result in one paragraph

All 26 sites exist at the stated GRCh37 positions, and every cited PMID is the paper claimed. Three errors in the candidate table would have produced wrong output: (1) **rs1156361 (OAS)** is listed as REF C / ALT T, but the GRCh37 reference base is T, so the reference carries the Neanderthal allele and "no row" means two copies, not none; (2) **rs12030972 (TBX15/WARS2)** is listed as a Denisovan-specific allele from a misread table column, and no archaic genome carries it; (3) **MC1R Val92Met (rs2228479)** is not carried by the Altai, Vindija or Denisova genomes. One open question is settled: the **BNC2** archaic allele goes with poorer tanning and more childhood sunburn, the opposite of the research file's guess. By candidate row the verdicts are 1 `keep`, 12 `keep_corrected`, 2 `hold`, 11 `drop`; of the 11 dropped rows, 5 are tags folded into a kept item, 1 is the mistaken TBX15 allele, and 5 are weak or clinical associations. Counting haplotypes once, **13 items are kept**.

## Method

1. **Site.** Ensembl GRCh37 REST `variation/human/<rsid>?pops=1` for position and alleles; reference base from the Ensembl GRCh37 sequence endpoint and, as second source, the UCSC hg19 sequence API (26 of 26 agree). The REF column of the archaic genotype files (built on hg19) is a third source at the 25 sites they cover.
2. **Archaic allele, checked in the archaic genomes themselves.** Remote `tabix` queries of single public positions in the Max Planck snpAD genotype files (`cdna.eva.mpg.de/neandertal/Vindija/VCF/{Vindija33.19,Altai,Denisova}/`, GRCh37) for every candidate and every alternative tag. This replaces the "F-inferred" frequency matching in the research file with a direct observation. Then the paper's own statement of the allele, where there is one.
3. **Papers.** PubMed E-utilities for every PMID (identity and abstract). Full text from Europe PMC or NCBI PMC for: Zeberg & Pääbo 2021 (PMC7936282), Huffman 2022 (PMC8837537), Zeberg 2020 PGR (PMC7475037), Faux 2023 (PMC10564861), SIGMA 2014 (PMC4127086), Sankararaman 2014 (PMC4072735), Dannemann 2016 (PMC4716682), Racimo 2017 (PMC5430617), Dannemann & Kelso 2017 (PMC5630192), Simonti 2016 (PMC4849557), Huerta-Sánchez 2014 (PMC4134395); Zeberg & Pääbo 2020 from the free article page at nature.com.
4. **Direction and replication.** GWAS Catalog REST v2 per rsID; Ensembl `phenotype/region` for catalogued associations near each haplotype.
5. **Tag versus haplotype.** Ensembl pairwise LD in 1000 Genomes populations, and phase read from the phased 1000 Genomes genotypes (`variation/human/<rsid>?genotypes=1`) to count how many chromosomes with the tag allele also carry a second allele.
6. **Callability.** UCSC hg19 `genomicSuperDups` and CRG 100-mer mappability at every kept tag: no segmental duplication, mappability 1.0 at all of them.
7. **Amino-acid changes** named in the output were confirmed with Ensembl GRCh37 VEP (PGR Val660Leu, SCN9A Met932Leu / Val991Leu / Asp1908Gly, SLC16A11 Pro443Thr / Val113Ile, TLR10 Ile775Val, MC1R Val92Met).

Only public rsIDs and public coordinates were sent to any service.

## Summary table

| # | Candidate | Verdict | Main reason |
|---|---|---|---|
| 1 | rs10490770 (chr3, COVID-19) | keep_corrected | Confirmed; primary tag of `chr3_covid_haplotype`; wording made calm, effect sources added |
| 2 | rs35044562 (chr3) | drop (merged) | Same haplotype as #1 (r2 = 1.0); kept as other tag |
| 3 | rs1156361 (OAS) | keep_corrected | **REF/ALT inverted in the table: reference carries the Neanderthal allele** |
| 4 | rs10774671 (OAS1 splice) | drop (merged) | Same haplotype as #3; ancestral and common in Africa, so not a tag |
| 5 | rs1042838 (PGR V660L) | keep_corrected | Confirmed; effect labelled single study, conflicting preterm-birth literature added |
| 6 | rs12478318 (SCN9A M932L) | keep_corrected | Confirmed; primary tag of `scn9a_nav17` |
| 7 | rs4369876 (SCN9A V991L) | drop (merged) | Travels with #6 (r2 ≈ 1) |
| 8 | rs3750904 (SCN9A D1908G) | drop (merged) | Same signal, only partly linked; also in the Denisovan genome; secondary tag |
| 9 | rs117767867 (SLC16A11) | keep_corrected | Confirmed, but not checkable in archaic files; primary tag changed to rs75493593 |
| 10 | rs4129009 (TLR10) | keep_corrected | Confirmed; tag marks only part of the archaic haplotypes, one direction only |
| 11 | rs2298080 (TBX15/WARS2) | keep_corrected | Confirmed but ancestral and shared with Neanderthals; primary tag changed to rs10923726 |
| 12 | rs12030972 (TBX15/WARS2) | drop | **No archaic genome carries the allele; table column misread** |
| 13 | rs10962612 (BNC2) | keep_corrected | **Direction resolved: archaic allele = poorer tanning, more sunburn** |
| 14 | rs62543578 (BNC2, second) | keep_corrected | Confirmed; single study; linkage caveat added |
| 15 | rs115127056 (RUNX2) | hold | Origin confirmed; effect single study with no independent support |
| 16 | rs62052168 (MC1R region) | keep_corrected | Confirmed; claim made specific (fewer red-heads); absorbs #26 |
| 17 | rs77004437 (SLC24A4) | keep_corrected | Confirmed; single study; linkage caveat added |
| 18 | rs75804782 (ASB1) | keep | Confirmed and replicated; no data correction |
| 19 | rs112294410 (EXOC6) | drop | 2% allele, single "narcolepsy" association, paper inconsistent about the tag |
| 20 | rs3917862 (SELP) | drop | Clinical clotting diagnosis; out of scope for a heritage panel |
| 21 | rs901033 (SLC6A11) | drop | Single EHR association, 0.5% allele |
| 22 | rs11030043 (STIM1) | drop | Single EHR association, mixed urinary phenotype |
| 23 | rs12049593 (SLC35F3) | drop | Single EHR association with malnutrition |
| 24 | rs3025343 (DBH) | keep_corrected | Confirmed; direction and association studies added |
| 25 | rs12488302 (HYAL2) | hold | Origin confirmed; no effect in people, selection claim from one study |
| 26 | rs2228479 (MC1R V92M) | drop | **Val92Met absent from all three archaic genomes checked**; haplotype covered by #16 |
| – | EPAS1 (not tabled) | hold | No single SNP can tag it (see below) |
| – | STAT2, POU2F3 (not tabled) | hold | No tag proposed, none verified |

## Archaic genotypes observed

Genotypes at each site in the Vindija 33.19 Neanderthal / Altai Neanderthal / Denisovan (plus strand; depth 11–83, all calls with genotype quality ≥ 53).

| rsID | GRCh37 | REF | Vindija | Altai | Denisova | Archaic allele |
|---|---|---|---|---|---|---|
| rs10490770 | 3:45864732 | T | C/C | C/C | T/T | C (alt) |
| rs35044562 | 3:45909024 | A | G/G | G/G | A/A | G (alt) |
| rs1156361 | 12:113375983 | **T** | T/T | T/T | C/C | **T (reference)** |
| rs10735079 | 12:113380008 | G | G/G | G/G | A/A | G (reference) |
| rs10774671 | 12:113357193 | G | G/G | G/G | G/G | G (reference; ancestral) |
| rs1042838 | 11:100933412 | C | A/A | A/A | C/C | A (alt) |
| rs12478318 | 2:167133540 | T | G/G | G/G | T/T | G (alt) |
| rs4369876 | 2:167129256 | C | A/A | A/A | C/C | A (alt) |
| rs3750904 | 2:167055393 | T | C/C | C/C | C/C | C (alt) |
| rs117767867 | 17:6946330 | C | no row | no row | no row | not checkable |
| rs75493593 | 17:6945087 | G | G/G | T/T | G/G | T (alt), Altai only |
| rs4129009 | 4:38774889 | T | C/T | T/T | T/T | C (alt), Vindija heterozygous |
| rs2298080 | 1:119570095 | G | A/A | A/A | A/A | A (alt; ancestral) |
| rs10923726 | 1:119557151 | A | A/A | A/A | G/G | G (alt), Denisovan only |
| rs12030972 | 1:119574289 | G | G/G | G/G | G/G | **none carries A** |
| rs10962612 | 9:16804167 | T | T/T | G/G | T/T | G (alt), Altai only |
| rs62543578 | 9:16904635 | C | G/G | G/G | C/C | G (alt) |
| rs115127056 | 6:45553288 | C | T/T | T/T | C/C | T (alt) |
| rs62052168 | 16:89947203 | G | A/A | A/A | G/G | A (alt) |
| rs2228479 | 16:89985940 | G | G/G | G/G | G/G | **none carries A** |
| rs77004437 | 14:92793206 | C | T/T | T/T | C/C | T (alt) |
| rs75804782 | 2:239316043 | T | C/C | C/C | T/T | C (alt) |
| rs112294410 | 10:94711457 | T | C/T | C/C | T/T | C (alt) |
| rs3917862 | 1:169593113 | A | G/G | G/G | A/A | G (alt) |
| rs901033 | 3:10962315 | C | T/T | T/T | C/C | T (alt) |
| rs11030043 | 11:3867350 | A | G/G | G/G | A/A | G (alt) |
| rs12049593 | 1:234099819 | C | T/T | T/T | T/T | T (alt) |
| rs3025343 | 9:136478355 | G | A/A | A/A | G/G | A (alt) |
| rs12488302 | 3:50341326 | C | T/T | T/T | C/C | T (alt) |

Every allele the research file inferred from frequency (rows marked F) matches an allele actually carried by a Neanderthal. Vindija has 4 A reads out of 20 at rs2228479, all on one strand; the caller reports G/G, and that pattern is what ancient-DNA damage looks like.

## Per-candidate findings

Frequencies are 1000 Genomes phase 3, AFR / AMR / EAS / EUR / SAS, for the archaic allele.

### 1 and 2. chr3 COVID-19 haplotype — keep_corrected (one item, `chr3_covid_haplotype`)

- **Site.** rs10490770 3:45864732 T>C; rs35044562 3:45909024 A>G. Frequencies of C: .004 / .043 / .005 / .081 / .296, as in the table.
- **Origin.** Zeberg & Pääbo 2020 (PMID 32998156, full text): index variant rs35044562; core haplotype chr3:45,859,651–45,909,024, 49.4 kb, r2 > 0.98; "the risk alleles of both of these variants are present in a homozygous form in the genome of the Vindija 33.19 Neanderthal"; origin from the common ancestor excluded, P = 0.0009; all risk haplotypes "form a clade with the three high-coverage Neanderthal genomes". Zeberg & Pääbo 2021 (PMID 33593941) use rs10490770 as the tag of this haplotype. Both alleles seen directly in Vindija and Altai.
- **Tag.** r2 between the two tags: 1.00 (CEU, GIH), 0.98 (BEB). Longer Neanderthal-like versions up to 333.8 kb exist (r2 > 0.32), so the tag shows the core, not the extent.
- **Effect.** Zeberg 2020: odds ratio 1.6 (1.42–1.79) for hospitalisation. COVID-19 HGI 2021 (PMID 34237774, via GWAS Catalog): rs10490770-C, hospitalised OR 1.65, critical illness OR 1.88, infection OR 1.16. Nakanishi 2021 (PMID 34597274, abstract): stronger in people aged 60 or younger. Zeberg 2022 (PMID 35193979, abstract): carriers have about 27% lower risk of HIV infection.
- **Changed.** Two rows merged. PMID 33593941 in row 1 supports the tag, not the risk claim; the effect-size sources were added. Wording written to describe a shift in odds across people, with no advice.

### 3 and 4. OAS haplotype — keep_corrected (one item, `oas_haplotype`)

- **Site, and the error.** rs1156361 12:113375983. Ensembl allele string `T/C`, reference base **T** (Ensembl, UCSC, archaic-file REF). The candidate table says "C/T (anc C)" and section 4.2 says the archaic allele is the ALT everywhere except row 4. Both are wrong for this row: T is the Neanderthal allele (Vindija T/T, Altai T/T, Denisova C/C; T frequencies .011 / .228 / .252 / .367 / .284) and T is the reference. The GRCh37 reference sequence carries the Neanderthal haplotype across this region (also at rs10735079 and rs10774671).
- **Consequence.** `reference_is_archaic: true`. None = alt/alt (C/C); one copy = ref/alt; two copies = no row. With the table as written, a person with two Neanderthal copies would have been told "none", and a C/C person "two copies".
- **Origin.** Zeberg & Pääbo 2021 (full text): haplotype chr12:113,350,796–113,425,679 (about 75 kb); "To tag the Neandertal OAS haplotype on chromosome 12, we use an SNP (rs1156361) that carries a derived Neandertal-like allele, is associated with the index variant of the GenOMICC study (r2 = 0.99 in Eurasia)"; 34 of 35 called alleles on the protective haplotype are found in the Neanderthal genomes. Mendez 2013 (PMID 23315957, abstract) had described the introgressed OAS haplotype earlier.
- **Tag.** r2 with rs10735079: 0.96 (CEU), 1.00 (CHB). Phase in 1000 Genomes: 1,034 of 1,074 chromosomes with rs1156361-T carry the OAS1 splice allele rs10774671-G (96%); 40 recombinants. Zeberg & Pääbo note haplotypes "partially made up of Neandertal-like DNA sequences due to recombination".
- **Row 4.** rs10774671-G is ancestral, the reference allele, and at 0.64 in Africa "independently of gene flow from Neanderthals" (Huffman 2022). It is the probable functional variant, not evidence of Neanderthal ancestry. Kept inside the item as a non-tag.
- **Effect.** Zeberg 2021: OR 0.78 (0.71–0.85) per copy for needing intensive care (GenOMICC). Huffman 2022 (PMID 35027740, full text): rs10774671-G, hospitalisation OR 0.92 (0.90–0.95) in Europeans, 0.94 in African-ancestry cohorts. HGI 2021 via GWAS Catalog: rs10774671-A, critical illness OR 1.20, that is about 0.83 for G. Zhou 2021 (PMID 33633408; title only). The first estimate is the most favourable, so the item quotes the range.

### 5. PGR V660L — keep_corrected (`pgr_v660l`)

- **Site.** rs1042838 11:100933412 C>A (gene on the minus strand; Val660Leu). A: .006 / .137 / .010 / .179 / .066.
- **Origin.** Zeberg, Kelso & Pääbo 2020 (PMID 32437543, full text): 56.2 kb haplotype chr11:100,877,202–100,933,412 "defined by 28 private SNPs on the Neandertal lineage (i.e., the Neandertal allele is missing in 108 Yoruba individuals)"; probability under incomplete lineage sorting P = 0.02. Vindija and Altai both A/A, matching "appears fixed in Neandertals". rs1042839 (H770H): Altai heterozygous, Vindija without it, matching "polymorphic".
- **Effect.** Same paper, UK Biobank via Gene ATLAS: "hemorrhage in early pregnancy" OR 0.83, adjusted P = 0.044; miscarriages OR 0.85, "nominal significant at P = 0.009, although not when corrected for multiple testing"; more sisters, P = 0.0036; higher PGR expression in GTEx.
- **Changed.** Strength stated as single study. The miscarriage figure is kept out of the user-facing sentences. The abstract's own statement that these variants "have been associated with preterm birth" is the item's limit.

### 6, 7 and 8. SCN9A — keep_corrected (one item, `scn9a_nav17`)

- **Sites.** rs12478318 2:167133540 T>G (M932L) .003 / .128 / .061 / 0 / .013; rs4369876 2:167129256 C>A (V991L), same frequencies; rs3750904 2:167055393 T>C (D1908G) .003 / .262 / .136 / 0 / .005.
- **Origin.** Zeberg et al. 2020 (PMID 32707058, abstract); Faux et al. 2023 (PMID 37816865, full text): introgression tracts of about 123 kb on Native American chromosomes covering all three positions. Vindija and Altai homozygous at all three; the Denisovan carries D1908G only.
- **Tag versus haplotype.** M932L and V991L: r2 = 1.00 (MXL, CHB), 0.97 (PEL). With D1908G: r2 = 0.21–0.32. Faux 2023 haplotypes in Latin Americans: none 0.671, all three 0.114, D1908G alone 0.192, M932L+V991L without D1908G 0.021. In 1000 Genomes 125 of 167 chromosomes with M932L also carry D1908G (75%; phasing over 78 kb may understate it).
- **Effect.** Zeberg 2020 abstract: the full variant and V991L+D1908G show "reduced inactivation"; the three substitutions "are found in ∼0.4% of present-day Britons, where they are associated with heightened pain sensitivity". Faux 2023: in 1,623 Colombians both loci are associated with a lower mechanical pain threshold after sensitisation with mustard oil (one of six measures; D1908G P < 1.4e-3), effects additive.
- **Changed.** One item. Primary tag M932L; D1908G as a secondary tag with its partial linkage stated.

### 9. SLC16A11 — keep_corrected (`slc16a11_haplotype`)

- **Site.** rs117767867 17:6946330 C>T (V113I), .003 / .242 / .097 / .017 / .004, as in the table.
- **Origin.** SIGMA 2014 (PMID 24390345, full text): the Altai Neanderthal "is homozygous across 5 kb for the 5 SNP haplotype at SLC16A11, including all four missense SNPs"; 73 kb haplotype, longer than expected without recent admixture (P = 3.9e-5); rs117767867 is the paper's "tag for risk haplotype". Sankararaman 2014 Extended Data Table 2 lists rs75493593-T, rs75418188-T and rs117767867-T.
- **Problem.** rs117767867 (and rs75418188) have no row in any of the three archaic genotype files, so the archaic allele cannot be observed directly there. The site is uniquely mappable for present-day reads.
- **Change.** Primary tag is now rs75493593 17:6945087 G>T (P443T; .003 / .242 / .100 / .017 / .004): Altai T/T observed; r2 with rs117767867 = 0.96 (MXL), 1.00 (CHB); 290 of 294 chromosomes carry both; the SIGMA forest plot of odds ratios uses this SNP. rs117767867 stays as other tag.
- **Effect.** OR 1.29 (1.20–1.38) discovery, 1.20 replication; "Each haplotype copy is associated with a ~20% increased risk". Stronger in younger, leaner cases. Rusu 2017 (PMID 28666119) exists as functional follow-up; title only.
- **Note.** The Vindija Neanderthal does not carry rs75493593-T. rs13342232 and rs13342692 are at 0.38 in Africa on another haplotype and are unusable as tags, as the research file says.

### 10. TLR6-TLR1-TLR10 — keep_corrected (`tlr_cluster`)

- **Site.** rs4129009 4:38774889 T>C (TLR10 Ile775Val). C: .011 / .140 / .269 / .207 / .147.
- **Origin.** Dannemann, Andrés & Kelso 2016 (PMID 26748514, full text): core haplotypes III and IV Neanderthal-like, VII Denisovan-like; "the putatively selected allele (C) is predominantly found on Neandertal-like core haplotype III (707 out of 741 C carrier haplotypes belong to core haplotype III)". Deschamps 2016 (PMID 26748513, abstract) names the cluster among genes with the highest Neanderthal ancestry. Vindija is heterozygous C/T; Altai is T/T.
- **Tag.** One-directional. 95% of C chromosomes are on haplotype III, but haplotype III is at 11–51% in non-African populations while C is at 14–27%, so many archaic copies lack C.
- **Effect.** Same paper: archaic-like alleles "are consistently associated with reduced Helicobacter pylori seroprevalence and with increased susceptibility to allergic disease", and carriers of haplotype III show higher expression of all three genes. Sources: Mayerle 2013 (PMID 23652523, abstract; lead rs10004195, OR 0.70) and Hinds 2013 (PMID 23817569, abstract). Phase check: 715 of 734 chromosomes with rs4129009-C carry rs10004195-A, the minor allele of the H. pylori lead SNP (r2 = 0.74 in CEU).
- **Note.** The abstract was corrected by erratum to "increased microbial resistance".

### 11 and 12. TBX15/WARS2 — keep_corrected (one item, `tbx15_wars2`); row 12 dropped

- **Row 12 is wrong.** Racimo 2017 Table 1 columns are `… CEU FREQ, ALTAI, VIN, DEN, HG00436, HG00407, UST'-ISHIM, STUTTGART, LOSCHBOUR`. The row for rs12030972 reads `0 0 0 2 0 0 0 0`: Altai 0, Vindija 0, **Denisova 0**, HG00436 2. HG00436 is "a present-day human genome that is homozygous for the introgressed tract". The research file read that 2 as the Denisovan. The Denisovan, Altai and Vindija files all show G/G. The paper says of such sites: "In the six SNPs where the introgressed tract carries a different allele than Denisova, the allele in the introgressed tract is derived".
- **Row 11.** rs2298080 1:119570095 G>A: A/A in all three archaic genomes, ancestral, .011 / .454 / .464 / .193 / .117. It is the paper's "marker for the introgressed haplotype", but as evidence of Denisovan origin it is weak for the reason the research file gives.
- **Change.** Primary tag rs10923726 1:119557151 A>G from the same table (selected allele G; ALTAI 0, VIN 0, DEN 2; ancestral A). Observed: Denisova G/G, both Neanderthals A/A. G: .011 / .451 / .473 / .193 / .118. r2 with rs2298080 = 1.00 (CEU, PEL, GIH), 0.96 (CHB); 1,103 of 1,113 chromosomes carry both.
- **Origin.** Racimo 2017 (PMID 28007980, full text): selected haplotype "closely related to the sequence in the Denisovan genome, and was likely introgressed from an archaic population".
- **Effect.** Selection: Fumagalli 2015 (PMID 26383953) scan in Greenlandic Inuit, as described in Racimo 2017, plus Racimo's own FST results for Native Americans. Expression: introgressed SNPs are eQTLs for TBX15 and WARS2 in several tissues. Body shape: positive effect on waist measures at P < 1e-5, but "when we conditioned on the SNP with the lowest P-value in the region (rs984222) we found no genome-wide significant association". The item therefore claims selection and gene activity only, and its sentences say that no personal effect is known.
- **Judgement.** Kept as a heritage item (the only Denisovan-like one) because both what it claims and where it comes from are published. If the panel is meant to hold only variants with a personal trait, hold it.

### 13. BNC2, first haplotype — keep_corrected (`bnc2_tanning`)

- **Site.** rs10962612 9:16804167 T>G. G: .023 / .353 / 0 / .727 / .176.
- **Archaic allele.** Altai G/G, Vindija T/T. Dannemann & Kelso 2017 define archaic alleles against the Altai genome, and give frequency 0.77 in UK Biobank, which only G can have.
- **Direction.** Paper (PMID 28985494, full text): the archaic allele "is associated with increased incidence of childhood sunburn (p = 1.5 × 10−9) and poor tanning (p = 1.6 × 10−22)". GWAS Catalog, Visconti 2018 (PMID 29739929): trait "Low tan response", effect allele rs10962612-T, "0.104 unit decrease", p = 4e-25. T lowers low-tan-response, so G raises it. The two agree. The research file read "risk T = low tan response" without the word "decrease".
- **Origin.** Sankararaman 2014 uses the BNC2 Neanderthal haplotype as its worked example; Vernot & Akey 2014 (PMID 24476670; cited by Dannemann & Kelso, not read).

### 14. BNC2, second haplotype — keep_corrected (`bnc2_second_haplotype`)

- **Site.** rs62543578 9:16904635 C>G. G: .008 / .089 / 0 / .188 / .046. Vindija and Altai G/G.
- **Effect.** Paper: a "second, less-frequent (19%) archaic haplotype near BNC2 … shows strong associations with darker skin pigmentation in individuals with British ancestry" (p = 1.6e-14). Single study.
- **Check.** In 1000 Genomes, 0 of 307 chromosomes with the tag allele carry rs12350739-A, and 306 of 307 carry rs10810650-C. The GWAS Catalog lists rs12350739-A with higher skin reflectance and more skin cancer, and rs10810650-C with a decrease in "low tan response" (Visconti 2018, p = 2e-59). The direction is therefore consistent with replicated signals, and may be nothing more than their absence. No linkage with the first BNC2 tag in CEU.

### 15. RUNX2 — hold

Site and allele confirmed (rs115127056 6:45553288 C>T; Vindija and Altai T/T; .002 / .030 / .003 / .065 / .017). Paper: "significantly associated with lighter skin color" (p = 4.2e-30). No skin-colour association is catalogued within 100 kb of the haplotype (one hair-colour signal, rs1928529). A categorical skin-colour question is exposed to residual ancestry differences, and a Neanderthal allele is by construction rarer in people with some African ancestry. Hold until a second study shows it.

### 16 and 26. MC1R region — keep_corrected (one item, `mc1r_region_haplotype`); row 26 dropped

- **Sites.** rs62052168 16:89947203 G>A, .005 / .024 / .286 / .069 / .018; rs2228479 16:89985940 G>A (MC1R Val92Met), .004 / .023 / .289 / .069 / .018.
- **Same haplotype.** r2 = 1.00 (CEU), 0.94 (CHB), 0.86 (JPT); 388 of 398 chromosomes with the tag carry Val92Met.
- **Archaic genotypes.** rs62052168: Vindija and Altai A/A. Val92Met: G/G in Vindija, Altai and Denisova.
- **What this means.** The haplotype is supported as introgressed (Dannemann & Kelso 2017: 71 archaic SNPs, FDR 1.8e-9; Ding 2014, PMID 24916031, abstract). The claim that Val92Met itself is a Neanderthal variant is not supported by the genomes available: it may have arisen on the haplotype later, or been rare in Neanderthals. I found no published rebuttal of Ding 2014 either (Europe PMC search); the correction rests on the genotype files alone.
- **Effect.** Paper: "The strongest association we found in this study was an archaic allele under-represented among red-haired individuals" (p = 3.7e-202), and "None of the variants resulting in red hair in modern humans are present in either of the two high-coverage Neanderthal genomes". In 1000 Genomes 0 of 398 tagged chromosomes carry R151C or R160W. The association is real and has a simple explanation, which the item states.

### 17. SLC24A4 — keep_corrected (`slc24a4_hair`)

Site and allele confirmed (rs77004437 14:92793206 C>T; Vindija and Altai T/T; .005 / .095 / .044 / .104 / .042). Paper: "individuals with darker hair color show higher Neanderthal ancestry at chr14: 92,767,097–92,801,297" (p = 4.6e-21); ILS FDR 0.008, the weakest of the kept items. Single study. Check: 0 of 262 tagged chromosomes carry rs12896399-T, the blond allele of Sulem 2007 (PMID 17952075; GWAS Catalog: blond versus brown OR 2.56). The direction is consistent, and may be explained by that absence alone. This is the most marginal keep; holding it would be defensible.

### 18. ASB1 — keep (`asb1_chronotype`)

Site and allele confirmed (rs75804782 2:239316043 T>C; Vindija and Altai C/C; .003 / .046 / .050 / .127 / .046). Paper names the alleles ("the archaic allele (C, blue) and the modern human allele (T, orange)") and reports evening preference, p = 3.6e-10, and p = 4.4e-9 in Hu 2016 (PMID 26835600). GWAS Catalog, Jones 2016 (PMID 27494321): rs75804782-T, "Morning vs. evening chronotype", OR 1.09, risk-allele frequency 0.88, so the archaic allele goes with eveningness. Caveat added from Velazquez-Arcelay 2023 (PMID 38095367, abstract): "the strongest introgressed effects on chronotype increase morningness".

### 19. EXOC6 — drop

Site and allele confirmed (rs112294410 10:94711457 T>C; Altai C/C, Vindija C/T; EUR .020). The paper's Table 1 gives this SNP for "Daytime dozing or sleeping (narcolepsy)" (p = 4.1e-9, allele frequency 0.017), while its text names rs71550011 as the EXOC6 tag and its table puts rs71550011 at EXOC2. A rare allele, one association, a clinical-sounding label, and an inconsistency in the source.

### 20 to 23. Simonti 2016 rows — drop

All four SNPs are in the paper (PMID 26912863, full text) with the stated European frequencies, and all four alternate alleles are carried by both Neanderthals (rs12049593-T also by the Denisovan). The associations passed the discovery threshold and replicated at P < 0.05 within the same network. They are diagnoses from billing codes: "hypercoagulable state", "protein-calorie malnutrition", "incontinence, bladder pain, and urinary tract disorders", "tobacco use disorder". rs3917862 has the best support (the paper cites added risk of venous thromboembolism), but that is medical risk information. Dannemann & Kelso 2017 note that some findings of this study "were not replicated in our study". rs901033 is at 0.6% in Europeans, the population studied.

### 24. DBH — keep_corrected (`dbh_smoking`)

- **Site.** rs3025343 9:136478355 G>A. A: .008 / .079 / .002 / .091 / .016. Vindija and Altai A/A.
- **Origin.** Sankararaman 2014 (PMID 24476815, full text) Extended Data Table 2: `rs3025343, 9:136,478,355, derived allele A, 8.44% Europeans, 0.00% East Asians, Smoking behavior`. Map-based; no dedicated haplotype study.
- **Effect (GWAS Catalog; PubMed records checked, full texts not read).** Tobacco and Genetics Consortium 2010 (PMID 20418890): rs3025343-G, OR 1.12, smoking cessation. Brazel 2019 (PMID 30679032): A, more pack-years and more cigarettes per day. Erzurumluoglu 2020 (PMID 30617275): A, smoking cessation phenotype. Saunders 2022 (PMID 36477530): A, smoking initiation, p = 3e-18. The research file's PMID supports the origin only.

### 25. HYAL2 — hold

Site and allele confirmed (rs12488302 3:50341326 C>T; Vindija and Altai T/T). The GRCh37 Ensembl record has no population data; the GRCh38 record gives T .002 / .267 / .619 / .012 / .011, as in the table. Ding 2014 (PMID 24336922, abstract) reports introgression and selection in East Asians and calls the ultraviolet-B link "suggestive". No effect in people. Later literature that discusses this region (a Europe PMC search returned 12 papers, among them one on how recessive deleterious variants can mimic adaptive introgression) was not read. Hold.

## Not tabled in the research file

- **EPAS1.** The five positions of the Denisovan motif in Huerta-Sánchez 2014 (hg18 46421420, 46422184, 46422521, 46423274, 46423846) map to GRCh37 2:46567916, 46568680, 46569017, 46569770, 46570342: rs115321619 G>A, rs73926263 A>G, rs73926264 A>G, rs73926265 G>A, rs55981512 G>A; the motif AGGAA is the alternate allele at all five. The Denisovan is homozygous alternate at the four callable sites; the Neanderthals share three of them, and rs55981512-A is Denisovan-only. But each allele also occurs in Africa: rs115321619-A .142, rs73926263-G .059, rs73926264-G .059, rs73926265-A .070, rs55981512-A .036 (10% in MSL), against .008–.009 in East Asia. No single SNP is an honest tag. The item needs all five and a haplotype rule, and a check against Zhang 2021. Hold.
- **STAT2, POU2F3.** No tag was proposed and I did not search for one.

## What could not be verified

- **Chagyrskaya Neanderthal.** The public genotype files could not be queried (the remote index does not match the files). Zeberg's papers used that genome; my checks rest on Vindija, Altai and the Denisovan.
- **rs117767867 and rs75418188 in archaic genomes.** No row in any of the three files. The SLC16A11 origin at these two sites rests on the SIGMA paper's statement about the Altai genome.
- **Full text not retrieved:** Zeberg et al. 2020 (SCN9A, PMID 32707058), Ding 2014 (both papers), Mendez 2013, Deschamps 2016, Mayerle 2013, Hinds 2013, Hu 2016, Jones 2016, Visconti 2018, Nakanishi 2021, Zeberg 2022, Fumagalli 2015, Vernot & Akey 2014, Rusu 2017, Zhou 2021, Velazquez-Arcelay 2023 and the four smoking studies. For these the check rests on the abstract, the GWAS Catalog record, or the description in a paper that was read. Supplementary tables were not read for any paper.
- **Effect sizes** for the four UK Biobank pigmentation and hair items: the paper publishes p-values, not per-copy effects.
- **Direction of the chronotype effect in the 23andMe study** (Hu 2016): reported only through Dannemann & Kelso.
- **Independent replication** of the second BNC2, SLC24A4 and MC1R-region associations in a cohort other than UK Biobank. The phase checks show the directions are consistent with replicated neighbouring variants; they do not show an effect of the Neanderthal DNA itself.
- **Later literature on HYAL2** and whether its selection signal holds.
- **dbSNP as a separate coordinate source** was not queried; coordinates rest on Ensembl GRCh37, UCSC hg19 and the archaic-file REF column.

## Points for the orchestrator

1. **Reference-is-archaic.** `oas_haplotype` is the only item where a missing row means two copies. On a genome where that site was not callable the tool would announce two Neanderthal copies; the assumption label matters most here.
2. **Multi-allelic sites.** rs1042838, rs10962612, rs4129009, rs75493593, rs10923726 have further rare alternate alleles (listed per tag in `other_alt_alleles_at_site`). An unmatched alternate allele is undetermined.
3. **Sensitive items.** `chr3_covid_haplotype`, `oas_haplotype`, `slc16a11_haplotype`, `pgr_v660l` have calm sentences that state a tendency and no advice. If the product cannot show them without added emphasis, hold them; the other nine items stand without them.
4. **Marginal keeps.** `slc24a4_hair` and `bnc2_second_haplotype` (single study, association possibly explained by a neighbouring variant) and `tbx15_wars2` (no personal trait). Each says so in its `limit`.
5. **`research.md` section 4.2** still says the archaic allele is the ALT everywhere except row 4; that sentence is wrong for row 3 as well.
