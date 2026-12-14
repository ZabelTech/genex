# Fun-traits panel: research notes (candidate, for independent verification)

Generated 2026-12-10. Companion data file: `panel.candidate.json` (21 entries, GRCh37, plus strand).

## 1. Method

**Coordinates and alleles.** For every rsID (included and most excluded candidates) I retrieved:

1. Ensembl GRCh37 REST `https://grch37.rest.ensembl.org/variation/human/<rsid>?content-type=application/json;pops=1`: chromosome, position, forward-strand `allele_string`, ancestral allele, 1000 Genomes phase 3 continental frequencies.
2. dbSNP build 157 GRCh37.p13 VCF by remote region query (`bcftools view -H -r <NC_accession>:<pos-1>-<pos+1> https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz`, keeping the row whose ID equals the rsID): POS, REF, ALT. RefSeq contig names were read from the VCF header (`##contig` lines, chr1..22, X, Y, MT in order: NC_000001.10 ... NC_000023.10).
3. Ensembl VEP GRCh37 REST (`/vep/human/id/<rsid>`) for every coding variant, to map each plus-strand allele to its amino acid. This is how strand was resolved for palindromic SNPs (C/G, A/T), never from the allele letters.
4. Where the Ensembl GRCh37 record had no population data (rs713598, rs8176746, rs8176747, rs41302905), the same 1000 Genomes phase 3 frequencies were taken from Ensembl GRCh38 REST. Where neither had them (rs10772420, rs41525747), frequencies come from NCBI ALFA via `https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/<id>/frequency`, with sample IDs mapped through the ALFA metadata endpoint (SAMN10492695 European, ...703 African, ...697 East Asian, ...702 South Asian, ...699 + ...700 Latin American 1+2 used as AMR).
5. Linkage checks used Ensembl GRCh37 `/ld/human/pairwise/<a>/<b>?population_name=1000GENOMES:phase_3:CEU`.

All coordinates, REF and ALT in the JSON were then re-checked by script against the dbSNP rows (all 30 variant records matched). **No coordinate or REF disagreement was found between Ensembl and dbSNP.** The only representational difference is the ABO indel rs8176719 (see that entry).

**Literature.** PubMed E-utilities (`esearch`, `esummary`, `efetch rettype=abstract`, tool name `trait_research`, no email) for abstracts; PMC E-utilities (`efetch db=pmc`) and Europe PMC search for open-access full text when the abstract did not state the allele direction. Every PMID in the JSON was retrieved in this session and the supporting sentence is quoted below. Quotes marked *(full text)* are from the PMC article body, not the abstract; the verifier should note that the abstract alone does not carry that specific claim.

**Frequencies** in the JSON are of the effect allele on the plus strand. For rule entries the top-level `allele_freq` is for the main variant and `allele_freq.per_variant` holds the rest.

**Important pattern found:** at several sites the GRCh37 reference carries the trait (effect) allele or the rarer phenotype: ADH1B rs1229984 (ref T = His48, fast), ACTN3 rs1815739 (ref T = 577X), SLC24A5 rs1426654 (ref A = light-skin Thr111), asparagus rs4481887 (ref A = minor "can smell" allele), OR5A1 rs6591536 (ref G = minor sensitive allele), and ABO rs8176719 (reference = O allele). In a variants-only VCF the "interesting" answer is often the absence of a row, or a homozygous-ALT row that means "typical".

## 2. Included traits (21)

Notation: plus-strand REF>ALT, effect allele in bold.

### 2.1 lactase_persistence (A; rule over 4 SNPs)
- rs4988235 chr2:136608646 G>**A**; rs41380347 chr2:136608651 A>**C**; rs145946881 chr2:136608746 C>**G**; rs41525747 chr2:136608643 G>**C**. Ensembl and dbSNP agree on all four.
- Literature writes these on the LCT (minus) strand: C/T-13910 (T persistent), T/G-13915, G/C-14010, C/G-13907. rs145946881 and rs41525747 are palindromic C/G.
- Rule: persistent if at least one effect allele at any of the four sites (dominant; no phasing needed).
- 11788828 (Enattah 2002): "a DNA variant, C/T-13910, roughly 14 kb upstream from the LCT locus, completely associates with biochemically verified lactase non-persistence in Finnish families and a sample set of 236 individuals from four different populations." Also: "Adult-type hypolactasia ... is a common autosomal recessive condition" (so persistence is dominant).
- 17159977 (Tishkoff 2007): "We conducted a genotype-phenotype association study in 470 Tanzanians, Kenyans and Sudanese and identified three SNPs (G/C-14010, T/G-13915 and C/G-13907) that are associated with lactase persistence and that have derived alleles that significantly enhance transcription from the LCT promoter in vitro."
- 17911653 (Imtiaz 2007): "Determination of disaccharidase activities in 25 intestinal biopsy samples showed a highly significant correlation between lactase activity and the T/G-13915 genotypes" and "The T/G-13915 variant is the founder mutation of lactase persistence in an urban Saudi population."
- Also read: 18179885 (Enattah 2008) on the Arabian compound allele (-13915G with -3712C).
- Freq (rs4988235-A, 1000G): EUR 0.51, AFR 0.03, EAS 0, SAS 0.11, AMR 0.22. The other three are rare in 1000G (no Middle Eastern or East African pastoralist samples); rs41525747 from ALFA.
- Uncertain: -13907G and -14010C are rare in available reference data, so they rarely fire; the rule's benefit is for users of East African/Arabian ancestry.

### 2.2 coffee_intake_cyp1a2 (B)
- rs2472297 chr15:75027880 C>**T**. Agree.
- 21357676 (Sulem 2011): "two sequence variants significantly associated with increased coffee consumption: rs2472297-T located between CYP1A1 and CYP1A2 at 15q24 (P = 5.4 · 10(-14)) and rs6968865-T near aryl hydrocarbon receptor (AHR) at 7p21 ... An effect of ∼0.2 cups a day per allele was observed for both SNPs." and "The association of these SNPs with coffee consumption was present in both smokers and non-smokers."
- 21490707 (Cornelis 2011, 47,341 Europeans): "two loci achieved genome-wide significance: 7p21 (P = 2.4 × 10(-19)), near AHR, and 15q24 (P = 5.2 × 10(-14)), between CYP1A1 and CYP1A2." Lead CYP1A2-region SNP there is rs2470893 (r2 0.66 with rs2472297, CEU).
- 25288136 (Cornelis 2015): "Eight loci ... met GW significance ... with per-allele effect sizes of 0.03-0.14 cups per day. Six are located in or near genes potentially involved in pharmacokinetics (ABCG2, AHR, POR and CYP1A2)".
- Freq T: EUR 0.21, AFR 0.01, EAS 0, SAS 0.03, AMR 0.09.

### 2.3 caffeine_intake_ahr (B)
- rs4410790 chr7:17284577 T>**C**. Agree.
- 21490707 *(full text, Table 2)*: "rs4410790 7 17251102 AHR 1 T 0.38 36013 −0.15 (0.02) 2.4×10 −19" (effect allele T, EAF 0.38, negative beta, so C raises intake). And: "The crude weighted mean difference in caffeine intake between homozygote genotypes was 44 mg/d for rs4410790 ... The two SNPs together, however, explained between 0.06 and 0.72% of the total variation in caffeine intake".
- 21357676: proxy rs6968865-T increases coffee (quote above). Ensembl LD rs4410790/rs6968865 r2 = 0.98, D' = 1.0 (CEU). Allele pairing (rs4410790-C with rs6968865-T) is inferred from the two studies' directions, not from a haplotype lookup.
- 25288136: AHR among confirmed loci (quote above).
- Freq C: EUR 0.62, AFR 0.44, EAS 0.41, SAS 0.47, AMR 0.37. Note T (reference) is the lower-intake allele.

### 2.4 bitter_taste_ptc (A)
- rs713598 chr7:141673345 C>**G**. Agree. VEP: gene-strand codon Gca (Ala49) -> Cca (Pro49), so plus C = Ala (non-taster AVI), plus G = Pro (taster PAV). Palindromic C/G. Ensembl also lists a patch mapping (HG7_PATCH); primary assembly used.
- 12595690 (Kim 2003): "We identified three coding SNPs giving rise to five haplotypes in this gene worldwide. These haplotypes completely explain the bimodal distribution of PTC taste sensitivity, thus accounting for the inheritance of the classically defined taste insensitivity and for 55 to 85% of the variance in PTC sensitivity."
- 20675712 (Reed 2010): "For PROP, the peak association was within TAS2R38 (rs713598, A49P, P = 1.6 × 10(-104)), which accounted for 45.9% of the trait variance."
- 26405625 (Boxer 2015): "There are two common haplotypes of this gene, the recessive AVI and the dominant PAV" and "the AAI, AAV, and PAI haplotypes present intermediate taste sensitivity."
- Also read: 15723792 (Bufe 2005) functional receptor assays.
- Freq G (Pro): EUR 0.42, AFR 0.48, EAS 0.68, SAS 0.34, AMR 0.66 (1000G via GRCh38 endpoint).

### 2.5 bitter_taste_quinine (B)
- rs10772420 chr12:11174276 G>**A**. Agree. VEP: plus A = Cys299.
- 20675712 (Reed 2010): "For quinine, the peak association ... explained 5.8% of the trait variance (TAS2R19, rs10772420, R299C, P = 1.8 × 10(-15)). We confirmed this association in a replication sample of twins of similar ancestry (P = 0.00001)." *(full text)*: "The TAS2R19 A allele corresponds to the cysteine amino acid at position 299 and is associated" [with more intense quinine perception], and "the A allele ... was associated with more intense quinine perception [F (2,66) = 13.8, P = 0.00001] with the same direction of effect ... in both the discovery and replication samples".
- 22977065 (Knaapila 2012): "The results of these association analyses confirmed previous genotype-phenotype results for PTC, quinine, and androstenone."
- Freq A (ALFA): EUR 0.51, AFR 0.37, EAS 0.22, SAS 0.27, AMR 0.44.
- Uncertain: replication sample small (F(2,66)); Knaapila's twins may overlap the same research programme. Reed notes the causal gene cannot be resolved.

### 2.6 asparagus_odour (B)
- rs4481887 chr1:248496863 A>**G** (G = higher anosmia). Agree. Reference A is the minor allele.
- 20585627 (Eriksson 2010, 23andMe): abstract: "the ability to smell the methanethiol produced after eating asparagus (rs4481887, near OR2M7)". *(full text)*: Table 2 "Asparagus rs4481887 ... G/A 0.26 ... OR 0.598"; "appears to be acting in a dominant fashion decreasing the odds of anosmia, with an odds ratio under a dominant model of 0.48"; Table 9 "GG ... Anosmic 1114 (43.3) GA 540 (29.1) AA 81 (26.0)". Minor allele A (MAF 0.26) = protective, consistent with 1000G plus-strand A frequency 0.28 (EUR).
- 27965198 (Markt 2016, NHS/HPFS, n = 6,909): abstract: "871 single nucleotide polymorphisms reached genome wide significance for asparagus anosmia, all in a region on chromosome 1 (1q44 ...)". *(full text)*: "The single nucleotide polymorphism identified previously in one study and validated in another study (rs4481887) was also significantly associated with asparagus anosmia in this population (P=1.41×10 -43 )".
- 20876394 (Pelchat 2011): "the inability to smell the odor is associated with a single nucleotide polymorphism (rs4481887) within a 50-gene cluster of olfactory receptors."
- Freq G: EUR 0.72, AFR 0.90, EAS 0.86, SAS 0.90, AMR 0.78.

### 2.7 earwax_type (A)
- rs17822931 chr16:48258198 C>**T**. Agree. Literature 538G>A on the ABCC11 (minus) strand; VEP plus T = Arg180.
- 16444273 (Yoshiura 2006): "a SNP, 538G --> A (rs17822931), in the ABCC11 gene is responsible for determination of earwax type. The AA genotype corresponds to dry earwax, and GA and GG to wet type. A 27-bp deletion in ABCC11 exon 29 was also found in a few individuals of Asian ancestry."
- 23325016 (Rodriguez 2013): "We found strong evidence (P=3.7 × 10(-20)) indicating differential deodorant usage according to the rs17822931 genotype. AA homozygotes were almost 5-fold overrepresented in categories of never using deodorant or using it infrequently."
- 24076068 (Harker 2014): "The SNP in the ABCC11 gene results in lower levels of axillary odour in the A/A homozygotes compared to those carrying the G allele, but A/A subjects still produce noticeable amounts of axillary odour."
- Freq T: EUR 0.14, AFR 0.01, EAS 0.78, SAS 0.48, AMR 0.14.

### 2.8 alcohol_flush_aldh2 (A)
- rs671 chr12:112241766 G>**A**. Agree. VEP: A = Lys504 (Lys487 in mature numbering).
- 2562960 (Crabb 1989): "These individuals suffer the alcohol-flush reaction ... the abnormality in the inactive enzyme shown to be a substitution of lysine for glutamate at position 487 ... the allele (ALDH2(2)) encoding the abnormal subunit is dominant."
- 37875790 (Cho 2023, 15,105 East Asian men): "This study confirms that ALDH2-rs671 and ADH1B-rs1229984 are associated with alcohol flushing in East Asian populations."
- Supporting numbers (not in pmids list): 32084087 (Yokoyama 2020): ALDH2*2(+) OR 23.0 for current or former flushing. Caveat source 25848305 (oesophageal cancer meta-analysis): "the heterozygote comparison was apparently associated with the risk of EC ... (AG/GG: OR=1.39...) ... Drinking men with the AG genotype appeared to show a higher risk".
- Freq A: EUR 0, AFR 0.0015, EAS 0.17, SAS 0, AMR 0.003.

### 2.9 alcohol_flush_adh1b (B)
- rs1229984 chr4:100239319 REF **T** > ALT C. Agree. VEP: T = His48, C = Arg48. **Effect allele is the reference.** Literature writes G (Arg) / A (His) on the gene (minus) strand.
- 18996923 (Macgregor 2009, 4,597 Australian twins): "Individuals carrying the rs1229984 G-allele (48Arg) reported a lower prevalence of flushing after alcohol (P=8.2 x 10(-7)), consumed alcohol on more occasions ... than those with the less common A-allele (48His)" and "confirming that the ADH1B-Arg48His polymorphism affects both alcohol-related flushing in Europeans and alcohol intake."
- 20205700 (Linneberg 2010, two Copenhagen cohorts 1,216 + 6,784): "alcohol drinkers with a genetically determined fast metabolism of ethanol (the A allele of the ADH1b rs1229984) had an increased risk of alcohol-induced hypersensitivity reactions (odds ratio AA/AG vs. GG in combined populations: 1.82, 95% CI 1.04-3.17)."
- 37875790 (Cho 2023): quote in 2.8.
- Also read: 32084087 (ADH1B*2 OR 2.27 for flushing in Japanese alcohol-dependent men; also "support the protective roles of the ADH1B*2(+) and ALDH2*2(+) genotypes against the development of alcohol dependence"), 26825972.
- Freq T: EUR 0.03, AFR 0.002, EAS 0.70, SAS 0.02, AMR 0.06.
- Borderline on the "non-medical" rule (alcohol-dependence association); included only for the flush/intake framing.

### 2.10 muscle_actn3 (B)
- rs1815739 chr11:66328095 REF **T** > ALT C. Agree. VEP (codon 620 on the transcript used): alt C "stop_lost" Tga->Cga, so T = stop (577X), C = Arg. **Effect allele (X) is the reference.**
- 12879365 (Yang 2003): "alpha-actinin-3 is absent in 18% of healthy white individuals because of homozygosity for a common stop-codon polymorphism in the ACTN3 gene, R577X" and "Both male and female elite sprint athletes have significantly higher frequencies of the 577R allele than do controls."
- 21542061 (Alfred 2011): "in Europeans the RR genotype is more common among sprint/power athletes compared with their controls" but "We found no association between R577X and grip strength (P = 0.09, n = 7,672 in males; P = 0.90, n = 7,839 in females) ... does not appear to be associated with objective measures of physical capability in the general population."
- 38609671 (El Ouali 2024, 25 studies, 14,541 participants): "the R allele frequency was higher in power athletes than in controls (OR 1.28; 95% CI 1.19-1.38...)".
- 10192379 (North 1999) retrieved but has no abstract (letter); not cited.
- Freq T (X): EUR 0.43, AFR 0.12, EAS 0.44, SAS 0.59, AMR 0.57.

### 2.11 eye_colour_herc2 (A)
- rs12913832 chr15:28365618 A>**G**. Agree. Literature (Sturm 2008, Cook 2009) uses the HERC2 minus strand T/C with C = blue; Eriksson 2010 uses plus G/A.
- 18252222 (Sturm 2008): "a single SNP in intron 86 of HERC2, rs12913832, predicted eye color significantly better (ordinal logistic regression R(2) = 0.68, association LOD = 444)" ... "the blue-eye-associated allele (frequency 78%)" ... "the C allele at rs12913832 leads to decreased expression of OCA2, particularly within iris melanocytes, which we postulate to be the ultimate cause of blue eye color."
- 18252221 (Kayser 2008): "In three independent genome-wide association (GWA) studies of a total of 1406 persons and a genome-wide linkage study of 1292 relatives, all from the Netherlands, we found that the 15q13.1 region is the predominant region involved in human iris color."
- 20585627 *(full text)*: "In HERC2, the well-known SNP rs12913832 has a score over 300 ... (thus the A allele is associated with darker eyes)."
- Also read: 18650849 (Cook 2009): "increased levels of OCA2 mRNA in rs12913832-T (brown eye) homozygotes compared to rs12913832-C (blue eye)".
- Freq G: EUR 0.64, AFR 0.03, EAS 0.002, SAS 0.07, AMR 0.20.

### 2.12 red_hair_mc1r (A; count rule over 4 SNPs)
- rs1805006 chr16:89985918 C>**A** (D84E); rs1805007 chr16:89986117 C>**T** (R151C); rs1805008 chr16:89986144 C>**T** (R160W); rs1805009 chr16:89986546 G>**C** (D294H, palindromic). All agree; VEP confirms each amino acid. MC1R is on the plus strand, so literature c. notation matches plus strand.
- Rule: R = number of effect alleles across the four; 0 / 1 / >=2.
- 14709592 (Duffy 2004, 2,331 adolescent twins and family): "four common alleles were strongly associated with red hair and fair skin (Asp84Glu, Arg151Cys, Arg160Trp and Asp294His), with a further three alleles having low penetrance (Val60Leu, Val92Met and Arg163Gln). These variants were ... designated as strong 'R' (OR=63.3; 95% CI 31.9-139.6) and weak 'r ' (OR=5.1 ...) red hair alleles. Red-haired individuals are predominantly seen in the R/R and R/r groups with 67.1 and 10.8%, respectively."
- 9302268 (Box 1997): "the three alleles Arg151Cys, Arg160Trp and Asp294His were associated with red hair" and "variance in the MSHR gene necessary but not always sufficient, for red hair production."
- 17616515 (Beaumont 2007): "the D84E, R151C, I155T and R160W variants showed a dominant negative effect ... The D294H variant also demonstrated a dominant negative effect on wild-type MC1R cAMP signalling".
- Also read: 7581459 (Valverde 1995) original discovery.
- Freq (rs1805007-T) EUR 0.07; rs1805008-T EUR 0.06; rs1805006-A EUR 0.01; rs1805009-C EUR 0.008; all near 0 elsewhere.
- Uncertain: the "67.1 and 10.8%" sentence is ambiguous (fraction of R/R people who are red-haired, or fraction of red-haired people who are R/R). The JSON reads it as the former and says so.

### 2.13 freckles_irf4 (A)
- rs12203592 chr6:396321 C>**T**. Agree. IRF4 on plus strand.
- 18483556 (Han 2008, >10,000 Europeans, four studies): "IRF4 rs12203592 showed strong associations with hair color, with ... p = 7.46x10(-127)... The IRF4 SNP was also associated with skin color (p = 6.2x10(-14)), eye color (p = 6.1x10(-13)), and skin tanning response to sunlight (p = 3.9x10(-89))." *(full text)*: "This variant allele was associated with lighter skin color, less tanning ability, and blue/light eye color".
- 24267888 (Praetorius 2013): "A SNP within an intron of the gene encoding Interferon Regulatory Factor 4 (IRF4) ... is strongly associated with sensitivity of skin to sun exposure, freckles, blue eyes, and brown hair color ... The allele associated with this pigmentation phenotype impairs binding of the TFAP2A transcription factor".
- 20585627 *(full text)*: freckling "rs12203592 6 341,321 IRF4 C/T 0.18 90.68" (strongest freckling hit; minor T).
- Freq T: EUR 0.12, AFR 0.008, EAS 0, SAS 0.006, AMR 0.07.

### 2.14 blond_hair_kitlg (B)
- rs12821256 chr12:89328335 T>**C**. Agree. Ensembl ancestral T.
- 24880339 (Guenther 2014): "This enhancer contains a common SNP (rs12821256) that alters a binding site for the lymphoid enhancer-binding factor 1 (LEF1) transcription factor ... Mice carrying ancestral or derived variants of the human KITLG enhancer exhibit significant differences in hair pigmentation". *(full text)*: "This SNP shows relatively large odds ratios of 1.9 – 2.4 per risk allele for blond vs. brown hair in northern Europeans" and "The blond-associated A to G substitution at this position is prevalent in northern European populations but virtually absent in Africa and Asia".
- 17952075 (Sulem 2007): "We then tested the most closely associated SNPs from six regions ... and replicated their association in a second sample of 2,718 Icelanders and a sample of 1,214 Dutch ... a variant near KITLG is associated with hair color". (Abstract does not name the SNP or allele.)
- Strand: Guenther's "A to G" cannot be the plus strand (plus alleles are T/C); it is the minus strand, so blond G (minus) = C (plus). Consistent with C being derived and 0.12 in EUR, absent in EAS.
- 20585627 *(full text)* tempers the effect: "rs12821256 in KITLG ... does not have a large effect size either here or in [5]".

### 2.15 hair_thickness_edar (A)
- rs3827760 chr2:109513601 A>**G**. Agree. Literature 1540T/C (370Val/Ala) on gene (minus) strand; VEP plus G = Ala370.
- 18065779 (Fujimoto 2008a): "the Asian-specific 1540C allele is associated with increase in hair thickness."
- 18704500 (Fujimoto 2008b): "1540T/C showed a significant association with hair cross-sectional area (P = 2.7 x 10(-6)) in Japanese. When all populations (Thai-Mai, Indonesian, and Japanese) were combined, the association of 1540T/C was stronger (P = 3.8 x 10(-10))".
- 19804850 (Kimura 2009): "The number of EDAR 1540C alleles in an individual was strongly correlated with the tooth-shoveling grade (p = 7.7 x 10(-10)). The effect of the allele was additive and explained 18.9% of the total variance in the shoveling grade".
- Also read: 23415220 (Kamberov 2013): "as in humans, hair thickness is increased in EDAR370A mice".
- Freq G: EUR 0.01, AFR 0.003, EAS 0.87, SAS 0.01, AMR 0.39.

### 2.16 skin_pigmentation_slc24a5 (A)
- rs1426654 chr15:48426484 REF **A** > ALT G. Agree. VEP: A = Thr111, G = Ala111. **Effect (light) allele is the reference.**
- 16357253 (Lamason 2005): "The evolutionarily conserved ancestral allele of a human coding polymorphism predominates in African and East Asian populations. In contrast, the variant allele is nearly fixed in European populations ... and correlates with lighter skin pigmentation in admixed populations".
- 24244186 (Basu Mallick 2013, 1,228 South Indians): "A non-synonymous substitution (rs1426654) in the third exon of SLC24A5 accounts for lighter skin in Europeans but not in East Asians ... explaining about 27% of total phenotypic variation" and "the rs1426654-A alleles in South Asian and West Eurasian populations are monophyletic".
- Freq A: EUR 0.997, AFR 0.07, EAS 0.01, SAS 0.69, AMR 0.59.

### 2.17 pigmentation_slc45a2 (B)
- rs16891982 chr5:33951693 C>**G**. Agree. VEP: plus G = Phe374 (gene-strand c.1122G>C). Palindromic.
- 18806926 (Branicki 2008): "Only L374F remained significantly associated with hair colour ... the rare allele L374 significantly increases the possibility of having black hair colour (OR = 7.05)".
- 18650849 (Cook 2009): "We found a statistically significant association of MATP-374L (darker skin) with higher TYR protein abundance ... we were able to show strong correlations in MATP-L374F, OCA2, and melanocortin-1 receptor with skin, eye, and hair color variation".
- 20585627 *(full text, Table 3, hair colour GWS)*: "rs16891982 5 33,987,450 SLC45A2 G/C 0.03 19.41".
- Freq G: EUR 0.94, AFR 0.04, EAS 0.006, SAS 0.06, AMR 0.46.

### 2.18 violet_scent_beta_ionone (A)
- rs6591536 chr11:59211188 G>**A**. Agree. VEP: G = Asp183, A = Asn183.
- 23910657 (Jaeger 2013): "Genome-wide and in vitro assays demonstrate rs6591536 as the causal variant for β-ionone odor sensitivity. rs6591536 encodes a N183D substitution in the second extracellular loop of OR5A1 and explains >96% of the observed phenotypic variation, resembling a monogenic Mendelian trait." (Full text not retrieved; the abstract does not say which allele is sensitive.)
- 35113854 (Li 2022, 1,000 Han Chinese + 364 diverse): abstract: "In both populations ... we replicated three previously reported associations (β-ionone/OR5A1, androstenone/OR7D4, cis-3-hexen-1-ol/OR2J3 LD-band)". *(full text)*: "We replicated the association between β-ionone intensity perception and the missense SNP rs6591536 (D183N) in OR5A1 in the discovery cohort (p<5.48x10 -42 ), the validation cohort ([high] p<7.80x10 -39 ...), and the meta-analysis (p<3.93x10 -75 )"; table row "OR5A1 ... β-ionone rs6591536 (G>A) √ [derived allele is less sensitive] 0.44 0.76 0.69" (frequency of less-sensitive allele AFR/EAS/EUR, matching 1000G plus-strand A).
- 34827404 (Razafindrazaka 2021, 235 Malagasy): "African ancestry significantly protects against specific anosmia/hyposmia due to the higher frequency of the functional gene". *(full text)*: "The variant involved (rs6591536: G>A) substitutes an aspartic acid for asparagine at position 183"; "individuals carrying the functional form of OR5A1 are able to detect a 100-fold lower concentration"; "AG and GG carriers did not differ on these four parameters and gave higher scores than AA carriers" (recessive).
- Freq A: EUR 0.69, AFR 0.44, EAS 0.76, SAS 0.74, AMR 0.58.

### 2.19 androstenone_smell_or7d4 (B)
- rs61729907 chr19:9325252 G>**A** (R88W). Agree. VEP: A = Trp88. In LD with rs5020278 (T133M; r2 0.97, CEU).
- 17873857 (Keller 2007): "A common variant of this receptor (OR7D4 WM) contains two non-synonymous single nucleotide polymorphisms (SNPs), resulting in two amino acid substitutions (R88W, T133M ...) that severely impair function in vitro. Human subjects with RT/WM or WM/WM genotypes as a group were less sensitive to androstenone and androstadienone and found both odours less unpleasant than the RT/RT group."
- 22362865 (Knaapila 2012, N = 1,573 + 266): "A previously reported association between the olfactory receptor OR7D4 and the androstenone was not detected until we specifically typed this gene (P = 1.1 × 10(-4)). We also tested these 2 associations in a second independent sample of subjects and replicated the results either fully (OR7D4, P = 0.00002)".
- 22567099 (Lunde 2012): "subjects with two copies of the functional OR7D4 RT variant were more sensitive to androstenone than subjects carrying a non-functional OR7D4 WM variant."
- 35113854 *(full text)*: "androstenone/rs61729907 (R88W) and rs5020278 (T133M) (in both cases, p<9.3x10 -8 )" in the discovery cohort.
- Freq A: EUR 0.20, AFR 0.06, EAS 0.22, SAS 0.17, AMR 0.11.

### 2.20 secretor_status_fut2 (A)
- rs601338 chr19:49206674 G>**A**. Agree. VEP: A = stop (W154* on the Ensembl transcript; literature W143X / 428G>A, same strand).
- 12692541 (Lindesmith 2003): "29% of our study population was homozygous recessive for the alpha(1,2)fucosyltransferase gene (FUT2) ... The FUT2 susceptibility allele was fully penetrant against Norwalk virus infection as none of these individuals developed an infection after challenge, regardless of dose."
- 16306606 (Thorven 2005): "homozygous nonsense mutation (428G-->A) in FUT2 segregated with complete resistance for the disease. Of all symptomatic individuals, 49% were homozygous (SeSe) and 51% heterozygous (Sese428) secretors, and none were secretor negative (se428se428), in contrast to 20% nonsecretors (se428se428) among Swedish blood donors".
- 19440360 (Carlsson 2009): "this is the first example of symptomatic GII.4 norovirus infection of a Le(a+b-) individual homozygous for the G428A nonsense mutation in FUT2" (title: "strong but not absolute protection").
- Freq A: EUR 0.44, AFR 0.49, EAS 0.004, SAS 0.28, AMR 0.34. East Asian partial-secretor allele rs1047781 (chr19:49206631 A>T, EAS T 0.44) looked up but not added.

### 2.21 abo_blood_group (A; rule over 4 variants)
- rs8176719 (c.261delG): dbSNP GRCh37 VCF `NC_000009.11 136132908 rs8176719 T TC`; Ensembl GRCh37 `9:136132909-136132908 allele_string -/C` (insertion between 908 and 909). Same event; the reference sequence (Ensembl `/sequence/region` 9:136132898-136132918 = AGCCAAGGGGTACCACGAGGA, T at 136132908) has no ambiguity in placement. **The GRCh37 reference is the O (deleted) allele**; the ALT insertion is the functional sequence. Ensembl 1000G frequency of the insertion allele: EUR 0.39, AFR 0.29, EAS 0.38, SAS 0.40, AMR 0.23 (so O allele about 0.6).
- rs8176746 chr9:136131322 G>**T** (c.796C>A, L266M, B); rs8176747 chr9:136131315 C>**G** (c.803G>C, G268A, B; palindromic); rs41302905 chr9:136131316 C>**T** (c.802G>A, O03/O2). All agree; VEP confirms.
- 2333095 (Yamamoto 1990): "The A and B genes differ in a few single-base substitutions, changing four amino-acid residues ... A critical single-base deletion was found in the O gene, which results in an entirely different, inactive protein".
- 40564908 (Mobegi 2025): "Predicted ABO phenotypes were initially determined based on single-nucleotide variants at gDNA261 (rs8176719), gDNA796 (rs8176746), and gDNA803 (rs8176747). However, certain O subtypes lacked the distinguishing deletion (rs8176719) and instead exhibited variations in exon 7 at gDNA802 (rs41302905) ... Typing results ... showed remarkable concordance with both serological results and molecular typing results by an independent laboratory".
- 39688789 (Naruto 2025): "ABO genotypes were determined ... using the O panel (rs8176719) and B panel (rs8176746 and rs8176747). RESULTS: The two panels distinguished six ABO genotypes (AA, AO, BB, BO, AB, and OO)."
- Also read: 34202464 (Wang 2021, 1,008 Han Chinese, three-SNP model accuracy 0.98 against serology).
- Uncertain: rs8176747 and rs41302905 are adjacent positions (136131315/136131316); a caller could merge them into one multi-nucleotide record. The rule's independence assumption (B and O2 alleles never carry 261delG) is standard but not quoted from a retrieved source.

## 3. Excluded candidates

| Candidate | Reason |
|---|---|
| CYP1A2 rs762551 "fast/slow caffeine metaboliser" | Popular but weak: not a lead or genome-wide significant SNP in the caffeine-intake GWAS above; in a 13C-caffeine breath test it showed no association (PMID 32303460: "No significant difference was observed in S90m among the genotypes of rs762551"). Inducibility evidence is from small candidate-gene studies. |
| Coriander/cilantro "soapy" (rs72921001 near OR6A2) | Single commercial cohort (23andMe, Eriksson 2012, not indexed in PubMed); tiny effect; an independent twin study found cilantro associations in other genes (TRPA1, GNAT3, TAS2R50; PMID 22977065), not OR6A2. |
| Photic sneeze reflex (rs10427255) | Single commercial cohort (23andMe, Eriksson 2010); no independent replication found. |
| Misophonia (rs2937573) | Single commercial cohort, no independent replication; also borders on a psychiatric symptom. |
| Motion sickness | Single commercial cohort (23andMe); polygenic with small per-variant effects. |
| Deep sleep / ADA rs73598374 | Small candidate-gene studies, no genome-wide replication. |
| Morningness / chronotype | Polygenic with tiny per-variant effects (also a brief non-goal). |
| Male-pattern baldness (AR/EDA2R) | Polygenic; X-linked (hemizygous in men, needs a sex-specific model); appearance-health crossover. |
| Fat taste CD36 rs1761667 | Small, inconsistent candidate-gene studies. |
| Sweet preference FGF21 rs838133 | Replicated GWAS signal but very small effect on intake, also associated with alcohol and macronutrient intake; not reliably self-checkable. |
| Hair curl TCHH rs11803731 | Replicated (Medland 2009; Liu 2018) but modest (~6% variance, AUC about 0.6) and an A/T palindromic SNP whose risk-allele strand I could not confirm from retrieved text. Candidate for v2 if direction is verified. |
| CCR5-delta32 (rs333) | Medical (HIV resistance); 32-bp deletion. |
| Duffy-null (rs2814778) | Medical (P. vivax malaria resistance; lower neutrophil counts of clinical relevance); also nearly fixed in Africans and absent elsewhere. Borderline: could return as a blood-group fact if the product wants it. |
| Rh(D) blood group | Not callable: RhD-negative is mainly a whole-gene RHD deletion. |
| Eye colour beyond blue/brown (OCA2 rs1800407, IrisPlex), green eyes | Needs a multi-SNP model. |
| Hair colour prediction (HIrisPlex) | Needs a model; the panel keeps only single-locus effects. |
| Skin colour prediction | Needs a model. |
| TAS2R38 three-SNP haplotype | Needs phasing in rare heterozygous combinations; single SNP rs713598 used instead. |
| Mosquito attractiveness | No replicated genome-wide variant. |
| "Warrior gene" MAOA (uVNTR) | Repeat (not callable as SNV) and claims are unreplicated, socially harmful. |
| OXTR rs53576 "empathy" | Candidate-gene claims failed replication. |
| COMT Val158Met "warrior/worrier", pain | Weak, inconsistent; psychiatric framing. |
| BDNF Val66Met, MTHFR C677T, APOE | Medical or weak; outside scope. |
| ACE I/D "endurance gene" | 287-bp Alu insertion, not a small indel; weak evidence. |
| PER3 VNTR, DEC2/BHLHE41 short sleep | Repeat not callable / rare variant. |
| Colour blindness | X-linked opsin gene arrays, not callable from short reads. |
| Gilbert's (UGT1A1 TA repeat), haemoglobin variants, celiac HLA, other carrier states | Medical, repeats or HLA. |
| Tongue rolling, earlobe attachment, widow's peak, hitchhiker's thumb, cleft chin, hand clasping | Popular "single-gene" classroom myths; either not single-gene or polygenic with small effects. |
| Grey hair (IRF4 in CANDELA) | Single cohort; IRF4 already in panel for freckles. |
| FADS1 omega-3 levels, vitamin levels, bilirubin | Not self-checkable (needs a blood test) and/or medical. |
| CYP2D6/CYP2C19 etc. | Drug dosing, out of scope. |
| ADORA2A rs5751876 caffeine anxiety/sleep | Small candidate-gene studies; no association in a breath-test study (PMID 32303460). |
| Bitter salicin (TAS2R16), saccharin bitterness (TAS2R31/43) | Small studies and/or copy-number deletion (TAS2R43) not callable. |
| cis-3-hexen-1-ol (grass) OR2J3 | Replicated (Li 2022) but weak LD-band association; no everyday self-check. |

## 4. Open issues for the verifier

1. **ABO rule (abo_blood_group)** — highest risk. (a) Confirm that the genome's variant caller emits rs8176719 as `chr9:136132908 T>TC` (left-aligned) and that a missed small indel would silently turn every A/B person into O. (b) Confirm the rule's assumption that B (796A/803C) and O03 (802A) alleles never carry 261delG; I did not retrieve a sentence stating this. (c) rs8176747 and rs41302905 are adjacent bases; check whether a caller could merge them into one MNV record and how the loader should split it. (d) Freq for the insertion allele is from Ensembl (`C`), the panel stores ALT as VCF `TC`.
2. **Reference-is-effect inversions**: ADH1B rs1229984, ACTN3 rs1815739, SLC24A5 rs1426654 (effect allele = REF) and asparagus rs4481887, OR5A1 rs6591536 (REF = minor allele). Please confirm the genotype_outcomes texts map ref/ref, ref/alt, alt/alt the right way round; an inversion here would tell users the opposite.
3. **Palindromic SNPs** (rs713598, rs16891982, rs1805009, rs8176747, rs145946881, rs41525747): strand set from VEP amino acids, not from letters; verify each against VEP.
4. **KITLG rs12821256**: blond allele = plus C, inferred from Guenther 2014's "A to G" being the minus strand plus the ancestral/derived annotation. Sulem 2007 abstract does not state the allele; the verifier may want Sulem 2007 full text (not open access).
5. **OR5A1 direction**: taken from Li 2022 and Razafindrazaka 2021 full text, because Jaeger 2013 (not open access) labels the variant "N183D" while VEP and Li call the same change D183N. Plus-strand A = Asn = less sensitive is supported by allele frequencies and by Malagasy genotype means, but the original paper's allele table was not seen.
6. **AHR rs4410790 direction**: from Cornelis 2011 full-text Table 2 (EA T, beta −0.15) plus the Sulem proxy; abstract of Cornelis 2011 does not name the SNP.
7. **MC1R 67.1% figure** is ambiguous in Duffy 2004 (see 2.12).
8. **Quinine (TAS2R19)** has the weakest replication in the panel (small second sample; Knaapila may not be independent). Consider dropping if the product wants only strong effects; same for the two caffeine entries (explain <1% of variance).
9. **ADH1B** sits closest to the medical boundary (alcohol dependence). ALDH2 carries an oesophageal-cancer caveat (PMID 25848305) that the product text must respect.
10. **Lactase rule**: -14010C, -13915G and -13907G are rare in every 1000 Genomes/ALFA population, so their effect cannot be sanity-checked against reference frequencies; their persistence claims rest on Tishkoff 2007 and Imtiaz 2007 only.
11. Caveat statements that are general background rather than quoted (smoking and caffeine clearance, RhD deletion, secondary lactase loss) are marked as such in the JSON; they were not separately sourced.
12. Excluded TCHH hair curl only because the strand of the risk allele could not be confirmed; a verifier with access to Medland 2009 full text could promote it.
