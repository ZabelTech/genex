# Fun-traits panel: independent verification

Verified 2026-12-10. Input: `panel.candidate.json` (21 entries) and `research.md`. Output data file: `panel.verified.json` (22 entries: the 21 candidates plus one added).

## Result in one paragraph

No coordinate, reference-base, strand or direction-of-effect error was found in the 19 single-SNP sites checked (18 candidate single-SNP entries plus lactase rs4988235), and every PMID resolves to the paper claimed. The corrections are to scope, wording, population labels and citations: 13 entries are `keep_corrected`, 5 are `keep` (4 unchanged candidates plus the new hair-curl entry), 2 are `drop` (the two caffeine entries, on the self-checkable rule, not for a data error) and 2 are `deferred_needs_model` (MC1R, ABO; not verified, by scope decision). The largest remaining risks are operational, not factual: five sites where the GRCh37 reference carries the notable or minor allele, and two sites with imperfect short-read mappability (see "Residual risk").

## Method

For each entry I took only the trait name and rsID from the candidate, established the facts below, and only then read the candidate's claims and `research.md`.

1. **Coordinates and alleles**, three sources:
   - Ensembl GRCh37 REST `variation/human/<rsid>?pops=1` (primary-assembly mapping; patch mappings ignored);
   - NCBI dbSNP GRCh37 VCF by remote region query (`bcftools view -H -r <NC>:<pos> .../GCF_000001405.25.gz`), keeping the row whose ID is the rsID;
   - reference base from the Ensembl GRCh37 sequence endpoint and, as a third source, the UCSC hg19 sequence API.
2. **Direction of effect**: Ensembl GRCh37 VEP for the codon and amino-acid change of each plus-strand allele; the paper's own allele notation and strand; 1000 Genomes phase 3 allele frequencies by superpopulation as a cross-check. Non-palindromic SNPs reported on the gene strand were mapped by complement and by amino acid; the three palindromic SNPs (rs713598 C/G, rs16891982 C/G, rs11803731 A/T) were resolved by amino acid plus frequency, never by letters.
3. **Citations**: every PMID of the 19 verified entries was fetched with PubMed E-utilities (`esummary` for identity, `efetch` for the abstract). Each abstract-level quote in `research.md` was matched by script against the retrieved abstracts (all matched). Full-text claims were checked against PMC full text fetched with `efetch db=pmc` where NCBI serves it.
4. **Callability**: UCSC hg19 `genomicSuperDups` and CRG 100-mer mappability tracks at each site.
5. A script compared the candidate's chromosome, position, REF, ALT and effect-allele frequencies with the fetched data: all 19 sites agree; frequencies agree to 4 decimals (for rs713598 against the 1000 Genomes values in VEP `colocated_variants`; for rs10772420 the candidate used NCBI ALFA, which differs slightly from 1000 Genomes: EUR 0.511 vs 0.505, EAS 0.222 vs 0.194).

### What could not be retrieved

- **Full text not served** by NCBI E-utilities or Europe PMC (author manuscripts or publisher-only): Sulem 2011 (21357676), Medland 2009 (19896111), Sturm 2008 (18252222), Kayser 2008 (18252221), Yang 2003 (12879365), Macgregor 2009 (18996923), Thorven 2005 (16306606), Kimura 2009 (19804850), Knaapila 2012 (22362865, 22977065), Crabb 1989 (2562960), Imtiaz 2007 (17911653); and the non-open-access Enattah 2002, Kim 2003, Yoshiura 2006, Harker 2014, Linneberg 2010, Yokoyama 2020, Sulem 2007, Fujimoto 2008a/b, Lamason 2005, Branicki 2008, Cook 2009, Jaeger 2013, Keller 2007, Lindesmith 2003. For these the check rests on the abstract. The PMC website and the publisher page for Medland 2009 answered with a bot challenge and HTTP 403; I did not try to get around them.
- Where the direction depended on a paper whose full text was unavailable, it was resolved from other primary sources and that is stated in the entry (KITLG, OR5A1, TCHH).
- MC1R and ABO were not checked at all (scope decision).

## Per-entry findings

Notation: plus-strand REF>ALT at GRCh37. "Three sources agree" means Ensembl GRCh37, dbSNP GRCh37 VCF and the UCSC hg19 reference base. Frequencies are 1000 Genomes phase 3 (EUR/AFR/EAS/SAS/AMR) for the named plus-strand allele.

### 1. lactase_persistence — keep_corrected

- **Found**: rs4988235 chr2:136608646 G>A (dbSNP `NC_000002.11 136608646 G A,C,T`); three sources agree. MCM6 intron, gene on the minus strand. Plus A: 0.508 / 0.027 / 0.000 / 0.114 / 0.216.
- **Direction**: literature C/T-13910 is on the minus strand, so plus A = -13910*T. Enattah 2002 (PMID 11788828, abstract): "a DNA variant, C/T-13910, roughly 14 kb upstream from the LCT locus, completely associates with biochemically verified lactase non-persistence in Finnish families and a sample set of 236 individuals from four different populations", and hypolactasia is "a common autosomal recessive condition", so persistence is dominant. Frequency fits (high in EUR, absent in EAS).
- **Outcomes written**: ref/ref (G/G) lactase likely switches off; ref/alt (G/A) and alt/alt (A/A) likely digests milk as an adult.
- **Discrepancies with the candidate**: none in the data. Reshaped per scope decision: single SNP, three genotype keys, `established_in` EUR only, PMIDs reduced to 11788828, basis trimmed, per-variant frequencies removed, the two four-site caveats removed and the East African / Middle Eastern caveat added. The ref/ref sentence no longer says "none of the known variants", which one SNP cannot support.
- **Not verified**: the caveat on secondary lactase loss is general background (the compiler says so too).

### 2. coffee_intake_cyp1a2 — drop

- **Found**: rs2472297 chr15:75027880 C>T (dbSNP REF C, ALT A,T); three sources agree; intergenic. Plus T: 0.215 / 0.014 / 0.000 / 0.033 / 0.089.
- **Direction**: Sulem 2011 (abstract): "two sequence variants significantly associated with increased coffee consumption: rs2472297-T located between CYP1A1 and CYP1A2 at 15q24". Cornelis 2015 (PMC4388784) Table 1: rs2472297 EA/NEA T/C, EAF 0.24, +0.15 cups/day, P = 6.45e-47; text: "The rs2472297 T and rs4410790 C alleles associated with increased coffee consumption". C/T is not palindromic and EAF 0.24 matches plus T. Candidate direction confirmed.
- **Citations**: all three confirmed. Cornelis 2011 supports the locus through rs2470893, not this SNP by name.
- **Inclusion**: fails "tangible and self-checkable". Per-allele effect 0.14-0.2 cups/day; "The two SNPs together, however, explained between 0.06 and 0.72% of the total variation in caffeine intake" (Cornelis 2011); all eight coffee loci "together explain ~1.3% of the phenotypic variance" (Cornelis 2015). A person cannot check a shift of a fifth of a cup against their own habit, so the result can neither be confirmed nor contradicted by the user.
- **Verdict**: drop on inclusion grounds. The data are correct and the entry is left unchanged, so it can be reinstated if the product accepts non-checkable entries.

### 3. caffeine_intake_ahr — drop

- **Found**: rs4410790 chr7:17284577 T>C; three sources agree; intergenic near AHR. Plus C: 0.615 / 0.440 / 0.414 / 0.472 / 0.373.
- **Direction**: Cornelis 2011 (PMC3071630) Table 2: "rs4410790 | 7 | 17251102 | AHR | 1 | T | 0.38 | 36013 | −0.15 (0.02) | 2.4×10−19" (effect allele T, negative beta, so C raises intake; EAF 0.38 = plus T in EUR 0.385). Cornelis 2015: rs4410790 EA/NEA T/C, EAF 0.37, −0.14 cups/day, and the sentence quoted above. Candidate direction confirmed (ref/ref T/T is the low end).
- **Inclusion**: fails for the same reason as entry 2: "The crude weighted mean difference in caffeine intake between homozygote genotypes was 44 mg/d for rs4410790" (Cornelis 2011), about half a cup of coffee between the two extreme genotypes.
- **Verdict**: drop on inclusion grounds; data correct, entry unchanged.

### 4. bitter_taste_ptc — keep_corrected

- **Found**: rs713598 chr7:141673345 C>G (dbSNP REF C, ALT A,G,T); three sources agree. Ensembl also maps the rsID to a patch (HG7_PATCH); the primary mapping is used. Plus G: 0.423 / 0.475 / 0.676 / 0.345 / 0.659.
- **Direction (palindromic C/G)**: VEP, TAS2R38 on the minus strand, codon `Gca/Cca`, amino acids A/P at position 49 for plus G. So plus C = Ala49 (AVI, non-taster), plus G = Pro49 (PAV, taster). Cross-checks: Ensembl ancestral allele is G (the taster haplotype is the ancestral one); plus G is higher in EAS (0.68) than EUR (0.42), matching the known excess of tasters in East Asia. Reed 2010: "the peak association was within TAS2R38 (rs713598, A49P, P = 1.6 × 10(-104)), which accounted for 45.9% of the trait variance". Boxer 2015: "the recessive AVI and the dominant PAV".
- **Outcomes**: ref/ref (C/C) probably non-taster; ref/alt taster; alt/alt strong taster. Correct and hedged ("probably").
- **Discrepancies**: `established_in` was `["EUR","global"]`. "global" is not a code, and the spec's normaliser would have expanded it to all five superpopulations. Campbell 2012 (PMID 22130969, abstract) reports "high frequencies of haplotypes in Africa associated with intermediate bitter taste sensitivity", which a single SNP mis-scores. Set to `["EUR"]`, caveat added. A small Japanese study (PMID 37242298, n = 79) shows the same PAV/AVI effect; not enough on its own to list EAS.

### 5. bitter_taste_quinine — keep_corrected

- **Found**: rs10772420 chr12:11174276 G>A; three sources agree (Ensembl also lists two patch mappings). VEP: TAS2R19 on the minus strand, `Cgc/Tgc`, R/C at 299 for plus A. Plus A (1000 Genomes via VEP): 0.505 / 0.359 / 0.194 / 0.257 / 0.464.
- **Direction**: Reed 2010 (PMC2951861), Fig. 3 legend: "The TAS2R19 A allele corresponds to the cysteine amino acid at position 299 and is associated with more intense perception of quinine in both samples." A = Cys is the plus-strand allele by VEP. Replication: "the A allele of the genetic variant TAS2R19 R299C (rs10772420) was associated with more intense quinine perception [F(2,66) = 13.8, P = 0.00001] with the same direction of effect".
- **Outcomes**: ref/ref (G/G) milder, alt/alt (A/A) more bitter. Correct.
- **Discrepancies**: replication sample is n = 73 (Reed Table 1), not "about 69" (69 is the genotyped subset implied by the F test). Knaapila 2012 (22977065) supports the association only at abstract level ("confirmed previous genotype-phenotype results for PTC, quinine, and androstenone"), and its twins come from the same research programme as Reed's US replication sample; independence not verified. Basis reworded.
- **Callability**: the site lies inside a segmental duplication (UCSC: 93.4% and 90.9% identity with copies at chr12:11.22 Mb and 11.27 Mb), although all overlapping 100-mers are unique. Caveat added.
- **Grade**: B is right; this is the weakest-replicated entry kept.

### 6. asparagus_odour — keep

- **Found**: rs4481887 chr1:248496863 A>G (dbSNP REF A, ALT G,T); three sources agree. Reference A is the minor allele. Plus G: 0.723 / 0.900 / 0.862 / 0.898 / 0.782.
- **Direction**: Eriksson 2010 (PMC2891811) Table 2: "rs4481887 | 1 | 246,563,486 | OR2M7 | G/A | 0.26 | ... | 0.598" with "Alleles are listed as major/minor"; text: "appears to be acting in a dominant fashion decreasing the odds of anosmia, with an odds ratio under a dominant model of 0.48"; Table 9: anosmic "1114 (43.3) | 540 (29.1) | 81 (26.0)" for GG, GA, AA. Pelchat 2011 (PMC3002398): "The A allele was associated with greater ability to detect the asparagus odorant". Markt 2016 (PMC5154975): rs4481887 "was also significantly associated with asparagus anosmia in this population (P=1.41×10-43)". A/G is not palindromic; MAF 0.26 matches plus A 0.28 in EUR.
- **Outcomes**: ref/ref (A/A) and ref/alt probably smell it; alt/alt (G/G) higher chance of anosmia. Correct, with the percentages stated rather than a certainty.
- **Discrepancies**: none.

### 7. earwax_type — keep

- **Found**: rs17822931 chr16:48258198 C>T (dbSNP REF C, ALT A,G,T); three sources agree. VEP: ABCC11 on the minus strand, `Ggg/Agg`, G/R at 180 for plus T. Plus T: 0.136 / 0.012 / 0.780 / 0.482 / 0.140.
- **Direction**: literature 538G>A is on the gene strand; plus T = 538A = Arg180. Yoshiura 2006 (abstract): "The AA genotype corresponds to dry earwax, and GA and GG to wet type." The dry allele is the common one in East Asians (0.78), as required.
- **Outcomes**: ref/ref and ref/alt wet; alt/alt (T/T) dry. Correct. "Almost certainly" is acceptable given the 27-bp deletion caveat.
- **Discrepancies**: none.

### 8. alcohol_flush_aldh2 — keep_corrected

- **Found**: rs671 chr12:112241766 G>A; three sources agree. VEP: ALDH2 on the plus strand, `Gaa/Aaa`, E/K at 504 (487 in mature numbering). Plus A: 0.000 / 0.0015 / 0.174 / 0.000 / 0.003.
- **Direction**: Crabb 1989 (abstract): "a substitution of lysine for glutamate at position 487 ... the allele (ALDH2(2)) encoding the abnormal subunit is dominant." Cho 2023 (PMC10594868) Table 1: rs671, A1 = A, EAF 0.079, beta 2.861, P = 8.61e-416 for flushing.
- **Outcomes**: ref/ref no ALDH2 flush; ref/alt likely flushes; alt/alt strong flush. Correct.
- **Discrepancies**: (a) `predictiveness` said "Near-deterministic for the flushing tendency". Cho 2023: "Flushers had a higher proportion of rs671 A allele carriers (45.5% of flushers vs. 8.7% of non-flushers)" with 17.9% flushers among regular-drinking men, which implies about 53% of drinking carriers report flushing (0.179 × 0.455 / (0.179 × 0.455 + 0.821 × 0.087)). Regular drinkers are selected for tolerance, but the cited sources do not support "near-deterministic" for self-reported flushing. Reworded to "Strong ... not deterministic"; "most carriers" changed to "carriers commonly". (b) Yokoyama 2020 (OR 23.0) studied alcohol-dependent men; now said. (c) Decision D8 forbids disease-risk statistics in panel text; the odds ratio was removed from the first caveat, the qualitative warning kept. (d) Cho 2023's abstract says 15,105 men, its full text 15,016 (13,456 + 1,560); the candidate follows the abstract, left as is.
- **Inclusion**: borderline on "non-medical" (oesophageal cancer in carriers who drink, PMID 25848305, retrieved and confirmed). Kept: the flush is the tangible trait.

### 9. alcohol_flush_adh1b — keep_corrected

- **Found**: rs1229984 chr4:100239319, reference **T** (Ensembl allele string T/A/C/G; dbSNP REF T, ALT A,C,G; UCSC T), alt C. VEP: ADH1B on the minus strand, `cAc/cGc`, H/R at 48 for plus C. Plus T: 0.029 / 0.0015 / 0.697 / 0.020 / 0.058.
- **Direction**: plus T = His48 = ADH1B*2 (fast); plus C = Arg48 = ADH1B*1. Macgregor 2009 (abstract, gene-strand letters): "Individuals carrying the rs1229984 G-allele (48Arg) reported a lower prevalence of flushing after alcohol (P=8.2 x 10(-7))". Linneberg 2010: "(the A allele of the ADH1b rs1229984) had an increased risk of alcohol-induced hypersensitivity reactions (odds ratio AA/AG vs. GG in combined populations: 1.82". Cho 2023 Table 1 (plus letters): rs1229984 A1 = T, EAF 0.663, beta 0.235, P = 1.08e-13. The His allele is the common one in East Asians (0.70), as required.
- **Outcomes**: ref/ref (T/T, His/His) fast converter, two copies; ref/alt one copy; alt/alt (C/C) typical. The reference-is-effect inversion is handled correctly in the candidate.
- **Discrepancies**: sentences said carriers "tend to drink less"; removed, and "more often flush" softened to "somewhat more likely to flush" (odds ratios 1.8-2.3). Added that in East Asians the entry barely discriminates: "rs1229984 A allele carriers (90.3% of flushers vs. 87.3% of non-flushers)" (Cho 2023).
- **Recommendation on "non-medical"**: keep, flush wording only, dependence caveat retained (consistent with decision D8). It is the first entry to cut if a strict non-medical line is wanted, because its best-known association is with alcohol dependence and its everyday effect is modest. It must not ship without the confirmed-reference safeguard (see "Residual risk").

### 10. muscle_actn3 — keep_corrected

- **Found**: rs1815739 chr11:66328095, reference **T** (dbSNP REF T, ALT C,A), alt C. VEP (transcript ENST00000513398, biotype polymorphic_pseudogene because the reference carries the stop): `Tga/Cga`, */R at 577, "stop_lost" for plus C. Plus T: 0.434 / 0.115 / 0.444 / 0.587 / 0.572.
- **Direction**: plus T = 577X (stop), plus C = 577R. Yang 2003: "alpha-actinin-3 is absent in 18% of healthy white individuals because of homozygosity for a common stop-codon polymorphism"; 0.434² = 19%. 
- **Outcomes**: ref/ref (T/T) = XX, no alpha-actinin-3; ref/alt and alt/alt make the protein. Correct; sentences state athlete statistics without telling the user they are a sprinter.
- **Discrepancies**: `established_in` listed EAS with no supporting citation (Alfred 2011 full text: data "on people described as Caucasians"); set to `["EUR"]`. Added a caveat that there is no reliable self-check: "We found no association between R577X and grip strength (P = 0.09, n = 7,672 in males; P = 0.90, n = 7,839 in females)" (Alfred 2011).
- **Inclusion**: borderline on "tangible and self-checkable".

### 11. eye_colour_herc2 — keep

- **Found**: rs12913832 chr15:28365618 A>G (dbSNP REF A, ALT C,G); three sources agree; HERC2 intron, gene on the minus strand. Plus G: 0.636 / 0.028 / 0.002 / 0.071 / 0.202.
- **Direction**: Sturm 2008 (abstract, gene-strand letters): "the C allele at rs12913832 leads to decreased expression of OCA2, particularly within iris melanocytes, which we postulate to be the ultimate cause of blue eye color"; minus C = plus G. Eriksson 2010 (plus letters, Table: "rs12913832 | 15 | 26,039,213 | OCA2 | G/A | 0.23"): "(thus the A allele is associated with darker eyes)". Blue-allele frequency 78% in Sturm's sample against plus G 0.64 (1000G EUR) and 0.76 (gnomAD non-Finnish European).
- **Outcomes**: ref/ref (A/A) brown; ref/alt brown or hazel; alt/alt (G/G) blue or light. Correct and hedged.
- **Discrepancies**: none in the data. Kayser 2008 (18252221) establishes the HERC2 region, not this SNP by name; acceptable as locus support.

### 12. red_hair_mc1r — deferred_needs_model

Not verified (scope decision D4). Entry copied unchanged; all checks `not_checked`.

### 13. freckles_irf4 — keep

- **Found**: rs12203592 chr6:396321 C>T (dbSNP REF C, ALT G,T); three sources agree; IRF4 intron, gene on the plus strand. Plus T: 0.116 / 0.008 / 0.000 / 0.006 / 0.072.
- **Direction**: Praetorius 2013 (PMC3873608): "The rs12203592-T variant of IRF4 also has major effects on freckling and sun sensitivity, but is associated with brown (over blond) hair and has a notable effect on eye color". Han 2008 (PMC2367449): "This variant allele was associated with lighter skin color, less tanning ability, and blue/light eye color (Table 5)". Eriksson 2010: "rs12203592 | 6 | 341,321 | IRF4 | C/T | 0.18 | 90.68 | 87.04 | 1.611" for freckling (positive per minor allele).
- **Outcomes**: ref/ref typical; ref/alt and alt/alt more freckles and sun sensitivity. Correct.
- **Discrepancies**: none. Grade A stands (functional enhancer mechanism plus very large replication).

### 14. blond_hair_kitlg — keep_corrected

- **Found**: rs12821256 chr12:89328335 T>C (dbSNP REF T, ALT A,C,G); three sources agree; VEP: enhancer, regulatory region variant. Plus C: 0.121 / 0.002 / 0.000 / 0.016 / 0.026.
- **Direction**: Guenther 2014 (PMC4704868), gene-strand letters: "we constructed derivatives of the H2 clone containing the ancestral allele (A, H2-ANC), the blond-associated allele (G, H2-BLD)"; "The blond-associated allele in humans changes a highly conserved, consensus-matching A nucleotide to a non-consensus G". A/G is the complement of plus T/C, so blond = plus C. Frequency agrees with "prevalent in northern European populations but virtually absent in Africa and Asia".
- **Outcomes**: ref/ref none; ref/alt one; alt/alt two blond-hair variants. Correct.
- **Discrepancies**: the ref/alt sentence said "especially in childhood" and the self-check asked about childhood blondness; no cited paper supports a childhood-specific effect. Both reworded. The Sulem 2007 abstract does not name the SNP; attribution rests on Guenther 2014 and Han 2008 ("KITLG rs12821256"), and Eriksson 2010 notes it "does not have a large effect size either here or in [5]".

### 15. hair_thickness_edar — keep_corrected

- **Found**: rs3827760 chr2:109513601 A>G (dbSNP REF A, ALT C,G); three sources agree. VEP: EDAR on the minus strand, `gTt/gCt`, V/A at 370 for plus G. Plus G: 0.011 / 0.003 / 0.873 / 0.013 / 0.392.
- **Direction**: literature 1540T/C on the gene strand, 1540C = 370A = plus G. Fujimoto 2008 (18065779): "the Asian-specific 1540C allele is associated with increase in hair thickness". Kimura 2009: "The number of EDAR 1540C alleles in an individual was strongly correlated with the tooth-shoveling grade ... The effect of the allele was additive and explained 18.9% of the total variance". Adhikari 2016 (PMC4773514) Table 1: "Hair shape | 2q12 | rs3827760 | EDAR | 3 × 10−119 | A>G" (ancestral>derived, plus letters).
- **Outcomes**: ref/ref typical; ref/alt thicker; alt/alt thick, straight hair and shovelling more likely. Correct.
- **Discrepancies**: `established_in` listed AMR, but none of the three cited papers studied an American population. Added Adhikari 2016 (PMID 26926045, retrieved and confirmed), which does. The alt/alt sentence said the traits "are likely"; changed to "are more likely".

### 16. skin_pigmentation_slc24a5 — keep_corrected

- **Found**: rs1426654 chr15:48426484, reference **A** (dbSNP REF A, ALT C,G,T), alt G. VEP: SLC24A5 on the plus strand, `Aca/Gca`, T/A at 111 for plus G. Plus A: 0.997 / 0.074 / 0.012 / 0.685 / 0.589.
- **Direction**: plus A = Thr111 = derived light-skin allele; plus G = Ala111 = ancestral. Lamason 2005 (abstract): "The evolutionarily conserved ancestral allele of a human coding polymorphism predominates in African and East Asian populations. In contrast, the variant allele is nearly fixed in European populations". Basu Mallick 2013: "the rs1426654-A alleles in South Asian and West Eurasian populations are monophyletic".
- **Outcomes**: ref/ref (A/A) two light-skin alleles; alt/alt (G/G) ancestral. Correct.
- **Discrepancies**: `established_in` contained "AMR (admixed)". Lamason's abstract says only "admixed populations"; no retrieved text establishes the association in a Latin American sample. Set to `["EUR","SAS"]` with the limits explained in the notes.

### 17. pigmentation_slc45a2 — keep_corrected

- **Found**: rs16891982 chr5:33951693 C>G (dbSNP REF C, ALT A,G); three sources agree. Plus G: 0.938 / 0.036 / 0.006 / 0.059 / 0.464.
- **Direction (palindromic C/G)**: VEP, SLC45A2 on the minus strand, `ttG/ttC`, L/F at 374 for plus G. So plus C = Leu374 (ancestral), plus G = Phe374 (light). The frequency check is decisive because the allele is far from 0.5: Eriksson 2010 "rs16891982 | 5 | 33,987,450 | SLC45A2 | G/C | 0.03 | 19.41 | 16.76 | 1.104" (major G, minor C, minor allele darker on a light-to-dark scale). Branicki 2008: "the rare allele L374 significantly increases the possibility of having black hair colour (OR = 7.05".
- **Outcomes**: ref/ref (C/C) ancestral; alt/alt (G/G) two lighter-pigment alleles. Direction correct.
- **Discrepancies**: the ref/ref label "Ancestral L374 (darker pigment)" and sentence read as a statement about the user, but C/C is the ordinary genotype in East Asians (C 0.994) and the association is established within Europeans. Reworded.
- **Grade**: B kept. A would also be defensible.

### 18. violet_scent_beta_ionone — keep_corrected

- **Found**: rs6591536 chr11:59211188 G>A (dbSNP REF G, ALT A,C,T); three sources agree. Reference G is the minor allele in most populations. VEP: OR5A1 on the plus strand, `Gac/Aac`, D/N at 183 for plus A. Plus A: 0.694 / 0.443 / 0.761 / 0.742 / 0.584.
- **Direction**: Razafindrazaka 2021 (PMC8615941): "AG and GG carriers did not differ on these four parameters and gave higher scores than AA carriers"; "A total of 95% of AA carriers were hyposmic while 98.9% of AG and 92.9% of GG were normosmic"; "the G allele dominantly confers sensitivity to ß-ionone". Li 2022 (PMC8812863) table: "OR5A1 | β-ionone | rs6591536 (G>A) | √ | 0.44 | 0.76 | 0.69" (frequencies of the less-sensitive derived allele, equal to plus A in AFR/EAS/EUR).
- **Outcomes**: ref/ref and ref/alt sensitive; alt/alt (A/A) less sensitive. Correct.
- **Discrepancies**: `established_in` used four free-text labels including "multi-ethnic" (which the spec's normaliser would expand to all five superpopulations) and "Madagascar". Set to `["EAS","EUR"]`.
- **Not verified**: Jaeger 2013 full text (the discovery paper) was unavailable; its abstract gives ">96% of the observed phenotypic variation" but not the allele, and the ancestry of its New Zealand cohort was not checked.

### 19. androstenone_smell_or7d4 — keep_corrected

- **Found**: rs61729907 chr19:9325252 G>A; three sources agree. VEP: OR7D4 on the minus strand, `Cgg/Tgg`, R/W at 88 for plus A. Plus A: 0.201 / 0.057 / 0.216 / 0.174 / 0.107.
- **Direction**: Keller 2007 (abstract): "Human subjects with RT/WM or WM/WM genotypes as a group were less sensitive to androstenone and androstadienone and found both odours less unpleasant than the RT/RT group." Li 2022: "rs61729907 (G>A)" with frequencies 0.06 / 0.22 / 0.2 equal to plus A.
- **Outcomes**: ref/ref (G/G, RT/RT) stronger; ref/alt and alt/alt milder. Direction correct.
- **Discrepancies**: the ref/ref label "Androstenone smells strong" and "you probably find ... strong and unpleasant" overstate a group difference. Lunde 2012 (PMC3342276): "Four of the sixteen subjects with the RT/RT genotype were classified as androstenone-insensitive." Reworded to "more likely than others".
- **Callability**: 27 of the 100 overlapping 100-mer start positions have mappability 0.5 (a second matching location). Caveat added.

### 20. secretor_status_fut2 — keep_corrected

- **Found**: rs601338 chr19:49206674 G>A; three sources agree. VEP: FUT2 on the plus strand, `tGg/tAg`, W/* at 154 (W143X in literature numbering), stop gained for plus A. Plus A: 0.441 / 0.491 / 0.004 / 0.283 / 0.342.
- **Direction**: Thorven 2005 (abstract): "homozygous nonsense mutation (428G-->A) in FUT2 segregated with complete resistance for the disease ... none were secretor negative (se428se428), in contrast to 20% nonsecretors (se428se428) among Swedish blood donors"; 0.441² = 19%. Carlsson 2009: "strong but not absolute protection".
- **Outcomes**: alt/alt (A/A) non-secretor, recessive. Correct.
- **Discrepancies**: (a) ref/ref and ref/alt said flatly "Secretor" with "two working copies of FUT2". One SNP cannot show that. In East Asians the weak-secretor allele is rs1047781 (chr19:49206631 A>T; Ensembl 1000G EAS T 0.439, EUR 0, AFR 0), so about 19% of East Asians are homozygous for an untested allele and would be mislabelled. Labels changed to "Secretor (likely)", sentences reworded, caveat added. (b) `established_in` listed AFR; no cited study is in an African population. Set to `["EUR"]`.
- **Callability**: 22 of the 100 overlapping 100-mer start positions have mappability 0.5 (FUT2 has a nearby pseudogene). Caveat added.
- **Inclusion**: borderline (secretor status needs a saliva test; the self-check is loose; touches infection susceptibility). Kept as low-stakes.

### 21. abo_blood_group — deferred_needs_model

Not verified (scope decision D4). Entry copied unchanged; all checks `not_checked`.

### 22. hair_curl_tchh — keep (new entry)

- **Found**: rs11803731 chr1:152083325 A>T (dbSNP REF A, ALT C,G,T); three sources agree; no segmental duplication, mappability 1. VEP: TCHH on the minus strand, `Ttg/Atg`, L/M at 790 for plus T. Plus T: 0.229 / 0.005 / 0.001 / 0.063 / 0.094.
- **Direction (palindromic A/T)**, four independent lines:
  1. Amino acid: the straight-hair change is Leu790Met ("a polymorphism of the TCHH gene encoding trichohyalin (rs11803731; c.2368T>A/p.Leu790Met)", review PMC7014782, describing Medland 2009); VEP gives Met for plus T.
  2. Adhikari 2016 (PMC4773514) Table 1: "Hair shape | 1q21 | rs11803731 | TCHH | 3 × 10−12 | A>T" under the heading "Alleles ancestral>derived"; the EDAR row in the same table ("A>G") shows the table uses plus-strand letters.
  3. Frequency: Medland 2009 (abstract): "These variants are at their highest frequency in Northern Europeans"; plus T is 0.23 in EUR (0.29 in gnomAD Finns) and about 0 in AFR and EAS, while plus A is the major allele everywhere, so the European-specific straight-hair allele can only be plus T.
  4. Linkage with a non-palindromic proxy: rs17646946 (chr1:152062767 G>A, minor A 0.24 EUR). Eriksson 2010: "The minor allele is associated with straighter hair, with each A conferring a reduction in curliness of about 0.29 points"; Liu 2018 Table 1: "rs17646946 | TCHHL1 | 1q21.3 | 152.06 | A | 0.19 | −0.22 | 1.78E-84". Ensembl LD between rs11803731 and rs17646946: r2 0.97 (CEU), 1.00 (GBR), 0.91 (FIN). With both minor-allele frequencies near 0.2, r2 above about 0.1 is only possible if the two minor alleles are on the same haplotype, so rs11803731 plus T travels with rs17646946-A.
- **Outcomes written**: ref/ref (A/A) no straight-hair variant; ref/alt one; alt/alt two. The percentages come from Eriksson 2010 Table 6 for the proxy: straight hair "923 (27.3) | 797 (44.9) | 111 (49.8)" for GG, GA, AA; the sentences say "a closely linked marker".
- **Rules**: tangible and self-checkable; non-medical; common in EUR; genome-wide significant in Medland 2009 (three Australian samples, P = 1.5e-31, about 6% of variance), Eriksson 2010 (23andMe), Liu 2018 (P = 5.82E-134 in 25,356 people; OR 0.50 per A allele for non-straight hair) and Adhikari 2016 (Latin Americans); SNV in unique sequence. Grade B (replicated, modest effect; causality of the missense change not proven).
- **Not verified**: Medland 2009 full text; its own allele table was not seen. The direction does not depend on it.

## Summary table

| # | id | rsID | GRCh37 plus REF>ALT | Effect allele (plus) | Grade | established_in | Verdict | Coords | Ref base | Direction | Citations | Inclusion |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | lactase_persistence | rs4988235 | chr2:136608646 G>A | A persistent | A | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 2 | coffee_intake_cyp1a2 | rs2472297 | chr15:75027880 C>T | T more coffee | B | EUR | drop | confirmed | confirmed | confirmed | confirmed | fail |
| 3 | caffeine_intake_ahr | rs4410790 | chr7:17284577 T>C | C more caffeine | B | EUR | drop | confirmed | confirmed | confirmed | confirmed | fail |
| 4 | bitter_taste_ptc | rs713598 | chr7:141673345 C>G | G taster | A | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 5 | bitter_taste_quinine | rs10772420 | chr12:11174276 G>A | A more bitter | B | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 6 | asparagus_odour | rs4481887 | chr1:248496863 A>G | G more anosmia | B | EUR | keep | confirmed | confirmed | confirmed | confirmed | pass |
| 7 | earwax_type | rs17822931 | chr16:48258198 C>T | T dry | A | EAS, EUR | keep | confirmed | confirmed | confirmed | confirmed | pass |
| 8 | alcohol_flush_aldh2 | rs671 | chr12:112241766 G>A | A flush | A | EAS | keep_corrected | confirmed | confirmed | confirmed | confirmed | borderline |
| 9 | alcohol_flush_adh1b | rs1229984 | chr4:100239319 T>C | T (REF) fast | B | EUR, EAS | keep_corrected | confirmed | confirmed | confirmed | confirmed | borderline |
| 10 | muscle_actn3 | rs1815739 | chr11:66328095 T>C | T (REF) 577X | B | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | borderline |
| 11 | eye_colour_herc2 | rs12913832 | chr15:28365618 A>G | G blue | A | EUR | keep | confirmed | confirmed | confirmed | confirmed | pass |
| 12 | red_hair_mc1r | 4 SNPs | not checked | not checked | A | EUR | deferred_needs_model | not_checked | not_checked | not_checked | not_checked | not_checked |
| 13 | freckles_irf4 | rs12203592 | chr6:396321 C>T | T freckles | A | EUR | keep | confirmed | confirmed | confirmed | confirmed | pass |
| 14 | blond_hair_kitlg | rs12821256 | chr12:89328335 T>C | C blond | B | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 15 | hair_thickness_edar | rs3827760 | chr2:109513601 A>G | G thick hair | A | EAS, AMR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 16 | skin_pigmentation_slc24a5 | rs1426654 | chr15:48426484 A>G | A (REF) light | A | EUR, SAS | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 17 | pigmentation_slc45a2 | rs16891982 | chr5:33951693 C>G | G light | B | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 18 | violet_scent_beta_ionone | rs6591536 | chr11:59211188 G>A | A less sensitive | A | EAS, EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 19 | androstenone_smell_or7d4 | rs61729907 | chr19:9325252 G>A | A milder | B | EUR, EAS | keep_corrected | confirmed | confirmed | confirmed | confirmed | pass |
| 20 | secretor_status_fut2 | rs601338 | chr19:49206674 G>A | A non-secretor | A | EUR | keep_corrected | confirmed | confirmed | confirmed | confirmed | borderline |
| 21 | abo_blood_group | 4 variants | not checked | not checked | A | not checked | deferred_needs_model | not_checked | not_checked | not_checked | not_checked | not_checked |
| 22 | hair_curl_tchh (new) | rs11803731 | chr1:152083325 A>T | T straighter | B | EUR, AMR | keep | confirmed | confirmed | confirmed | confirmed | pass |

Counts: keep 5, keep_corrected 13, drop 2, deferred_needs_model 2. No evidence grade was changed.

Notes on the file format: the compiler's per-entry `verification` object was removed and replaced by `verdict`. For the two deferred entries the `checks` values are `not_checked`, which is outside the enumerations requested for `coords`, `direction`, `citations` and `inclusion`; the alternative would have been to claim a check that was not done.

## Residual risk

Things a careful reviewer should still check by hand.

1. **Reference-is-notable sites and missing rows.** At rs1229984 (ADH1B), rs1815739 (ACTN3) and rs1426654 (SLC24A5) the GRCh37 reference is the effect allele, and at rs4481887 (asparagus) and rs6591536 (OR5A1) it is the minor allele. A site with no variant row read as homozygous reference yields "two copies of ADH1B*2" (rare in Europeans), "no alpha-actinin-3" or "probably smells asparagus". If a site was not covered or was filtered, that is the opposite of the truth for most users. Decision D1 covers this; the ADH1B entry in particular should not be shown from an assumed-reference call without its caveat.
2. **Mappability.** rs601338 (FUT2) and rs61729907 (OR7D4) have 22% and 27% of overlapping 100-mers matching a second location; rs10772420 (TAS2R19) sits in a segmental duplication. I did not inspect any genome's read data (out of scope). A geneticist should confirm that calls at these three sites have normal depth and genotype quality before trusting them, especially homozygous calls.
3. **Multi-allelic sites.** dbSNP lists further alternate alleles at most sites (for example rs713598 A,G,T; rs1229984 A,C,G; rs11803731 C,G,T). They are extremely rare, but a row with an unlisted ALT must make the trait undetermined, never be read as reference or as the panel ALT (decision D6 already says so).
4. **Papers checked at abstract level only** (list under "What could not be retrieved"). The abstracts support every claim attributed to them, but numbers the compiler took from full text of non-open papers were not re-read. Worth a manual look: Sturm 2008 (allele strand and the 78% figure are in the abstract; genotype-to-colour proportions are not), Macgregor 2009 (flush prevalence by genotype), Medland 2009 (allele table for rs11803731), Jaeger 2013 (allele table and cohort ancestry for rs6591536), Sulem 2007 (allele and odds ratio for rs12821256).
5. **TCHH is new and its numbers are by proxy.** The direction is secure (four lines of evidence), but the 27% / 45% / 50% straight-hair figures are for rs17646946 in 23andMe customers. A geneticist should confirm against Medland 2009's own genotype table and decide whether the proxy wording is acceptable.
6. **Quinine (TAS2R19) has thin replication**: one discovery cohort and one replication of 73 twins; the third paper may share subjects with the second. It meets the two-cohort rule only just.
7. **Borderline inclusions**: ALDH2 and ADH1B (alcohol; decision D8 accepts them), ACTN3 (not self-checkable), FUT2 (needs a saliva test to confirm; infection-related). These are judgement calls for the product owner, not data questions.
8. **Caveat lists mix user-facing statements with instructions to the product** (for example "Medical framing must be avoided", "Socially sensitive; present as an evolutionary story"). I left them as the compiler wrote them apart from the changes listed; someone should decide which are shown to users. The ADH1B caveat still mentions alcohol dependence qualitatively.
9. **Population lists are conservative.** `established_in` now contains only superpopulations for which I retrieved a study. TAS2R38, earwax, FUT2 and OR5A1 are functional variants that very probably behave the same elsewhere; users outside the list get the `outside_established_ancestry` caveat rather than a wrong answer. A geneticist may reasonably widen TAS2R38 to EAS and FUT2 to AFR and SAS after checking a study in each.
10. **Statements not sourced to a retrieved paper** remain in three caveats, as the compiler flagged: secondary lactase loss, tolerance developing in ALDH2 heterozygotes who drink, and hygiene/diet effects on body odour.
11. **Dropped caffeine entries** are factually correct. If the product later wants them, they can be reinstated as they stand, but the self-check questions cannot work.
12. **MC1R and ABO were not verified at all.** Nothing in this report should be read as support for their coordinates, rules or citations.
