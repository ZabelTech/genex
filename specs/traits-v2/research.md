# Fun-traits panel, round 2: research notes (candidates for independent verification)

Generated 2026-12-10. Companion data file: `panel.candidate.json` (`single`: 2 entries in the shipped trait schema; `models`: 5 multi-site models in the proposed model schema). Build GRCh37, plus strand throughout.

## 1. Summary

- **Models proposed: 5.**
  - ABO blood group (4 sites, one of them a 1-bp insertion). Grade A.
  - MC1R red hair (6 strong-R sites). Grade A.
  - Lactase persistence over 5 sites, which fixes the shipped trait's European-only limit. Grade A.
  - TAS2R38 three-SNP diplotype. Grade A; optional, low priority.
  - FUT2 secretor status with the East Asian weak allele. Grade A for status; optional, weak self-check.
- **Single SNPs proposed: 2, both borderline.**
  - Galaxolide musk anosmia, rs1453542. Grade B.
  - Photic sneeze, rs10427255. Grade B; **blocked until an allele-direction question is settled.**
- **Not included after review:** eye colour IrisPlex and hair colour HIrisPlex (section 5), and Rh(D) (section 6).
- **Exclusions:** 34 rows in section 8, including carried-over ones that were not searched again (marked).
- **Strongest candidates:** ABO and lactase-multi (textbook mechanisms, serology or biopsy validation).
- **Weakest:** photic sneeze (modest effect, direction to confirm) and Galaxolide (causal receptor unresolved, strongly linked to the shipped OR5A1 trait).

## 2. Method

- **Coordinates.** Every model and single-SNP site was checked against three sources:
  - Ensembl GRCh37 REST `variation/human/<rsid>`;
  - the reference base from Ensembl GRCh37 `/sequence/region`;
  - the dbSNP GRCh37 VCF by remote `bcftools view -r NC_...` (GCF_000001405.25), keeping the row whose ID is the rsID.
  
  All 27 sites agree: chromosome, position, REF and ALT set (`verify` table in section 9).
- **Amino acids and strand.** Ensembl GRCh37 VEP gave the amino acid for each plus-strand allele. Palindromic sites were resolved from the amino acid, or (lactase) from the position arithmetic plus the literature's minus-strand ancestral allele, never from the letters.
- **ABO naming.** On GRCh37 the primary ABO transcript is annotated `processed_transcript`, because the reference carries the O frameshift. Amino acids were therefore read from the HG79_PATCH coding transcript, and the plus-strand allele correspondence was confirmed on the primary assembly (`n.807C>A` for plus T at rs8176746).
- **Linkage.** Ensembl GRCh37 `/ld/human/pairwise` (1000 Genomes CEU, YRI and CHB).
- **Literature.** Every PMID cited in the JSON was retrieved with PubMed E-utilities in this session (`esummary`/`efetch`; tool name `trait_research`, no email), and the abstract was read. Full text was read through PMC `efetch db=pmc` where NCBI serves it: Lane 2018, Morgan 2018, Wang 2021, Chun 2019.
  - The Morgan 2018 Fig. 2 penetrance matrix was read from the publisher's figure image; the Supplementary Table 2 spreadsheet was not opened.
- **Helper agents.** Two helpers were used.
  - **Smell/taste search (Task B).** Its PMIDs were confirmed by me: 30899065, 29559738 and 36370695 retrieved; 35113854 and 38591752 retrieved earlier. Its full-text quotes were **not** re-read by me; they are marked in the entries.
  - **IrisPlex/HIrisPlex.** This run was **stopped early by Anthropic's safeguards**. Its partial findings are reported in section 5 as unverified. I did not redo that work.
- **Not searched again this round** (round-1 reasons carried over unchanged): sleep variants, mosquito attractiveness, pain and red hair, sprint/endurance beyond ACTN3, COMT and other popular-but-weak claims, chin/earlobe/widow's peak. They are marked "carried over" in section 8.

## 3. Models

### 3.1 ABO blood group (`abo_blood_group`): grade A, recommend include

**Sites (GRCh37 plus strand):**

| rsid | pos (chr9) | REF>ALT | literature (ABO is on the minus strand) | plus allele meaning |
|---|---|---|---|---|
| rs8176719 | 136132908 | T>TC (insertion) | c.261delG (O01/O02 frameshift) | **REF T = deleted, O sequence**; ALT TC = non-deleted chromosome |
| rs8176746 | 136131322 | G>T | c.796C>A, Leu266Met | T = B |
| rs8176747 | 136131315 | C>G (palindromic) | c.803G>C, Gly268Ala | G = B |
| rs41302905 | 136131316 | C>T | c.802G>A, Gly268Arg | T = O.02 (old names O2, O03): non-deleted but inactive |

**The indel.**
- Ensembl GRCh37 gives `9:136132909-136132908 -/C`, an insertion between 136132908 and 136132909.
- dbSNP SPDI gives `NC_000009.11:136132908::C`, which as a VCF record is `POS 136132908 REF T ALT TC`. The dbSNP GRCh37 VCF row reads exactly that.
- Flanking plus sequence 136132903-136132914 is `AGGGGT|ACCACG`. The inserted C sits between T and A and is not part of a repeat, so the left-aligned representation is unique.
- **The GRCh37 reference carries the O allele.** An O/O person has no row; A/O and B/O are `0/1 T>TC`; AA, AB and BB are `1/1`.
- 1000 Genomes frequency of the TC allele (Ensembl): EUR 0.395, AFR 0.294, EAS 0.380, SAS 0.401, AMR 0.232.

**Rule.**
- Inputs:
  - f = copies of TC at rs8176719;
  - b = copies of T at rs8176746;
  - b2 = copies of G at rs8176747;
  - o2 = copies of T at rs41302905.
- Indeterminate if b ≠ b2, or if b + o2 > f.
- Otherwise a = f − b − o2, and the phenotype is:
  - AB if a > 0 and b > 0;
  - A if only a > 0;
  - B if only b > 0;
  - O if neither.
- The full 27-row table is in the JSON.
- No phasing is needed. Each marker class identifies its own chromosome type, under the assumption that B and O.02 chromosomes do not carry c.261delG.
- **Assumption source.** Grunnet 1994 (PMID 7801614, abstract) describes O2 as typing "as B in nucleotide position 526 and as A in positions 703, 796, and 803 … The structural defect in the O2 allele appears to be an additional substitution at nucleotide position 802", and as "discordant to the proposed genetic model" (that is, not deleted).
  - I found no sentence stating in general that B alleles never carry 261delG.
  - Rare hybrid alleles exist (Yip 2002, PMID 12014997: "about half of the remaining alleles … can better be explained by intragenic recombination").

**What unphased genotypes can and cannot say.**
- Under the assumption, the six common genotypes (AA, AO, BB, BO, AB, OO) and the O.02 combinations are fully determined.
- AA and AO both report "A" (same group).
- What cannot be told: weak subgroups (A3, Ax, Bw), A1 versus A2, and the rare alleles below.

**Failure modes.**
1. **cis-AB.** cis-AB01 is the A102 sequence plus c.803G>C only; cis-AB02 is B-backbone without 796A (Chun 2019, PMID 30430772, full text Table 1). Both give b ≠ b2, so the rule returns **indeterminate**, which is the desired behaviour. cis-AB is "0.0354% (60/169,605)" of Koreans and rarer elsewhere (Chun 2019, full text).
2. **B(A) and other hybrids.** Some give b ≠ b2 (caught); others may be miscalled.
3. **Weak A and B subgroups** are called as plain A or B. Olsson 2001 (PMID 11532186) reviews these. Keller 2019 (PMID 31935331): its four discordances between two low-resolution assays "all involved group A versus A2 discrepancies".
4. **Missed indel call.** An A person whose TC insertion is not called becomes O. If a B marker is present, b > f catches it; for A nothing does.
5. **Other non-deletional O alleles** besides O.02 are called A. One example is c.804dupG, rs782782485, in a C7 run at 136131314-136131320 (Mobegi 2025, PMID 40564908); gnomAD frequency is about 0, so it is not included.
6. **Adjacent sites.** 136131315 and 136131316 could be merged into one MNV record by some callers. The current row classifier treats a multi-base REF as `unexpected_allele`, so the trait is not determined (safe).

**Expected accuracy against serology.** No published validation of exactly this unphased 4-site rule was found. The nearest evidence:
- **Grunnet 1994** (300 serotyped Danish donors, abstract): "In all cases A, B, and AB at least one allele of correctly predicted status was found. However, in O phenotype individuals, 11 out of 150 carried one allele discordant to the proposed genetic model" (O2, 3.7% allele frequency). Adding rs41302905 addresses that discordance.
- **Lane 2018** (PMID 29780001, bloodTyper, whole-genome sequencing):
  - 99.5%, then 99.8%, then 99.2% concordance across 38 red-cell antigens (ABO included) in 110 MedSeq and 200 INTERVAL genomes (abstract).
  - In the full text, the ABO discordances came from phasing: the initial algorithm "did not integrate/phase heterozygous A, B, and O nt changes", and there was an "Inability to integrate/phase two different O alleles (O*01.01 / O*02.01)". The rule above resolves exactly these by counting.
- **Wang 2021** (PMID 34202464, 1,008 serotyped Han Chinese): a 3-SNP model (rs8176719 plus two tag SNPs) reached "high accuracy (0.98)".
- **My estimate, not a published figure:** at least 97% in Europeans, limited mainly by subgroups and the indel call.

**Rh is excluded** (section 6).

- **Self-check:** blood group from a donor card or a pregnancy or hospital record.
- **Populations:** the mechanism is universal; validated in Danish, US/UK and Han Chinese samples.
- **Category:** none of the seven existing categories fits. Proposed new category `blood_group` (judgement call J3).
- **No-call behaviour:** any site no-call or with an unexpected allele means the trait is not determined; it is never defaulted to O. With no rows at all four sites on a WGS-like upload, the result is assumed O/O with the D1 caveat. O/O is about 37-56% common, so the D10 guard will not block it.

### 3.2 MC1R red hair (`red_hair_mc1r`): grade A, recommend include

**Sites.** MC1R is on the plus strand and every ALT is the variant amino acid (VEP; Ensembl, the reference base and dbSNP agree):

| rsid | chr16 pos | REF>ALT | change |
|---|---|---|---|
| rs1805006 | 89985918 | C>A | D84E |
| rs11547464 | 89986091 | G>A | R142H |
| rs1805007 | 89986117 | C>T | R151C |
| rs201326893 | 89986122 | C>A | Y152* |
| rs1805008 | 89986144 | C>T | R160W |
| rs1805009 | 89986546 | G>C | D294H (palindromic; VEP Gac/Cac) |

All six are classed "Strong-R" in Morgan 2018 Table 2.

**Low-penetrance 'r' alleles are not counted.** These are V60L rs1805005, V92M rs2228479 and R163Q rs885479, plus I155T rs1110400, which Morgan classes as weak-r.
- In UK Biobank, an R paired with an r gave red hair in only 1-8%: R151C/R163Q 2%, R160W/R163Q 2%, V60L/R151C 8% (Morgan 2018 Fig. 2). So r alleles do not change the call.
- The upstream rs3212379 (Strong-R in Morgan 2018, a single study) and the indels N29insA (rs312262906) and 537insC/I182Hfs (rs555179612) are not included.

**Rule.**
- R = total ALT copies over the six sites. Outcomes: 0 → no_R; 1 → one_R; ≥2 → two_R.
- **Compound-heterozygote assumption:** two R alleles at different sites are assumed to be in trans.
  - Error direction: if they are in cis, the person is a single-R carrier and the rule **over-calls** red hair.
  - No published frequency of cis R pairs was found. Each R allele has frequency 0.06 or below in Europeans, so cis pairs are expected to be rare. This is unquantified.

**Penetrance** (UK Biobank, % with red hair; read from the Morgan 2018 Fig. 2 image):

| genotype | % red hair |
|---|---|
| D294H/D294H | 89 |
| R151C/D294H | 77 |
| R142H/R142H | 77 |
| R151C/R151C | 74 |
| R151C/R160W | 54 |
| D84E/R151C | 52 |
| R160W/D294H | 50 |
| R160W/R160W | 35 |
| D84E/D84E | 19 |

- Morgan 2018 full text: "93% of individuals with red hair carry two MC1R variants, these make up only 15% of people who carry two MC1R variants". That counts any variants including r, so it is not the R/R penetrance. It also says "only 6.3% carry a single allele" (of red-haired people).
- Duffy 2004 (abstract): R OR = 63.3; "Red-haired individuals are predominantly seen in the R/R and R/r groups with 67.1 and 10.8%". The round-1 ambiguity remains; this figure is not used in the outcome text.
- No numeric single-R penetrance was found, so the one_R sentence says only "uncommon".

**Claims that hold for one R allele.**
- Freckling: "Carriers of one or two MC1R gene variants had a 3- and 11-fold increased risk of developing ephelides" (Bastiaens 2001, PMID 11487574, abstract). This counts any variant, not only R.
- Tanning: "Heterozygotes were intermediate between wild-type individuals and those with two variant alleles" for the degree of tanning (Healy 2000, PMID 10744096, abstract).
- Several traits: "evidence for a heterozygote effect on beard hair colour, skin type and freckling" (Flanagan 2000, PMID 11030758, abstract).

**Further evidence.**
- Valverde 1995 (7581459) discovery.
- Flanagan 2000 (11030758): "red hair is usually inherited as a recessive characteristic with the R151C, R160W, D294H, R142H, 86insA and 537insC alleles".
- Beaumont 2007 (17616515): functional loss and dominant-negative effects.

**Notes.**
- **Caveat on framing:** MC1R is a skin-cancer risk gene. The text stays on hair, freckles and tanning (as decision D8 does for alcohol).
- **No-call behaviour:** a missing call at a site makes the trait not determined unless the called sites already give R ≥ 2. The reference is the non-R allele at all six sites, so D10 never blocks.

### 3.3 Lactase persistence over five sites (`lactase_persistence_multi`): grade A, recommend include (replaces the shipped single-SNP entry)

**Sites.** LCT/MCM6 is on the minus strand; plus pos = 136608646 + (|offset| − 13910):

| rsid | pos (chr2) | plus REF>ALT | literature allele |
|---|---|---|---|
| rs4988235 | 136608646 | G>A | -13910*T |
| rs41525747 | 136608643 | G>C (palindromic) | -13907*G |
| rs41380347 | 136608651 | A>C | -13915*G |
| rs869051967 | 136608745 | A>C | -14009*G |
| rs145946881 | 136608746 | C>G (palindromic) | -14010*C |

All five agree in Ensembl, the reference base and dbSNP. The plus REF is in every case the complement of the literature's ancestral minus-strand allele.

**Rule.** Any persistence allele (n ≥ 1) means persistent. Dominant, so no phasing is needed.

**Evidence** (abstracts):
- Tishkoff 2007 (17159977): "470 Tanzanians, Kenyans and Sudanese … three SNPs (G/C-14010, T/G-13915 and C/G-13907) … derived alleles that significantly enhance transcription".
- Ranciaro 2014 (24630847): "confirmed the association between the LP trait and three common variants in intron 13 (C-14010, G-13907, and G-13915)" in 513 eastern Africans. This is the same research group as Tishkoff 2007, so sample overlap is possible.
- Jones 2013 (23993196): an independent group, "lactose-tolerance-tested Ethiopian cohort of more than 350"; "-14009T>G … significantly associated with lactose-digester status, and in vitro functional tests confirm".
- Imtiaz 2007 (17911653): Saudi biopsies, "highly significant correlation between lactase activity and the T/G-13915 genotypes".
- Liebert 2017 (29063188) lists all five as "independent functional single nucleotide variants".
- Enattah 2008 (18179885): -13915G acts as a compound allele with -3712C ("both SNPs … are required for the enhancer effect"). It is cited in a caveat.
- **-14009*G** has one association cohort (Jones 2013) plus function. It is the thinnest of the five but is supported by function.

**Notes.**
- **Populations:** EUR and AFR (East African pastoralists, not all of Africa). Middle East has no code (judgement call J4).
- **Reference frequencies:** the four African/Arabian alleles are near 0 in 1000 Genomes and gnomAD (gnomAD `mid` −14009C 0.0068), so they cannot be sanity-checked by frequency.
- **No-call behaviour:** see the JSON. It is ancestry-dependent for the four rare sites (judgement call J5).

### 3.4 TAS2R38 diplotype (`bitter_taste_tas2r38_diplotype`): grade A, optional and low priority

**Sites.** TAS2R38 is on the minus strand; VEP amino acids:
- rs713598 chr7:141673345 C>G: plus G = Pro49.
- rs1726866 chr7:141672705 G>A: plus **REF G = Ala262**, A = Val262.
- rs10246939 chr7:141672604 T>C: plus REF T = Ile296, C = Val296.

**The GRCh37 reference haplotype is AAI, not AVI.** A missing row at rs1726866 therefore means Ala/Ala. This trap needs a fixture test.

**Rule.** Count Pro49, Ala262 and Val296 copies. Match the count triple to pairs of the six known haplotypes (PAV, AVI, AAV, AAI, PAI, PVI; Boxer 2015 frequencies 42.3 / 53.1 / 2.5 / 1.2 / 0.8 / 0.1%). The 27-row table is generated in the JSON.
- Two triples have alternative pairs with a different outcome:
  - (1,1,1): PAV/AVI against AAV/PVI, prior odds about 1,800:1.
  - (1,2,1): PAV/AAI against AAV/PAI, about 25:1.
  
  The frequent pair is taken.
- Nine triples fit no pair and give "unusual".

**Outcomes:** strong_taster, taster, non_taster, intermediate, unusual.

**Evidence:**
- Kim 2003 (12595690): five haplotypes "completely explain the bimodal distribution".
- Bufe 2005 (15723792): "five different haplotypes … code for operatively distinct receptors".
- Boxer 2015 (26405625): "AAI, AAV, and PAI haplotypes present intermediate taste sensitivity" (97 people). This is the only study for the intermediate claim; that claim alone would be grade B.
- Campbell 2012 (22130969): intermediate haplotypes are frequent in Africa.

**Worth upgrading?** Only marginally in Europeans: about 4.6% of haplotypes are not PAV or AVI. LD: rs713598-rs1726866 r² 0.83 in CEU, 0.39 in YRI, 1.0 in CHB. The benefit is larger in African ancestry, but Campbell 2012 also reports many rare additional variants there.

**Recommendation:** adopt only if the model engine is built anyway for ABO and MC1R. Otherwise keep the shipped single SNP.

### 3.5 FUT2 secretor status with the East Asian allele (`secretor_status_fut2_multi`): grade A for status, optional

**Sites:**
- rs601338 chr19:49206674 G>A: stop W154* (literature W143X).
- rs1047781 chr19:49206631 A>T: Ile140Phe on ENST00000425340, which is Ile129Phe / A385T in the literature. 1000G T: EAS 0.44, EUR 0, AFR 0.

**Rule:**
- two null alleles → non-secretor;
- null + weak = 2 (with weak ≥ 1) → weak or non-secretor;
- more than 2 → indeterminate;
- otherwise secretor.

**Trans assumption for null/weak.** If the two are in cis the person is a normal secretor, so the rule under-calls secretor status. They are rarely on one chromosome because they come from different populations.

**Evidence:**
- Kudo 1996 (8621666, abstract): in 226 Japanese, "40 having a Le(a+b-) phenotype and 5 having a Le(a-b-) nonsecretor phenotype were homozygous for sej/sej, whereas 149 having a Le(a-b+) phenotype and 32 having a Le(a-b-)-secretor phenotype possessed at least one Se1 or Se2".
- Henry 1996 (8981090): the same A385T allele gives "weak, but detectable" enzyme activity and the partial-secretor phenotype in Polynesians. Hence the label "weak or non-secretor".
- Ferrer-Admetlla 2009 (19487333): a recent variant spreading in East Asia.

**Weakness: the self-check.** The shipped norovirus question fits only the European non_secretor outcome. No norovirus claim was verified for the East Asian weak allele, and the outcome text makes none.

**Recommendation:** optional. A cheaper alternative is to keep the shipped single SNP, which already carries the rs1047781 caveat.

## 4. Single-SNP candidates (shipped schema)

### 4.1 Galaxolide musk (`galaxolide_musk_or4d6`, rs1453542): grade B, judgement call J6

**Site.** chr11:59224885 G>C, palindromic. VEP: OR4D6 is on the plus strand, aGt/aCt, so plus C = Thr151. Ensembl, the reference base and dbSNP (ALT A,C) agree. 1000G C: EUR 0.28, EAS 0.17, AFR 0.05.

**Evidence** (helper, from Li 2022 full text; not re-read by me):
- Han Chinese discovery, n = 1,000: P < 3.0e-25.
- Independent New York validation, n = 364: P < 1.02e-5.
- 13.3% and 7.5% of variance explained.
- "With few exceptions, participants homozygous for the OR4D6 variant are unable to smell Galaxolide".

**Causal gene unresolved.**
- Li 2022: "None of the ORs in the associated LD-block … responded to Galaxolide".
- Yoshikawa 2022 (36370695, abstract, checked by me): "the clarified functional variation of OR5A2 accounts for the reported association".
- Emter 2024 (38591752, abstract, checked by me), on an independent panel: OR5A2 P172L homozygotes have "around 40-60-fold higher sensory detection threshold".

**Concerns.**
- In Europeans the variant is in strong LD with the shipped OR5A1 rs6591536 (r² 0.90 CEU, per the helper; not rechecked by me). So it adds little independent information there.
- The self-check is weak: a "clean laundry" musk.

**Recommendation:** include only if the product wants a second smell trait; it is honest but partly redundant.

### 4.2 Photic sneeze (`photic_sneeze`, rs10427255): grade B, blocked pending direction check

**Site.** chr2:146125523 C>T, intergenic. Ensembl, the reference base and dbSNP agree.

**What changed since round 1**, when this was excluded as single-cohort: an independent genome-wide replication. Wang 2019 (30899065, abstract, checked): 3,417 Chinese, "reproducibly identified both a replicative rs10427255", OR 1.68 (1.50-1.88). Sasayama 2018 (29559738, abstract, checked): 11,409 Japanese, "evidence supporting the two additional SNPs on 2q22.3".

**Direction.**
- Eriksson 2010 full text (per the helper, not re-read by me): sneezers CC 40.1% against TT 27.6%. So plus C, the GRCh37 REF, is the risk allele; the outcomes follow this.
- **Open:** the helper reports that Wang 2019 names T as its risk/minor allele with MAF 0.44, while 1000G EAS has C = 0.44. C/T is not palindromic, so this cannot be a strand flip; it is probably a labelling error, but that is unconfirmed.
- **Do not ship until a verifier reads Wang 2019 Table 1/2 and Eriksson 2010 Table 9.**

**Effect:** modest (about 28% to 40%); whether that is "individually noticeable" is judgement call J7.

## 5. Eye colour (IrisPlex) and hair colour (HIrisPlex): recommend do not include (judgement call J8)

**Status of this research.** The helper assigned to this question was **stopped part-way by Anthropic's safeguards**. Everything below is its partial report, **not verified by me**. The PMIDs below were reported as checked by the helper but not by me: 19278628, 20457092, 21813346, 22917817, 24528593, 29753263, 30884346, 23986280, 35946314, 31762634.

**Coefficients.**
- Walsh 2013 (HIrisPlex) Table 3 reportedly gives only one-vs-rest betas without intercepts.
- The working multinomial parameters were distributed as an Excel macro in a supplement, which was not obtained.
- The Erasmus MC webtool was refit on larger data, and its page says "prediction values may differ from IrisPlex or HIrisPlex Excel prediction values previously published".
- Current parameters were not found published.

**Licence and terms.**
- The webtool footer reportedly reads "All Rights Reserved. No part of this website or manual may be reproduced without consent. Part of the knowledge used is protected by the European patent EP2195448".
- Walsh 2013 is reportedly CC BY-NC-ND.
- No explicit terms for commercial or non-forensic use were found. **Unresolved; needs legal review, not cleared.**

**Accuracy** (reported):
- Webtool eye AUC: blue 0.939, intermediate 0.735, brown 0.946. Intermediate sensitivity is "0.001 +/- 0.003", so green/hazel is effectively never predicted.
- Hair AUC: blond 0.80, brown 0.72, red 0.92, black 0.83.
- Many "undefined" hair predictions at the 0.7 threshold (58.8%, Walsh 2013 Table 4).
- Intermediate eyes failed in Italian, Slovenian and Argentine studies.

**Simple rule.**
- rs12913832 alone reportedly gives AUC 0.877 (blue) and 0.899 (brown), against about 0.94-0.95 for the full model.
- The shipped HERC2 trait already captures most of the signal.
- An OCA2 rs1800407 refinement for green/hazel was not researched (helper stopped).

**Recommendation.** Do not ship the multinomial models: there are no usable published parameters, the licence is unclear, and they fail on the intermediate category. Keep HERC2 alone. For hair:
- red is covered by the MC1R model (3.2);
- blond by the shipped KITLG and SLC45A2 entries.

## 6. Rh(D): exclude (not callable from SNV/indel rows)

- Wagner 2000 (10845894, abstract): "In whites, a cde haplotype with a deletion of the whole RHD gene occurs with a frequency of approximately 40%."
- Gleadall 2020 (32750130; full-text quote via WebFetch): "the most common reason for the D-negative phenotype in Europeans is deletion of the entire RHD gene"; the array detects it by "RHD copy number".
- Lane 2018 (full text): bloodTyper determines RHD zygosity from read depth, "Copy Number RHD = Average Coverage RHD / Average Coverage RHCE ∗ 2".

So RhD status needs read-depth or copy-number data, which the genome database (variant rows only) does not hold. **Exclude**; revisit only if a coverage track or CNV calls are ingested.

## 7. Proposed model schema (and why)

The shipped schema is one SNV with `hom_ref`/`het`/`hom_alt`. Models need more. Proposal: a separate top-level `models` list, so the v1 trait loader and its tests are untouched, with `schema_version` 2.

```
{ id, title (<=80), category, gene?,
  sites: [ {rsid, chrom, pos, ref, alt, strand:"+", role, type?: "snv"|"insertion"|"deletion"} ],
  rule: { type: "allele_count" | "any_allele" | "count_table",
          inputs: <named allele counts, one per site or site group>,
          pre_checks?: [...],          // consistency checks -> "indeterminate"
          table: [ {<count or range per input>, outcome} ]   // exhaustive; unmatched -> indeterminate
        },
  outcomes: { <key>: {label <=40, sentence <=220 ending "."} },   // must include every outcome in table
  self_check (<=160, "?"), evidence {grade, basis, pmids}, populations, caveats,
  no_call_behaviour (text; per-model, see below), curator_note? }
```

**Why this shape.**
1. **Deterministic and data-only.** Each model's rule is a lookup table over per-site ALT-allele counts, with no expressions to evaluate. This keeps the "no rule engine" spirit of D4: the engine is one generic count-and-lookup function.
2. **Every count reuses v1 machinery.** Each site's count is produced by the existing per-site genotype determination (`_determine_genotype` cases 1-3, D1 and D10). One extension is needed: a site of `type: "insertion"` must match its exact anchored REF/ALT. Today `_classify_site_row` returns `ignore` for anchored indels, which would read every A/B person as O.
3. **Exhaustive by construction.** An unmatched count combination gives `indeterminate`, a real outcome shown to the user, never a silent fallback. This follows the spirit of D6.
4. **No-call policy is per model.** A single rule cannot fit all five: MC1R can still report two_R from partial data, but ABO must never default to O. The schema keeps a text field, and the implementer turns it into one of three enumerated policies:
   - `all_required`: any no-call → not determined;
   - `monotone`: the outcome stands if the missing sites cannot change it;
   - `fallback_single`: use the shipped single-SNP outcome.
5. **Assumed reference.** Whether to assume reference for a whole model (all sites missing, WGS-like) is decided site by site under D1 and D10. ABO, MC1R and lactase all have a reference that is the common or non-notable allele, except ABO's O allele, which is still common.

**Loader constraints to carry over:**
- a site may appear in a model and in a single entry only if the single is retired (lactase, TAS2R38, FUT2 replace their singles);
- `chrom` stays 1-22, since chrX is out of scope (AR/EDA2R rs6152, section 8);
- the category list needs `blood_group` if ABO ships.

## 8. Exclusions

| Candidate | Reason |
|---|---|
| Eye colour IrisPlex (6-SNP multinomial) | Usable parameters not published (refit webtool, Excel supplement); unclear licence (copyright notice, EP2195448, CC BY-NC-ND); intermediate category essentially never predicted. HERC2 single already ships. Partial, unverified research (helper stopped by safeguards). |
| Hair colour HIrisPlex | Same parameter and licence problems; many "undefined" predictions; red covered by the MC1R model, blond by KITLG/SLC45A2. |
| Rh(D) | Mainly a whole-gene RHD deletion; needs read depth or copy number, not variant rows (Wagner 2000; Gleadall 2020; Lane 2018). |
| CCR5-Δ32 (rs333) | Outcome is "HIV-1 resistance when homozygous", an infectious-disease claim outside the panel's non-medical tone, and no everyday self-check. The 32-bp deletion is shorter than a read and usually callable by modern indel callers, but representation varies; callability was not tested here. |
| Duffy-null (rs2814778, chr1:159174683 T>C, C = null; 1000G C AFR 0.96, EUR 0.006) | Not self-checkable without a blood test; its effects are malaria resistance and a neutrophil-count difference with clinical relevance (medical); almost entirely predicted by ancestry, so it tells the user nothing ancestry does not. |
| ALDH2 + ADH1B combined model | Both ship as singles; a joint outcome adds no new self-checkable claim and moves toward drinking-behaviour statistics (D8). |
| Male-pattern baldness AR/EDA2R (rs6152, chrX:66765627) | X-linked (hemizygous in men; loader is autosomes only), polygenic, appearance-health crossover. Unchanged from round 1. |
| ABO A2 typing (rs1053878 c.467C>T, rs56392308/rs8176750 c.1061delC in a GGG run) | Not needed: A2 is group A; c.467T is also on Asian A1 alleles; the deletion is in a homopolymer. |
| ABO rs782782485 (c.804dupG) | O allele near 0 in gnomAD; in a C7 homopolymer overlapping the B/O.02 sites. |
| MC1R r alleles (V60L, V92M, R163Q) and I155T as counted alleles | R/r gives red hair in only 1-8% in UK Biobank (Morgan 2018 Fig. 2). |
| MC1R rs3212379 (upstream) and frameshift indels (N29insA, 537insC) | Upstream: one study. Indels: possible later, but left out to keep the MC1R model SNV-only. |
| OR5AN1 musk/muscone (rs7941190, L289F) | Not genome-wide significant; no association with intensity in 530 New Yorkers; P = 0.0027 in 54 Japanese, confounded by OR5A1 (Sato-Akuhara 2023, per helper). Not in Trimmer 2019. |
| OR11H7P isovaleric acid | Menashe 2007 only; Trimmer 2019 could not test it ("Poor genotyping frequency", per helper). |
| OR10G4 guaiacol | Trimmer 2019 "previously identified using this dataset" (same cohort as Mainland 2014); genotype concordance "<85%" (per helper). |
| OR2J3 cis-3-hexen-1-ol | Not replicated in Trimmer 2019; only nominal (P < 0.02) in Li 2022 discovery, not validation (per helper). Round-1 exclusion stands. |
| OR6A2 coriander (rs72921001) | No independent genotype-phenotype replication since Eriksson 2012 (per helper). |
| OR51B2 body odour (3-methyl-2-hexenoic acid) | Replicated in Li 2022 but 4% of variance; no practical self-check (per helper). |
| TAS2R31 saccharin/acesulfame-K | Small studies (n = 60, 108, 82); no new replication (per helper). |
| TAS2R16 salicin | Single follow-up (n = 296); no everyday self-check. |
| CA6 rs2274333 (gustin) | Both papers from one group; PROP bitterness "mostly due to TAS2R38" (per helper). |
| Monobrow (PAX3) | Not replicated: a 23andMe study of 69,284 found other loci (per a review cited by the helper); Pakistani pilot negative. |
| Hair greying (IRF4 rs12203592) | **New:** replicated in 849 Poles (Pośpiech 2020, PMID 32758128, per helper), but effect "~1%", and the same SNP already ships as the freckles trait (duplicate site). |
| Motion sickness | No independent replication of Hromatka 2015 (PMID 25628336) found (per helper). |
| Coffee/caffeine (CYP1A2 rs2472297, AHR rs4410790) | Data correct, but 0.14-0.2 cups/day per allele, under 1% of variance, not self-checkable (round-1 verifier). No new evidence searched. |
| CYP1A2 rs762551 "fast/slow metaboliser" | Carried over: not genome-wide significant; no breath-test association. |
| Tanning response as a separate trait | Covered by IRF4 (shipped) and the MC1R model (Healy 2000 tanning claim). |
| Norovirus resistance beyond FUT2 | No separate variant proposed; FUT2 model (3.5) covers the East Asian allele. No further search. |
| Short sleep DEC2/BHLHE41, ADRB1; PER3 | Carried over (not re-searched): rare familial variants; PER3 VNTR not callable and weak. |
| Mosquito attractiveness | Carried over (not re-searched): no replicated genome-wide variant. |
| Pain sensitivity / anaesthetic need with red hair | Carried over (not re-searched): small studies; medical. |
| Sprint/endurance beyond ACTN3 (ACE I/D, others) | Carried over (not re-searched): ACE I/D is a 287-bp Alu; others weak. |
| "Warrior/worrier" COMT, MAOA, OXTR, BDNF | Carried over (not re-searched): failed replication, repeats, psychiatric framing. |
| Chin dimple, earlobe attachment, widow's peak, tongue rolling, hitchhiker's thumb | Classroom myths: not single-gene. Carried over (not re-searched this round). |
| Lewis blood group (FUT3) | Not self-checkable; not researched further. |

## 9. Verification status

**Coordinates.** All agree across Ensembl GRCh37, the Ensembl reference base and the dbSNP GRCh37 VCF:

| rsid | chr:pos | REF | ALT (dbSNP) |
|---|---|---|---|
| rs8176719 | 9:136132908 | T | TC |
| rs8176746 | 9:136131322 | G | A,C,T |
| rs8176747 | 9:136131315 | C | A,G,T |
| rs41302905 | 9:136131316 | C | G,T |
| rs1805006 | 16:89985918 | C | A,G |
| rs11547464 | 16:89986091 | G | A |
| rs1805007 | 16:89986117 | C | A,G,T |
| rs201326893 | 16:89986122 | C | A |
| rs1805008 | 16:89986144 | C | A,T |
| rs1805009 | 16:89986546 | G | A,C,T |
| rs4988235 | 2:136608646 | G | A,C,T |
| rs41525747 | 2:136608643 | G | C |
| rs41380347 | 2:136608651 | A | C,G,T |
| rs869051967 | 2:136608745 | A | C |
| rs145946881 | 2:136608746 | C | G,T |
| rs713598 | 7:141673345 | C | A,G,T |
| rs1726866 | 7:141672705 | G | A,C,T |
| rs10246939 | 7:141672604 | T | C |
| rs601338 | 19:49206674 | G | A |
| rs1047781 | 19:49206631 | A | C,T |
| rs1453542 | 11:59224885 | G | A,C |
| rs10427255 | 2:146125523 | C | T |

Several sites list extra ALT alleles in dbSNP. Only the ALT named in the JSON counts; any other ALT makes the site an unexpected allele.

## 10. Unverified items

1. All IrisPlex/HIrisPlex facts and PMIDs in section 5 (helper stopped by safeguards; not checked by me).
2. Full-text quotes in 4.1, 4.2 and the "per helper" exclusion rows (Li 2022, Trimmer 2019, Sato-Akuhara 2023, Eriksson 2010 Table 9, Pośpiech 2020, Wang 2019 allele labels). PMIDs 30899065, 29559738, 36370695, 35113854 and 38591752 were confirmed by me; 32758128, 25628336, 21672920, 23599216, 27966661, 24177185, 24040192, 25447475 and 35994154 were not.
3. OR4D6 rs1453542 LD with OR5A1 rs6591536 (r² 0.90 CEU), reported by the helper and not rechecked.
4. The photic-sneeze direction in Wang 2019 (4.2).
5. Morgan 2018 penetrance numbers were read from the figure image, not the supplementary table.
6. Frequency of cis R/R pairs in MC1R, and of cis null/weak pairs in FUT2: no source found.
7. The ABO assumption "B alleles do not carry 261delG" is supported for O.02 by Grunnet 1994, but no general statement was found. The "at least 97%" accuracy figure in 3.1 is my estimate, not a published number.
8. Ranciaro 2014 and Tishkoff 2007 may share subjects (same group). Lactase replication independence for -14010/-13915/-13907 rests on Jones 2013 and Imtiaz 2007.

## 11. Judgement calls (with recommendation)

- **J1. Ship ABO at all?** D4 said a wrong blood group is worse than a missing one. The rule routes every inconsistent pattern to "indeterminate", labels everything "predicted", and forbids medical use.
  - Residual risk: a missed indel call (A → O) and weak subgroups.
  - **Recommend include,** with the indel site matched exactly and a fixture test for the "no row = O" path.
- **J2. Model schema as a separate `models` list (schema_version 2) instead of generalising the trait entry.** **Recommend** the separate list: v1 tests and the loader stay intact.
- **J3. New category `blood_group`** for ABO. The alternative is `immunity`, which is misleading. **Recommend** the new category.
- **J4. Lactase populations.** There is no code for the Middle East. **Recommend** `["AFR","EUR"]` with the note. Users of Middle Eastern ancestry get `outside_established_ancestry`, which is acceptable.
- **J5. Lactase no-call at the rare sites.** **Recommend** the ancestry-dependent rule in the JSON. The simpler alternative, "any no-call → not determined", would hide the trait from Europeans for sites irrelevant to them.
- **J6. Galaxolide musk.** It is honest grade B but partly redundant with the shipped OR5A1 trait in Europeans, and the causal gene is unresolved. **Recommend** not shipping now; keep it as a candidate.
- **J7. Photic sneeze.** Replication is now met; the effect is modest but the self-check is excellent. **Recommend** shipping only after the direction check (4.2) passes.
- **J8. Eye/hair colour models.** **Recommend** not including (section 5), and noting that the research was incomplete.
- **J9. TAS2R38 and FUT2 upgrades.** **Recommend** adopting only if the model engine is built for ABO and MC1R. On their own they do not justify the engine.
- **J10. MC1R "two_R" label "Red hair possible or likely".** The range is 19-89% by pair. A per-pair sentence would be more precise but needs 21 sentences. **Recommend** the single sentence with the range, keeping the per-pair figures in the caveats.
