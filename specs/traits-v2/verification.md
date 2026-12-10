# Traits v2: independent verification of the candidate panel

Verified 2026-12-10 against `panel.candidate.json` and `research.md`. Machine-readable result: `panel.verified.json`.

## Result

Six of the seven candidates can ship once corrected, and one is held. None is kept unchanged.

The correction that matters most is in ABO. The rule assumes that the two B markers never sit on a chromosome carrying the O deletion. That is true in European, East Asian and admixed American reference samples, and false in African-ancestry samples, where about 3% of chromosomes carry both. The candidate listed African ancestry as established and said every unusual pattern is routed to "indeterminate"; in fact 1.2% of African-ancestry reference samples would be told "B" when their haplotypes say A. ABO should ship only with an ancestry gate and the other conditions listed under J1.

The photic-sneeze direction, which blocked that trait, is resolved: the risk allele is plus-strand C (the reference) in both studies, and the conflict comes from swapped allele letters in one paper's table.

| Candidate | Verdict | Main reason |
|---|---|---|
| `abo_blood_group` | keep_corrected, with ship conditions | Coordinates and table are right. The main assumption fails in African ancestry; gate added, populations cut to EAS and EUR, sentences given a not-a-blood-test line, evidence text corrected. |
| `red_hair_mc1r` | keep_corrected | Sites and penetrance figures confirmed from the supplementary table. Wording of the two-variant outcome tightened; I155T caveat corrected. |
| `lactase_persistence_multi` | keep_corrected | Sites and directions confirmed. One citation over-stated; AFR removed from populations; no-call rule simplified. |
| `bitter_taste_tas2r38_diplotype` | keep_corrected, optional | Table reproduced and tested on phased data. Three rows had no data behind them; a guard is needed for the all-reference case. |
| `secretor_status_fut2_multi` | keep_corrected, optional | Sites, table and trans assumption confirmed. Benefit is confined to East Asian ancestry. |
| `photic_sneeze` | keep_corrected | Direction resolved (risk = C = reference). Labels softened; EAS removed from populations until confirmed. |
| `galaxolide_musk_or4d6` | hold | Data are right, but the causal receptor is unresolved, the marker nearly duplicates a shipped trait in Europeans, and the self-check does not work. |

Counts: keep 0, keep_corrected 6, hold 1, drop 0.

## Method

- **Coordinates and reference bases.** All 22 sites were looked up in Ensembl GRCh37 (variation and sequence endpoints) and in UCSC hg19; the 21-base windows agree. The four ABO sites and three TAS2R38 sites also match the rows in the 1000 Genomes phase 3 VCF.
- **Amino acids and strand.** Ensembl VEP on GRCh37 for MC1R, TAS2R38, FUT2 and OR4D6. For ABO the GRCh37 reference transcript is non-coding (the reference is the O allele), so codons were checked by reverse-complementing the reference sequence.
- **Rule tables.** Each table was enumerated by script over every genotype combination. The ABO, TAS2R38 and FUT2 rules were then run on real genotypes: 1000 Genomes phase 3 (2,504 samples, GRCh37) and, for ABO, also the 2022 high-coverage 1000 Genomes panel (GRCh38, unrelated samples). The rule's answer from unphased counts was compared with the answer from the phased haplotypes.
- **Citations.** All 49 PMIDs cited in the candidate file and the research file exist and belong to the papers named. Full text was read for Eriksson 2010, Wang 2019, Li 2022, Morgan 2018 (with supplement), Boxer 2015, Lane 2018, Lang 2016, Chun 2019, Wang 2021 and Tishkoff 2007. The rest were checked against their PubMed abstracts.
- **Linkage.** Ensembl LD endpoint on 1000 Genomes populations.

No personal or genome data was sent anywhere. Only the two output files were written.

## Per-candidate findings

### ABO blood group

**Confirmed**

- rs8176719 is `9 136132908 T TC`. The plus strand reads `AAGGGG T ACCACG`; the inserted C sits between T and A, so the left-aligned record is unique. The reference carries the deletion (the O allele), in GRCh37 and in GRCh38. Both 1000 Genomes call sets write the row this way.
- rs8176746 `136131322 G>T` is c.796C>A (Leu266Met); rs8176747 `136131315 C>G` is c.803G>C (Gly268Ala); rs41302905 `136131316 C>T` is c.802G>A (Gly268Arg, the O.02 allele).
- The 27-row table matches its formula in every row.
- In EUR (525 samples), EAS (512) and AMR (353) the rule's answer equals the phased-haplotype answer in every sample, with no "indeterminate". Predicted frequencies are plausible (EUR: A 42%, O 42%, B 10%, AB 6%).
- The O.02 marker always sits on a non-deleted chromosome without B markers, as assumed.

**Wrong or over-stated**

1. *B markers on a deleted chromosome.* In the high-coverage panel 43 of 1,372 African-ancestry chromosomes (3.1%) carry c.261delG together with both B markers: ESN 5.7%, YRI 4.6%, MSL 3.4%, ACB 2.6%, GWD 2.1%, ASW 1.6%, LWK 1.0%. The count is 0 of 2,780 in EUR, EAS and AMR, and 2 of 1,028 in SAS. Phase 3 shows the same picture, and Ensembl reports D' = 0.60 between the two sites in YRI against 1.0 elsewhere. Applied to the 686 African-ancestry samples, the candidate rule returns "indeterminate" for 34 (5.0%) and "B" for 8 (1.2%) whose haplotypes are A plus this B-like O allele. That is about 6% of the "B" calls in that group. Lane 2018 describes one such person (serologically O, homozygous deletion, heterozygous B changes).
2. *cis-AB.* The pre-check catches cis-AB01, 02, 04, 05, 08 and 09. cis-AB03, 06 and 07 carry both B markers and look like plain B (Chun 2019, Table 1). They are very rare; their frequency was not found.
3. *Evidence text.* Wang 2021's 0.98 is an in-sample regression on rs8176719, rs635634 and rs7030248, not a test of this rule. The "at least 97%" figure is the researcher's own estimate. No published validation of this exact rule was found.
4. *Outcome sentences.* None carried a not-a-blood-test warning, and the O sentence said "both your copies carry a known O change", although an O result is the absence of variant rows.
5. *Populations.* AFR, AMR and SAS were listed without a serology study behind them.

**Changed**

- Ancestry gate: for AFR or unknown ancestry the pattern (insertion 1, B markers 1 and 1, O.02 0) returns "indeterminate".
- Populations are now EAS and EUR.
- Every blood-group sentence ends with "This is a prediction, not a blood test: never use it for transfusion or any medical decision." The title says "predicted, not a blood test".
- Evidence basis now cites what exists: Mizuno 2004 (1,132 of 1,134 Japanese concordant, PCR genotyping), Lang 2016 (451 of 453 Germans concordant, exon 6 and 7 sequencing; both misses were weak-A alleles typed as O), Lane 2018 (98% of 90 and 100% of 200, whole-genome typing with a similar decision tree). Grade A is kept for the mechanism; the accuracy evidence is indirect.
- Caveats now cover a missed insertion call, weak A typed as O, African ancestry, and trace A activity with O.02 (Seltsam 2005, Wagner 2005, Yazer 2008).
- Any multi-base row overlapping a site is "not determined". Today `_classify_site_row` would ignore such a row and could hide a variant.

**Observed, no change needed.** Phase 3 lists a 5.8 kb deletion across all four sites (17 of 1,322 African-ancestry chromosomes). Carriers show the other chromosome's alleles as homozygous, which gives the right group if the deleted copy is inactive. This was not checked against serology.

### MC1R red hair

**Confirmed**

- Six sites and amino acids: D84E, R142H, R151C, Y152*, R160W, D294H. All six are "Strong-R" in Morgan 2018 Table 2.
- Penetrance, from Morgan 2018 Supplementary Table 2 (red-haired / total per pair). The table is an image in the supplement and was read by eye from the extracted image.

| Pair | Red / total | Share |
|---|---|---|
| D294H / D294H | 143 / 161 | 89% |
| R151C / D294H | 1,435 / 1,863 | 77% |
| R142H / R142H | 17 / 22 | 77% |
| R151C / R151C | 2,973 / 4,034 | 74% |
| R151C / R160W | 3,540 / 6,529 | 54% |
| D84E / R151C | 514 / 981 | 52% |
| R160W / D294H | 768 / 1,528 | 50% |
| R160W / R160W | 975 / 2,813 | 35% |
| D84E / D84E | 11 / 59 | 19% |
| All 21 pairs of the six | 11,382 / 20,278 | 56% |

- Every percentage the researcher read from Fig. 2 matches. The pooled 56% is my own sum.
- Trans assumption: no phase 3 haplotype carries two of the six alleles (0 of 5,008; the 11 double carriers are all in trans). Zorina-Lichtenwalter 2019 reports the same in UK Biobank. The penetrance figures are for unphased pairs, so the sentence holds whatever the phase.

**Wrong or over-stated**

- "R with a weak allele gives 1-8%" is right for V60L, V92M and R163Q but not for I155T, where 11-23% of carriers with a strong variant had red hair (for example R151C/I155T 187 of 815).
- "Red hair possible or likely" and "tan poorly" promised more than the data.

**Changed.** The two-variant sentence now reads "a little over half ... from about 20% to 90% depending on the pair". The one-variant sentence says red hair is rare with a single variant and gives no number. Caveats name I155T and the upstream variant rs3212379 as untested. Untested Strong-R alleles make up about 1 strong allele in 20 (summed frequency 0.013 against 0.234).

**Not found.** A penetrance figure for one strong variant alone. Supplementary Table 5 gives 989 of 167,931 (0.6%) for exactly one MC1R variant of any kind, strong or weak. Duffy 2004's "67.1 and 10.8%" is ambiguous in the abstract and the full text is paywalled, so it stays unused.

### Lactase persistence, five sites

**Confirmed.** All five positions, reference bases and directions. Each plus-strand position follows from 136608646 plus the offset from -13910, and each plus-strand reference is the complement of the literature's ancestral allele. The two C/G sites cannot be set from letters and were set this way. Allele-to-rsID names match the Jones 2013 and Liebert 2017 abstracts. The dominant any-allele rule is right.

**Wrong or over-stated**

- The candidate cites Tishkoff 2007 as association evidence for three alleles. The full text supports only -14010*C; for -13915*G and -13907*G "these associations are not significant in the subpopulations or in the meta-analysis". Their support is in-vitro function, Ranciaro 2014 (abstract, same research group), Imtiaz 2007 for -13915*G (25 biopsies) and Jones 2013.
- In East Africa the tested variants explained about 20% of the variation in tolerance-test results, and many people without them digested lactose (Tishkoff 2007). "None of the five" is therefore a weak predictor of non-persistence there.

**Changed.** Populations are EUR only; the basis text states what Tishkoff 2007 shows; the no-call policy is the simple monotone rule; the sentences keep "lactase non-persistent" and "lactase persistent" as decision D12 requires.

### TAS2R38 diplotype

**Confirmed.** Three sites; the reference haplotype is AAI; `ala262` counts the reference allele at rs1726866. The 27-row table was regenerated independently with no differences. On 2,504 phased samples the candidate table matched the phased diplotype in 2,500; the other four carry AVV, a haplotype outside the six.

**Gain over the shipped single SNP.** The result changes for 4.6% of EUR, 17.7% of AFR, 2.5% of SAS, 3.7% of AMR and 0% of EAS samples, in every case from "non-taster" to "in between".

**Wrong or over-stated**

- AVI/PVI, PVI/PVI and PAI/PVI were labelled "intermediate". Boxer 2015 has one or two PVI carriers and draws no conclusion.
- A genome with no rows at the three sites would be reported as AAI/AAI. AAI is 0.1% of European chromosomes, so three missing rows more likely mean a coverage gap. The per-site D10 guard does not catch this.

**Changed.** The three PVI rows go to "unusual"; a joint reference guard is added; the "intermediate" sentence says the evidence is from few people; the fallback-to-single-SNP policy is dropped in favour of "not determined".

### FUT2 secretor status, two sites

**Confirmed.** rs601338 G>A is the stop variant; rs1047781 A>T is the weak East Asian allele (EAS 0.44, absent in EUR and AFR). All nine genotype combinations land on an outcome. No phase 3 haplotype carries both alleles (0 of 5,008); the sites are 43 bases apart. Kudo 1996: all 45 homozygotes for the weak allele among 226 Japanese were non-secretors by Lewis phenotype. The entry makes no norovirus claim for the weak allele.

**Changed.** The table is written as nine explicit rows; the no-call policy is "not determined"; two shipped caveats are restored.

**Weakness.** The self-check fits only the non-secretor outcome. The gain is that 19% of East Asians, labelled "Secretor (likely)" today, get the right answer; nothing changes for anyone else.

### Photic sneeze

**Direction resolved.**

- Eriksson 2010, full text: alleles major/minor T/C, minor allele frequency 0.46, odds ratio 1.32 per minor allele. Sneezers: T/T 27.6%, T/C 32.1%, C/C 40.1%. The risk allele is plus-strand C, which is the GRCh37 reference. C/T is not a palindromic pair, so there is no strand ambiguity.
- Wang 2019 prints the 0.44 allele as T and says T raises risk. In 1000 Genomes Chinese samples C is the 0.46 allele. The same swap of letters appears at all nine informative SNPs in Wang's Table 1. The regression counted minor alleles, so the risk allele there is C as well. The paper's "paradox" of a switched risk allele is a labelling artefact.

This reading of Wang 2019 is my inference; the paper does not say it. For that reason EAS is removed from populations and a caveat says so.

**Changed.** The "do not ship" note is replaced; labels read "Somewhat more likely", "About average chance", "Somewhat less likely"; sentences give the survey percentages.

**Trap for the engine.** The reference allele is the risk allele, so a missing row read as reference yields "somewhat more likely".

### Galaxolide musk (held)

The facts check out: rs1453542 `11:59224885 G>C` is OR4D6 S151T; Li 2022 reports discovery P < 3.03e-25, validation P < 1.02e-5 in 364 people, and that homozygotes mostly cannot smell Galaxolide. LD with the shipped violet-scent SNP rs6591536 is r² 0.90 in CEU, 0.88 in GBR, 0.63 in CHB and 0.59 in JPT.

Reasons to hold:

- No receptor in the block responded to Galaxolide in Li 2022, and Yoshikawa 2022 and Emter 2024 attribute the effect to OR5A2 P172L. The SNP is a marker of unknown reach across ancestries.
- The validation cohort is not genome-wide significant alone.
- In Europeans it is nearly the same test as a shipped trait.
- People cannot tell which musk a product contains, and Galaxolide-anosmic people still smell other musks, so the self-check fails.

One caveat in the candidate is wrong: "poor Galaxolide smellers are mostly good beta-ionone smellers". Li 2022 found the two perceptions uncorrelated (rho = -0.01).

## Not verified

- **Full text not retrievable:** Duffy 2004, Ranciaro 2014, Jones 2013, Sasayama 2018, Gleadall 2020, Zorina-Lichtenwalter 2019, Bufe 2005, Campbell 2012.
- **Abstract only:** Yamamoto 1990, Grunnet 1994, Mizuno 2004, Kudo 1996, Henry 1996, Kim 2003, Yoshikawa 2022, Emter 2024, Beaumont 2007, Flanagan 2000, Valverde 1995, Bastiaens 2001, Healy 2000, Imtiaz 2007, Liebert 2017, Enattah 2002 and 2008, Lindesmith 2003, Thorven 2005, Ferrer-Admetlla 2009, Seltsam 2005, Wagner 2005, Yazer 2008.
- **ABO:** no serology study of this four-site rule in any population; none at all for AFR, SAS or AMR. Whether the B-like O allele is always serologically O (assumed from the frameshift; one published case). The frequency of cis-AB03, 06 and 07. Which positions Mizuno 2004 typed. The 5.8 kb deletion's phenotype.
- **MC1R:** penetrance of a single strong variant. The supplementary table was read by eye from an image.
- **Lactase:** how much East African persistence the five alleles leave unexplained, beyond the Tishkoff 2007 figures.
- **Photic sneeze:** the Chinese direction is inferred; Sasayama 2018's allele and direction were not seen.
- **Galaxolide:** the rsID and LD of OR5A2 P172L.
- **General:** dbSNP's GRCh37 VCF was not queried separately (Ensembl, UCSC and 1000 Genomes agree). Callability and mappability of the model sites were not checked; round 1 did this with UCSC tracks. The helper's full-text quotes for the exclusion rows (Trimmer 2019, Sato-Akuhara 2023, Pośpiech 2020) were not re-read; the nine helper PMIDs exist and match their topics. The eye-colour and hair-colour section was ignored as instructed.

## Judgement calls

**J1. Ship ABO?** Yes, but only if all of these hold. Otherwise hold it.

1. The engine matches the insertion row exactly (`9 136132908 T TC`).
2. ABO is reported only when the upload demonstrably contains small-indel calls. A whole-genome-sized upload with SNVs only would turn every group A user into O.
3. The ancestry gate is implemented. If the engine cannot condition on ancestry, do not ship ABO.
4. Any row overlapping a site that is not the exact expected REF/ALT makes the trait "not determined". A no-call never defaults to O.
5. The outcome sentence is shown whole, with its not-a-blood-test line, and the assumed-reference caveat is shown whenever the result rests on missing rows.
6. Fixtures cover all 27 rows, unequal B markers, a third allele at each site, and the gate.

Wording: "Blood group X (predicted)" with the sentence in `panel.verified.json`. Residual error in European and East Asian ancestry is about 1 person in 200 to 600, judging from the gene-based typing studies, mostly weak-A alleles typed as O.

**J2. Separate `models` list.** Agree.

**J3. New category `blood_group`.** Agree. `immunity` would mislead.

**J4. Lactase populations.** Disagree with `["AFR","EUR"]`; I set `["EUR"]`. The cost: an East African user with a -14010*C result sees "persistent" with the outside-ancestry caveat, although the allele was established in East Africans. The alternative shows "non-persistent" to African-ancestry users without that caveat, which is the worse error. This is a product decision; the alternative is defensible.

**J5. Ancestry-dependent no-call rule.** Disagree. Use the monotone policy: a persistence allele at any site stands; otherwise a no-call at any site means "not determined". A stored row with a missing genotype at these sites is very rare, and the extra branch is not worth its tests.

**J6. Galaxolide.** Agree: hold.

**J7. Photic sneeze.** The direction check passes for European ancestry. Shipping is reasonable at grade B with the softened labels. The effect (28% against 40%) is at the edge of "individually noticeable", so this remains the owner's call.

**J8. Eye and hair colour models.** Not re-examined, as instructed. They stay excluded.

**J9. TAS2R38 and FUT2 upgrades.** Agree: adopt only if the engine is built for ABO, MC1R and lactase. FUT2 has the stronger case because it fixes a known wrong answer. TAS2R38 adds a grade-B "in between" outcome and needs the joint guard.

**J10. MC1R two-variant wording.** Agree with a single sentence. Use the pooled figure and the range rather than "possible or likely"; per-pair figures stay in the caveats.

## Residual risk

- Every model depends on an engine that does not exist yet. Three reference-allele traps need fixtures: ABO (the reference is O), TAS2R38 (`ala262` counts the reference allele) and photic sneeze (the reference is the risk allele).
- ABO remains the entry where an error matters most. The ancestry gate rests on reference-panel haplotypes, not on serology.
- The photic-sneeze reading of Wang 2019 should be confirmed with the authors or a second East Asian source before EAS is listed.
