# Fun-traits panel: excluded and deferred candidates

One line per candidate, `id or rsID: reason`. The shipped panel is `mcp_server/traits_panel.json` (18 traits).
Sources: `panel.verified.json` / `verification.md` (independent verification, 2026-12-10) and `research.md` section 3.

## Excluded or deferred after verification

- MC1R red hair (red_hair_mc1r; rs1805006, rs1805007, rs1805008, rs1805009): needs a model (v2 candidate). Red hair depends on the count of variant alleles across several MC1R SNPs; a single SNP would tell carriers of the others they have none. Not verified.
- ABO blood group (abo_blood_group; rs8176719, rs8176746, rs8176747, rs41302905): needs a model (v2 candidate). Needs a multi-variant rule including a 1-bp insertion where the GRCh37 reference is the O allele; a wrong blood group is worse than a missing one. Not verified.
- coffee_intake_cyp1a2 (rs2472297): dropped by the verifier; data correct, but about 0.15 cups a day per allele and under 1% of variance cannot be checked against one's own habit.
- caffeine_intake_ahr (rs4410790): dropped by the verifier for the same reason as rs2472297.
- lactase persistence, other variants (rs41380347, rs145946881, rs41525747): not in v1; the entry ships as the single European SNP rs4988235 with a caveat.

## Research exclusions

Hair curl (TCHH rs11803731) was excluded at research time for an unresolved strand; the verifier resolved it and it ships.

- CYP1A2 rs762551 "fast/slow caffeine metaboliser": Popular but weak: not a lead or genome-wide significant SNP in the caffeine-intake GWAS above; in a 13C-caffeine breath test it showed no association (PMID 32303460: "No significant difference was observed in S90m among the genotypes of rs762551"). Inducibility evidence is from small candidate-gene studies.
- Coriander/cilantro "soapy" (rs72921001 near OR6A2): Single commercial cohort (23andMe, Eriksson 2012, not indexed in PubMed); tiny effect; an independent twin study found cilantro associations in other genes (TRPA1, GNAT3, TAS2R50; PMID 22977065), not OR6A2.
- Photic sneeze reflex (rs10427255): Single commercial cohort (23andMe, Eriksson 2010); no independent replication found.
- Misophonia (rs2937573): Single commercial cohort, no independent replication; also borders on a psychiatric symptom.
- Motion sickness: Single commercial cohort (23andMe); polygenic with small per-variant effects.
- Deep sleep / ADA rs73598374: Small candidate-gene studies, no genome-wide replication.
- Morningness / chronotype: Polygenic with tiny per-variant effects (also a brief non-goal).
- Male-pattern baldness (AR/EDA2R): Polygenic; X-linked (hemizygous in men, needs a sex-specific model); appearance-health crossover.
- Fat taste CD36 rs1761667: Small, inconsistent candidate-gene studies.
- Sweet preference FGF21 rs838133: Replicated GWAS signal but very small effect on intake, also associated with alcohol and macronutrient intake; not reliably self-checkable.
- CCR5-delta32 (rs333): Medical (HIV resistance); 32-bp deletion.
- Duffy-null (rs2814778): Medical (P. vivax malaria resistance; lower neutrophil counts of clinical relevance); also nearly fixed in Africans and absent elsewhere. Borderline: could return as a blood-group fact if the product wants it.
- Rh(D) blood group: Not callable: RhD-negative is mainly a whole-gene RHD deletion.
- Eye colour beyond blue/brown (OCA2 rs1800407, IrisPlex), green eyes: Needs a multi-SNP model.
- Hair colour prediction (HIrisPlex): Needs a model; the panel keeps only single-locus effects.
- Skin colour prediction: Needs a model.
- TAS2R38 three-SNP haplotype: Needs phasing in rare heterozygous combinations; single SNP rs713598 used instead.
- Mosquito attractiveness: No replicated genome-wide variant.
- "Warrior gene" MAOA (uVNTR): Repeat (not callable as SNV) and claims are unreplicated, socially harmful.
- OXTR rs53576 "empathy": Candidate-gene claims failed replication.
- COMT Val158Met "warrior/worrier", pain: Weak, inconsistent; psychiatric framing.
- BDNF Val66Met, MTHFR C677T, APOE: Medical or weak; outside scope.
- ACE I/D "endurance gene": 287-bp Alu insertion, not a small indel; weak evidence.
- PER3 VNTR, DEC2/BHLHE41 short sleep: Repeat not callable / rare variant.
- Colour blindness: X-linked opsin gene arrays, not callable from short reads.
- Gilbert's (UGT1A1 TA repeat), haemoglobin variants, celiac HLA, other carrier states: Medical, repeats or HLA.
- Tongue rolling, earlobe attachment, widow's peak, hitchhiker's thumb, cleft chin, hand clasping: Popular "single-gene" classroom myths; either not single-gene or polygenic with small effects.
- Grey hair (IRF4 in CANDELA): Single cohort; IRF4 already in panel for freckles.
- FADS1 omega-3 levels, vitamin levels, bilirubin: Not self-checkable (needs a blood test) and/or medical.
- CYP2D6/CYP2C19 etc.: Drug dosing, out of scope.
- ADORA2A rs5751876 caffeine anxiety/sleep: Small candidate-gene studies; no association in a breath-test study (PMID 32303460).
- Bitter salicin (TAS2R16), saccharin bitterness (TAS2R31/43): Small studies and/or copy-number deletion (TAS2R43) not callable.
- cis-3-hexen-1-ol (grass) OR2J3: Replicated (Li 2022) but weak LD-band association; no everyday self-check.
