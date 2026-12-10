# Research: finer-than-continental ancestry for `lineage().finer_ancestry`

Measured feasibility study. Answers the question left open by `specs/lineage/decisions.md`
**D7**: can genoscope honestly say something finer than the continent, computed locally from
open data, and at what resolution?

Every number below is tagged **[measured]** (produced by the scripts in this directory on
real 1000 Genomes data, this run), **[quoted]** (from a named publication, with PMID/DOI),
or **[estimated]** (my arithmetic/extrapolation from a measured number — the derivation is
given).

Prototype: `prototype_panel.py` (extract + build + score + selftest). Study driver:
`study.py`. Raw numbers: `results.json`. All three in this directory; see §3 for how to
re-run them.

---

## 1. Summary and recommendation

**Recommendation: ship, at a resolution of 13 merged groups — not 26 populations — with the
caveat sentences in §8 mandatory rather than optional.**

Yes, we can honestly say something finer than the continent. On 2,504 real 1000 Genomes
samples, 5-fold cross-validated with marker selection and allele frequencies taken from
training folds only, a 20,000-marker panel assigns a genome to one of **13 groups** with
**97.6% top-1 accuracy (95% CI 96.9–98.1)**, every group right at least **93.0%** of the
time. The groups are things a lay person would find interesting and that we can defend:
Finland · north-west Europe · southern Europe · Japan · northern East Asia · south-east
Asia · northern South Asia · south India and Sri Lanka · Gambia · Sierra Leone · Kenya ·
west Africa and the Atlantic diaspora · the admixed Americas.

**What we cannot say, measured rather than assumed.** At the full 26-population resolution
the same panel manages only **84.9%**, and the failures are not spread evenly: African-
American 34.4%, British 45.1%, African-Caribbean 60.4%, Mexican-American 60.9%, Han Chinese
(Beijing) 72.8%. Those are not fixable with more markers — the 1000 Genomes project's own
F_ST table puts CEU/GBR at 0.0003 and CHB/CHS at 0.0011 (§2.4), and eight of the nine pairs
my own confusion matrix merges first are among the eleven lowest-F_ST rows in that table
(§5.3). The
continent-level answer, by contrast, is already **98.9%** at 500 markers and **99.1%** at
20,000: every marker past the first few hundred buys within-continent resolution and nothing
else.

**Three findings that change how this must be built.**

1. **The naive-Bayes posterior is not a probability.** Raw, it claims a mean confidence of
   **0.996** while being right **84.9%** of the time; 2,468 of 2,504 samples land in the
   0.9–1.0 bin, where true accuracy is 0.855 (ECE 0.146). One fitted temperature
   (T ≈ 0.0253 — i.e. 20,000 linked markers carry the decisive weight of about 500
   independent ones) cuts ECE to 0.086, and the group posterior reaches ECE **0.048** while
   being slightly *under*-confident, which is the right direction. **This bug exists in the
   shipped `infer_ancestry` today** (§6.3).
2. **Admixture must be detected or the answer is actively misleading.** A simulated
   first-generation European × West African genome is called **ASW (African-American) 99
   times out of 99**; European × East Asian is called CLM or BEB. A mixture-margin rule
   catches **100%** of cross-continental F1s and 54–97% of backcrosses, at a 5% false-alarm
   rate on unadmixed samples, and correctly stays quiet for within-group crosses (CEU × GBR:
   1.1%). Not optional.
3. **The honest limit is the panel, not the method.** Removing a population from the
   reference and scoring its samples against the other 25: a Japanese genome is called Han
   Chinese 101 times out of 104, median posterior 0.80, **0.0% flagged as between/outside**.
   Same for Finns (CEU/GBR, 1.0% flagged), Dai (KHV, 1.1%), British (CEU, 2.2%), Esan (YRI,
   0.0%). **The tool cannot tell a user it has never seen their part of the world** — so it
   has to say so, every time, in text the client cannot drop.

**Cost**: one 3.92 MB JSON (1.13 MB gzipped) or a small SQLite; **0.81 s** end-to-end at
20,000 markers — measured against a database with genoscope's real `variants` schema, with
the position join confirmed index-served — inside the under-2 s budget; no new dependencies. Licence is
clean — 1000 Genomes genotypes are unrestricted with no embargo and only per-population
frequencies would ship, not individual data (§9).

**Caveats on the recommendation itself**: the study covers **13.1% of the accessible
autosome** (chr8, 15, 20, 21, 22), and accuracy was still rising with pool depth, so the
panel should be rebuilt genome-wide before shipping and the accuracy re-measured on the
panel that actually ships (J9). The group partition is partly derived from my own confusion
matrix, which is circular; it reproduced identically in only 1 of 5 leave-one-fold-out
re-derivations, though the instability is confined to the recently-admixed African and
American blocks (the European, South Asian and East Asian blocks were identical every time),
and the independently published SNP2pop partition (PMID 32179800) agrees with mine almost
completely (§2.5), which is the best available check. No real genome was scored — the brief
forbids it — so the SQLite path is measured against the real schema but a synthetic genome.
Twenty-four further gaps are listed in §11.

### 1.1 Why this is not the same answer as D7

`specs/lineage/decisions.md` D7 said "small marker panels separate continents, not regions,
so a finer estimate will be offered only if a held-out accuracy study supports the
resolution it claims." That reading was right about **26-population** resolution and about
*published small panels*, which are built for continental assignment by design (§2.2). What
it missed is the middle rung: a panel of a few thousand markers chosen for
*within*-continent informativeness, scored against all 26 populations and then **reported at
a resolution the confusion matrix supports**, lands well above the continent and well below
the population. The held-out study D7 asked for is §5. It supports a middle rung, not the
bottom one.

---

## 2. Literature

### 2.1 How fine can you go with a few thousand unlinked SNPs?

The literature is consistent and blunt: **continental assignment is nearly free; within-continent
assignment is expensive**, and the cost scales as 1/F_ST².

- **Patterson, Price & Reich 2006** (PMID 17194218, DOI 10.1371/journal.pgen.0020190) give the
  governing law: with data size `D = n_samples × n_markers`, two equal subpopulations become
  detectable when `D·F_ST² ≈ 1`. They state a typical Northern-vs-Southern European F_ST is
  "about .006". They also note the Tracy–Widom statistic "is more reliable with LD correction"
  and was "hopelessly poor" under strong uncorrected LD. **[quoted]**
- **The ADMIXTURE 1.4 manual** (Alexander, Shringarpure, Novembre & Lange) states the marker
  requirement is "inversely proportional to the genetic distance (F_ST)" and gives the rule of
  thumb that ~**10,000 markers** suffice for continental separation (F_ST > 0.05) while
  "more like **100,000** markers are necessary when the populations are within a continent
  (Europe, for instance, F_ST < 0.01)". It also admits the model "does not explicitly take LD
  into consideration" and recommends `plink --indep-pairwise 50 10 0.1`. **[quoted]**
- **LASER / TRACE** (Wang et al. 2014, PMID 24633160; 2015, PMID 26027497) quantify the same
  asymmetry by reference-panel projection. Worldwide placement reaches Procrustes similarity
  t₀ = 0.9985 with 12,580 exome-chip SNPs, and t₀ > 0.99 with ~2,000 random HGDP SNPs.
  **Within Europe**, 3,983 shared exome-chip SNPs gave t₀ = 0.5112, rising only to 0.8135 with
  K′=20 and 0.9087 with an imputed panel. **[quoted]**
- **Novembre et al. 2008** (PMID 18758442, DOI 10.1038/nature07331): 1,387 Europeans at
  **197,146 SNPs** after filtering (from 500,568 genotyped) placed 50% of individuals within
  310 km and 90% within 700 km of reported origin (populations with n > 6). This is the
  canonical "genes mirror geography" result — and it needed ~200k markers. **[quoted]**
- **Paschou et al. 2010** (PMID 20921023, DOI 10.1136/jmg.2010.078212) is the closest published
  analogue of this study: HGDP, 51 populations, 5-nearest-neighbour assignment, accuracy as a
  function of panel size. **350 SNPs achieve almost perfect accuracy for 7 broad geographic
  regions**, but *within* Europe accuracy is **65.4% with 300 markers, 73.7% with 900, 78.2%
  with 5,000 PCAIMs** (cross-validated 51%→68%), and within China **84.2% with 500, 87.7% with
  1,500**. **[quoted]**
- **SNPweights** (Chen et al. 2013, PMID 23539302) does resolve Northwest European / Southeast
  European / Ashkenazi Jewish — but with **343,070–542,944 genome-wide SNPs**, and it reports
  that with only **150 AIMs** the projected-PC R² collapses to 0.418/0.407. Its own
  minimum-marker statement is "1000 random SNPs or 10 000 random SNPs are sufficient" for
  African-American and European-American *continental* admixture respectively. **[quoted]**
- **Rosenberg et al. 2003** (PMID 14631557, DOI 10.1086/380416) defines the informativeness
  statistic (`I_n`) this study uses for marker ranking, alongside ORCA and `I_a`; δ applies only
  to two source populations, and F_ST "performs only slightly better than random markers".
  **[quoted]**
- **Bamshad et al. 2003** (PMID 12557124) is the classic continental-resolution number: ≥90%
  mean accuracy of continent-of-origin assignment "required a minimum of 60 Alu markers or
  microsatellites", 99–100% with ≥100 loci — but only **87%** for a historically admixed
  southern Indian sample. **[quoted]**

### 2.2 What shipped tools actually claim

| Tool | Markers | Resolution it reports | Accuracy it publishes |
|---|---|---|---|
| **GRAF-pop** (Jin et al. 2019, PMID 31151998) | fixed 10,000 "fingerprint" SNPs; "about 2,000 … needed to obtain good resolution", 100–200 separate the main continental groups | 5 reference populations → 9 PopIDs (continental + a few admixed bins) | 1000G: EUR 100%, EAS 100%, SAS 99.0%, AFR 99.2%, **AMR 81.6%** |
| **GrafAnc** (Jin et al. 2025, PMID 41088759, DOI 10.1016/j.xhgg.2025.100530) | **282,424** AIM SNPs | 8 continental + 38 subcontinental groups | UK Biobank 98.3% agreement with self-report overall, but 21.8% for "Other ethnic group", 41.5% "Any other mixed background"; SGDP subcontinental agreement with bigsnpr only **71%** |
| **SNPweights** (PMID 23539302) | 343k–543k | continental; within-Europe NW/SE/AJ | 5 of 1,636 misclassified among 3 European subgroups |
| **iAdmix** (PMID 25592880) | 249,075 LD-pruned (r²<0.3) | **continental only** — "difficult to estimate the admixture coefficients associated with populations within each continental group" | RMSE 0.0028–0.0037 |
| **Somalier** (PMID 32664994) | 17,766 sites (17,384 autosomal) | the shipped label file's `superpop` column is **AFR/AMR/EAS/EUR/SAS**; the wiki calls ancestry "still experimental" | **none published** |
| **peddy** (PMID 28190455) | 23,556 biallelic SNPs; PCA→SVM on 4 PCs, unknown below p ≤ 0.65 | "super-population" | **none published** |
| **ADMIXTURE supervised** (PMID 19648217; manual) | ~13k in the paper's own HapMap3 run; manual says 100k for within-continent | K ancestral components | — |
| **AEon** (DOI 10.1101/2024.06.18.599246) | preprint only; marker count unverified | 26 1000G reference populations | within-continent accuracy **unverified** |

The pattern: **every tool that ships a small panel reports continental resolution.** The two
tools that go subcontinental (GrafAnc, SNPweights) use 280k–540k markers, and GrafAnc's own
subcontinental agreement with an independent method is 71%.

### 2.3 Which 1000 Genomes populations are documented as near-inseparable

- **GrafAnc 2025** (PMID 41088759), on 1000 Genomes: "GBR and CEU fall in one cluster" while
  IBS and TSI separate; "CDX clusters with KHV"; "YRI and ESN cluster closely but distinctly,
  as do GWD and MSL"; "GIH splits between low and high SA2 values, with some grouping with
  PJL"; "SAS and AMR overlap" in its first two genetic-distance axes; Caribbean individuals
  "cannot be separated by PCA without subsetting". **[quoted]**
- **GRAF-pop 2019** (PMID 31151998): no clear boundary between African and African American, or
  between East Asian and Asian-Pacific Islander; AMR 81.6% even at superpopulation level.
  **[quoted]**
- **Paschou et al. 2010** (PMID 20921023), with *all 650,000* HGDP SNPs: Northern Italians
  "cannot be completely distinguished from Tuscans"; no successful differentiation of Balochi /
  Brahui / Makrani; Hazara and Uygur indistinguishable; Pathan "largely indistinguishable from
  the Sindhi"; Druze and Palestinians "cannot be separated even using all 650 000 SNPs"; "the
  Bantu cannot be easily differentiated from the Yoruba". On HapMap3, CEU's *within-Europe*
  sub-assignment failed ~20–25% of the time and JPT's within-East-Asia node scored 49/86 with
  the smallest panel. **[quoted]**
- **Scale of the problem in NW Europe**: Leslie et al. 2015 (PMID 25788095) measured average
  pairwise F_ST between 30 UK sampling districts at **0.0007** (max 0.003) and between the 17
  inferred clusters at **0.002** (max 0.007) — and reported that PCA and ADMIXTURE "are not
  able to distinguish many of the other clusters found by fineSTRUCTURE", which models
  haplotypes. Price et al. 2008 (PMID 18208327) give genome-wide F_ST of **0.005** between NW
  and SE European clusters. **[quoted]**
- **What was hard to find, and what was**: the pairwise F_ST values for the 26 phase 3
  populations are **not** in the main text of the phase 3 paper (which uses an F_ST-based PBS
  statistic for selection scans only) but **are** in its Supplementary Information, Table 5 —
  reproduced in §2.4 below, second-hand (§11.15). A **published 26-population confusion
  matrix was not found at all**; SNP2pop (§2.5) publishes the resulting grouping and summary
  accuracies but not the matrix. The confusion matrix in §5 is therefore **[measured]** here,
  not a reproduction.

### 2.4 Pairwise F_ST among the 26 populations — the published floor

From the 1000 Genomes phase 3 supplement (PMID 26432245, Supplementary Table 5; Weir &
Cockerham, per chromosome then averaged), as reported by my literature helper **[quoted]**:

| Pair | F_ST | Pair | F_ST |
|---|---|---|---|
| CEU–GBR | **0.0003** (lowest in the matrix) | ESN–YRI | 0.0009 |
| CHS–CHB | 0.0011 | ITU–STU | 0.0012 |
| IBS–TSI | 0.0016 | CDX–KHV | 0.0019 |
| STU–BEB | 0.0022 | IBS–CEU | 0.0024 |
| ACB–ASW | 0.0026 | GIH–PJL | 0.0037 |
| MSL–GWD | 0.0037 | CLM–PUR | 0.0056 |
| CEU–FIN | 0.0064 | CHB–JPT | 0.0069 |
| LWK–YRI | 0.0073 | PEL–PUR | 0.0564 |
| CEU–CHB | 0.1029 | CEU–YRI | 0.1383 |

All ten SAS pairs are ≤ 0.0045. A second, independent matrix (Privé, bioRxiv 2020, DOI
10.1101/2020.10.06.328203) agrees to ~4 digits (CEU–GBR 0.0002, CHB–CHS 0.0010, IBS–TSI
0.0015). Bhatia et al. 2013 (PMID 23861382) warn that absolute F_ST magnitudes depend on
estimator and ascertainment, so only the ordering within one table should be relied on.

Put through Patterson's `D·F_ST² ≈ 1` with n = 2,504 reference samples **[estimated]**:
separating CEU from GBR (F_ST = 0.0003) needs `D ≈ 1.1 × 10⁷` sample-markers, i.e. ~4,400
markers at n = 2,504 — but that is the threshold for *detecting the split in the reference
panel*, not for assigning one individual, which needs far more. For CHS–CHB (0.0011) the
threshold is ~330 markers; for ITU–STU (0.0012) ~280. The 1000 Genomes phase 1 paper
(PMID 23128226) reports that genome-wide only **17 SNPs** differ by ≥ 0.25 in frequency
between CEU and GBR (the fewest of any pair) versus **343** between FIN and TSI (the most)
**[quoted]** — a concrete statement that the per-marker signal separating CEU from GBR
barely exists.

### 2.5 Someone already measured the 26→10 collapse

**SNP2pop** (Scientific Reports 2020, PMID 32179800, DOI 10.1038/s41598-020-61854-x)
reports **26-group cross-validated accuracy of 75–85%**, and that after merging frequently
confused groups into **10** categories accuracy exceeds **99%**. Its grouping
(Supplementary Table S3) **[quoted]**:

`{ACB, ASW, ESN, YRI}` · `{GWD, MSL}` · `LWK` · `{BEB, GIH, ITU, PJL, STU}` ·
`{CDX, CHB, CHS, KHV}` · `JPT` · `{CEU, GBR}` · `{IBS, TSI}` · `FIN` · `{CLM, MXL, PEL, PUR}`

Independent support for the same merges: GrafAnc (PMID 41088759) puts GBR and CEU "in one
cluster" while IBS and TSI separate; Diaz-Papkovich et al. 2019 (PMID 31675358) find UMAP
merges GBR+CEU, IBS+TSI, ACB+ASW, CDX+KHV and CHB+CHS (JPT separate) and ESN+YRI. **No
published full 26×26 confusion matrix was found**, so §5's matrix is measured here, and
§5.4 scores SNP2pop's published partition on the same held-out calls as a cross-check.

### 2.6 Overconfidence from linked markers — and the one-parameter fix

The method in §4 is a naive Bayes classifier. The literature says precisely what is wrong
with that, and what to do about it.

- **Why it is overconfident**: Niculescu-Mizil & Caruana 2005 (ICML '05 pp. 625–632, DOI
  10.1145/1102351.1102430) — "Models such as Naive Bayes, which make unrealistic
  independence assumptions, push probabilities toward 0 and 1"; "Because Naive Bayes makes
  the unrealistic assumption that the attributes are conditionally independent given the
  class, it tends to push predicted values toward 0 and 1." **[quoted]** This is exactly
  what §5.5 measures.
- **In this field specifically**: Alexander, Novembre & Lange 2009 (PMID 19648217) —
  resampling that assumes independent SNPs "leads to overconfident (downward-biased)
  standard errors"; they use a block bootstrap and prune for LD. **[quoted]**
- **The precedent for a single tempering factor is fineSTRUCTURE**: Lawson et al. 2012
  (PMID 22291602, DOI 10.1371/journal.pgen.1002453) divide their chunk counts by a factor
  `c` "to account for … non-independence of chunks in practice", defining an "effective
  number of independent chunks" estimated by block jackknife. **[quoted]** The tempering
  factor `T` in §5.5 is the same device, fitted out-of-fold instead of by jackknife.
- **Composite-likelihood theory names it**: Varin, Reid & Firth, *Statistica Sinica*
  2011;21:5–42 (no DOI on the journal PDF) — composite likelihoods behave as "misspecified
  likelihoods, where misspecification occurs because of the working independence
  assumption", so Fisher information must be replaced by the Godambe "sandwich"
  `G = H J⁻¹ H`, and the likelihood-ratio statistic has a non-standard distribution fixed
  by a mean adjustment, a Satterthwaite adjustment, a curvature adjustment (Chandler & Bate
  2007) or **vertical rescaling** — in the scalar case, "dividing the composite
  log-likelihood ratio statistic by `J⁻¹H`". **[quoted]** That scalar divisor is
  mathematically the same object as `T`.
- **Effective number of independent markers**, if one preferred to derive `T` rather than
  fit it: Cheverud 2001 (PMID 11678987, DOI 10.1046/j.1365-2540.2001.00901.x),
  Nyholt 2004 (PMID 14997420, DOI 10.1086/383251, SNPSpD), Li & Ji 2005 (PMID 16077740,
  DOI 10.1038/sj.hdy.6800717) — all estimate it from the eigenvalues of the marker
  correlation matrix. Not used here; fitting `T` on held-out folds is directly measurable.
- **Forensics says the same about ancestry likelihood ratios**: Tvedebrink 2022
  (PMID 35052480, DOI 10.3390/genes13010141) — forensic ancestry likelihoods assume
  "Hardy–Weinberg equilibrium and independent genetic markers. This corresponds to a naïve
  Bayes classifier", and with denser markers "closer proximity of genetic markers results
  in statistical dependence (e.g., due to linkage disequilibrium, LD) … such dependencies
  must be adequately modelled". Truelsen et al. 2021 (PMID 34545122) simply **excluded 32
  linked markers** from a forensic ancestry panel "to maintain the a priori assumption that
  the genetic markers used for the analysis were independent and in HWE". **[quoted]**
- **A large LR does not mean the right answer** — the same caution §5.9 measures:
  Tvedebrink et al. 2018 (PMID 29278682) — "The fact that the likelihood ratio (LR) of one
  population compared to that of another population is large does not imply that any of the
  populations is relevant." **[quoted]**
- **LD pruning parameters with citable sources**: the ADMIXTURE manual's
  `plink --indep-pairwise 50 10 0.1`; Anderson et al. 2010 (PMID 21085122, DOI
  10.1038/nprot.2010.116) `--indep-pairwise 50 5 0.2` plus removal of extended-LD regions.
  **Long-range-LD regions**: Price et al. 2008 (PMID 18606306, DOI
  10.1016/j.ajhg.2008.06.005, AJHG 83:132–135) is the paper usually cited; **its own region
  table could not be fetched**, and the widely-used coordinate list (chr6:25–35 Mb MHC,
  chr8:7–13 Mb inversion, chr2:134.5–138 Mb LCT, …) comes from the Genome Analysis Wiki,
  <https://genome.sph.umich.edu/wiki/Regions_of_high_linkage_disequilibrium_(LD)>, **not**
  from the paper — treat the numbers as second-hand (§11.10).
- **Calibration machinery**: temperature scaling is "a single-parameter variant of Platt
  Scaling" (Platt 1999, *Advances in Large Margin Classifiers* pp. 61–74, no DOI) as
  described by Guo et al. 2017 (arXiv:1706.04599), who note they are "not aware of any
  prior use in the context of calibrating probabilistic models" — i.e. **Guo did not invent
  it**. Expected calibration error is from Naeini et al. 2015, AAAI, DOI
  10.1609/aaai.v29i1.9602, not from Guo. **[quoted]**
- **Negative result**: no published calibration curve for *ancestry* posteriors, and no
  published figure for how many-fold LD inflates them, was found. §5.5 measures it here.
  **[quoted — as an absence]**

### 2.7 Honest wording

The output form in §8 is not my invention; it is close to verbatim what this literature
recommends.

- **Mathieson & Scally 2020** (PMID 32150538, DOI 10.1371/journal.pgen.1008624): "three
  distinct concepts – genealogical ancestry, genetic ancestry, and genetic similarity – are
  frequently conflated"; "most statements about ancestry are really statements about genetic
  similarity"; "measures of similarity are always sensitive to the choice and labelling of
  reference populations"; "the usefulness of genetic similarity is limited by restricted or
  biased sampling of reference panels"; individuals "may find their ancestry attributed to
  related groups or regions that happen to be better represented". **[quoted]** That last
  sentence is §6.1 and §5.9, stated in print before I measured it.
- **Coop 2022** (arXiv:2207.11595 v2, preprint) gives the sentence template directly: "As a
  field we should move away from genetic ancestry labels and towards simple statements of
  genetic similarity"; "This sample/haplotype is genetically similar to the XX sample set
  (in comparisons to YYY samples using ZZZ metric)"; e.g. "Graham is genetically similar to
  the GBR 1000 Genome samples (on the first 10 PC)" rather than "Graham has Northwestern
  European genetic ancestry"; "'similar to' does not imply 'same as'". **[quoted,
  preprint]**
- **Wagner et al. 2023** (PMID 36798092, DOI 10.1016/j.xhgg.2023.100178, *HGG Advances*,
  roundtable guidelines co-authored by Royal and Bamshad) is the closest thing to a
  checklist for exactly this feature: "The assumptions, type and number of genetic markers,
  and reference populations used for ancestry inference should be explicitly described"; "An
  easily interpretable assessment of confidence, accuracy, and limitations should accompany
  quantitative claims"; reference-population disclosure "should include their size,
  geographic location, level of population inclusivity"; and the consensus that "genetic
  ancestry tests alone not be used to associate people with culturally, legally, or socially
  defined groups". Also: "the confidence of particular percentage ancestry estimates is
  unclear". **[quoted]**
- **NASEM 2023** (DOI 10.17226/26902, PMID 36989389). Recommendation 1: "researchers should
  not use race as a proxy for human genetic variation. In particular, researchers should not
  assign genetic ancestry group labels to individuals or sets of individuals based on their
  race, whether self-identified or not." Recommendation 2: "when grouping people in studies
  of human genetic variation, researchers should avoid typological thinking, including the
  assumption and implication of hierarchy, homogeneity, distinct categories, or stability
  over time of the groups." Recommendation 3: "researchers … should be attentive to the
  connotations and impacts of the terminology they use to label groups." Its definition:
  "Genetic similarity: quantitative measure of the genetic resemblance between individuals
  that reflects the extent of shared genetic ancestry"; NHGRI's summary of the report:
  "Genetic similarity is a preferred descriptor in most cases". **[quoted — but
  second-hand: nationalacademies.org bot-blocked my helper, so Recs 1–3 are quoted from
  PMC12542624 and PMC10479941, and the definition from an NHGRI slide deck; see §11.]**
  The AJHG 2025 data-model paper (PMID 40513563, DOI 10.1016/j.ajhg.2025.05.011) paraphrases
  NASEM as recommending "that genetically defined descriptors are reported in terms of the
  reference population used to define groups", with the example **"1000G EUR-like"** instead
  of "EUR". **[quoted, as that paper's paraphrase]**
- **Royal et al. 2010** (PMID 20466090, DOI 10.1016/j.ajhg.2010.03.011 — the ASHG Ancestry
  Testing Task Force white paper): reference databases "reflect a woefully incomplete
  sampling of human genetic diversity"; where a reference population is a weak proxy a
  method "might compensate by adding admixture from other ancestral populations";
  "Population genetic inference is ultimately a statistical exercise"; and it calls for
  standards "for the representation of the statistical confidence in ancestry inference
  results". **[quoted]**
- **Why percentages are out**: Blell & Hunter 2019 (PMID 30984759,
  DOI 10.3389/fmed.2019.00048) — region percentages "provide an appearance of precision to
  the consumer but this very appearance is 'dangerously seductive and equally misleading'"
  (inner quote from Duster 2015, DOI 10.1111/1468-4446.12118). And the empirical version:
  Huml et al. 2020 (PMID 31207220, DOI 10.1016/j.amjmed.2019.04.052) tested identical twins
  — ancestry agreement **within** one company was 94.5–99.2%, but when the same person was
  tested by **two** companies it was only **52.7–84.1%**: "These results raise questions
  about the usefulness of such testing." **[quoted]**
- **Bolnick et al. 2007** (PMID 17947567, DOI 10.1126/science.1150098): "Commercially
  available tests of genetic ancestry have significant scientific limitations, but are
  serious matters for many." **[quoted — only the abstract sentence; the full text was
  inaccessible]**
- **Lawson, van Dorp & Falush 2018** (PMID 30108219): ADMIXTURE/STRUCTURE proportions are
  routinely over-interpreted; very different histories give indistinguishable bar plots.
  **[quoted]**
- **GrafAnc** (PMID 41088759) supplies the concrete warning for admixed users: agreement
  with self-report in UK Biobank was 21.8% for "Other ethnic group", 41.5% for "Any other
  mixed background", 63.0% for "White and Asian". **[quoted]**

Taken together these rule out "percent Italian" output and prescribe a single honest form:
name the **reference samples**, state the measured accuracy, and say what the method cannot
resolve. §8 turns that into rules.

---

## 3. Data used

Exactly this, nothing else. No real person's genome was touched, read or looked for.

| What | File | Where from | Bytes |
|---|---|---|---|
| Genotypes | `ALL.chr{22,21,20,15,8}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz` | `https://1000genomes.s3.amazonaws.com/release/20130502/` (the AWS Open Data mirror of the IGSR FTP release) | 214,453,750 (chr22); 218,612,970 (chr21); 341,680,844 (chr20); 457,900,567 (chr15); 861,233,457 (chr8) — 2.09 GB in all, downloaded and deleted one at a time |
| Sample labels | `integrated_call_samples_v3.20130502.ALL.panel` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/` | 55,156 |
| Accessibility | `20140520.strict_mask.autosomes.bed` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/accessible_genome_masks/` | 120,177,797 |
| Population names | `README_populations.md` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/` | — |

**Why the AWS mirror.** The EBI FTP site rate-limited us partway through: chr22 came down
at ~1 MB/s, chr21 dropped to ~10 kB/s after about 70 MB. IGSR documents this ("FTP access is
subject to rate limiting", §9.1). The AWS Open Data mirror delivered ~6.5 MB/s
(**[measured]**: 20 MB in 3.1 s). The mirror carries `v5a` for every autosome; EBI now serves
a 2021 `v5b` re-release for chr20–22. On chr22 the two versions produced **the same 84,594
candidate biallelic SNVs** under this study's filters **[measured]**, so the version
difference does not affect anything here — but only chr22 was checked (§11).

**Samples**: all **2,504** phase 3 individuals, **26 populations**, 5 superpopulations.
Per-population counts from the panel file **[measured]**: GWD 113, YRI 108, TSI 107,
IBS 107, CHS 105, PUR 104, JPT 104, GIH 103, CHB 103, STU 102, ITU 102, LWK 99, KHV 99,
FIN 99, ESN 99, CEU 99, PJL 96, ACB 96, CLM 94, CDX 93, GBR 91, BEB 86, PEL 85, MSL 85,
MXL 64, ASW 61.

**Accessible bases in the strict mask, per chromosome [measured]** (`awk` over the mask BED):
chr8 114.4 Mb · chr15 59.5 Mb · chr20 46.8 Mb · chr21 26.3 Mb · chr22 23.4 Mb. Summing all
22 autosomes gives **2,064.6 Mb** accessible, so the five chromosomes used here are
**270.4 Mb = 13.1% of the accessible autosome** — which is the single biggest limitation of
this study (§5.8, §11). The full per-chromosome list, for the genome-wide build in §7.3:
chr1 170.6 · chr2 188.3 · chr3 157.1 · chr4 150.0 · chr5 140.8 · chr6 133.0 · chr7 115.5 ·
chr8 114.4 · chr9 85.6 · chr10 100.5 · chr11 102.1 · chr12 101.2 · chr13 78.0 · chr14 68.8 ·
chr15 59.5 · chr16 54.8 · chr17 53.5 · chr18 60.8 · chr19 33.6 · chr20 46.8 · chr21 26.3 ·
chr22 23.4 Mb. **[measured]**

**Disk discipline**: each VCF was downloaded, reduced to a haplotype matrix, then deleted;
peak scratch use was 1.49 GB **[measured]**, inside the 2.5 GB budget. Everything above
5 MB was deleted at the end.

**Reproducing it.** Three files in this directory are everything needed:

- `prototype_panel.py` — `extract` (download-free; runs `bcftools` over a VCF you supply),
  `build` (marker selection → shipped panel), `score` (the runtime path, against a
  `result.sqlite`), `selftest`.
- `study.py` — the cross-validation driver that produced every number in §5. Run as
  `CHROMS=8,15,20,21,22 MARKER_COUNTS=500,2000,5000,20000 MAIN_N=20000
  SHIP_PARTITION=refined13 python -I study.py <work-dir> results.json` after
  `prototype_panel.py extract` has written the haplotype matrices. 148 s with a warm page
  cache on this machine, 468 s cold.
- `results.json` — its output, 86 KB, the raw numbers behind every table in §5.

Scratch layout, deleted after the run: `/tmp/.../dl/finer-ancestry/{data,work2,scripts}`.
Peak 1.49 GB; nothing above 5 MB was kept.

---

## 4. Method

All of it is in `prototype_panel.py` (the shipped-side scorer and the panel build) and in
the study driver described in §3. Commands that produced each number are named in §5.

### 4.1 Candidate marker pool (uses all 2,504 samples — see the leakage note)

1. `bcftools query -T <strict mask> -i 'TYPE="snp" && N_ALT=1 && AF>=0.02 && AF<=0.98'`
   over each chromosome's genotype VCF: **biallelic SNVs only**, inside the **20140520
   strict accessibility mask**, globally common. Indels, multi-allelics and anything outside
   the mask are excluded, so segmental duplications, low-complexity sequence and
   low-mappability regions are excluded by construction (§9.2 quotes the mask definition:
   mapping quality ≥ 56, ≤ 0.1% MAPQ-0 reads, depth within 50% of the mean).
2. Any position carrying more than one surviving record is dropped entirely (an ambiguous
   REF/ALT at a position would be unmatchable against the genome's split, left-aligned
   rows).
3. Thinned to **one marker per 1,000 bp**, keeping the first.
4. Genotypes read as the two phased haplotypes (`%GT` with `|`) so that admixture can be
   simulated with real haplotypes; the classifier itself only ever sees the unphased ALT
   count `h0 + h1 ∈ {0,1,2}`.

**Leakage note, stated plainly.** Steps 1–3 use the global `AF` field, i.e. all 2,504
samples, to define the *candidate pool*. Everything that follows — the MAF filter at 5%,
LD pruning, informativeness ranking and every allele frequency — uses **training folds
only**. A global MAF≥2% pool filter is standard practice and its leak is negligible (it
cannot tell populations apart), but it is a leak and it is not hidden here.

### 4.2 Per fold (5 folds, stratified by population)

5. **MAF filter** on training samples: 0.05 ≤ MAF ≤ 0.95.
6. **LD pruning** on training genotypes: greedy sliding window, 100 markers, step 50, drop
   the later marker of any pair with r² > 0.1. This is `plink --indep-pairwise 100 50 0.1`
   in spirit; the ADMIXTURE manual recommends `50 10 0.1` and Anderson et al. 2010
   `50 5 0.2` (§2.6).
7. **Marker ranking** by Rosenberg's `I_n` (PMID 14631557), computed in nats on training
   frequencies. Six rankings are built: one *within* each of the five superpopulations
   (across only that superpopulation's member populations) and one across all 26. The panel
   takes equal round-robin shares from the six, deduped. Ranking only globally would spend
   the budget on continent-separating markers, which are already free.
8. **Frequencies** per population from training samples, Laplace-smoothed:
   `f = (ALT alleles + 1) / (2n + 2)`. With n ≈ 61–113 per population this floors a
   frequency at roughly 0.4–0.8%.

### 4.3 Classifier

9. Per-population binomial log-likelihood of the unphased ALT count, markers treated as
   independent (the binomial coefficient is dropped — constant across populations):
   `logL_k = Σ_m [ g_m · log f_km + (2 − g_m) · log(1 − f_km) ]`.
10. **Posterior** = softmax of `T · logL` with a uniform prior over the 26 populations. `T`
    is a single tempering factor fitted by minimising held-out negative log-likelihood;
    it is fitted **out of fold** (the `T` applied to fold *f* is fitted on the other four
    folds' held-out predictions, so no sample's own prediction helps fit its own `T`).
11. **Group posterior** = sum of the tempered population posteriors inside each group. The
    reported group is the argmax of that sum, not the group containing the argmax
    population — they differ for samples whose probability mass is spread.
12. **Between-or-outside rule**: compare the best single-population log-likelihood with the
    best log-likelihood of a 50/50 frequency mixture of two reference populations,
    `f_mix = (f_i + f_j)/2`. The statistic is the difference divided by the marker count
    (so the threshold is marker-count-independent). It fires above a threshold set at the
    **95th percentile of the unadmixed reference populations** — all populations except the
    four AMR ones (CLM, MXL, PEL, PUR) and ASW and ACB, which 1000 Genomes documents as
    recently admixed; n = 2,000 of the 2,504.

### 4.4 Evaluation

13. **5-fold stratified cross-validation** over all 2,504 samples. A sample's genotypes
    never contribute to the frequencies, the LD pruning or the marker ranking used to score
    it. Folds are assigned by shuffling within each of the 26 populations, so every fold
    holds ~20% of each population.
14. **Three levels** reported from the *same* held-out predictions: 26 populations, merged
    groups, 5 superpopulations.
15. **The merged groups are derived, not chosen by hand**: repeatedly merge the pair of
    current groups with the highest symmetric cross-call rate `(C_ij + C_ji)/(n_i + n_j)`,
    recording accuracy at every cut from 26 down to 2. The reported cut is the **largest**
    number of groups at which every group's own top-1 accuracy is ≥ 0.80.
    - This grouping is derived from the same held-out confusion matrix whose accuracy is
      then quoted, which is mildly optimistic. Two things bound that: the partition is
      re-derived with each fold's predictions left out of the derivation (§5.3), and
      SNP2pop's **independently published** 10-group collapse (§2.5) is scored on the same
      predictions for comparison (§5.4).
16. **Confidence intervals**: Wilson score intervals at 95%, computed on the held-out
    counts. These treat samples as independent; the phase 3 set is nominally unrelated (see
    §11.7 on cryptic relatives).
17. **Calibration**: 10 equal-width bins of the reported confidence, with expected
    calibration error `Σ (n_b/N)·|mean confidence − empirical accuracy|`.
18. **Missingness**: each test genotype independently forced to 0 ALT copies with
    probability 0, 2%, 5% and 10%, which is exactly what genoscope's storage model does to
    a site with no row. Both accuracy and the *shift in which groups get called* are
    reported, because a bias toward the reference allele is not symmetric across
    populations.
19. **Simulated admixture**: for held-out pairs of individuals from two populations, one
    recombinant gamete is drawn from each parent's two phased haplotypes with Poisson
    crossovers at 1 cM/Mb, and summed — a true F1. A backcross (25% of population B) is
    built by crossing the simulated F1 back to a second held-out individual from
    population A. Both parents are always in the test fold.
20. **A population the reference lacks**: leave-one-population-out. The 26th population's
    samples are scored against frequencies for the other 25 only. This is the closest
    available proxy for a user from the Middle East, Central Asia, Oceania or most of
    Africa and eastern Europe, who has no reference population at all.

---

## 5. Results

Everything in this section is **[measured]** on held-out predictions over all 2,504
reference samples, 5-fold stratified cross-validation, unless a row says otherwise. Raw
numbers in `results.json`.

### 5.1 Accuracy as a function of marker count

Pool: 225,600 candidate biallelic SNVs on chr8, 15, 20, 21, 22. Per fold, 161,422–161,634
passed the training-fold MAF filter and **22,587–22,757** survived LD pruning at r² < 0.1 —
so 20,000 markers is close to the whole independent signal these five chromosomes contain.
Folds: 511, 506, 502, 497, 488 samples. Study runtime **147.5 s** for the run that produced
the committed `results.json` (468 s on the first, cold-cache run).

| markers used | 26-pop top-1 | 26-pop top-2 | within-continent (oracle) | 5 superpopulations |
|---|---|---|---|---|
| 500 | 67.5% (65.6–69.3) | 88.2% | 68.3% | 98.9% (98.4–99.2) |
| 2,000 | 78.2% (76.6–79.8) | 94.3% | 78.9% | 99.0% (98.6–99.4) |
| 5,000 | 82.1% (80.5–83.5) | 96.2% | 82.7% | 99.1% (98.7–99.4) |
| **20,000** | **84.9% (83.5–86.3)** | 96.5% | 85.7% | **99.1% (98.6–99.4)** |

CIs are Wilson 95%. "Within-continent (oracle)" is accuracy among the populations of the
true superpopulation, given the superpopulation for free — it tracks the unconditional
number almost exactly, which says the 26-population errors are **essentially all
within-continent**. That is the single most important fact in this study: the continent is
already solved at 500 markers (98.9%), and every marker after that buys only
within-continent resolution.

Returns diminish steeply: 500 → 2,000 buys +10.7 points, 2,000 → 5,000 buys +3.9,
5,000 → 20,000 buys +2.8. The superpopulation number does not move at all across a
40-fold range of marker counts.

### 5.2 Confusion at 26 populations

At 20,000 markers, 26-way top-1 is **84.9%**, and the errors are not spread evenly — they
sit in a handful of pairs.

| population | n | top-1 | 95% CI | most often called instead |
|---|---|---|---|---|
| ASW | 61 | **34.4%** | 23.7–47.0 | ACB 33, YRI 3 |
| GBR | 91 | **45.1%** | 35.2–55.3 | CEU 50 |
| ACB | 96 | 60.4% | 50.4–69.6 | YRI 27, ASW 10 |
| MXL | 64 | 60.9% | 48.7–71.9 | CLM 14, PEL 9 |
| CHB | 103 | 72.8% | 63.5–80.5 | CHS 27 |
| GIH | 103 | 76.7% | 67.7–83.8 | PJL 16, ITU 5 |
| CEU | 99 | 77.8% | 68.6–84.8 | GBR 22 |
| ESN | 99 | 78.8% | 69.7–85.7 | YRI 21 |
| ITU | 102 | 80.4% | 71.6–86.9 | STU 17, PJL 3 |
| CLM | 94 | 81.9% | 72.9–88.4 | IBS 7, MXL 5 |
| STU | 102 | 83.3% | 74.9–89.3 | ITU 15 |
| PEL | 85 | 88.2% | 79.7–93.5 | MXL 9 |
| PUR | 104 | 88.5% | 80.9–93.3 | IBS 5, ASW 4 |
| CHS | 105 | 88.6% | 81.1–93.3 | CHB 12 |
| IBS | 107 | 90.7% | 83.6–94.8 | TSI 8, CEU 2 |
| PJL | 96 | 92.7% | 85.7–96.4 | ITU 5, STU 2 |
| BEB | 86 | 94.2% | 87.1–97.5 | ITU 5 |
| CDX | 93 | 94.6% | 88.0–97.7 | KHV 4 |
| TSI | 107 | 96.3% | 90.8–98.5 | IBS 4 |
| KHV | 99 | 97.0% | 91.5–99.0 | CHS 2, CDX 1 |
| YRI | 108 | 97.2% | 92.1–99.1 | ESN 3 |
| FIN | 99 | 98.0% | 92.9–99.4 | CEU 2 |
| MSL | 85 | 98.8% | 93.6–99.8 | GWD 1 |
| JPT | 104 | 99.0% | 94.8–99.8 | CHB 1 |
| GWD | 113 | 100.0% | 96.7–100.0 | — |
| LWK | 99 | 100.0% | 96.3–100.0 | — |

**This table is the whole argument against 26-population output.** Every bottom entry is
either (a) a pair the literature already says is inseparable — CEU/GBR, CHB/CHS, ITU/STU,
ESN/YRI, IBS/TSI (§2.3, §2.4) — or (b) a recently admixed sample set whose "correct" answer
is a mixture proportion, not an ancestry: ASW, ACB, MXL, CLM, PUR. Telling a user "you match
the British samples" when the method is right 45.1% of the time, and names CEU the other 50
times out of 91, is exactly the claim the product bar forbids.

Superpopulation, as a sanity check: AFR 99.5% (98.7–99.8), AMR 94.2% (91.3–96.2),
EAS 100.0%, EUR 100.0%, SAS 100.0% — all n ≥ 347. AMR is the only continental group that is
not essentially perfect, and §5.7/§5.9 explain why (it is itself an admixture).

### 5.3 Where the merge wants to go, and the cut

Agglomerative merge driven by the symmetric held-out cross-call rate (§4.4). The order is
read off my own confusion matrix with no reference to the literature, so it is an
independent check on §2.4's F_ST table:

| from → to | merged | cross-call rate | published F_ST (§2.4) |
|---|---|---|---|
| 26 → 25 | CEU + GBR | 0.379 | **0.0003** (lowest in the matrix) |
| 25 → 24 | ACB + ASW | 0.274 | 0.0026 |
| 24 → 23 | CHB + CHS | 0.188 | 0.0011 |
| 23 → 22 | ITU + STU | 0.157 | 0.0012 |
| 22 → 21 | MXL + PEL | 0.121 | not among the quoted rows |
| 21 → 20 | ESN + YRI | 0.116 | 0.0009 |
| 20 → 19 | {ACB,ASW} + {ESN,YRI} | 0.085 | — (not a single pair) |
| 19 → 18 | GIH + PJL | 0.080 | 0.0037 |
| 18 → 17 | CLM + {MXL,PEL} | 0.078 | — |
| 17 → 16 | IBS + TSI | 0.056 | 0.0016 |
| 16 → 15 | {ITU,STU} + {GIH,PJL} | 0.050 | — |
| 15 → 14 | CDX + KHV | 0.026 | 0.0019 |
| 14 → 13 | PUR + {CLM,MXL,PEL} | 0.020 | — |
| 13 → 12 | {IBS,TSI} + {CLM,MXL,PEL,PUR} | 0.027 | — ⚠ |
| 12 → 11 | BEB + {GIH,ITU,PJL,STU} | 0.010 | 0.0022 (BEB–STU) |
| 11 → 10 | {CHB,CHS} + {CDX,KHV} | 0.010 | — |

**The agreement with the published F_ST table is good but not exact, and the disagreement is
itself informative.** My algorithm makes **nine** single-population merges first; **eight of
them are among the eleven lowest-F_ST rows quoted in §2.4** — CEU–GBR 0.0003 (rank 1),
ESN–YRI 0.0009 (2), CHS–CHB 0.0011 (3), ITU–STU 0.0012 (4), IBS–TSI 0.0016 (5),
CDX–KHV 0.0019 (6), ACB–ASW 0.0026 (9), GIH–PJL 0.0037 (joint 10). **[measured,
cross-checked against a quoted table]** Ranks are within §2.4's quoted rows, which are a
selection from the supplement rather than the full 325-pair matrix. The merge order is
therefore clearly tracking the same structure F_ST tracks, and is not an artefact of my
marker choice.

Three honest discrepancies:

- **MXL + PEL is my fifth merge but is not among the quoted low-F_ST rows** (the supplement
  row I have for that block is PEL–PUR at 0.0564, which is high). Two Indigenous-American-
  and-European admixed populations are *far* more confusable to a classifier than a drift
  statistic suggests, because what separates them is a mixture proportion rather than drift.
- **ACB + ASW is my second merge but only the ninth-lowest quoted F_ST pair** (0.0026), and
  **GIH + PJL is my eighth merge but joint tenth** (0.0037). Same explanation for ACB/ASW:
  both are admixed, so a likelihood classifier confuses them far more than F_ST predicts.
- **GWD + MSL (F_ST 0.0037, joint tenth) is never merged** in my 18 groups: they are called
  at 100.0% and 98.8% respectively, so the classifier separates them *better* than their
  F_ST suggests — the opposite direction of error from ACB/ASW.

So: F_ST predicts the *drift* structure, and the confusion matrix measures what a classifier
can actually do. They agree on the unadmixed populations and diverge, in both directions, on
the admixed ones. That divergence is the reason the shipped partition is based on the
confusion matrix rather than on F_ST, and the reason the American block is kept whole.

**⚠ The 13 → 12 merge is where blind agglomeration must be overruled.** It merges IBS+TSI
(Iberian and Tuscan) with the entire American block. That is not a similarity statement
anyone should ship: it happens because the American reference samples carry substantial
European ancestry, so a European sample is "closer" to them than the remaining groups are
to each other. Any partition taken straight off the dendrogram below 13 groups is
unusable. The shipped partition (§5.4) is therefore **hand-defined and then measured**, not
read off the cut.

Accuracy along the agglomerative path, with the caveat above:

| groups | overall | weakest group |
|---|---|---|
| 26 | 84.9% | 34.4% |
| 24 | 89.5% | 60.9% |
| 21 | 93.1% | 76.7% |
| 19 | 95.3% | 76.7% |
| 18 | 95.9% | 81.9% |
| 17 | 96.7% | 88.5% |
| 15 | 98.0% | 88.5% |
| 13 | 98.4% | 94.2% |
| 12 | 99.0% | 94.2% ⚠ (includes the bad EUR+AMR merge) |
| 11 | 99.2% | 98.0% ⚠ |
| 10 | 99.4% | 98.0% ⚠ |
| 5 | 100.0% | 99.9% |

**Stability.** Re-deriving the merge with each fold's own calls removed produced 18 groups
every time, but the *same* 18 groups in only **1 of 5 folds [measured]**. Exactly where it
moved, read off `results.json`:

- **European block: identical in all five folds** — always `{CEU,GBR}`, `FIN`, `IBS`, `TSI`.
- **South Asian block: identical in all five folds** — always `{GIH,PJL}`, `{ITU,STU}`,
  `BEB`.
- **East Asian block: identical in all five folds** — always `{CHB,CHS}`, `CDX`, `KHV`,
  `JPT`.
- **African block: varied in one respect** — `{ACB,ASW,ESN,YRI}` in 2 folds,
  `{ACB,ASW,YRI}` with `ESN` standing alone in 3.
- **American block: varied the most** — `{CLM,MXL,PEL}`+`PUR` in 3 folds, `{MXL,PEL}`+`CLM`
  +`PUR` in 1, `{CLM,MXL}`+`PEL`+`PUR` in 1.

So the instability is confined to exactly the two blocks whose populations are recently
admixed, which is both reassuring and the reason the shipped partition (§5.4) **does not
split the American block at all** and keeps the whole `{ACB,ASW,ESN,YRI}` block together.
It is still recorded as a real weakness in §11.8: a grouping derived from one's own
confusion matrix is circular, and this check bounds that circularity rather than removing
it.

### 5.4 The shipped partition, and the published one

Six partitions, all scored on the **same** held-out 26-population calls at 20,000 markers,
so the comparison is apples to apples. Two scoring rules are reported, because they differ:
**mapped** takes the 26-population argmax and maps it to its group; **posterior** sums the
tempered population posteriors inside each group and takes the argmax of the sums. The
second is what the tool would do (§4.3), and it is the one J2 decides on.

| partition | groups | overall (mapped) | overall (posterior) | weakest group (posterior) |
|---|---|---|---|---|
| `derived` (my 18-group cut) | 18 | 95.9% (95.1–96.6) | 95.9% | CLM 81.9% |
| `refined14` | 14 | 97.6% (97.0–98.2) | 97.4% | **BEB 86.0%** |
| **`refined13` (recommended)** | **13** | **97.6% (97.0–98.2)** | **97.6% (96.9–98.1)** | **BEB+GIH+PJL 93.0%** |
| `refined12` | 12 | 98.6% (98.1–99.0) | 98.5% | CLM+MXL+PEL+PUR 93.4% |
| `snp2pop10` (published, PMID 32179800) | 10 | 98.8% (98.3–99.2) | — | CLM+MXL+PEL+PUR 94.2% (mapped) |
| `superpop5` (continents) | 5 | 99.1% (98.6–99.4) | — | AMR 94.2% (mapped) |

The two rules agree to within 0.2 points on every partition's **overall** accuracy. Where
they diverge sharply is at the **group** level: in `refined14` the posterior rule costs BEB
**8.2 points** (94.2% mapped → 86.0% posterior), because a singleton group's single
posterior competes against multi-population sums. See "Why 13" below.

**The published `snp2pop10` partition and my own confusion-derived grouping agree almost
completely** (§2.5), which is the strongest available evidence that the grouping is not an
artefact of my marker panel: an independent group, with a different method and a different
marker set, collapsed the same 26 populations into the same ten blocks. `refined13` differs
from `snp2pop10` by **three splits and nothing else**: it separates GWD from MSL, splits
`{CDX,CHB,CHS,KHV}` into `{CHB,CHS}` and `{CDX,KHV}`, and splits South Asia into
`{BEB,GIH,PJL}` and `{ITU,STU}`. It adds no merge SNP2pop did not make, and like SNP2pop it
keeps the four American populations as a single block.

**My numbers also land where SNP2pop's did.** They report 26-group cross-validated accuracy
of **75–85%** and over **99%** after collapsing to 10 groups **[quoted]**; I measure
**84.9%** at 26 and **98.8%** on their partition **[measured]**. My 26-group figure sits
inside their stated range; my 10-group figure is 0.2–0.4 points below their "over 99%", which
is as close as two different marker sets and classifiers could reasonably land. Two
independent studies converging on the same two numbers is the strongest evidence in this
document that the resolution limit is a property of the reference data rather than of my
method.

**`refined13`, called the way the tool would call it** — argmax of the summed tempered
population posteriors within each group. Overall **97.6% (96.9–98.1)**:

| group (proposed label) | 1000 Genomes populations | n | top-1 | 95% CI | most often mistaken for |
|---|---|---|---|---|---|
| North-west Europe | CEU, GBR | 190 | 100.0% | 98.0–100.0 | — |
| Kenya | LWK | 99 | 100.0% | 96.3–100.0 | — |
| Southern Europe | IBS, TSI | 214 | 99.5% | 97.4–99.9 | CEU+GBR (1) |
| East Asia (north) | CHB, CHS | 208 | 99.5% | 97.3–99.9 | CDX+KHV (1) |
| West Africa + Atlantic diaspora | ACB, ASW, ESN, YRI | 364 | 99.2% | 97.6–99.7 | the Americas (3) |
| Gambia | GWD | 113 | 99.1% | 95.2–99.8 | West Africa (1) |
| Japan | JPT | 104 | 99.0% | 94.8–99.8 | CHB+CHS (1) |
| Sierra Leone | MSL | 85 | 98.8% | 93.6–99.8 | GWD (1) |
| South-east Asia | CDX, KHV | 192 | 98.4% | 95.5–99.5 | CHB+CHS (3) |
| South India / Sri Lanka | ITU, STU | 204 | 98.0% | 95.1–99.2 | BEB+GIH+PJL (4) |
| Finland | FIN | 99 | 97.0% | 91.5–99.0 | CEU+GBR (3) |
| The Americas (admixed) | CLM, MXL, PEL, PUR | 347 | 93.4% | 90.3–95.5 | IBS+TSI (18) |
| Northern South Asia | BEB, GIH, PJL | 285 | 93.0% | 89.4–95.4 | ITU+STU (20) |

**Every group is right at least 93% of the time, eleven of thirteen at least 97%.**

**Why 13 and not 12, 14 or 18.**

- **12 → 13** costs 0.9 points overall (98.5% → 97.6% from the group posterior) and buys a
  genuine north/south split of the Indian subcontinent — Bangladesh + Gujarat + Punjab
  versus Telugu + Tamil — with **both** sides at 93.0% and 98.0%. This is a real geographic
  cline, not a statistical artefact, and the South Asian block was identical in all five
  fold-stability runs. It is also the kind of answer a user would actually find interesting,
  which is the product bar.
- **13 → 14** (splitting Bangladesh off on its own) is *free* on the mapped metric — both
  score 97.64% — but **not** free from the group posterior: as a singleton group, BEB drops
  to **86.0%**, because summing one population's posterior competes against a two-population
  sum. **[measured]** That is a real and slightly counter-intuitive property of the group
  rule — it penalises small groups — and it is enough to rule out the 14-group partition.
- **13 → 18** costs 1.7 more points overall and drops the weakest group to **81.9%**, which
  fails the floor outright. The splits it buys are ones I refuse on independent grounds:
  splitting the American block three ways (an admixture-proportion difference, J7, and the
  block that was least stable across folds, §5.3) and splitting IBS from TSI (90.7%,
  Spain-vs-Italy, nationality-adjacent).
- **13 → 14 by splitting CDX from KHV was measured and rejected.** On the *mapped* metric
  it looked viable: 97.4%, CDX 94.6%, KHV 97.0%, and the East Asian block was stable in all
  five folds. Under the **shipped group-posterior rule** it is not. Both arms below were run
  on the same re-extracted pool, same folds, same 20,000 markers, so they compare line by
  line (see the provenance note at the end of this subsection):

  | group | 13 groups | 14 groups (CDX/KHV split) |
  |---|---|---|
  | **overall** | **97.4% (96.7–98.0)** | **97.1% (96.4–97.7)** |
  | CEU+GBR | 100.0% | 100.0% |
  | GWD | 100.0% | 100.0% |
  | LWK | 100.0% | 100.0% |
  | CHB+CHS | 99.5% | 99.5% |
  | ACB+ASW+ESN+YRI | 99.2% | 99.2% |
  | IBS+TSI | 99.1% | 99.1% |
  | JPT | 99.0% | 99.0% |
  | CDX+KHV → CDX / KHV | **97.9% (94.8–99.2)** | **CDX 94.6% (88.0–97.7) · KHV 92.9% (86.1–96.5)** |
  | ITU+STU | 97.5% | 97.5% |
  | FIN | 97.0% | 97.0% |
  | MSL | 96.5% | 96.5% |
  | CLM+MXL+PEL+PUR | 93.9% | 93.9% |
  | BEB+GIH+PJL | 92.6% | 92.6% |
  | group-posterior ECE | **0.047** | 0.059 |
  | mean confidence | 0.928 | 0.912 |
  | coverage at the 0.60 abstention threshold | **97.7%** | 96.2% |

  Splitting the pair costs **0.3 points overall**, turns one group at 97.9% into two at
  94.6% and **92.9%**, worsens calibration (ECE 0.047 → 0.059), and costs 1.5 points of
  coverage at the shipped abstention threshold. Every other group is identical to the
  decimal, as it must be — the split touches nothing else. **The singleton penalty is real
  and it is the whole story**: KHV loses **5.0 points** relative to the merged group purely
  because one population's posterior now competes against multi-population sums, exactly as
  the BEB result predicted. The tempering factor (T ≈ 0.0253), the 26-population accuracy,
  and the between/outside rule (threshold 0.003475 per marker, 5.0% false alarm on unadmixed
  samples by construction, 43.3% of the admixed reference populations flagged) are
  partition-independent and identical in both arms.

  **Verdict: the 93% floor does not hold for 14 groups, so 13 stands.** One honest footnote:
  on this re-extracted pool the 13-group partition's own weakest group, BEB+GIH+PJL, measures
  **92.6% (89.0–95.1)** rather than the 93.0% in the main run — so Northern South Asia sits
  *at* the floor, not above it, and which side of 93% it lands on is within measurement
  noise. That is an argument for treating 93% as "about 93%", not for shipping a 14th group
  that adds a second group there.

  **Provenance of this comparison [measured].** The haplotype matrices for the main run had
  been deleted, so the five chromosomes were re-downloaded and re-extracted. The strict-mask
  file I could retrieve is not byte-identical to the one used before (chr22 candidates 84,291
  vs 84,594; pool 225,291 vs 225,600 markers; pruned 22,624–22,790 vs 22,587–22,757), so the
  two arms above are comparable with **each other** but are offset by ~0.2 points from the
  rest of §5. Raw numbers under `cdx_khv_split_followup` in `results.json`; reproduce with
  `SHIP_PARTITION=refined14_ea`.

Partition × marker count — note that **the group answer is far more robust to a small panel
than the population answer is**:

| markers | derived 18 | refined14 | **refined13** | refined12 | snp2pop10 | superpop5 |
|---|---|---|---|---|---|---|
| 500 | 78.9% | 85.1% | **85.7%** | 89.2% | 92.0% | 98.9% |
| 2,000 | 89.9% | 93.7% | **94.0%** | 96.2% | 97.1% | 99.0% |
| 5,000 | 93.3% | 96.5% | **96.6%** | 97.7% | 98.2% | 99.1% |
| 20,000 | 95.9% | 97.6% | **97.6%** | 98.6% | 98.8% | 99.1% |

At 2,000 markers `refined13` is already at 94.0% — within 3.6 points of its 20,000-marker
value, on a data file 3.5 MB smaller (§5.10). Below 2,000 markers every finer-than-continent
partition degrades fast, and below 500 none of them is defensible.

### 5.5 Calibration: the posterior is badly overconfident until tempered

This is the clearest measured result in the study, and the one the existing `infer_ancestry`
tool gets wrong.

**Raw naive-Bayes posterior over 26 populations**: mean confidence **0.996**, actual
accuracy **0.849**. Expected calibration error **0.146**. 2,468 of 2,504 samples land in the
0.9–1.0 bin, where the mean stated confidence is 0.999 and the empirical accuracy is 0.855.
**[measured]**

| raw posterior bin | n | mean confidence | accuracy |
|---|---|---|---|
| 0.5–0.6 | 7 | 0.555 | 0.429 |
| 0.6–0.7 | 3 | 0.633 | 0.333 |
| 0.7–0.8 | 12 | 0.747 | 0.417 |
| 0.8–0.9 | 14 | 0.879 | 0.643 |
| 0.9–1.0 | 2,468 | **0.999** | **0.855** |

In other words the raw posterior says "99.9% sure" and is wrong one time in seven. It is not
a probability; it is an argmax with decoration. This is exactly the behaviour
Niculescu-Mizil & Caruana 2005 describe (§2.6): the independence assumption pushes
probabilities to 0 and 1. With ~22,700 LD-pruned markers the log-likelihood gaps are
hundreds of nats, so the softmax saturates.

**Tempering fixes it with one number.** Fitting a single temperature `T` out-of-fold by
minimising held-out NLL gives **T ≈ 0.0253** **[measured]** (per fold: 0.0249, 0.0249,
0.0268, 0.0249, 0.0249 — stable to 1 significant figure across folds). That is a divisor of
≈ 40 on the log-likelihood: the 20,000 correlated markers carry roughly the decisive weight
of **≈ 500 independent ones**. That ratio is itself an interesting measured quantity and it
is the "effective number of independent markers" of §2.6, obtained empirically.

After tempering, ECE falls from 0.146 to **0.086**, and the bins become usable:

| tempered bin | n | mean confidence | accuracy |
|---|---|---|---|
| 0.3–0.4 | 35 | 0.364 | 0.571 |
| 0.4–0.5 | 160 | 0.458 | 0.519 |
| 0.5–0.6 | 327 | 0.551 | 0.670 |
| 0.6–0.7 | 329 | 0.650 | 0.815 |
| 0.7–0.8 | 382 | 0.752 | 0.893 |
| 0.8–0.9 | 362 | 0.848 | 0.920 |
| 0.9–1.0 | 907 | 0.979 | 0.951 |

Still slightly under-confident in the middle and over-confident at the top, but a stated
0.65 now means about 0.8 rather than about 0.85-at-0.999.

**The group posterior is better calibrated than either.** Summing tempered population
posteriors within each `refined13` group gives ECE **0.048**, accuracy 0.976 against mean
confidence 0.928 — i.e. **conservative**, which is the right direction to err:

| group posterior bin | n | mean confidence | accuracy |
|---|---|---|---|
| 0.4–0.5 | 6 | 0.447 | 0.500 |
| 0.5–0.6 | 44 | 0.550 | 0.682 |
| 0.6–0.7 | 82 | 0.654 | 0.829 |
| 0.7–0.8 | 151 | 0.760 | 0.921 |
| 0.8–0.9 | 343 | 0.857 | 0.977 |
| 0.9–1.0 | 1,878 | 0.976 | **0.995** |

Every bin is under-confident: a stated 0.76 delivers 0.92, a stated 0.98 delivers 0.995.
**This is the number the tool should show the user**, and it is the only confidence figure
in this document I would be willing to put in front of a lay person.

**Abstention buys very little, because the base rate is already high.** Refusing to answer
below a group-posterior threshold (`refined13`):

| threshold | coverage | accuracy when reported |
|---|---|---|
| 0.0 | 100.0% | 97.6% (96.9–98.1) |
| 0.5 | 99.8% | 97.7% (97.0–98.2) |
| 0.6 | 98.0% | 98.2% (97.6–98.7) |
| 0.7 | 94.7% | 98.7% (98.2–99.1) |
| 0.8 | 88.7% | 99.2% (98.7–99.5) |
| 0.9 | 75.0% | 99.5% (99.0–99.7) |

Giving up 11.3% of users to go from 97.6% to 99.2% is a poor trade; giving up 2.0% to reach
98.2% is nearly free. **Recommended: threshold 0.60** — it costs almost no coverage and it
catches the genuinely ambiguous calls. The abstention message should say "between groups",
which is also what the §5.7 rule says.

### 5.6 Missing genotypes forced to 0 ALT copies

This is the data-model risk: a panel site with no row in `variants` is scored as hom-ref,
whether it truly is hom-ref or merely not callable. Simulating that by forcing a random
fraction of each held-out sample's panel sites to 0 ALT copies:

| sites forced to 0 ALT | 26-pop top-1 | `refined13` groups (95% CI) |
|---|---|---|
| 0% | 84.9% | 97.6% (97.0–98.2) |
| 2% | 85.1% | 97.6% (97.0–98.2) |
| 5% | 85.4% | 97.6% (96.9–98.1) |
| 10% | 82.9% | 97.4% (96.7–97.9) |

**[measured]** The effect is negligible — smaller than the fold-to-fold noise — up to 10%.
At 2% and 5% the 26-population number even rises slightly, which is noise, not signal.

Two reasons it is this benign. First, the markers are common by construction (MAF ≥ 0.05 in
the training fold), so forcing a site to 0 ALT removes evidence rather than inventing
evidence for a particular population. Second, the penalty is shared: every population's
log-likelihood takes a hit at a zeroed site, and only the *difference* between populations
decides the call.

**The call distribution barely shifts either.** At 10% missing, no group's share of calls
moves by more than 0.8 percentage points (the largest: Northern South Asia
10.78% → 11.54%, South India/Sri Lanka 8.75% → 7.99%). There is no systematic drift toward the group with the lowest ALT
frequencies, which was the failure I was looking for.

**The real protection is still the refusal rule**, not this robustness: the scorer requires
≥ 80% of panel sites to be either matched or legitimately absent and refuses otherwise
(§6.6).
This experiment says that if the refusal rule passes, the answer is safe.

### 5.7 Simulated admixture, and the "between or outside" rule

**The rule.** For each genome, compare the best single-population log-likelihood with the
best 50/50 two-population frequency mixture, and divide the gain by the marker count. The
threshold is the 95th percentile of that statistic over the **unadmixed** reference
populations only (everything except the AMR superpopulation, ASW and ACB; n = 2,000) — so
the false-alarm rate on unadmixed samples is **5.0% by construction**. Measured threshold:
**0.00342 log-likelihood units per marker** at 20,000 markers.

**False alarms are not uniform** — and the pattern is informative rather than alarming:

| superpopulation | flagged | population detail |
|---|---|---|
| EAS | 1.2% | CDX 0.0%, CHB 0.0%, JPT 0.0%, KHV 2.0%, CHS 3.8% |
| EUR | 2.8% | CEU 0.0%, GBR 0.0%, TSI 0.0%, IBS 4.7%, **FIN 9.1%** |
| SAS | 14.1% | STU 3.9%, ITU 6.9%, PJL 16.7%, BEB 18.6%, **GIH 25.2%** |
| AFR | 15.3% | ESN/LWK/YRI 0.0%, GWD 2.7%, MSL 9.4%, **ACB 52.1%, ASW 65.6%** |
| AMR | 39.8% | PEL 27.1%, PUR 32.7%, CLM 47.9%, **MXL 56.2%** |

**[measured]** The populations the rule fires on most are precisely the ones that *are*
admixed or structured: ASW (African-American, 65.6%), ACB (African-Caribbean, 52.1%), the
four American sets, and the northern South Asian sets. Overall **45.2%** of the genuinely
admixed reference populations (AMR + ASW + ACB) are flagged. FIN's 9.1% is the one
suspicious entry — Finns are a drifted isolate, not an admixture, and a CEU-plus-something
mixture apparently fits them slightly better than any single reference set; this is a true
false alarm and is listed in §6.

**Simulated first-generation admixture** (recombinant gametes from *held-out* parents,
Poisson crossovers at 1 cM/Mb). This is the headline result of the section:

| cross | n | F1 flagged | F1 top call | backcross flagged | backcross top call |
|---|---|---|---|---|---|
| CEU × YRI | 99 | **100.0%** | ASW 99 | 97.0% | PUR 86 |
| IBS × YRI | 107 | **100.0%** | ASW 107 | 93.5% | PUR 89 |
| YRI × CHB | 103 | **100.0%** | ASW 103 | 90.3% | ACB 59 |
| CEU × CHB | 99 | **100.0%** | CLM 60, BEB 39 | 80.8% | CEU 49 |
| CEU × GIH | 99 | **100.0%** | GIH 43, PJL 30 | 57.6% | CEU 74 |
| TSI × GIH | 103 | **100.0%** | GIH 52, TSI 26 | 54.4% | TSI 96 |
| YRI × LWK | 99 | 98.0% | YRI 68, LWK 30 | 19.2% | YRI 96 |
| CHB × JPT | 103 | 91.3% | JPT 61, CHB 36 | 28.2% | CHB 83 |
| FIN × TSI | 99 | 90.9% | CEU 54, FIN 25 | 52.5% | FIN 84 |
| CEU × TSI | 99 | **49.5%** | TSI 44, CEU 38 | 23.2% | CEU 69 |
| GIH × PJL | 96 | **47.9%** | GIH 56, PJL 38 | 34.4% | GIH 76 |
| CEU × GBR | 91 | **1.1%** | CEU 59, GBR 31 | 1.1% | CEU 65 |

Read this table as **two separate results**:

1. **Cross-continental admixture is caught essentially every time** — 100% for every
   continent-crossing F1 tested, and 54–97% even for a backcross (75%/25%) — the low end
   being the two Europe×South-Asia backcrosses, CEU×GIH 57.6% and TSI×GIH 54.4%. Crucially, the
   *single-population* answer for such a genome is actively misleading: a CEU×YRI F1 is
   called **ASW** 99 times out of 99, and a CEU×CHB F1 is called **CLM** or **BEB**. The
   method does not fail gracefully on admixture; it confidently names a reference
   population that is itself admixed. Without the mixture rule, the tool would tell a
   person with one European and one West African parent that they resemble the
   African-American reference samples — true in a narrow statistical sense, grossly
   misleading as an ancestry statement. **The mixture rule is not optional.**
2. **Within-group admixture is correctly *not* flagged**: CEU × GBR fires 1.1% of the time
   (as it should — they are the same shipped group), CEU × TSI 49.5%, GIH × PJL 47.9%. This
   is the right behaviour: a British-Italian F1 is not "between groups" in any sense the
   user would care about, and a flag there would be noise.

**The cheap mixture search is as good as the exhaustive one.** Restricting the pair search
to the top 6 single populations (15 pairs instead of 325) gives: flag disagreement
**0.20%**, identical flags on 98.6% of samples, Pearson r = **0.995**, maximum absolute
difference 0.014 per marker. **[measured]** The restriction is free, and it is what makes
the runtime in §5.10 possible.

### 5.8 Pool depth, and what a genome-wide panel should do

The whole study runs on 13.1% of the accessible autosome, so the key question is whether
accuracy is limited by the **number of markers used** or by the **depth of the pool they are
chosen from**. Holding the marker count fixed and varying the pool:

| pool | accessible Mb | LD-pruned pool | n = 500 | n = 2,000 |
|---|---|---|---|---|
| chr22 | 23.4 | 2,605 | 56.9% / 79.5% | 64.2% / 86.3% |
| chr21+22 | 49.7 | 5,065 | 60.2% / 81.0% | 71.5% / 90.9% |
| chr20+21+22 | 96.5 | 9,409 | 64.3% / 83.3% | 75.8% / 92.9% |
| all five | 270.4 | 22,724 | 67.5% / 85.7% | 78.2% / 94.0% |

(26-population / `refined13` group accuracy. **[measured]**)

**Pool depth matters, and it is not saturated.** At a fixed 2,000 markers, going from a
2,605-marker pool to a 22,724-marker pool buys **+14.0 points** of 26-population accuracy
(64.2% → 78.2%) and +7.7 points of group accuracy (86.3% → 94.0%). The markers themselves get better when
there are more to choose from, which is what informativeness-ranking is for.

**Extrapolation to genome-wide [estimated].** 2,064.6 Mb of the autosome is inside the
strict mask; this study covers 270.4 Mb of it. At the measured density of 0.84 pruned
markers per accessible Mb per 1,000 — concretely, 22,724 pruned markers from 270.4 Mb, i.e.
84 per Mb — a genome-wide pool would hold **≈ 173,000 LD-pruned markers**, about 7.6× this
study's. Three things follow:

- **The shipped panel size would not change, but every marker in it would be better.**
  Already at 20,000 markers the five chromosomes are nearly exhausted (22,587–22,757 pruned
  per fold), so the panel is currently "almost everything available" rather than a
  selection. Drawn from a 173,000-marker genome-wide pool it would be a genuine top-12%
  selection by informativeness. **The direction is certain; the magnitude is not.** The
  measured 8.7× pool-depth step bought +14.0 points at a fixed 2,000 markers — but it
  started from a 2,605-marker pool, where 2,000 markers is 77% of everything available, so
  it measures escape from a severe shortage rather than the value of a deeper pool near
  saturation. I will not turn it into a number for the genome-wide case. **This is the
  single biggest open question in the study** (§11.1).
- **The group numbers have little room to move.** `refined13` is at 97.6% and `superpop5` at
  99.1% on 13.1% of the genome. A genome-wide panel cannot improve those much; what it
  could do is make a *finer* partition viable — possibly the 18-group one, which is at
  95.9% here.
- **The 26-population answer would still not be shippable.** CEU/GBR at F_ST 0.0003 is not
  a marker-count problem (§2.4); Mathieson's and the 1000 Genomes authors' own statements
  say these pairs are not separable at any density with these sample sizes.

### 5.9 A population the reference lacks

The most likely real-world user is someone whose own ancestry is **not one of the 26**. I
simulated that by removing one population from the reference entirely and scoring its
samples against the remaining 25.

| held-out population | n | flagged as between/outside | nearest called | median posterior |
|---|---|---|---|---|
| ESN | 99 | **0.0%** | YRI 99 | 0.98 |
| JPT | 104 | **0.0%** | CHB 101, CHS 3 | 0.80 |
| FIN | 99 | **1.0%** | CEU 81, GBR 18 | 0.67 |
| CDX | 93 | **1.1%** | KHV 91 | 0.88 |
| GBR | 91 | **2.2%** | CEU 90 | 0.84 |
| CHB | 103 | 4.9% | CHS 102 | 0.97 |
| TSI | 107 | 6.5% | IBS 101, CEU 5 | 0.68 |
| PEL | 85 | 8.2% | MXL 84 | 1.00 |
| YRI | 108 | 9.3% | ESN 108 | 0.92 |
| STU | 102 | 12.7% | ITU 99 | 0.77 |
| CEU | 99 | 13.1% | GBR 91, IBS 8 | 0.76 |
| BEB | 86 | 29.1% | ITU 48, STU 38 | 0.50 |
| ITU | 102 | 27.5% | STU 93 | 0.69 |
| GWD | 113 | 30.1% | MSL 110 | 0.81 |
| CHS | 105 | 31.4% | CHB 95 | 0.89 |
| ASW | 61 | 42.6% | ACB 51 | 0.99 |
| IBS | 107 | 45.8% | TSI 76, CEU 27 | 0.55 |
| KHV | 99 | 58.6% | CDX 82 | 0.69 |
| PJL | 96 | 60.4% | ITU 38, GIH 36 | 0.50 |
| GIH | 103 | 61.2% | ITU 43, PJL 42 | 0.47 |
| LWK | 99 | 62.6% | YRI 62, ACB 35 | 0.56 |
| ACB | 96 | 68.8% | YRI 62, ASW 28 | 0.74 |
| MXL | 64 | 71.9% | CLM 37, PEL 25 | 1.00 |
| PUR | 104 | 76.9% | CLM 80 | 0.99 |
| CLM | 94 | 91.5% | PUR 46, MXL 28 | 0.93 |
| MSL | 85 | 92.9% | GWD 57, YRI 28 | 0.56 |

**[measured]** **This is the honest bad news of the study, and it is the reason §8 has a
mandatory "the panel is incomplete" sentence.**

The rule fires on an absent population only when that population is itself admixed or
structured relative to the rest (ASW, ACB, the American sets, MSL, LWK). For an absent
population that is simply *a different unadmixed place*, the method fails silently and
confidently: a held-out Japanese sample is called Han Chinese **101 times out of 104, with a
median posterior of 0.80 and a 0.0% between-groups flag**. Same for Finns (called CEU/GBR,
1.0% flagged), Dai (called KHV, 1.1%), British (called CEU, 2.2%), Esan (called YRI, 0.0%).

In other words: **the tool cannot tell you that you are from somewhere it has never seen.**
A user from Iran, Ethiopia, Poland, Indonesia, Papua New Guinea or the Arabian peninsula
will be told, with high stated confidence, that they resemble the nearest of 26 sample sets
— and that answer can be the wrong part of the continent. Mathieson & Scally predicted
exactly this in print (§2.7); here it is at 0–2% detection for five of the six cleanest
cases. No in-panel statistic fixes it, because the model has no term for "none of the
above". The only honest response is the wording rule.

### 5.10 Runtime and file size

**[measured]** on this machine, pure Python + SQLite, single sample, excluding the SQLite
read:

| markers | pure Python, single-population | + top-6 mixture search | total | numpy equivalent |
|---|---|---|---|---|
| 500 | 0.0051 s | 0.0070 s | 0.0121 s | 0.55 ms |
| 2,000 | 0.0105 s | 0.0153 s | 0.0258 s | 1.30 ms |
| 5,000 | 0.0222 s | 0.0325 s | 0.0547 s | 2.54 ms |
| 20,000 | 0.0702 s | 0.0966 s | **0.1667 s** | 12.72 ms |

At 20,000 markers the arithmetic is **0.17 s in pure Python**, a twelfth of the under-2 s
budget, and 13 ms with numpy. Cost is close to linear in marker count, as it should be, and
the mixture search is consistently ~1.4× the single-population pass.

**End-to-end check on the real shipped artefact [measured].** `prototype_panel.py build`
on the 225,600-marker pool produced the recommended 20,000-marker panel
(`161,502` markers passing MAF, `22,724` after LD pruning, **3,918,179 bytes** of JSON —
2,180 bytes more than the `3,915,999` in `results.json`, because `study.py` and
`prototype_panel.py` serialise the same markers with slightly different key order),
and `prototype_panel.py selftest` scored a synthetic genome against it in **0.575 s total**,
including parsing the 3.9 MB panel. The gap between 0.17 s of arithmetic and 0.58–0.81 s
end-to-end is almost entirely the JSON parse — which is the measured argument for J10's
SQLite recommendation. The output is the shape the tool would return:

```json
{"group": "CEU+GBR", "group_confidence": 0.999,
 "group_label": "the reference samples collected in England and Scotland, and from Utah
                 residents of northern and western European ancestry",
 "confident": true, "between_or_outside_reference_groups": false,
 "closest_two_population_mixture": ["GBR", "CEU"],
 "mixture_margin_per_marker": -0.00282,
 "nearest_populations": [{"population": "GBR", "score": 0.994},
                         {"population": "CEU", "score": 0.005},
                         {"population": "IBS", "score": 0.001}]}
```

Spot-checked for FIN, JPT, YRI, PEL, TSI and GBR; each got its own population first and a
plausible runner-up (YRI → ESN 0.004, TSI → IBS 0.001, GBR → CEU 0.005), and none was
falsely flagged as between-groups. **These confidences are inflated** — the self-test draws
each marker independently, so the synthetic genome carries no LD (§11.4); the real
calibration is §5.5's.

**The SQLite read path was measured too [measured].** I built a database with the *real*
`variants` schema and indexes copied from `webapp.py:229-244`, populated it with a synthetic
genome drawn from reference frequencies — only non-reference rows stored, as the data model
requires — and ran `prototype_panel.py score` against it:

| check | result |
|---|---|
| 20,000-marker panel, 13,519 stored rows (67.6% of panel sites) | **0.809 s total**, including panel load |
| `EXPLAIN QUERY PLAN` on the chunked `(chrom=? AND pos=?) OR …` query | `MULTI-INDEX OR` → `SEARCH variants USING INDEX idx_variants_pos` for every term |
| panel sites with no row at all | scored as 0 ALT copies, as intended |
| rows carrying a different ALT at a panel position | counted as unusable, **not** silently read as 0 |
| 45% of stored rows mutated to a non-panel ALT | refused: `{"available": false, "reason": "only 69.6% of the 20000 panel markers are usable in this genome", "usable_fraction": 0.6958}` |

So the whole runtime path — index-served position join, allele matching, refusal rule,
tempering, group posterior and mixture search — runs in **0.81 s at 20,000 markers**, inside
the under-2 s budget with room for the rest of `lineage()`. **The genome was synthetic**: no
real `result.sqlite` was available or used (§11.4), so the row counts and the per-population
no-call behaviour of a real short-read pipeline remain unverified, but the SQL, the schema
and the index behaviour are now measured rather than assumed.

**Panel file size [measured]**, one JSON record per marker (chrom, pos, ref, alt, and 26
population frequencies rounded to 4 decimal places):

| markers | JSON | gzipped |
|---|---|---|
| 500 | 0.10 MB | 0.03 MB |
| 2,000 | 0.39 MB | 0.12 MB |
| 5,000 | 0.98 MB | 0.29 MB |
| 20,000 | **3.92 MB** | 1.13 MB |

20,000 markers fits the ~5 MB budget as raw JSON, with 1.1 MB to spare. 5,000 markers fits
it four times over. A SQLite panel with frequencies as a packed binary blob would be
roughly half the JSON size; it is not needed at 20,000 markers and would be needed if a
genome-wide build ever pushed the panel past ~25,000.

---

## 6. Failure modes

Ordered by how badly they could mislead a lay reader.

### 6.1 A population the reference lacks is named its nearest neighbour, confidently

This is the worst one and the hardest to fix. 1000 Genomes has **no** reference samples from
the Middle East, Central Asia, Oceania, North Africa, the Horn of Africa, southern Africa,
eastern Europe, the Balkans, the Caucasus, Scandinavia outside Finland, Indigenous
populations of North America or Australia, or most of continental Africa and Asia. The
leave-one-population-out experiment (§5.9) measures exactly what happens: remove a
population from the reference and its members are confidently assigned to the genetically
nearest one that remains, and the between/outside rule fires for only a minority of them.

**There is no measurement in this study that detects this case, because there is no
reference data for it.** The mitigation is entirely in the wording (§8): the claim must be
"closest among these 26 reference sets", which is always true, never "you are from X".

### 6.2 Recent admixture that the rule misses

The mixture rule catches **100%** of simulated cross-continental F1s and 54–97% of
backcrosses (§5.7), but it has three measured holes.

- **Within-continent admixture is largely invisible**: a simulated CEU × TSI F1 is flagged
  49.5% of the time, GIH × PJL 47.9%, a CEU × TSI backcross 23.2%. A user with one British
  and one Italian grandparent will simply be told "north-west Europe" or "southern Europe"
  with no hint of the other side. This is partly by design — those two are one group or
  adjacent groups — but it means the tool **cannot** support any claim of the form "you are
  half X". §8.2 forbids such claims outright.
- **Three or more sources are not modelled at all.** The rule searches 50/50 *two*-way
  mixtures only. A genome with European, West African and Native American ancestry (the
  actual composition of the American reference populations) is scored against two-way
  mixtures and may well fit one of the admixed reference populations better than any
  mixture. Untested beyond the AMR false-alarm rate.
- **The 5% false-alarm rate is a design choice, not a measurement.** The threshold is set
  at the 95th percentile of the unadmixed reference populations, so 5% is true by
  construction. **FIN is the one population where that rate is clearly too high
  (9.1% flagged)**: Finns are a drifted isolate, and a CEU-plus-something mixture fits them
  better than any single reference set. One Finnish user in eleven will be told they look
  "between groups" when they are not. If that matters, the threshold can be set per
  superpopulation, which I did not try.

### 6.3 Confidence that is not confidence

Measured in §5.5: the raw naive-Bayes posterior over 26 populations has mean confidence
**0.996** against accuracy **0.849**, and 2,468 of 2,504 samples land in the 0.9–1.0 bin
where accuracy is 0.855. **Any number the raw model emits as a probability is wrong by
about 15 percentage points at the top of the range.**

Two consequences:

- The **existing `infer_ancestry` tool has this bug today.** `_score_ancestry` in
  `mcp_server/tools.py` sums per-marker log-likelihoods over SNPedia HapMap markers and
  softmaxes them with no temperature. It has far fewer markers, so the saturation is
  milder, but the direction is the same and it has never been measured. Whatever happens to
  `finer_ancestry`, `infer_ancestry`'s confidence should be either tempered or not shown.
- The fix is one float in the data file, and it must be **fitted out-of-fold**, not on the
  data the frequencies came from. §7's build script does this. If someone later regenerates
  the panel without re-fitting `T`, the posteriors silently become meaningless again while
  the accuracy stays the same — a failure mode with no symptom. The build script should
  write `T` and the panel in the same pass and the scorer should refuse a panel with no `T`.

### 6.4 The American reference populations

CLM, MXL, PEL and PUR are not ancestral groups; they are four present-day admixed
populations whose genomes are mixtures of European, Native American and (for CLM and PUR)
West African ancestry in *different proportions*. Measured consequences:

- In the shipped partition they are the **second** weakest group at **93.4%** from the group
  posterior (Northern South Asia is marginally lower at 93.0%); in the 12-group and 10-group
  partitions, where South Asia is one block, they are the weakest. Eleven of the thirteen
  groups are at 97% or better, so this group and Northern South Asia are the only two below
  97%. Their most common error is being called **IBS+TSI** — 18 of 347 — i.e. southern
  European. **[measured]**
- At the 26-population level they are near-unusable: MXL 60.9%, CLM 81.9%, PUR 88.5%. The
  distinction between them is a distinction in admixture *fraction*, so calling it is
  closer to estimating a percentage than to naming an ancestry — which is the thing this
  whole document refuses to do.
- The agglomerative merge wants to fuse them with southern Europe (§5.3, the 13 → 12 step),
  which is a direct measurement of how much European ancestry they carry.
- 39.8% of them trip the "between or outside" rule, correctly.

So this group is both the least accurate and the most easily misread, and it is also the
group most likely to match a user in the Americas. §8.4 therefore attaches a mandatory extra
sentence to it, and J7 records that I considered and rejected simply not reporting it.

### 6.5 Missing genotypes read as reference homozygotes

Measured in §5.6 and **this one turned out not to matter**: forcing 2%, 5% and 10% of panel
sites to 0 ALT copies changes the group answer by 0.0, 0.0 and 0.2 points respectively, and
shifts no group's share of calls by more than 0.8 points.

The residual risk is that my simulation dropped sites **at random**, and real missingness is
**clustered** — a low-coverage region, a failed capture, a region excluded by the pipeline's
own filters takes out contiguous markers that are also correlated with each other. Clustered
dropout of the same total magnitude removes more independent information than random dropout
of that magnitude. I did not test it (§11). The strict-mask requirement is the mitigation:
every panel marker is in a region the 1000 Genomes project found well-mappable, which is
where a short-read pipeline is least likely to fail.

### 6.6 Markers the genome records differently

A panel marker is only usable if the genome has either no row at that position (→ 0 ALT
copies) or a row whose `(ref, alt)` matches the panel's. A row with a *different* ALT at the
same position (a different SNV, or an indel that `bcftools norm` left-aligned onto the same
coordinate) cannot be scored and is counted, not silently treated as 0 — otherwise a genome
that is in fact heterozygous for something else would be scored as a reference homozygote.
`prototype_panel.py` reports `rows_with_other_alleles`; the tool should degrade to
`available: false` if usable markers fall below 80% of the panel. **This threshold is a
guess, not a measured value** — the missingness curve in §5.6 is the only evidence behind
it, and it was measured with random, not clustered, dropout.

### 6.7 Within-group heterogeneity presented as a group

Every group in the shipped partition contains populations that are *not* interchangeable.
"IBS+TSI" merges Iberians and Tuscans; "BEB+GIH+PJL" merges Bengali, Gujarati and Punjabi
cohorts spanning Bangladesh to Pakistan; "ACB+ASW+ESN+YRI" merges two Nigerian populations
with two recently admixed diaspora cohorts; "CLM+MXL+PEL+PUR" merges four American cohorts
whose admixture proportions differ substantially. The group is a statement about *what this method
can resolve*, not about those populations being alike. §8.1.3 makes the tool say so.

### 6.8 Reference-panel sample sizes are small and uneven

61 (ASW) to 113 (GWD) individuals per population. The Laplace-smoothed frequency of a
marker seen once in ASW is 2/124 = 1.6%; the same count in GWD is 2/228 = 0.9%. The
likelihood therefore has systematically more variance for the small populations, which is
one reason ASW and ACB are the worst-performing populations at the 26-way level. Not
corrected for (a hierarchical shrinkage toward the superpopulation frequency would be the
obvious fix and was **not tried**).

### 6.9 Sex chromosomes, chrM, and anything non-autosomal

Not used, deliberately — the panel is autosomal SNVs only, so the result does not depend on
the user's sex and cannot conflict with the maternal/paternal sections of `lineage()`.

---

## 7. Proposed data file and build recipe

### 7.1 The file

Shown here as JSON because it is easier to read. **J10 recommends shipping it as
`data/finer_ancestry.db` instead** — same fields, markers in a table indexed on
`(chrom, pos)`, scalars in a one-row `meta` table — because at 20,000 markers the JSON parse
costs ~0.1 s of the 2 s budget on every call. The JSON form is the right answer if J3 picks
5,000 markers.

`mcp_server/finer_ancestry_panel.json` — one JSON object, written with
`separators=(",",":")` and sorted keys so the build is byte-reproducible (the style
`build_lineage_data.py` already uses):

```json
{"schema":1,
 "source":"1000 Genomes phase 3, release 20130502, GRCh37, biallelic SNVs in the 20140520 strict accessibility mask",
 "populations":["ACB","ASW",...,"YRI"],
 "superpopulation_of":{"ACB":"AFR",...},
 "groups":[["CEU","GBR"],["IBS","TSI"],["FIN"],["CHB","CHS"],["CDX","KHV"],["JPT"],["BEB","GIH","PJL"],["ITU","STU"],["ACB","ASW","ESN","YRI"],["GWD"],["MSL"],["LWK"],["CLM","MXL","PEL","PUR"]],
 "group_accuracy":{"CEU+GBR":1.000,"IBS+TSI":0.995,"FIN":0.970,"...":"held-out, 95% CI in results.json"},
 "group_labels":{"CEU+GBR":"the 1000 Genomes reference samples collected in Britain and from Utah residents of northern and western European ancestry", ...},
 "temper": 0.0253,
 "group_threshold": 0.60,
 "admix_margin_threshold": 0.00342,
 "n_reference_samples":2504,
 "markers":[[22,16051249,"T","C",[0.0104,...26 floats...]], ...]}
```

- Marker key is **`(chrom, pos, ref, alt)` on GRCh37, not rsID** — the spec already
  establishes that the coordinate is the robust key and that rsID joins silently drop
  variants when dbSNP carries co-located records (`specs/mcp.spec.md`, "Position join —
  `snpedia_loci`"). The genome's `variants` table is GRCh37, plus-strand, left-aligned,
  multi-allelics split, with `idx_variants_pos ON variants(chrom, pos)`, so a chunked
  `(chrom=? AND pos=?)` lookup is index-served. `chrom` in the panel is stored bare
  (`22`) and `chr`-prefixed at query time.
- Frequencies rounded to 4 decimal places, Laplace-smoothed, so no entry is 0 or 1 and the
  log-likelihood needs no epsilon in the common case.
- **No individual genotypes** — only per-population frequencies over ≥ 61 people each
  (§9.4).

Measured sizes **[measured]**: 3.92 MB as raw JSON at 20,000 markers (1.13 MB gzipped), 0.98 MB at
5,000, 0.39 MB at 2,000 — see §5.10. The 20,000-marker file fits the ~5 MB budget with
1.1 MB to spare.

### 7.2 The build script

`build_finer_ancestry.py` at the repo root, in the style of `build_pop_freq.py` /
`build_lineage_data.py`: argparse, idempotent, prints what it did, non-zero exit on
failure. Three stages, all in `prototype_panel.py` already:

1. `extract` per chromosome — `bcftools query` twice (sites, then genotypes at the selected
   sites), writing a haplotype matrix; delete the VCF before the next chromosome so peak
   disk stays at one VCF plus the matrices.
2. `build` — MAF filter, LD prune at r² < 0.1, rank by `I_n` within each superpopulation
   plus globally, take the top N, write the JSON.
3. the thresholds (`temper`, `group_threshold`, `admix_margin_threshold`) are **not
   free parameters** — they are measured by cross-validation on the panel that ships, and
   the build should refuse to emit a panel without them, so a rebuild cannot silently
   change the calibration while leaving the old numbers in the text.

The study driver that produces the cross-validated numbers must be run as part of the build,
and its `results.json` committed next to the panel, so the accuracy quoted in the tool's
output is always the accuracy of the file that shipped.

### 7.3 Cost of a genome-wide build

- **Download**: all 22 autosome genotype VCFs are **15,486,733,888 bytes = 14.4 GiB**
  **[measured]** from the S3 listing (chr1 1.22 GB … chr22 0.21 GB). At the mirror's
  measured ~6.5 MB/s that is **~40 minutes**; at the EBI FTP rate we hit, days.
- **Disk**: one VCF at a time (peak 1.3 GB) plus the haplotype matrices. The pool density
  measured here is 0.88 markers per accessible kb on chr22 (20,636 / 23.4 Mb), 0.85 on
  chr21, 0.83 on chr20 and 0.83 on chr15 **[measured]**, so at 1,000 bp spacing the
  genome-wide pool would be ≈ 2,064.6 Mb × 0.85/kb ≈ **1.75 M pool markers**
  **[estimated]**, i.e. ≈ 8.8 GB of
  `uint8` matrices for both haplotypes. **This does not fit the 5 GB free on this machine.**
  Two ways out, both cheap: (a) store dosage only (`h0+h1`, halves it to ~4.4 GB) since
  phased haplotypes are needed only for the admixture simulation, which can run on a few
  chromosomes; or (b) LD-prune per chromosome during extraction, so only the ≈ 173k pruned
  markers are ever kept (173,000 × 2,504 bytes ≈ **0.43 GB** as dosage) — at the cost of
  pruning on all 2,504 samples rather than per fold, which then has to be redone per fold on
  the reduced set.
  **(b) is the right shape for a build script.**
- **CPU**: extraction measured at ~4–8 min per chromosome under load on this machine
  (two full passes of `bcftools query` over each VCF) → **~2–3 hours** genome-wide.
  Cross-validation on ≈ 173k pruned markers: the LD pruning dominates and is ~1 min per
  chromosome per fold → another ~1–2 hours.
- **Where it could run**: a developer machine with ~20 GB free, or any CI/cloud box. It must
  **not** run on the Fly app — the Dockerfile ships the data, it does not build it, and the
  app has neither the disk nor a reason to download 14 GB. This matches how
  `build_gene_lookup.py` (a 15–20 minute dbSNP scan) is already handled: a development-time
  script whose output is committed.
- **Net**: ~4–6 hours of unattended work on a machine with 20 GB free, once.

---

## 8. Wording rules

These are rules for the strings the tool emits, not style advice. A test should enforce the
"never" list by walking the serialized output, the way the archaic section's test already
walks it for `percent`/`%` (spec §3).

### 8.0 Where the rules come from

Each rule below maps onto a published recommendation, so this is not taste:

| Rule | Source |
|---|---|
| Say "genetically similar to the … reference samples", not an ancestry label | Coop arXiv:2207.11595; Mathieson & Scally PMID 32150538 |
| Attach a confidence/accuracy statement to every quantitative claim | Wagner et al. PMID 36798092 ("An easily interpretable assessment of confidence, accuracy, and limitations should accompany quantitative claims"); Royal et al. PMID 20466090 |
| State the marker count and name the reference panel, its size and the places it was collected | Wagner et al. PMID 36798092 (reference disclosure "should include their size, geographic location, level of population inclusivity") |
| Never associate the result with a national, legal, cultural or ethnic group | Wagner et al. PMID 36798092 consensus statement; NASEM 2023 Recs 1–3 |
| No region percentages | Blell & Hunter PMID 30984759; Huml et al. PMID 31207220 (52.7–84.1% cross-company agreement for identical twins); Wagner et al. PMID 36798092 |
| Avoid implying the groups are homogeneous, hierarchical or fixed | NASEM 2023 Rec 2 ("avoid typological thinking") |
| Say that the reference panel is incomplete | Royal et al. PMID 20466090 ("woefully incomplete sampling of human genetic diversity") |

### 8.1 The tool may say

1. **The group, named by its reference samples**, with the measured accuracy attached:
   > "Across 20,000 positions this genome is closest to the 1000 Genomes
   > reference samples collected in **Finland**. In a held-out test on all 2,504 reference
   > individuals, this group was called correctly **97.0%** of the time (95% CI 91.5–99.0),
   > and across all thirteen groups 97.6% of the time."

   The accuracy quoted must be **this group's** held-out number, not the overall one, and
   both must come from `results.json` for the panel that shipped — never hard-coded.
2. **The two or three nearest reference populations**, as a ranked list with scores, each
   named by the project's own sampling description **verbatim and unshortened** (§9.3) —
   "Finnish in Finland", "British in England and Scotland", "Sri Lankan Tamil in the UK",
   "Utah residents (CEPH) with Northern and Western European ancestry". Shortening any of
   these to a demonym is forbidden by 8.2.
3. **What it cannot resolve**, concretely and by name, always:
   > "This cannot separate the Utah (CEPH) from the British samples, the Han Chinese from
   > Beijing from those from southern China, the Esan from the Yoruba, the Telugu from the
   > Sri Lankan Tamil, or the Iberian from the Tuscan samples: in the reference data they
   > are too similar to tell apart at any marker count."

   The sentence must be generated from the shipped group's own membership, not hard-coded,
   and the groups it names are exactly the ones §2.3/§2.4 and §5.3 agree on.
4. **That it is a similarity statement, not a nationality**:
   > "This says which reference samples the genome most resembles. It is not a statement
   > about nationality, ethnicity, or where anyone's family is from."
5. **"Between or outside the reference groups"** when the mixture rule fires:
   > "This genome fits a mixture of two reference groups better than any single one
   > (closest: X and Y). A single closest group is not reported."
6. **A refusal**, when the group posterior is below the confidence threshold or too few
   panel markers were usable:
   > "Not reported: the evidence does not single out one reference group."

### 8.2 The tool must never say

- A **percentage of a country, nationality, ethnicity or region**: no "62% Italian", no
  "¼ Irish", no "mostly Scandinavian". The output has no admixture-proportion field at all.
- A **bare demonym or nationality** as the answer: not "Finnish", not "Tuscan" — always
  "the reference samples collected in …". (Rationale: Mathieson & Scally 2020, PMID
  32150538; Coop arXiv:2207.11595; NASEM 2023, DOI 10.17226/26902 — §2.7.)
- Anything about **where ancestors lived or migrated from**, or any date or place of origin.
- A **tribe, caste, clan, religion or language group**. The 1000 Genomes labels include
  terms like "Sri Lankan Tamil" and "Punjabi"; those are sampling descriptions of a cohort
  recruited in one place, not identity claims, and must only ever appear inside the
  "reference samples collected as …" frame.
- The **26-population call as the headline**. The per-population scores may be shown as a
  ranked list, under the group answer, because they are informative — but the number quoted
  as accuracy must be the group number, never the population number.
- A **raw naive-Bayes posterior**. Only the tempered, out-of-fold-calibrated number may be
  shown (§5.5: the untempered posterior says 0.9+ for most people and is right far less
  often than that).
- **Any claim at all** when `available` is false. The reason sentence is the only output.

### 8.3 The labels

Every label is built only from the project's own sampling description
(`README_populations.md`, §9.3) — never a demonym on its own, never a nationality.

| Group | Plain-language label the tool may use |
|---|---|
| `CEU+GBR` | "the reference samples collected in England and Scotland, and from Utah residents of northern and western European ancestry" |
| `IBS+TSI` | "the reference samples collected in Spain and in Tuscany, Italy" |
| `FIN` | "the reference samples collected in Finland" |
| `CHB+CHS` | "the Han Chinese reference samples collected in Beijing and in southern China" |
| `CDX+KHV` | "the reference samples collected from Dai people in Xishuangbanna, China and Kinh people in Ho Chi Minh City, Vietnam" |
| `JPT` | "the reference samples collected in Tokyo" |
| `BEB+GIH+PJL` | "the reference samples collected from Bengali people in Bangladesh, Punjabi people in Lahore, Pakistan, and Gujarati Indians sampled in Houston, Texas" |
| `ITU+STU` | "the reference samples collected from Indian Telugu people sampled in the UK and Sri Lankan Tamil people sampled in the UK" |
| `ACB+ASW+ESN+YRI` | "the reference samples collected from Yoruba and Esan people in Nigeria, and from people of African ancestry in Barbados and the southwestern United States" |
| `GWD` | "the reference samples collected from Gambian people in the Western Division of The Gambia" |
| `MSL` | "the reference samples collected from Mende people in Sierra Leone" |
| `LWK` | "the reference samples collected from Luhya people in Webuye, Kenya" |
| `CLM+MXL+PEL+PUR` | "the reference samples collected in Medellín (Colombia), Lima (Peru) and Puerto Rico, and from people of Mexican ancestry in Los Angeles" |
| `BEB+GIH+ITU+PJL+STU` (if South Asia ships as one group) | "the South Asian reference samples — Bengali in Bangladesh, Punjabi in Lahore, and Gujarati, Telugu and Sri Lankan Tamil groups sampled in the United States and the United Kingdom" |
| `GWD+MSL` (if that merge ships) | "the reference samples collected from Gambian people in The Gambia and Mende people in Sierra Leone" |
| `CDX+CHB+CHS+KHV` (if that merge ships) | "the East Asian reference samples collected in Beijing, southern China, Xishuangbanna (China) and Ho Chi Minh City (Vietnam)" |

### 8.4 Mandatory sentences

Three sentences appear on **every** successful call, not only on failures:

- the "similarity, not nationality" sentence (8.1.4),
- the "cannot separate …" sentence (8.1.3), naming this group's own unresolvable members,
  and
- the "reference panel is incomplete" sentence below.

And on every call where the user's best group is one of the four American reference
populations, one more (see J7):
> "The 1000 Genomes reference samples from the Americas are themselves recently admixed, so
> a match to them means the genome resembles that mixture — not a single ancestral source."

The "reference panel is incomplete" sentence, required by Royal et al. 2010 and measured in
§5.9:
> "The reference panel covers 26 sample sets and leaves out most of the world — among them
> the Middle East, Central Asia, Oceania, North and East Africa, and eastern Europe. Someone
> whose ancestry is not represented is still given the closest of these 26, which may be the
> wrong part of the world."

---

## 9. Licence and attribution

The shipped file would derive from exactly **three** open datasets. No other source is used.

### 9.1 1000 Genomes Project phase 3 genotypes (the allele frequencies)

- Files: `ALL.chr{N}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz`
  and `integrated_call_samples_v3.20130502.ALL.panel`.
- Canonical URL: <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/> ·
  mirror used here: <https://1000genomes.s3.amazonaws.com/release/20130502/>
- Terms: **IGSR disclaimer**, <https://www.internationalgenome.org/IGSR_disclaimer>.
  Fetched text states: "Data from the 1000 Genomes Project is now available without embargo,
  following the final publication from the project"; "the 'Terms of Use for EMBL-EBI
  Services' apply to online services, data and software provided by IGSR"
  (<https://www.ebi.ac.uk/about/terms-of-use> — **not fetched**, see §11); "restrictions on
  different pieces of data within IGSR and rights claimed on pieces of data vary"; "It
  remains the responsibility of users to ensure that their exploitation of the data does not
  infringe any of the rights of third parties, including the data owners"; "For all data
  collections in IGSR, please check the accompanying data reuse statements and cite any
  available publications appropriately." **[quoted]**
- Data-use summary: open, no embargo, no stated licence text — attribution by citation is
  what IGSR asks for. **There is no file named for data use, licence or terms at the top of
  the FTP tree** (the top level holds `CHANGELOG`, `PRIVACY-NOTICE.txt`, and
  `README_*` files only). **[quoted]**
- Required citations, per <https://www.internationalgenome.org/faq/how-do-i-cite-1000-genomes-project>:
  - IGSR in general → the IGSR *Nucleic Acids Research* database paper,
    <https://academic.oup.com/nar/article/48/D1/D941/5580898>.
  - The 1000 Genomes Project in general → "A global reference for human genetic variation,
    The 1000 Genomes Project Consortium, *Nature* 526, 68–74 (01 October 2015)",
    DOI 10.1038/nature15393 (PMID 26432245). **[quoted]**
  - Note: that *paper* is under CC BY-NC-SA 3.0; **that licence governs the paper, not the
    data.** **[quoted]**
- Also quoted from <https://www.internationalgenome.org/data>: "IGSR provides open data to
  support the community's research efforts"; "FTP access is subject to rate limiting, so it
  is essential to download local copies for your work." (We hit that rate limit — see §3.)

### 9.2 The 1000 Genomes strict accessibility mask (which sites are eligible)

- File: `20140520.strict_mask.autosomes.bed`, at
  <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/accessible_genome_masks/>
- Definition, from `README.accessible_genome_mask.20140520` **[quoted]**: total coverage
  "within 50% of the average", "no more than 0.1% of reads have mapping quality of zero",
  "the average mapping quality for the position should be 56 or greater"; average total
  depth across phase 3 samples 17,920, so "sites with a depth of coverage of <8960 or >26880
  were excluded"; "This definition is quite stringent and focuses on the most unique regions
  of the genome."
- Terms: **the README names no licence and no paper for the strict mask.** It is part of the
  phase 3 release, so the IGSR disclaimer in §9.1 is what applies. (Only the *pilot* mask
  section cites a paper, the 2010 pilot *Nature* paper.) **[quoted]**

### 9.3 The 1000 Genomes population descriptions (the plain-language labels)

- File: <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/README_populations.md> (and
  `phase3/20131219.populations.tsv`). Supplies the sampling descriptions used verbatim in
  §8's labels, e.g. CEU = "Utah residents (CEPH) with Northern and Western European
  ancestry", GBR = "British in England and Scotland", FIN = "Finnish in Finland", STU =
  "Sri Lankan Tamil in the UK". Same terms as §9.1. **[quoted]**

### 9.4 What `LINEAGE_DATA.md` should say

One block, in the style the lineage stream already uses for PhyloTree/YFull:

> `data/finer_ancestry.db` (or `mcp_server/finer_ancestry_panel.json`; see J10) is derived from 1000 Genomes Project phase 3 (release
> 20130502, GRCh37) genotypes and the project's 20140520 strict accessibility mask,
> obtained from the IGSR FTP site. The 1000 Genomes data are available without embargo;
> IGSR publishes no licence text for them and asks that users cite the project. We cite
> The 1000 Genomes Project Consortium, *Nature* 526:68–74 (2015), doi:10.1038/nature15393,
> and the IGSR database paper, *Nucleic Acids Research* 48:D941 (2020). Terms:
> <https://www.internationalgenome.org/IGSR_disclaimer>. The strict-mask README states no
> licence of its own. Population descriptions are taken verbatim from the project's
> `README_populations.md`. The file contains only allele frequencies aggregated over at
> least 61 reference individuals per population — no individual genotypes.

The last sentence matters: shipping per-population **frequencies** (not genotypes) is both
smaller and avoids redistributing individual-level data.

---

## 10. Judgement calls

For the coordinator. My recommendation is on each one; none of them is implemented.

**J1. Ship a finer estimate at all?**
Options: (a) ship at the merged-group level; (b) ship only a coarse refinement, e.g. only
"Finland vs the rest of Europe" and "Japan vs mainland East Asia"; (c) do not ship, leave
D7 standing.
→ **Recommend (a).** The held-out numbers clear the product bar with room to spare: 13
groups at **97.6%** overall, every group at **93.0% or better**, on 2,504 real reference
genomes with marker selection and frequencies taken from training folds only. That is "right
most of the time" by any reading. Option (b) is strictly worse than (a) for the same
engineering effort — the hard part is the panel and the calibration, not the number of
groups, and "Finland vs the rest of Europe" is one of the thirteen groups anyway. Option (c)
leaves a measured 97.6% capability unshipped on the strength of a prediction (D7) that this
study contradicts.

**The condition on (a)** is J6: the mandatory wording is not decoration. §5.9 measures that
a user from a population the panel lacks is named their nearest neighbour with a median
posterior of 0.67–0.98 and a 0–2% between-groups flag. Ship (a) with the caveats, or ship
(c); do not ship (a) without them.

**J2. Which partition?**
Options: `snp2pop10` — the partition **published** by SNP2pop (PMID 32179800) and therefore
not fitted to this study's data at all; `refined12` — that partition plus the extra splits
our own confusion supports (GWD vs MSL, CHB+CHS vs CDX+KHV); `refined13` — `refined12` with
South Asia also split north/south; `refined14` — `refined13` with Bangladesh on its own;
`refined14_ea` — `refined13` with CDX split from KHV;
`derived` — the 18-group partition our agglomerative merge produces; `superpop5` — the
status quo. All seven were scored on the same held-out calls (full table and both scoring
rules in §5.4; `snp2pop10` and `superpop5` are shown mapped, the rest from the posterior):

| partition | groups | overall | weakest group |
|---|---|---|---|
| `derived` | 18 | 95.9% | CLM 81.9% |
| `refined14` (SAS 3-way) | 14 | 97.4% | **BEB 86.0%** |
| `refined14_ea` (CDX/KHV split) | 14 | 97.1% | **KHV 92.9%** |
| **`refined13`** | **13** | **97.6% (96.9–98.1)** | **BEB+GIH+PJL 93.0%** |
| `refined12` | 12 | 98.5% | CLM+MXL+PEL+PUR 93.4% |
| `snp2pop10` | 10 | 98.8% | CLM+MXL+PEL+PUR 94.2% |
| `superpop5` | 5 | 99.1% | AMR 94.2% |

(`refined14_ea` and its matched 13-group baseline were measured on a slightly different pool;
see §5.4. On that pool the 13-group figure is 97.4% and `refined14_ea` 97.1%.)

→ **Recommend `refined13`.** It is the finest partition I measured where *every* group is
right at least 93% of the time, and the 0.9-point cost over `refined12` buys a real
north/south split of the Indian subcontinent. `refined14` looks free on the mapped metric
and is not: a singleton group loses to multi-population groups under the posterior sum, and
BEB falls to 86.0%. `derived`'s 18 groups split the American block three ways and drop the
weakest group to 81.9%.

**The judgement in this call is the 93% floor**, which is mine, not a measurement. If the
coordinator wants a 95% floor, ship `refined12`; if 90%, `refined14` becomes arguable. What
is *not* a judgement call is that 26 populations fails any such floor — ASW 34.4%, GBR
45.1% (§5.2).

**The one option that was left open has now been measured and closed.** `refined13` plus a
CDX/KHV split (14 groups) looked viable on the mapped metric (97.4%, CDX 94.6%, KHV 97.0%)
but fails under the shipped group-posterior rule: **overall 97.1% (96.4–97.7) against the
13-group 97.4% (96.7–98.0), with KHV at 92.9% (86.1–96.5)** — below the floor — worse
calibration (ECE 0.059 vs 0.047) and 1.5 points less coverage at the 0.60 threshold. The
singleton penalty that cost BEB 8.2 points costs KHV 5.0. **13 groups stands; no further
partition work is needed.** Full line-by-line table in §5.4.

**J3. Marker count, and therefore file size.**
Options: 500 / 2,000 / 5,000 / 20,000 markers. Measured, for `refined13`:

| markers | groups | 26-pop | JSON | gz | scoring time (pure Python) |
|---|---|---|---|---|---|
| 500 | 85.7% | 67.5% | 0.10 MB | 0.03 MB | 0.012 s |
| 2,000 | 94.0% | 78.2% | 0.39 MB | 0.12 MB | 0.026 s |
| 5,000 | 96.6% | 82.1% | 0.98 MB | 0.29 MB | 0.055 s |
| 20,000 | 97.6% | 84.9% | 3.92 MB | 1.13 MB | 0.167 s |

→ **Recommend 20,000**, with **5,000 as the fallback** if the ~5 MB budget tightens. 20,000
fits the budget (3.92 MB raw, 1.13 MB gzipped) and scores in 0.17 s — 0.81 s end-to-end
including the panel parse and the SQLite read, well under half the 2 s allowance. The step from 5,000 to 20,000 is only +1.0 point today — but §5.8 shows that
accuracy is still limited by *pool depth*, so a genome-wide 20,000-marker panel (J9) has
real headroom while a 5,000-marker one has much less. Below 2,000 markers nothing finer than
the continent is defensible: at 500 markers the weakest group would be well under 80%.

**J4. Confidence rule — report always, or abstain?**
The raw naive-Bayes posterior is badly overconfident (§5.5) and must be tempered whatever
else is decided. The open call is whether to abstain below a group-posterior threshold.
Options: always report with the number attached; abstain below 0.70; abstain below 0.80.
→ **Recommend: temper, always show the tempered group posterior, and abstain below 0.60.**

Tempering is not a judgement call — the raw posterior claims 0.996 and delivers 0.849
(§5.5), so shipping it would be shipping a false number. The temperature is one float
(T ≈ 0.0253), fitted out-of-fold.

The abstention threshold *is* a judgement call, and the measured trade is unattractive at
every level (`refined13`):

| threshold | coverage | accuracy when reported |
|---|---|---|
| 0.0 | 100.0% | 97.6% |
| 0.6 | 98.0% | 98.2% |
| 0.7 | 94.7% | 98.7% |
| 0.8 | 88.7% | 99.2% |

0.60 costs 2.0% of users for +0.6 points. 0.80 costs 11.3% for +1.6. I recommend 0.60
because the calls it drops are the genuinely ambiguous ones (the 0.4–0.7 bins run at
0.50–0.83 accuracy) and because a refusal is a better user experience than a wrong answer
the user cannot check. I would not go above 0.70: refusing one user in nine, to move a
number that is already 97.6%, trades a real cost for a cosmetic gain.

**J5. The between-or-outside-reference rule.**
Options: ship the mixture-margin rule at a 5% false-alarm threshold; ship it at a stricter
threshold; do not ship it and rely on the confidence threshold alone.
→ **Recommend shipping it at the 5%-false-alarm threshold**, with the mixture search
restricted to the 6 best-fitting populations for runtime (§5.7 measures the cost of that
restriction). It is the only mechanism that catches a genuinely admixed user, and the
measured false-alarm rate on unadmixed reference samples is 5.0% by construction, and 9.1% for Finnish samples specifically.
**Caveat the coordinator must accept:** this rule does **not** detect a user from a
population the reference lacks (§5.9). Those people are named their nearest neighbour,
confidently. Shipping therefore depends on J6's wording being mandatory, not optional.

**J6. Wording — are §8's mandatory sentences acceptable?**
They make every successful answer at least three sentences long, two of which are caveats.
Options: as written; shorten to one combined caveat sentence; put the caveats in
`caveats[]` only and let the client decide whether to show them.
→ **Recommend as written, in the user-visible text, not only in `caveats[]`.** The honesty
of this feature rests entirely on them: the classifier cannot tell "this person is Finnish"
from "this person is from somewhere the reference lacks and Finland is the nearest of 26
options". Putting the caveat in a field a client may drop converts a true statement into a
false one.

**J7. The four American reference populations (CLM, MXL, PEL, PUR).**
They are themselves recently admixed, which is why they are the weakest group in every
partition and why they drive the mixture rule's apparent false-alarm rate
(39.8% of them are flagged). Options: report that group like any other, with
the extra sentence in §8.4; suppress it and return "between reference groups" whenever it
wins; drop the four populations from the panel entirely.
→ **Recommend reporting it with the mandatory extra sentence.** Suppressing it would be
worse: a user with genuine Indigenous-American ancestry would get "between reference
groups" with no information, and the four populations are also what makes the mixture rule
work for other admixed users.

**J8. Should the 26-population ranked list be shown under the group answer?**
Options: show the top 3 with scores; show nothing below the group; show all 26.
→ **Recommend the top 3 with scores**, since `FinerAncestrySection.nearest_populations`
already exists in the spec (§"FinerAncestrySection") and the information is real — provided
the accuracy quoted to the user is always the **group** number, never the population one
(§8.2).

**J9. Build genome-wide before shipping, or ship the panel this study measured?**
→ **Recommend building genome-wide before shipping.** §5.8 shows accuracy still rising with
pool depth, so a 5-chromosome panel both underperforms and would have to be rebuilt later
anyway; and the quoted accuracy must be measured on the panel that actually ships.
Cost is in §7.3 and it is modest: **14.4 GiB of download [measured from the S3 listing]**,
one VCF at a time so peak disk stays near 1.3 GB if markers are LD-pruned during extraction,
and **~4–6 hours of unattended CPU** on a developer machine with ~20 GB free. This study
itself moved 2.09 GB for five chromosomes and never exceeded 1.49 GB of scratch. All of it is
one offline build; nothing changes at runtime, and the repo already handles a comparable
script this way (`build_gene_lookup.py`). The reason to pay it is that §5.8 measures accuracy
still rising with pool depth, and that the accuracy we quote must be the accuracy of the file
that shipped.

**If the coordinator declines the genome-wide build**, the fallback that stays honest is to
ship *this* 5-chromosome panel and quote *these* numbers — they are measured on the panel
that would ship, which is the property that matters. What is not acceptable is shipping a
genome-wide panel and quoting this study's numbers, or vice versa.

**J10. Where the panel lives.**
Options: a JSON in `mcp_server/` (as `archaic_panel.json` does); a `data/*.db` built by a
`build_finer_ancestry.py` (as `snpedia.db` does).
→ **Recommend a `data/*.db` built by a `build_finer_ancestry.py`**, following `snpedia.db`.
Three measured reasons. (1) At 20,000 markers the JSON is 3.92 MB and parsing it costs ~0.1 s
of the 2 s budget on every call, for data that never changes; SQLite with an index on
`(chrom, pos)` is read lazily and lets the scorer fetch only the markers the genome actually
has rows near. (2) A build script is the natural place to enforce that the temperature and
the thresholds are re-fitted whenever the frequencies change — §6.3 is a failure mode with
no symptom, and a script that writes all four artefacts in one pass is the cheapest
guard. (3) The repo already has the pattern, so it is the lower-surprise choice (Rule 10).
A JSON in `mcp_server/` would be defensible at 5,000 markers (0.98 MB) and is the right
answer if J3 goes that way.

**J11. Re-point `infer_ancestry()` at the same panel?**
Out of this stream's scope, but worth recording. The existing tool scores SNPedia's
`{{population diversity}}` HapMap blocks aggregated into superpopulations
(`build_pop_freq.py`), where **AMR comes from the single HapMap MEX cohort and SAS from GIH
alone** (`build_pop_freq.py:30-37`), with a hard floor of 20 markers
(`_ANCESTRY_MIN_MARKERS`) and a frequency floor of 0.005 (`_FREQ_EPS`). The panel proposed
here gives the five superpopulations at 99.1% (98.6–99.4) on held-out data from real
1000 Genomes samples.
→ **Recommend a follow-up ticket**, not a change in this stream: `infer_ancestry()` is
depended on by `discover`, `polygenic_scores` and `lineage`'s population resolution, so
re-pointing it is a behaviour change with its own test surface.

---

## 11. What was not checked

Things a reader should not assume I verified.

**Data and scope**
1. **Only five chromosomes.** Nothing here is a genome-wide measurement. §5.8
   argues from the pool-depth experiment how the numbers should move, but that is an
   extrapolation, marked as such.
2. **The 20130502 release only, and `v5a` from the AWS mirror.** EBI now serves a 2021 `v5b`
   re-release for some chromosomes. On chr22 both versions produced an identical candidate
   set (84,594 SNVs), which is reassuring but is a one-chromosome check.
3. **No GRCh38 panel.** genoscope is GRCh37, so this is GRCh37 throughout. A GRCh38 build
   would need the high-coverage 1000G call set (Byrska-Bishop et al. 2022, PMID 36055201)
   or a liftover, neither attempted.
4. **No real genome was scored.** The brief forbids it and no genome was available. The
   scorer was exercised only on synthetic ALT-count vectors drawn from reference
   frequencies (`prototype_panel.py selftest`, and a synthetic `result.sqlite` built with
   the real schema, §5.10) — which, being drawn independently per marker, carry no LD and
   therefore produce *more* confident posteriors than a real genome would. The SQL path,
   the index behaviour and the refusal rule **are** now measured against the real schema
   (§5.10), but **never against a real `result.sqlite`**: the actual row count, the real
   distribution of multi-allelic and indel rows at panel positions, and the per-population
   no-call rate of the pipeline are all unverified. It must be run against one real genome
   before anything ships.
5. **No `callable_regions` interaction tested.** The missingness experiment forces random
   markers to 0 ALT copies; it does not model the real case where a coverage track exists
   and could distinguish "homozygous reference" from "not callable". With a track, a panel
   marker outside a `callable` interval should be *dropped* rather than scored as 0, which
   is strictly better than what was measured.

**Statistical caveats not resolved**
6. **Real no-call patterns are not random.** Sequencing dropout clusters in low-mappability
   and GC-extreme regions and correlates with ancestry (non-European genomes carry more
   non-reference alleles, and reference bias affects them more). Restricting to the strict
   mask should absorb most of this, but the per-population no-call rate of a real
   short-read pipeline was **not measured**, so the measured missingness numbers are a
   best case.
7. **Cryptic relatives.** Phase 3 is nominally unrelated and I did not run a relatedness
   check (no KING/plink run). Published reports of residual relatedness in phase 3 exist;
   if a pair of close relatives straddles a fold boundary, the held-out accuracy is
   slightly optimistic. Not quantified.
8. **The grouping was derived on the same held-out predictions it is scored on.** Bounded
   by the leave-one-fold-out stability check (§5.3) and by scoring SNP2pop's independent
   partition (§5.4), but not eliminated. A fully clean number would need a second
   reference cohort.
9. **Wilson intervals assume independent samples** and ignore the variance from fold
   assignment and from marker selection. No repeated-CV or bootstrap-over-folds was run, so
   the intervals are narrower than the true uncertainty.
10. **Long-range-LD regions were not explicitly excluded.** The regions conventionally
    dropped before PCA (the MHC on chr6, the 8p23 inversion, LCT on chr2) are attributed to
    Price et al. 2008 (PMID 18606306), **whose own region table my helper could not fetch**
    — the coordinate list in circulation comes from the Genome Analysis Wiki, which even
    miscites Price's volume and pages. The r² < 0.1 pruning thins these regions but does
    not remove them; none of the chromosomes in this study carries the MHC or LCT. A
    genome-wide build should exclude the list, after someone opens the actual paper.
11. **The NASEM recommendations in §2.7 are second-hand**, quoted from papers that quote
   them, because nationalacademies.org blocks automated fetches. Recommendations 7–13 were
   not read at all.
12. **No comparison against a published tool on the same samples.** GRAF-pop, SNPweights,
    ADMIXTURE and peddy were not run. §2.2's numbers are what those tools publish, measured
    on their own data, and are not head-to-head with mine.
13. **Only two admixture generations**, F1 and one backcross, and only between the pairs
    listed in §5.7. Three- and four-way admixture, and admixture involving a population
    absent from the reference, were not simulated.

**Not fetched / not read**
14. **EMBL-EBI "Terms of Use for EMBL-EBI Services"** (<https://www.ebi.ac.uk/about/terms-of-use>)
    — the IGSR disclaimer defers to it and I did not open it. Anyone shipping this should.
15. **The phase 3 Supplementary Table 5 image itself.** The F_ST values in §2.4 are as
    reported to me by the literature helper, which read the supplement; I did not open the
    PDF page. Treat them as second-hand.
16. **The 1000 Genomes per-collection "data reuse statement"** the IGSR disclaimer refers
    to was not located for phase 3; its FTP tree has no such file.
17. **Some citations in §2 are identity-verified but not content-verified** (Alexander &
    Lange 2011, RFMix 2013 — PMC served CAPTCHAs to the helper). Flagged there.
18. **AEon's marker count** (~128k) appeared only in a search snippet and is unverified.
19. **Rosenberg 2003's own "number of markers" section** could not be retrieved, so no
    marker-count/accuracy figure is quoted from it — only its `I_n` definition, which the
    helper did read.

**Engineering not done**
20. **No benchmark inside the FastAPI process**, and no test against a real 4.87M-row
    `variants` table. The chunked `(chrom=? AND pos=?)` query **is** now confirmed
    index-served by `EXPLAIN QUERY PLAN` on a database with the real schema (§5.10), and
    the whole path measured at 0.81 s — but on a 13.5k-row table, not a 4.87M-row one.
    B-tree lookups should be ~2 levels deeper at that size, i.e. a small constant factor,
    but that is reasoning, not a measurement. Panel load time and resident memory inside
    the running app were not measured at all.
21. **The group-posterior rule's bias against small groups was measured on one case only.**
    BEB as a singleton group scores 86.0% from the group posterior but 94.2% when the
    26-population argmax is simply mapped to groups (§5.4). That is a 8.2-point gap caused
    purely by the scoring rule, and it is why `refined14` was rejected. Whether other
    singleton groups (FIN, JPT, GWD, MSL, LWK — all of which score ≥ 97%) are quietly
    paying a smaller version of the same penalty was **not** examined; a group-size prior
    would be the obvious thing to try and was not tried.
22. ~~The most promising extra split was not scored from the group posterior.~~ **Now
    measured (§5.4): the CDX/KHV split fails the floor under the shipped rule (KHV 92.9%),
    and 13 groups stands.** What remains unchecked is whether a **group-size prior** would
    remove the singleton penalty altogether and make 14 — or the 18-group partition —
    viable. The penalty is now measured twice (BEB −8.2 points, KHV −5.0), so it is a
    systematic property of the group-posterior rule rather than a quirk, and correcting for
    it is the obvious next experiment. Not tried.
23. **The re-extracted pool used for the §5.4 CDX/KHV comparison is not byte-identical to
    the main run's** (pool 225,291 vs 225,600 markers), because the strict-mask file I could
    re-download differs slightly from the one used originally and the original had been
    deleted. The two arms of that comparison are internally consistent; they sit ~0.2 points
    off the rest of §5. On that pool the 13-group partition's weakest group is 92.6% rather
    than 93.0%, i.e. **the 93% floor is at the edge of measurement noise for Northern South
    Asia** either way.
24. No decision implemented anywhere. Nothing in `mcp_server/` was changed; the
    `finer_ancestry` section still returns `available: false` per D7.
