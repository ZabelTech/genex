# Literature addendum (from the literature helper; arrived at the coordinator after hand-back)

Status of each item is the helper's own: "verified" = it fetched the source; anything
marked UNVERIFIED must not be cited without opening it.

## Pairwise F_ST among the 26 populations (verified)
Source: 1000 Genomes Project Consortium, Nature 2015;526:68-74, PMID 26432245,
Supplementary Information Table 5 (p. 117, an image; Weir & Cockerham, per chromosome then
averaged).
- EUR: CEU-GBR 0.0003 (lowest in the whole matrix); IBS-TSI 0.0016; IBS-CEU 0.0024;
  IBS-GBR 0.0024; TSI-CEU 0.0036; TSI-GBR 0.0038; CEU-FIN 0.0064; GBR-FIN 0.0068;
  IBS-FIN 0.0103; TSI-FIN 0.0118.
- EAS: CHS-CHB 0.0011; CDX-KHV 0.0019; KHV-CHS 0.0033; CDX-CHS 0.0049; KHV-CHB 0.0062;
  CHB-JPT 0.0069; CDX-CHB 0.0086; CHS-JPT 0.0088; KHV-JPT 0.0140; CDX-JPT 0.0169.
- SAS (all <= 0.0045): ITU-STU 0.0012; STU-BEB 0.0022; ITU-BEB 0.0024; PJL-ITU 0.0033;
  GIH-PJL 0.0037; PJL-STU 0.0037; PJL-BEB 0.0038; GIH-ITU 0.0039; GIH-STU 0.0044;
  GIH-BEB 0.0045.
- AFR: ESN-YRI 0.0009; ACB-ASW 0.0026; ACB-YRI 0.0027; MSL-GWD 0.0037; YRI-MSL 0.0040;
  YRI-GWD 0.0062; LWK-YRI 0.0073; LWK-ESN 0.0080; ASW-YRI 0.0089; LWK-MSL 0.0096;
  LWK-GWD 0.0109.
- AMR: CLM-PUR 0.0056; MXL-CLM 0.0093; PEL-MXL 0.0174; MXL-PUR 0.0189; PEL-CLM 0.0391;
  PEL-PUR 0.0564.
- Anchors: CEU-CHB 0.1029; CEU-YRI 0.1383; CHB-YRI 0.1614.
Independent second matrix agreeing to about the fourth digit: Prive F., bioRxiv 2020,
DOI 10.1101/2020.10.06.328203, Tables S1-S5 (CEU-GBR 0.0002, CHB-CHS 0.0010, IBS-TSI
0.0015). Caveat on absolute values: Bhatia et al., Genome Res 2013, PMID 23861382 (estimator
and ascertainment change magnitudes; rely on ordering within one table).

## Empirical collapse of 26 populations (verified)
SNP2pop, Sci Rep 2020, PMID 32179800, DOI 10.1038/s41598-020-61854-x: 26-group
cross-validated accuracy 75-85%; after merging frequently confused groups into 10
categories, >99%. Their grouping (Suppl. Table S3): {ACB, ASW, ESN, YRI}; {GWD, MSL}; LWK;
{BEB, GIH, ITU, PJL, STU}; {CDX, CHB, CHS, KHV}; JPT; {CEU, GBR}; {IBS, TSI}; FIN;
{CLM, MXL, PEL, PUR}.
Supporting: GrafAnc (PMID 41088759): GBR and CEU "are mixed in one cluster"; IBS and TSI
separate there. Diaz-Papkovich et al., PLoS Genet 2019, PMID 31675358: UMAP merges GBR+CEU,
IBS+TSI, ACB+ASW, CDX+KHV, CHB+CHS (JPT separate), ESN+YRI. 1000G phase 1 paper, PMID
23128226: 17 SNPs genome-wide differ by >= 0.25 in frequency between CEU and GBR (fewest),
343 between FIN and TSI (most). No published full 26x26 confusion matrix was found.

## Correlated markers make posteriors overconfident (verified)
- Alexander, Novembre, Lange, Genome Res 2009, PMID 19648217: resampling that assumes
  independent SNPs "leads to overconfident (downward-biased) standard errors"; block
  bootstrap; prune for LD. (This is in the 2009 paper, not the 2011 one.)
- Price et al., AJHG 2008, PMID 18606306: 24 long-range LD regions > 2 Mb (chr6:25.5-33.5,
  chr8:112-115, chr11:46-57, chr8:8-12 inversion, chr2:134.5-138, ... full list in paper;
  genome build not stated).
- Pruning recipe with a citable source: Anderson et al., Nat Protoc 2010, PMID 21085122:
  `--indep-pairwise 50 5 0.2` and remove extended-LD regions entirely.
- Composite likelihood theory: Varin, Reid, Firth, Statistica Sinica 2011;21:5-42
  (working-independence likelihoods are misspecified; adjust by an effective-number factor);
  Ribatet et al., arXiv:0911.5357 (magnitude adjustment: scale the log-likelihood by
  k = p / sum(eigenvalues of H^-1 J)).
- Forensic: Tvedebrink, Genes 2022, PMID 35052480 (the ancestry likelihood ratio is a
  naive-Bayes classifier assuming independent markers); Kling et al. 2012, PMID 21813350
  (too-dense markers bias toward the closer hypothesis).
- Negative result: no published calibration curve for ancestry posteriors and no published
  figure for how many-fold LD inflates them; that number has to come from our own held-out
  study.

## Wording (verified unless marked)
- Mathieson & Scally, PLoS Genet 2020, PMID 32150538: "most statements about ancestry are
  really statements about genetic similarity"; naming clusters after present-day
  populations is a persistent source of misinterpretation.
- Coop, arXiv:2207.11595 (preprint): say "genetically similar to the GBR 1000 Genomes
  samples", not "has Northwestern European genetic ancestry".
- NASEM 2023, DOI 10.17226/26902: use population descriptors consistently; genetic
  similarity is the quantitative measure.
- ASHG 2008 ancestry-testing statement; Royal et al., AJHG 2010, PMID 20466090: quantitative
  ancestry claims need an accuracy or confidence statement; results depend on the reference.
- Projection shrinkage with a 2.5k-sample reference: Prive et al., Bioinformatics 2020,
  PMID 32415959 (matters for PCA-projection methods, less for frequency likelihoods).
