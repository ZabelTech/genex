# Decisions: pharmacogenomics (binding)

Taken by the orchestrator on the research's judgement calls.

- **D1 (J1). Source: CPIC only** (plus PharmCAT's positions VCF for normalised
  alleles). The bundle carries attribution: CPIC, its version, the date accessed,
  guideline URLs; `PGX_DATA.md` records the licence position exactly as the
  research found it (`cpic-data/LICENSE.md` says CC0 1.0; its clause 6 points the
  API at ClinPGx's CC BY-SA terms) so the owner can decide. PharmVar is not used
  (its terms could not be read).
- **D2 (J2). Guideline prose is linked, not bundled.** Per gene–drug pair the
  bundle keeps drug, CPIC level, guideline URL and the one-word CPIC
  classification where available. Only CPIC level A and B pairs are listed.
- **D3 (J3). G6PD is not in v1**; it is listed under `not_callable` with the
  reason (many alleles without rsIDs, X-linked logic) as "not supported yet".
- **D4 (J4). CYP2D6 is refused, not approximated.** It appears under
  `not_callable` with one sentence on why copy-number matters. No SNV-only
  diplotype is ever emitted for it.
- **D5 (J5). Reference-assumed defining sites** follow the existing rule: on a
  WGS-like genome (`_looks_like_wgs`) a site with no row is homozygous reference,
  labelled as an assumption, and the per-gene count of assumed sites is always
  reported; with a coverage track, the track decides. On a non-WGS genome nothing
  is assumed: undetermined sites lower `confidence` and a gene with undetermined
  defining sites gets no "normal" call.
- **D6. Inverted sites** (GRCh37 reference base is the star-allele base: CYP3A5
  rs776746, CYP2C19 rs3758581, DPYD rs1801265, and any other the build finds) are
  flagged in the bundle by the build script from the data, not hard-coded in the
  tool, and the calling code treats "no row" at such a site as homozygous for the
  star-allele base. A test pins the three known ones.
- **D7 (J6). All consistent diplotypes are returned**, never one arbitrary pick;
  `phenotype` is set only when they all agree.
- **D8 (J7). DPYD and SLCO1B1 use their guideline-specific paths.**
- **D9 (J8). v1 genes:** CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5,
  UGT1A1 as diplotype genes; VKORC1, ABCG2, CYP4F2 as single-variant reports.
  CPIC's own reference allele naming is used as CPIC publishes it (for example
  CYP2C19 `*38`), with a display note where that differs from the familiar `*1`.
  Alleles CPIC lists without defining variants are skipped and counted.
- **D10. Wording.** Every result says this is research-grade sequencing, not a
  clinical pharmacogenomic test; that medicines must never be started, stopped or
  changed on this basis without a clinician or pharmacist; and that a normal
  result does not rule out variants this panel does not cover.
- **D11. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D12. Ambiguous diplotypes stay honest but useful** (settles the spec reviewer's
  escalation on the common CYP2C19 `*2` heterozygote, which fits both `*1/*2` and
  `*2/*35`; amends D7, which otherwise stands):
  - `phenotype` remains `null` whenever the consistent diplotypes disagree.
  - `candidates` are sorted by a PharmCAT-style match score (number of defining
    positions explained), each with its score; when exactly one candidate has the
    top score it is flagged `conventional_call: true`, described as "the call a
    standard pharmacogenomic tool would report from unphased data", never as the
    result.
  - A new field `phenotype_range` lists the distinct candidate phenotypes in
    severity order (for example "Intermediate or Poor Metabolizer"), so a reader
    can say "at least intermediate".
  - `drugs` is **not empty** in this case: it lists the gene–drug pairs relevant to
    any candidate phenotype, each entry naming the candidate phenotype(s) it
    applies to.
  - The ambiguity text explains in one or two plain sentences why the data cannot
    tell (the two variants may sit on the same or on different copies) and that a
    clinical test can.
- **D13. All-reference diplotypes** are pinned by tests from what the real bundle
  yields; the hand-back lists them per gene and the orchestrator checks them
  against CPIC before merging. The three inverted sites are pinned independently.
- **D14. Allele names are CPIC's, as published**, with the display note of D9. No
  alias table.
- **D15. No population-frequency guard on assumed-reference pharmacogene sites in
  v1.** Every assumption is labelled and counted; for the single-variant genes the
  result says explicitly when it rests on the absence of a call. Confirming
  reference sites from the raw caller output is the named follow-up.
- **D16. Version skew between the live CPIC API and PharmCAT's pinned positions
  VCF does not block the build.** A CPIC allele that has a defining site with no
  row in the positions VCF is skipped whole (never matched on a remainder of its
  sites), counted and named in the bundle's provenance under `skipped_alleles`,
  and the gene's result carries a caveat that newer alleles are not covered. The
  build fails (exit 1) only if a skipped allele is in a short named list of core
  alleles (at least CYP2C19 `*2`, `*3`, `*17`; CYP2C9 `*2`, `*3`; TPMT `*2`, `*3A`,
  `*3B`, `*3C`; NUDT15 `*3`; SLCO1B1 `*5`, `*15`; CYP3A5 `*3`, `*6`, `*7`; the DPYD
  HapB3, `c.1905+1G>A`, `c.1679T>G`, `c.2846A>T` variants; UGT1A1 `*28`, `*6`).
  This overrides the spec's "any missing site is a build failure".
- **D17. Candidates are scored by PharmCAT's actual rule** (the reference allele of
  CYP2C19, `*1`, scored densely as PharmCAT's `fixCyp2c19` does; a wobble position
  does not count where the base assigned to that allele is the GRCh38 reference).
  The first implementation's score ranked `*2/*35` above `*1/*2` for the ordinary
  CYP2C19 `*2` carrier, the opposite of PharmCAT. Tests pin PharmCAT's documented
  Disclaimers Table 1 and 2 rows for the v1 genes.
- **D18. `conventional_call` ships, and it decides the phenotype** (replaces the last
  part of D12). When exactly one candidate has the top score, it is flagged
  `conventional_call: true` and `phenotype` is that candidate's phenotype: this is the
  call a standard pharmacogenomic tool reports from unphased data, and it is what a
  clinical laboratory working from the same genotypes would report. Confidence is then
  at most `moderate`; `phenotype_range` and every other consistent candidate stay in
  the output; a fixed sentence says that unphased data also fit the alternatives, and
  drugs are listed for the reported phenotype with the alternatives' phenotypes named.
  When the top score is tied, `phenotype` stays null as in D12. (Owner may veto: the
  stricter option is to keep `phenotype` null whenever candidates disagree.)
- **D19. Candidates carry CPIC's allele frequencies** (replaces D15's "no frequency
  data" for display only; frequencies never change a call or a score). The bundle
  stores CPIC's per-allele frequency by population group; each alternative candidate
  gets one templated sentence naming its rarest allele's frequencies (for example
  "`*35`: not observed in European or East Asian samples, 1.6-3.2% in
  African-ancestry samples (CPIC)"). The word "improbable" or "most likely" is never
  generated; the numbers speak.
- **D20. No measured site, no `high`.** A gene result that rests only on assumed
  reference sites (no determined site has a row in the genome) is at most `moderate`.
- **D21. Never sum duplicate observations of a site allele.** Identical repeated
  non-reference dosages remain `conflicting`. Combine different split ALTs separately.
  A `0/0` or `0|0` placeholder (`.`, `<NON_REF>`, `<*>`) beside a concrete ALT is a
  presumed split sibling only when their known DP, GQ and FILTER match exactly.
  Otherwise it contributes a competing reference call. A genotype selecting a
  placeholder ALT remains `unexpected_allele`. For an indel, a placeholder can
  have the site's full REF or the REF of an observed concrete allele in its
  original or minimal spelling. A short anchor by itself cannot confirm a repeat.
  When the dosages for the same normalized allele disagree, including zero versus
  a nonzero dosage, apply the shared clinical rule. Require known filters and
  nonnegative integer GQ and DP for every observation. Exactly one PASS row must
  reach both maxima across all rows. Use its dosage and cap confidence at moderate.
  Otherwise the site is `conflicting` and its genotype is undetermined. This
  supersedes the cross-row summation in the site resolution section of the spec.
- **D22. `classification` is explained wherever it is shown**: one fixed sentence says
  it is CPIC's strength of recommendation for that phenotype, which may be to use the
  standard dose, and that the recommendation is at the link. The drug list is never
  called "affected drugs".
- **D23. The disclaimer and the never-advise sentences are constants in the code**,
  pinned by tests as literals; the bundle cannot blank them.
- **D24. The build knows which sites may be reference-is-variant**: an allow-list
  (CYP2C19 rs3758581, CYP3A5 rs776746, DPYD rs1801265); any other inverted site
  fails the build.

- **Superseded in part 2026-12-14 by owner decision (`specs/original-feel` O10).** Every
  disclaimer, referral and hedge this spec required in tool output is removed; the
  descriptions of data quality stay. `specs/original-feel/decisions.md` O10 lists what
  changed here.
