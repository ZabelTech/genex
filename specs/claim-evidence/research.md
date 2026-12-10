# Research: claim-evidence (S7)

Date: 2026-12-10. Worktree `insight-discover`, branch `integration`. Every number about the
GWAS Catalog below was computed today from the release dated 2026-12-08, downloaded from
EBI. Scripts and raw files were in the session scratchpad and have since been deleted.
"UNVERIFIED" marks anything I could not confirm from a source fetched today.

## 1. Summary and recommendation

- **GWAS Catalog mirror.** Build from the v1.0.2 associations zip (73.6 MB zip, 755.8 MB
  TSV, 1,213,683 rows). Keep only single-rsID rows at p < 5e-8, one row per (rsID, EFO
  term). Store the replicated pairs only: 60,644 rows, 8.5 MB as SQLite (measured).
- **Replication rule.** Use "≥2 distinct PubMed IDs at p < 5e-8 for the same rsID and the
  same mapped EFO term". That gives 60,644 pairs over 35,815 rsIDs. It over-counts:
  21,773 of those pairs (36%) rest only on studies that list UK Biobank as a cohort. A
  stricter variant ("≥1 of the publications has no UK Biobank study") gives 38,794 pairs
  over 25,946 rsIDs. I recommend the stricter variant (judgement call J1).
- **SNPedia claims are not GWAS claims.** SNPedia findings carry free text
  (`genotype_attrs.summary`) and no trait id, so a GWAS hit cannot honestly regrade the
  SNPedia sentence. Recommendation: keep the paper-type proxy grade on the SNPedia claim,
  and attach the replicated GWAS association as its own statement. Its `basis` names the
  GWAS trait, the number of publications and the best p (section 5, J2).
- **Claim-level grade** applies only when the insight is the source's own claim:
  - ClinVar P/LP at 3–4 stars → A; at 2 stars → B.
  - CPIC level A → A; B or A/B → B.
  - Replicated GWAS → B (A only under the stricter rule J3).
  - Everything else falls back to the proxy, and `basis` says which grade applies.
- **`actionability`** ∈ {`none`, `lifestyle`, `discuss_with_clinician`}, set by a
  deterministic rule for each source. **`sensitivity`** ∈ {`light`, `health`, `serious`}.
  `serious` comes from a closed gene list plus a condition keyword list (section 7).
- **`highlights`** (new default): a round-robin by source in a fixed order, keeping each
  lens's own ranking. Items are deduplicated by id, `serious` items are excluded, and 8
  are taken. Scores are never compared across sources, because they cannot be compared.
- **Conflicts to settle** (Rule 6):
  - fun-traits.spec.md:47 says fun stays a lens, is never blended, and the default stays
    `surprising`. The v2 plan (insight-surface-v2.plan.md:45-47) reverses this. The plan
    is newer, so it wins.
  - The plan also says no lens returns pathogenic findings unless
    `include_clinical=True` (plan:38-39). That constrains `actionable` and `highlights`.

## 2. GWAS Catalog: facts

**Download URLs**: from https://www.ebi.ac.uk/gwas/docs/file-downloads, sizes from HTTP
`Content-Length` today.

| File | URL (all under `https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/`) | Bytes |
|---|---|---|
| All associations v1.0 (full) | `gwas-catalog-associations-full.zip` | 69,224,925 |
| All associations v1.0.2, ontology-annotated (full) | `gwas-catalog-associations_ontology-annotated-full.zip` | 73,553,699 |
| (split by publication year) | `…-associations-split.zip` / `…_ontology-annotated-split.zip` | 67,803,375 / ~69M (listing) |
| All studies v1.0 | `gwas-catalog-studies.tsv` | 81,751,888 |
| All studies v1.0.2.1 (adds COHORT etc.) | `gwas-catalog-studies-download-alternative-v1.0.2.1.tsv` | 135,559,487 |
| All studies v1.0.3.1 | `gwas-catalog-download-studies-v1.0.3.1.tsv` | 138,262,051 |
| Ancestry v1.0 | `gwas-catalog-ancestry.tsv` | 53,835,381 |
| Ancestry v1.0.3.1 | `gwas-catalog-download-ancestries-v1.0.3.1.tsv` | 55,733,670 |
| Reported-trait → EFO mappings | `gwas-efo-trait-mappings.tsv` | 19,481,277 (downloaded) |

- **Inside the zip.** The v1.0.2 zip holds one file,
  `gwas-catalog-download-associations-alt-full.tsv` (755,811,652 bytes, dated
  2026-12-08).
- **Old API endpoints are gone.** `https://www.ebi.ac.uk/gwas/api/search/downloads/full`
  and `/alternative` both return HTTP 404 today, so use only the FTP paths.
- **Cadence.** The downloads page says "Data is released biweekly". The archive agrees:
  `releases/2026/` has one folder per month (01–12), and `2026/11/` holds two releases
  (`02/` and `19/`). `latest/` is 2026-12-08.
- **Licence and terms.**
  - The GWAS "about" page says the Catalog is "available under the general Terms of Use
    for EMBL-EBI Services". Summary statistics are "made available under CC0 unless
    otherwise stated".
  - The EMBL-EBI terms say "EMBL-EBI itself places no additional restrictions on the use
    or redistribution of the data". They also say "EMBL-EBI expects attribution", that
    the original data "may be subject to rights claimed by third parties", and that the
    data is provided "AS IS".
  - The terms page does not mention clinical use.
- **Required citation** (https://www.ebi.ac.uk/gwas/docs/citation): Cerezo M, Sollis E,
  Ji Y, … Harris LW. *Nucleic Acids Research* 53(D1):D998–D1005, 6 Jan 2025,
  doi:10.1093/nar/gkae1070. The title is not shown on the page (UNVERIFIED).
- **Genome build.** The curation page says positions come from "dbSNP Build 156, Genome
  Assembly GRCh38.p14". The genome and SNPedia loci in this server are GRCh37
  (tools.py:1131-1134), so the join must use rsIDs, never positions.
  - 10,694 single-rsID rows have `SNP_ID_CURRENT` ≠ the rsID in `SNPS`, because of dbSNP
    merges. Index both the reported rsID and `rs`+`SNP_ID_CURRENT`.
- **Inclusion** (https://www.ebi.ac.uk/gwas/docs/methods/criteria):
  - Associations are included at "p-value less than 1 x 10⁻⁵". Most rows are therefore
    not genome-wide significant.
  - When a paper gives a combined discovery + replication result, the Catalog records
    "the combined effect estimate and combined p-value".
  - Discovery-only results are indexed when there is no replication cohort.
  - The Catalog has no per-association replication flag.

**Columns.** The file has 38 columns, in this exact order:
`DATE ADDED TO CATALOG, PUBMEDID, FIRST AUTHOR, DATE, JOURNAL, LINK, STUDY, DISEASE/TRAIT,
INITIAL SAMPLE SIZE, REPLICATION SAMPLE SIZE, REGION, CHR_ID, CHR_POS, REPORTED GENE(S),
MAPPED_GENE, UPSTREAM_GENE_ID, DOWNSTREAM_GENE_ID, SNP_GENE_IDS, UPSTREAM_GENE_DISTANCE,
DOWNSTREAM_GENE_DISTANCE, STRONGEST SNP-RISK ALLELE, SNPS, MERGED, SNP_ID_CURRENT, CONTEXT,
INTERGENIC, RISK ALLELE FREQUENCY, P-VALUE, PVALUE_MLOG, P-VALUE (TEXT), OR or BETA,
95% CI (TEXT), PLATFORM [SNPS PASSING QC], CNV, MAPPED_TRAIT, MAPPED_TRAIT_URI,
STUDY ACCESSION, GENOTYPING TECHNOLOGY`.
The docs page uses slightly different names (`MAPPED GENE(S)`, `INITIAL SAMPLE
DESCRIPTION`). Code must use the names in the file.

**Counts (computed).**
- Data rows: 1,213,683. Every row has 38 fields.
- Distinct rsIDs appearing anywhere in `SNPS`: 451,753.
- Distinct study accessions: 76,808. Distinct PUBMEDIDs: 6,987.
- Distinct `MAPPED_TRAIT_URI` terms: 16,759. 100,741 rows list more than one URI (comma
  separated); 3 rows have none.
- Rows with p < 5e-8 (parsed `P-VALUE`): 1,023,051, or 84%. These include chr:pos and
  multi-SNP rows. Single-rsID rows at p < 5e-8: 847,150.
- Single-rsID (rsID, URI) pairs at p < 5e-8: 628,650, covering 336,076 rsIDs.

**`STRONGEST SNP-RISK ALLELE` encodings** (row counts):

| Pattern | Rows | Example |
|---|---|---|
| `rsN-<base>` | 751,216 | `rs1408537-C` |
| `rsN-?` (risk allele unknown) | 234,834 | `rs10983614-?` |
| `chrN:pos-<allele or ?>` (no rsID) | 203,275 | `chr14:89741552-?` |
| `rsN-<multi-base>` (indel) | 16,816 | `rs397737647-CT` |
| SNP×SNP interaction, ` x ` | 3,288 | `rs147903261-G x rs6493454-C` |
| haplotype / several SNPs, `; ` | 1,956 | `rs202166511-C; rs202117805-G; …` |
| other (e.g. `10:4699372-?`, `rs537474121--`, `rs726857-?, rs6745079-?`, bare `rs138361`) | 2,298 | |

`SNPS` mirrors these: 1,003,360 rows hold a single rsID, 203,552 a chr:pos, 3,288 use
` x `, 1,956 use `; `, 3 use `, `, and 1,524 are other.

**P-values.**
- `P-VALUE` is always `<int>E-<int>` (all 1,213,683 rows match `\d+E-\d+`). It is
  "rounded to one significant digit" (docs).
- Values such as `1E-5698` underflow to 0.0 as a float. Use `PVALUE_MLOG`, the full
  precision -log10 (e.g. `44.15490195998574` for `7E-45`).
- 9,085 single-rsID rows read exactly `5E-8`. They pass a `≥ 7.30103` test on
  `PVALUE_MLOG` but fail a strict `p < 5e-8` test.
- `P-VALUE (TEXT)` is a free-text qualifier with 9,069 distinct values. The most common
  are `(genotypic)` 30,461, `(EA)` 14,324, `(dominant)` 7,216 and `(MTAG)` 3,824.

**OR vs beta.** The two cannot be told apart from the `OR or BETA` column alone.
- **Direction lives in the CI text.** Betas are stored unsigned, with direction and units
  in `95% CI (TEXT)`, e.g. `[0.081-0.159] unit decrease`.
- **Classification by CI text.** Among the 1,023,002 rows with a value:
  - 941,436 have `increase`/`decrease` in the CI text, so they are betas.
  - 66,331 are ≥1 with no direction text, so they are ORs.
  - 15,235 are <1 with no direction text. Of these, 15,154 were added from 2021 on and
    only 81 before, which matches the curation change below.
  - 6 values are negative (counted in the <1 groups above); 190,681 rows are empty.
- **OR inversion policy.** The curation page says: before January 2021 an OR below 1 was
  inverted along with its allele; since then the OR and risk allele are recorded
  "exactly as reported in the paper, without inversion".
- **Consequence.** The `risk allele` is the reported effect allele. It is not
  necessarily the allele that raises risk.
- **Rule for the mirror:** `effect_type='beta'` if the CI text contains increase or
  decrease; else `'or'` if the value is numeric; else NULL. The direction word is kept
  verbatim.

**Five representative rows** (selected columns, verbatim):
```
1 OR, classic: PUBMEDID=26961502 STUDY ACCESSION=GCST006801 DISEASE/TRAIT=Type 2 diabetes
  CHR_ID=10 CHR_POS=112998590 MAPPED_GENE=TCF7L2 STRONGEST SNP-RISK ALLELE=rs7903146-T
  SNPS=rs7903146 CONTEXT=intron_variant P-VALUE=7E-45 PVALUE_MLOG=44.15490195998574
  P-VALUE (TEXT)=(additive model) OR or BETA=1.4 95% CI (TEXT)=[1.35-1.45]
  MAPPED_TRAIT=type 2 diabetes mellitus MAPPED_TRAIT_URI=http://purl.obolibrary.org/obo/MONDO_0005148
2 beta: PUBMEDID=28512139 GCST004399 Lipoprotein(a) levels adjusted for apolipoprotein(a)
  isoforms; 19:44908822 APOE rs7412-T rs7412 missense_variant P-VALUE=3E-9
  OR or BETA=2.78 95% CI (TEXT)=[1.69-3.87] unit decrease
  MAPPED_TRAIT=lipoprotein A measurement, apolipoprotein A 1 measurement (two URIs)
3 unknown allele: PUBMEDID=28470677 GCST004485 Survival in pancreatic cancer; rs10983614-?
  P-VALUE=9E-7 OR or BETA=1.369863 95% CI (TEXT)=[1.22-1.56]   (also below 5e-8 threshold)
4 interaction: PUBMEDID=28813576 GCST004870 Age-related macular degeneration (SNP x
  mitochondrial A4917G interaction…); rs147903261-G x rs6493454-C; SNPS=rs147903261 x
  rs6493454; CONTEXT=intergenic_variant x intron_variant; P-VALUE=2E-8; OR/CI empty
5 haplotype: PUBMEDID=28492228 GCST004366 Rheumatic heart disease; CHR_ID=14;14;14;14;14;14
  STRONGEST SNP-RISK ALLELE=rs202166511-C; rs202117805-G; …  P-VALUE=4E-9
  P-VALUE (TEXT)=(IGHV4-61*02) OR or BETA=1.43 95% CI (TEXT)=[1.27-1.61]
```

**Trait labels.**
- `MAPPED_TRAIT` is a comma-joined label list, and labels can themselves contain commas
  (e.g. `1,5 anhydroglucitol measurement`). It cannot be split reliably.
- Take the label for each URI from `gwas-efo-trait-mappings.tsv`. Its columns are
  `Disease trait, EFO term, EFO URI, Parent term, Parent URI`; it has 110,339 rows and
  20,047 distinct URIs, with no URI carrying two labels.
- 1,951 URIs used by genome-wide-significant rows are missing from that file. For those,
  fall back to `MAPPED_TRAIT` when the row has a single URI, else to the URI id.
- URIs are not all EFO: `MONDO_`, `OBA_` and others occur. Store the bare id (e.g.
  `MONDO_0005148`).

## 3. Replication rule and computed counts

**What the literature says** (fetched abstracts and pages only):
- Kraft, Zeggini & Ioannidis 2009, *Stat Sci* (PMID 20454541, PMC2865141), abstract:
  - "consistent replication can greatly improve the credibility … [but] may not
    eliminate spurious associations due to biases shared by many studies".
  - "lack of replication … occasionally … may point to differences in linkage
    disequilibrium or effect modifiers across studies".
- NCI-NHGRI Working Group 2007, "Replicating genotype–phenotype associations", *Nature*
  447:655 (PMID 17554299). Only the title and lead question were accessible; the body is
  paywalled. Its replication criteria (same SNP, same direction, comparable phenotype,
  independent sample) are commonly cited but UNVERIFIED here.
- The GWAS Catalog has no replication flag and records combined discovery + replication
  estimates as one association (section 2). One Catalog row can therefore already be an
  internally replicated result. Counting PMIDs measures independent *reports*, not
  independent *samples*.

**Rules computed** (single-rsID rows; pairs keyed by rsID × mapped URI; a row with k URIs
counts for each):

| Rule | Pairs | Distinct rsIDs |
|---|---|---|
| any p < 5e-8 (strict, `P-VALUE`) | 628,650 | 336,076 |
| **R1** ≥2 distinct PMIDs at p < 5e-8 | **60,644** | **35,815** |
| R1 with `PVALUE_MLOG ≥ 7.30103` (admits rounded `5E-8`) | 61,266 | 36,215 |
| ≥2 distinct study accessions (not PMIDs) | 117,800 | n/a |
| **R2** R1 and ≥1 PMID whose studies list no UK Biobank (`UKB`/`UKBB`) in COHORT | **38,794** | **25,946** |
| R3 ≥3 distinct PMIDs | 18,499 | 11,566 |
| ≥5 distinct PMIDs | 3,969 | n/a |
| R1 pairs where *every* supporting study lists UK Biobank | 21,773 | n/a |
| R1 pairs with ≥2 PMIDs naming the same concrete risk allele | 33,464 | 19,210 |

COHORT comes from the studies v1.0.2.1 file (247,789 studies). The column is
`|`-separated. Its most common values are `UKB` 71,688, `Knight_ADRC` 25,123, empty
15,083, `ADNI` 13,746 and `UKBB` 5,548. 71,607 studies include UK Biobank.

**Traps, with evidence from this file:**
- **Overlapping cohorts.** 36% of R1 pairs are UK Biobank only. One publication can hold
  thousands of studies: PMID 40789849 has 16,710 study accessions, and 141 PMIDs have
  ≥100 studies. Counting studies instead of PMIDs would roughly double the count
  (117,800 vs 60,644).
- **Successive meta-analyses by one consortium** reuse samples, so GIANT/GLGC-style
  updates count as separate PMIDs. COHORT is too coarse to catch this, and it is empty
  or `NR` for many studies. Unfixable from this file (UNVERIFIED size).
- **Trait granularity.**
  - Example: rs4988235, the lactase variant. Its replicated pairs are BMI (5 PMIDs), gut
    microbiome (4) and 1,5-anhydroglucitol (3). Its lactase rows map to
    "lactase-phlorizin hydrolase measurement" (2 PMIDs) and "lactose measurement". None
    is "lactase persistence".
  - Grouping by EFO URI splits near-synonyms ("eye color" vs "eye colour measurement,
    strand of hair color, skin pigmentation"), which under-counts. Grouping by parent
    term merges unrelated measurements, which over-counts.
- **Proxy SNPs.** Different papers report different lead SNPs in LD for one signal, so
  the same locus can show as two unreplicated rsIDs. Rows report "proxy SNPs" in `SNPS`
  (curation page).
- **Allele direction.**
  - Among the 44,694 R1 pairs where ≥2 PMIDs give a concrete allele, 20,355 name
    different alleles. Most of this is the post-2021 no-inversion policy and
    effect-allele conventions (an OR < 1 or a beta "decrease" on the other allele), not
    real disagreement.
  - Checking direction would need allele + sign + strand harmonisation. The curation
    page says nothing about strand (UNVERIFIED). Do not attempt it in v1.
- **Missing risk alleles.** 234,834 rows are `-?`. Those rows cannot be tied to the
  user's genotype at all.

**Recommendation.** Use R2 as the "replicated" bar for grading. Store `n_pmids` and a
`ukb_only` flag so the rule can change without a rebuild.
- **Over-counts:** consortium re-analyses, and trait terms nested inside each other (BMI
  and "BMI-adjusted …").
- **Under-counts:** textbook functional variants whose trait is never a GWAS phenotype.
  Of the 18 shipped panel traits, rs17822931 (earwax), rs713598 (PTC), rs6591536,
  rs4481887, rs1815739 (ACTN3), rs61729907 and rs10772420 have no replicated pair.
  Neither do rs53576 (OXTR) and rs762551 (CYP1A2), checked separately. The curated panel
  grade must therefore stay curated.

## 4. Mirror schema (`data/gwas.db`)

```sql
CREATE TABLE gwas_assoc(          -- one row per (rsid, efo_id) with >=1 association at p<5e-8
  rsid TEXT NOT NULL,             -- reported rsID (SNPS); single-rsID rows only
  efo_id TEXT NOT NULL,           -- bare ontology id, e.g. MONDO_0005148
  trait TEXT NOT NULL,            -- label from gwas-efo-trait-mappings.tsv (fallback rules §2)
  n_pmids INTEGER NOT NULL,       -- distinct PUBMEDID at p<5e-8
  n_studies INTEGER NOT NULL,     -- distinct STUDY ACCESSION at p<5e-8
  ukb_only INTEGER NOT NULL,      -- 1 if every supporting PMID has a UKB/UKBB study
  best_mlog REAL NOT NULL,        -- max PVALUE_MLOG
  best_p TEXT NOT NULL,           -- P-VALUE text of that row, e.g. '7E-45'
  risk_allele TEXT,               -- of the representative row; NULL when '?'
  effect REAL, effect_type TEXT,  -- 'or' | 'beta' | NULL (rule in §2)
  effect_text TEXT,               -- 95% CI (TEXT) verbatim, carries units/direction
  effect_pmid TEXT,
  pmids TEXT NOT NULL,            -- comma-joined, numeric order
  PRIMARY KEY (rsid, efo_id)) WITHOUT ROWID;
CREATE TABLE gwas_rsid_alias(rsid TEXT PRIMARY KEY, current_rsid TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE gwas_meta(key TEXT PRIMARY KEY, value TEXT);  -- release date, source URL, counts
```

- **Representative effect.** Take it from the most significant row that has both a
  concrete allele and an effect, not from the most significant row overall. For example,
  the best row for rs7903146 → T2D has `OR or BETA` empty.
- **Measured size.** A prototype with the columns above, minus `ukb_only` and
  `effect_type`, measured:
  - 78.5 MB for all 628,650 genome-wide-significant pairs;
  - 8.5 MB for the 60,644 R1 pairs.
- **Recommendation: store only pairs with `n_pmids ≥ 2`**, about 9 MB including the
  alias table. The build streams the zip, so it needs no 756 MB extract on disk.

## 5. Trait matching: SNPedia claims vs GWAS traits

What a SNPedia finding has:
- `_carried_genotypes` selects `rsid, allele1, allele2, magnitude, repute, summary,
  orientation, gene` from `genotype_attrs` (tools.py:1123-1124). It builds
  `Finding(type='snpedia', id, gene, chrom, pos, genotype='(a1;a2)', magnitude, repute,
  summary)` (tools.py:1186-1190).
- Page prose (`content`) and cited PMIDs are attached later (schemas.py:119-133).
- The evidence grade is computed from cited PMIDs only (tools.py:2817-2825).
- There is no trait id, no condition id and no allele-to-trait link. `summary` is free
  text such as "ACTN3 R577X heterozygote" (tests/test_discover.py:696).

Options:
- **(a) Regrade the SNPedia insight from any replicated GWAS pair of its rsID.**
  Dishonest. rs4988235 would get "replicated" from a BMI association while the claim is
  about lactose.
- **(b) Keep the proxy grade on the SNPedia claim and add the GWAS association as a
  separate statement**, e.g. a new optional `evidence.associations: [{trait, efo_id,
  n_pmids, best_p}]` (top 3 by n_pmids), mentioned in `basis`. Honest and deterministic,
  but it adds a schema field.
- **(c) Emit GWAS associations as their own insights** (`kind='association'`,
  `source='gwas_catalog'`), titled "rsX: replicated association with <trait>", and grade
  them claim-level. Honest, but most traits are biomarker "measurements" (e.g. "X-12707
  measurement" for rs4680) that make poor cards. They would need a whitelist of
  user-meaningful traits.
- **(d) Regrade only on a lexical match.** The EFO label (or parent label) appears as a
  whole phrase in the SNPedia summary or page title, case-insensitive. Deterministic,
  but it misses synonyms ("T2D" vs "type 2 diabetes mellitus") and false-matches generic
  words ("measurement", "cancer"). Not measurable here: no SNPedia DB in this worktree
  (UNVERIFIED match rate).

**Recommendation: (b).** The grade stays on the claim the card makes, and the GWAS fact
is visible next to it. Proposed `basis` wording:
- SNPedia proxy, unchanged prefix rules plus a source tag: `"paper-type proxy: cites 4
  papers; 3 in local corpus, best is a controlled or comparative study (tier 3)"`
  (format of `_snpedia_basis`, tools.py:2677-2691).
- Appended when a replicated pair exists: `"; separately, GWAS Catalog reports a
  replicated genome-wide significant association of this variant with type 2 diabetes
  mellitus (39 publications, best p 3E-1315); that grades the association, not this
  summary"`.
- GWAS used as the claim itself (option c or d): `"GWAS Catalog: associated with
  {trait} at p<5e-8 in {n} independent publications (best p {p}){'; all include UK
  Biobank' if ukb_only}; claim-level grade"`.

**Alleles.** GWAS `risk_allele` is the reported effect allele, and its strand is not
stated. SNPedia genotypes have their own `orientation` (tools.py:1181-1182). Do not
claim that the user "carries the risk allele" from GWAS data in v1. Say "this variant is
associated", not "your genotype raises".

## 6. Grade mapping

Sources (fetched today):
- **ClinVar review status.** https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/,
  aggregate germline scale:
  - four stars: "practice guideline";
  - three: "reviewed by expert panel";
  - two: "criteria provided, multiple submitters, no conflicts";
  - one: "criteria provided, conflicting classifications" or "criteria provided, single
    submitter";
  - none: "no assertion criteria provided", "no classification provided", "no
    classification for the individual variant".
- **ClinVar terms.** https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/:
  - five ACMG/AMP terms;
  - ClinGen low-penetrance and risk-allele terms ("Pathogenic, low penetrance",
    "Established/Likely/Uncertain risk allele");
  - other terms: "drug response", "association" ("for variants identified in a GWAS
    study"), "protective", "Affects" ("non-disease phenotype, such as lactose
    intolerance"), "other", "not provided".
  - A conflict is reported between pathogenic/risk vs uncertain vs benign groups.
- **CPIC levels.** The cpicpgx.org pages are bot-blocked, and cpicpgx.org/levels/ now
  301-redirects to clinpgx.org/cpic. Definitions below are from a table "adopted from
  cpicpgx.org" (PMC7796098, Table 2); primary-source wording is UNVERIFIED.
  - A: "Genetic information should be used to change the prescribing of the affected
    drug"; evidence "high or moderate"; "At least one moderate or strong action".
  - B: "could be used to change prescribing … alternative therapies/dosing are extremely
    likely to be as effective and as safe"; evidence "weak with little conflicting data";
    "At least one optional action".
  - C: "no prescribing actions are recommended".
  - D: "few published studies, clinical actions are unclear … substantial conflicting
    data"; "No prescribing actions are recommended".
  - Provisional levels A/B, B/C and C/D also exist.

| Source, level | Grade | Why |
|---|---|---|
| ClinVar P or LP, 4★ (practice guideline) | A | highest review status, guideline-level |
| ClinVar P or LP, 3★ (expert panel) | A | expert panel overrides all other submitters |
| ClinVar P or LP, 2★ | B | ≥2 independent labs agree with criteria, but no expert review |
| ClinVar P/LP, low penetrance, or Established risk allele, ≥2★ | B | real but weaker effect; the wording must say "low penetrance" |
| ClinVar P/LP 1★, any 0★ | no claim-level grade → proxy | single lab or no criteria; below the brief's bar |
| ClinVar "Conflicting classifications…" (1★) | none; not a claim | the source itself disagrees |
| ClinVar Benign / Likely benign | not an insight | a claim of *no* effect; never a card |
| ClinVar Uncertain significance / VUS | not an insight | no claim to grade |
| ClinVar drug response | defer to CPIC | ClinVar has no standard PGx terms (clinsig page) |
| ClinVar association / protective / Affects / risk factor | proxy | non-ACMG terms; review rarely ≥2★ (UNVERIFIED count, S2 mirror can measure) |
| CPIC A | A | guideline says change prescribing |
| CPIC B, A/B | B | optional action; weaker evidence |
| CPIC B/C, C, C/D, D | proxy (PGx insight with no proxy: C for C, D for D) | no prescribing action recommended |
| GWAS R2 replicated | B | matches the fun-panel B definition, "replicated genome-wide significant association without a characterised mechanism" (fun-traits.spec.md:117-120) |
| GWAS R2 and ≥3 PMIDs | A (J3) or B | the Catalog has no mechanism data, so A needs a curator |
| GWAS single PMID at p<5e-8 | proxy | not replicated |
| fun panel | curated A/B (unchanged) | fun-traits.spec.md:117-120 |
| PRS | unchanged B–D (`_grade_prs`, tools.py:2694-2700) | per-score, not a variant claim |

- **CPIC grades the gene–drug pair**, not the user's diplotype call. Call confidence
  still belongs in `caveats` (plan decision 5, plan:40-41).
- **A ClinVar grade covers only the variant–condition pair.** For a heterozygous carrier
  of a recessive condition, the claim is "carrier", not "affected". The S2 stream will
  have to supply zygosity and inheritance; that dependency is UNVERIFIED.

## 7. Actionability and sensitivity

**Frameworks (fetched):**
- **ClinGen Actionability.** Hunter et al., *Genet Med* 2016, doi:10.1038/gim.2016.40.
  Scores four domains: "(i) severity of the outcome; (ii) likelihood of the disease;
  (iii) effectiveness of the intervention; and (iv) nature of the intervention in terms
  of burden and risk". Each is scored "from 0 to 3, resulting in a final 'actionability
  score' from 0 … to 12", with a knowledge-base letter "A" to "E". The per-level wording
  of Table 2 was not reachable (UNVERIFIED).
- **ACMG SF.**
  - v3.0 (*Genet Med* 2021, doi:10.1038/s41436-021-01172-3) had "a total of 73 genes".
    Genes are judged on "actionability, severity, penetrance, and impact and/or burden of
    available treatment modalities". Cardiovascular genes are there "due to the morbidity
    and mortality of sudden cardiac death (SCD) and heart failure".
  - v3.3 (doi:10.1016/j.gim.2025.101454; ACMG release of 9 July 2025) added ABCD1,
    CYP27A1 and PLN. A total of 84 genes is UNVERIFIED (third-party copy only).
- **Consumer gating.** 23andMe's help page says the "Late-onset Alzheimer's Disease
  Report, Parkinson's Disease Report, BRCA1/BRCA2 (Selected Variants) Report, and the
  MUTYH-associated polyposis (MAP) Report require you to make an additional choice …
  Some people may be upset by learning about personal risks". Health reports as a whole
  need a first opt-in, and "once you have viewed your genetic information, the knowledge
  is irrevocable".

**`actionability` ∈ {`none`, `lifestyle`, `discuss_with_clinician`}.** Rules, applied in
order:

| Source | Rule |
|---|---|
| ClinVar P/LP (any stars, only when `include_clinical=True`) | `discuss_with_clinician` |
| PGx phenotype with a CPIC A/B pair and a non-normal phenotype | `discuss_with_clinician` (before prescribing; never "change your dose") |
| PGx normal phenotype, or only C/D pairs | `none` |
| panel trait | `none`, unless the panel entry is in a fixed lifestyle list (`lactase_persistence`, `alcohol_flush_aldh2`, `alcohol_flush_adh1b`) → `lifestyle` |
| SNPedia genotype/genoset | `none`, unless the same rsID+genotype is ClinVar P/LP ≥2★ or CPIC A/B (then as above); SNPedia has no action data |
| polygenic score | `none` (no action is defined for a percentile; base-rate caveat stays) |
| GWAS association statement | `none` |

- **What it misclassifies.**
  - Real lifestyle levers on SNPedia items, such as HFE or MTHFR folate claims, get
    `none`.
  - Carrier status for recessive conditions gets `discuss_with_clinician`, although the
    action is reproductive counselling only.
  - `none` means "no source-backed action", not "nothing to do". The field description
    must say so.
- **The panel lifestyle list** cannot be a new JSON key without loosening the strict key
  check `_FUN_TRAIT_KEYS` (tools.py:3113-3114). A code-side list of panel ids is the
  surgical option (judgement call J5).

**`sensitivity` ∈ {`light`, `health`, `serious`}.** The first rule that matches wins:
1. **`serious`** if any of these holds:
   - the source is ClinVar P/LP;
   - the gene is in the ACMG SF list (store the list in code; the v3.3 gene table still
     needs to be fetched from the policy statement, UNVERIFIED);
   - the rsID is an APOE ε4 marker (rs429358);
   - the gene is in {BRCA1, BRCA2, PALB2, MLH1, MSH2, MSH6, PMS2, EPCAM, APC, MUTYH,
     TP53, PTEN, CDH1, STK11, LRRK2, GBA, GBA1, SNCA, PSEN1, PSEN2, APP, MAPT, GRN,
     C9orf72, HTT, SOD1, PRNP, KCNQ1, KCNH2, SCN5A, MYH7, MYBPC3, RYR2, PKP2, DSP, TTN,
     LMNA, FBN1};
   - the title, summary or trait (case-insensitive, whole word) matches a keyword: cancer,
     carcinoma, tumou?r, lymphoma, leukaemia/leukemia, melanoma, Alzheimer, dementia,
     Parkinson, Huntington, amyotrophic, ALS, frontotemporal, prion, Creutzfeldt,
     "sudden cardiac", "sudden death", "long QT", Brugada, cardiomyopathy, arrhythmogenic,
     "aortic aneurysm", Marfan, schizophrenia, bipolar, suicide, infertility, stillbirth,
     lethal, fatal.
2. **`light`** if the source is the curated panel, or a lineage item.
3. **`health`** for everything else: SNPedia findings, PRS, PGx, GWAS statements.

- **What it misclassifies.**
  - Keyword false positives: "cancer" in a protective or neutral finding; "skin cancer"
    for a pigmentation SNP such as rs12203592, whose GWAS traits include basal cell
    carcinoma.
  - Keyword false negatives: conditions phrased differently ("BRCA-related" without a
    gene field, "neurodegenerative").
  - PRS for "breast cancer" becomes `serious`, which is arguably right.
  - A panel trait never becomes `serious`, by construction (panel rule 2,
    fun-traits.spec.md:102).
  - The sensitivity rule must run before the panel rule so that ALDH2 stays `light`
    unless a ClinVar flag is present.

## 8. Mixed deck (`highlights`)

- **What other systems do.** Federated search merges heterogeneous result lists either
  by round-robin, which "only use[s] source rank information and doc rank information,
  fast but less effective" (Voorhees et al. 1997, as summarised in a Purdue IR course
  deck,
  https://www.cs.purdue.edu/homes/clifton/cs473/FederatedSearch.pdf), or by normalising
  scores (CORI, Callan et al. 1995).
- **Why round-robin here.** Normalising scores needs comparable scores. The sources here
  rank by unrelated keys:
  - rarity, then grade, then magnitude for `surprising` (tools.py:2892-2893);
  - grade, then magnitude for `good_news` (tools.py:2894-2895);
  - tail distance for PRS (tools.py:3050-3051);
  - low confidence, ancestry, grade, then file order for `fun` (tools.py:3535-3537).
  So rank-only round-robin is the honest choice.
- **Product decks** (23andMe, Nebula etc.): no fetched source describes how their card
  feeds are mixed (UNVERIFIED).

**Recommended rule.**
1. Build each source list with its own lens function and order, at the caller's
   `min_evidence` and `population`. Use limit = 25, the cap, with `offset` 0. Sources in
   fixed order: `fun`, `surprising`, `pharmacogenomics` (CPIC A/B pairs with a
   non-normal phenotype, when S3 exists), `good_news`, `polygenic_extremes`.
2. Drop `serious` items from every source list, and count them. With
   `include_clinical=False` no ClinVar items enter at all (plan decision 4).
3. Round-robin: take the 1st of each non-empty source in order, then the 2nd, and so on.
   Skip an id already taken (the same rsID can be in `surprising` and `good_news`; first
   occurrence wins).
4. `limit` defaults to 8 for this lens (J6). `offset`/`limit` slice the interleaved list,
   which is deterministic, so paging is stable.
5. `notes`:
   - one line per source that is unavailable (reuse the existing degrade notes);
   - `"{k} serious items held back; ask for lens='risks' or the clinical_variants tool"`
     when k > 0;
   - the per-source withheld counts, summed into `withheld_below_evidence`.
6. `base_rate` is the PRS one if any PRS item is shown, else null.

**Why this rule.** It is deterministic, has no cross-source score, and shows at least one
item from each available source in the first five. It degrades by simply skipping a
missing source.
- **Cost:** a weak item from a thin source can outrank a strong item from a rich one.
- **Alternatives:**
  - fixed quotas (2 fun, 2 surprising, 1 PGx, 2 good news, 1 PRS), the same idea with
    more constants;
  - a grade-first merge (all A, then B), which mixes incomparable grades (proxy vs
    claim-level).

**`actionable` lens.** It holds only `discuss_with_clinician` and `lifestyle` items, in
that order, then grade. It is round-robin across sources within each band. ClinVar items
appear only with `include_clinical=True`.

## 9. Tests affected by changing the default lens

These call `discover()` with no `lens` and assert `surprising` behaviour, so each must
pass `lens='surprising'` or be rewritten for `highlights`. All are in
`tests/test_discover.py`:

| Lines | Test | What it pins |
|---|---|---|
| 630-647 (call 633) | `test_surprising_ranks_by_rarity_not_magnitude` | ids and `why` of the `surprising` order |
| 649-661 (calls 652, 657) | `test_rs103_weak_evidence_withheld_by_default_and_explained` | `withheld_below_evidence == 1` |
| 663-667 (664) | `test_full_page_does_not_add_withheld_note` | |
| 669-672 (670) | `test_short_page_note_also_at_offset` | `ids == ['rs106']` at offset 3 |
| 674-682 (677) | `test_zero_freq_label_is_not_rare_and_gets_caveat` | `sur` is `surprising` |
| 691-698 (694) | `test_position_matched_row_with_different_genome_rsid_gets_rarity` | |
| 700-711 (703) | `test_call_confidence` | last id is rs106 |
| 816-821 (818) | `test_out_of_range_page_still_reports_withheld` | |
| 844-849 (845, 848) | `test_case_insensitive_args_are_normalised` | `out.lens == "surprising"` |
| 851-852 | `test_limit_clamped_to_one` | needs ≥1 item, probably still passes |
| 887-894 (889) | `test_drilldown_rarity_matches_insight` | rs101 present with rarity |
| 896-905 (899, 902) | `test_caller_population_other_than_eur_has_no_rows` | `insights == []` and the "no candidates for lens 'surprising'" note; under `highlights` the fun/good-news items fill it |
| 993-1004 (997) | `test_pop_freq_missing_no_population_given` | `insights == []` |
| 1006-1022 (1010) | `test_caller_population_with_pop_freq_missing` | `insights == []` |
| 1024-1030 (1027) | `test_too_few_markers_means_no_population` | `insights == []` |
| 1083-1093 (1087) | `test_genome_without_dp_gq` | `i.call.dp` for every insight; PRS insights have `call=None`, so it fails |
| 831-843 (832-834) | `test_validation_errors_list_valid_values` | passes if `highlights` is added to `_DISCOVER_LENSES` (tools.py:2573); extend the tuple |
| 917-930 | `test_tool_description_has_use_when_line_and_examples` | pins "PROXY" etc. in the docstring (tools.py:3575-3593); the docstring will change |

Elsewhere:
- **`tests/test_fun_traits.py`**
  - 712-726 `test_other_lenses_do_not_see_the_panel`: a fixed tuple, so it still passes.
    Its stated "why" (decision D3, fun-traits.spec.md:47) is superseded; add
    `highlights` as the lens that *does* load the panel.
  - 1096-1101 `test_description_mentions_fun_and_stays_short`: pins "except lens 'fun'",
    which breaks if the grade wording changes.
- **`tests/test_summary_hooks.py`**
  - 498-511 `test_snpedia_db_absent`: pins `next == ["discover(lens='fun')",
    "discover(lens='polygenic_extremes')"]`. `genome_summary` offers `discover()` only
    when SNPedia exists (tools.py:2537-2538). `highlights` works without SNPedia, so if
    the gate changes this test changes (J7).
  - 1036-1041 `test_genome_summary_next_follows_its_own_sections`: the string
    `discover()` is unchanged; only the comment "offers the default lens" needs updating.
  - 1015-1030 `test_every_emitted_string_resolves_and_at_most_three` *executes*
    `discover()` and `discover(population='EUR')` and requires no `ErrorOut`.
    `_discover_prs` raises when prs.db is not precomputed (tools.py:3013-3014, "fail
    loud"). Inside `highlights`, a missing source must therefore be caught and turned
    into a note, or this test and real clients break.
  - 867-878 (`query_findings` browse hook, tools.py:1889-1890) and 922-956
    (`discover(population='EUR')` from `infer_ancestry`, tools.py:1912): the strings are
    unchanged, so these pass. Semantically, the ancestry hook wants rarity, so it should
    become `discover(lens='surprising', population=…)`. That changes 925 and 956.
- **`tests/test_steering_text.py`**
  - 75-80 and 166-170 pin the string `discover()`; these pass.
  - 126-133 accepts any lens in `_DISCOVER_LENSES`; passes.
- **Text that becomes wrong without a test catching it:**
  - prompts.py:56-59 ("Call discover() for genotypes that are rare in their ancestry");
  - prompts.py:136 (ancestry story uses `discover(population=…)` for rarity phrases);
  - tools.py:3580 ("surprising (default …)");
  - app.py:18-19.
  These belong to S8 but must be listed for it.

## 10. Pitfalls

- **Build mismatch:** GRCh38 positions vs a GRCh37 genome. Join on rsID plus the
  `SNP_ID_CURRENT` alias. Never join on position.
- **P-values:** `P-VALUE` underflows (`1E-5698`) and is rounded. Threshold and rank on
  `PVALUE_MLOG`. Decide whether exactly `5E-8` counts; strict `<` excludes 9,085 rows.
- **84% of rows are already p < 5e-8**, so "genome-wide significant" alone is a weak
  filter. Replication does the work.
- **Multi-URI rows** (100,741) count toward every mapped term, so one association can
  "replicate" a broad and a narrow term at once.
- **Risk allele ≠ risk.** It is the reported effect allele, not inverted since 2021.
  Never render it as "your risk allele".
- **The zip extracts to 756 MB.** Stream it (`zipfile` + `csv`, `QUOTE_NONE`), and stay
  inside any disk budget on Fly.
- **The release changes every ~2 weeks.** Record the release date in `gwas_meta` and in
  `basis`, if wanted.
- **ClinVar and CPIC pages block bots.** Build scripts must use the FTP or API files,
  not the HTML pages.
- **A failing source must not fail the deck.** The single lenses fail loud
  (`_discover_prs` raises, tools.py:3012-3014; genome DB absent gives `ErrorOut`).
  `highlights` must catch each source's `GenoscopeError`/`NotFound`, add a note and go
  on. It must still fail when the genome itself is missing.
- **Opt-in collision.** Plan decision 4 (no pathogenic findings without
  `include_clinical=True`) applies to `actionable` and `highlights`. The `serious` filter
  is a second, separate gate.
- **The grade order changes meaning.** An A can now be claim-level or proxy.
  `min_evidence` filtering and `_lens_key` tie-breaks (tools.py:2889-2896) treat them
  the same. `basis` must carry the distinction, or a new `evidence.level` ∈ {claim,
  proxy} could (J4).

## 11. Unverified items

- NCI-NHGRI 2007 replication criteria (paywalled).
- CPIC level wording from cpicpgx.org itself (bot-blocked); a secondary table was used.
- ClinGen SQM per-level wording (Table 2 not in the fetched text).
- ACMG SF v3.3 total gene count and gene table.
- Exact title of the Cerezo 2025 citation.
- Strand convention of GWAS risk alleles.
- How many ClinVar non-ACMG-term records reach ≥2★ (for S2 to measure).
- Match rate of lexical trait matching (no SNPedia DB in this worktree).
- How consumer products interleave cards.
- Output shapes of S2 and S3: no spec existed in their worktrees today, so field names
  such as stars, significance and phenotype are assumptions.

## 12. Judgement calls

- **J1. Replication bar.**
  - R1 ≥2 PMIDs (60,644 pairs);
  - **R2 R1 + one non-UK-Biobank PMID (38,794; recommended)**;
  - R3 ≥3 PMIDs (18,499).
- **J2. SNPedia + GWAS.**
  - **(b) separate statement, grade unchanged (recommended)**;
  - (c) separate GWAS insights;
  - (d) lexical-match regrade.
- **J3. GWAS top grade.**
  - **B always (recommended; consistent with fun-traits B)**;
  - A when R2 and ≥3 PMIDs.
- **J4. Claim vs proxy marking.**
  - **`basis` prefix only, "claim-level:" / "paper-type proxy:" (recommended, no schema
    change)**;
  - new `evidence.level` field.
- **J5. Panel lifestyle flag.**
  - **code-side list of three panel ids (recommended)**;
  - a new panel JSON key, which needs a validator change at tools.py:3113.
- **J6. `highlights` size.**
  - **limit default 8 for this lens only (recommended)**;
  - keep the global default 5 (tools.py:3573).
- **J7. `genome_summary` hook without SNPedia.**
  - **offer `discover()` whenever any source works (recommended; changes
    test_summary_hooks.py:507-508)**;
  - keep the SNPedia gate.
- **J8. Mirror scope.**
  - **replicated pairs only, ~9 MB (recommended)**;
  - all genome-wide-significant pairs, 78.5 MB, which allows single-study statements.
- **J9. Serious gene list source.**
  - **ACMG SF list + the fixed list in §7 (recommended)**;
  - ClinGen actionability scores, which have no simple download verified today.
