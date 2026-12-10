# Research: `pharmacogenomics(gene=None)` — data sources, coordinates, calling

All facts below were fetched on **2026-12-10**. Anything not fetched today is marked
**UNVERIFIED** with the reason. Downloads used for this document live in
`/tmp/claude-1000/s/470482332199/scratchpad/dl/pharmacogenomics/` (19 MB; >5 MB files deleted after writing).

---

## Summary and recommendation

**Source: CPIC, via its REST API, as the single source of truth.** It publishes allele definitions,
allele clinical function, the function-pair→phenotype map, and gene–drug pairs with CPIC level and
guideline URL. It is the source PharmCAT itself uses ("All content is sourced from the CPIC
database" — PharmCAT `docs/Disclaimers.md` §B) and the only one of the four candidates under a
licence that unambiguously permits bundling a derived file in an open-source repo (CC0 1.0).
PharmVar is **not** needed for v1 and its terms could not be verified. PharmCAT is used for two
things only: its `pharmcat_positions_<ver>.vcf` release asset (normalised GRCh38 REF/ALT for every
defining position; MPL-2.0) and its published algorithm, which we follow but do not copy.

**Coordinates: build-time lift, not runtime.** CPIC gives GRCh38 (`NC_000010.11`-style) and
RefSeqGene coordinates only — no GRCh37 (verified in both the API `sequence_location` rows and the
`*_allele_definition_table.xlsx`). The build step takes the normalised GRCh38 REF/ALT from
`pharmcat_positions`, lifts POS with the `ref/hg38ToHg19.over.chain.gz` chain the repo already
ships for `_lift_to_grch37`, then **verifies the lifted REF against the local GRCh37 FASTA**
(`ref/GRCh37_chr.fa.gz` from `prepare_reference.sh`). Every lift today was 1:1, plus strand and
REF-verified.

**v1 genes (9 in the measured bundle):** CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5,
UGT1A1 as star-allele/diplotype genes, and VKORC1 as a single-variant report; add ABCG2
(rs2231142) and CYP4F2 (rs2108622, warfarin) as two more single-variant reports.
**Explicitly out:** CYP2D6, HLA-A, HLA-B, MT-RNR1, CFTR, RYR1, CACNA1S, NAT2, CYP2B6, G6PD —
reasons in the gene table.

**Bundle format and size (measured):** one versioned JSON in the package, exactly like
`mcp_server/traits_panel.json` (39,721 bytes, `schema_version`/`panel_version`/`build` header,
validated at load). A prototype built today for the 9 v1 genes — sites with GRCh37 chrom/pos/ref +
rsID + GRCh38 provenance, allele definitions, allele function and activity value,
function-pair→phenotype lookup, gene/drug/level/guideline-URL — is **90,918 bytes raw, 12,030
gzipped**. Do **not** bundle CPIC recommendation prose: the same slice of `recommendation_view` is
1,037,108 bytes raw (28,698 gzipped) for these genes. Link the guideline URL instead.

**Algorithm:** enumerate every diplotype consistent with the observed genotypes (PharmCAT's
unphased procedure), report *all* of them with their scores rather than picking one, and derive the
phenotype only when every consistent diplotype agrees — strictly more conservative than PharmCAT,
which returns only the top-scoring call.

---

## Sources and licences

### CPIC — recommended

* API: `https://api.cpicpgx.org/v1/` — PostgREST. 40 endpoints, from
  `GET https://api.cpicpgx.org/v1/` → `paths`; the ones this feature needs are
  `/gene`, `/allele`, `/allele_definition` (+ nested `allele_location_value(sequence_location)`),
  `/gene_result`, `/gene_result_lookup`, `/diplotype`, `/pair_view`, `/recommendation_view`,
  `/population_frequency_view`, `/file_artifact`, `/change_log`.
* Repo + full DB export: `https://github.com/cpicpgx/cpic-data`, latest release **v1.61.0**
  (2026-10-26). The release has no GitHub assets — the export is
  `https://files.cpicpgx.org/data/database/cpic_db_dump-v1.61.0.sql.gz`, `content-length: 3862754`
  (3.7 MB Postgres dump; needs psql, so prefer the API).
* Per-gene Excel artifacts via `/file_artifact?entityids=cs.%7BCYP2C19%7D`: `ALLELE_DEFINITION`,
  `ALLELE_FUNCTION_REFERENCE`, `DIPLOTYPE_PHENOTYPE`, `GENE_PHENOTYPE`, `FREQUENCY`, `GENE_CDS`,
  `GENE_RESOURCE` — e.g.
  `https://files.cpicpgx.org/data/report/2026-10-26/frequency/CYP2C19_frequency_table.xlsx`
  (67,401 bytes; sheets `Allele frequency`, `Diplotype frequency`, `Phenotype frequency`,
  `References`, `Methods and Caveats`, `Change log`).
* **Licence** — `https://raw.githubusercontent.com/cpicpgx/cpic-data/main/LICENSE.md`:
  > "CPIC resources are freely available for use by anyone. All curated content published by
  > CPIC is available free of restriction under the [CC0 1.0 Universal (CC0 1.0) Public Domain
  > Dedication](https://creativecommons.org/publicdomain/zero/1.0/)."
  Attribution *requests* (not conditions): primary source `www.clinpgx.org`; cite the relevant
  publication; note that content is subject to updates; **"The CPIC logo and acronym may not be
  reproduced on another website or in advertising materials without the permission of NIH"**;
  "To cite specific content, indicate CPIC®. URL [date accessed]."; for API/DB downloads
  "indicate the URL, the date accessed, and the version number".
* **Conflict to surface (Rule 6).** The same LICENSE.md clause 6 says the CPIC database and API
  "are also bound by these [licensing and terms of use]
  (https://www.clinpgx.org/page/dataUsagePolicy)", and ClinPGx's own download licence
  (`LICENSE.txt` inside `https://s3.pgkb.org/data/drugLabels.zip`, fetched today) is **CC BY-SA
  4.0**: *"ShareAlike: If you alter, amend, reuse or otherwise change ClinPGx data you agree that
  if you distribute such product, all recipients shall first agree to be subject to this license…
  Under no circumstances can ClinPGx data be sold for other's private or commercial use."* CC0 and
  CC BY-SA cannot both bind the same bytes. **Recommendation:** treat the bundle as CC0-origin CPIC
  content but attribute CPIC/ClinPGx in its header and in the tool output anyway, carry the
  version/date-accessed strings, and never reproduce the CPIC logo — that satisfies either reading.

### PharmCAT — use for positions + method, not for data licensing

* Repo `https://github.com/PharmGKB/PharmCAT`, licence **MPL-2.0** (GitHub licence API:
  `spdx_id: MPL-2.0`, file `LICENSE`; the file itself starts "Mozilla Public License Version 2.0").
* Latest release **v3.4.0** (2026-07-14). Assets verified: `pharmcat-3.4.0-all.jar` 32,292,707 B;
  `pharmcat_positions_3.4.0.vcf` **64,934 B**; `pharmcat_positions_3.4.0.vcf.bgz` 11,027 B;
  `pharmcat-preprocessor-3.4.0.tar.gz` 28,289 B.
* Allele-definition JSONs live in the repo, not the release:
  `src/main/resources/org/pharmgkb/pharmcat/definition/alleles/<GENE>_translation.json`
  (CYP2C19 62,679 B … RYR1 3,336,516 B; `exemptions.json` 10,736 B). Header fields
  `source: "CLINPGX"`, `version: "2026-07-13-11-40"`, `genomeBuild: "GRCh38.p14"`; then
  `variants[]` (`position`, `rsid`, `chromosomeHgvsName`, `cpicAlleles`, `cpicToVcfAlleleMap`,
  `ref`, `alts`) and `namedAlleles[]` (`name`, PharmGKB `id`, positional `alleles[]`,
  `reference`, `structuralVariant`, `corePositions`, `score`). `exemptions.json` holds per-gene
  `requiredPositions` (NAT2 only), `ignoredPositions` (G6PD, RYR1), `extraPositions`
  (CYP2C9 rs12777823), `ignoredAlleles` (G6PD `Mediterranean Haplotype`) and
  `unphasedDiplotypePriorities` (NAT2 only).
* MPL-2.0 is file-level copyleft: a derived data table generated from these files would arguably be
  an MPL "Modification". Because CPIC's API gives the same content under CC0, **derive definitions
  from CPIC and take only the normalised REF/ALT spelling from `pharmcat_positions.vcf`**
  (coordinate facts, not expression). Record the PharmCAT version used.

### PharmGKB / ClinPGx — not needed for v1

* Downloads: `https://api.clinpgx.org/v1/download/file/data/<name>.zip` → 303 to
  `https://s3.pgkb.org/data/<name>.zip` (`genes.zip` 2,910,435 B; `drugLabels.zip` 60,976 B,
  containing `LICENSE.txt`, `CREATED_2026-12-05.txt`, `README.pdf`, `drugLabels.tsv`,
  `drugLabels.byGene.tsv`). Licence **CC BY-SA 4.0**, quoted above from that `LICENSE.txt`.
* API page (`https://api.clinpgx.org/`): *"All data accessed through this API is subject to
  ClinPGx's Data Usage Policy… Limitation: please limit requests to 2 per second. Too frequent
  requests will result in a 429 response."*
* `https://www.clinpgx.org/page/dataUsagePolicy` is a JavaScript-only shell (4,784 bytes, body
  text "Javascript Is Disabled! ClinPGx requires Javascript."), so its prose is **UNVERIFIED**.
* CPIC covers every field the tool returns, so ClinPGx adds nothing for v1.

### PharmVar — do not depend on it in v1

* Downloads work without a key:
  `https://www.pharmvar.org/get-download-file?name=CYP2C19&refSeq=ALL&fileType=zip&version=current`
  → HTTP 200, 7,788,698 B, `application/force-download`. Contents (version **6.2.30**): 147 files
  each under `RefSeqGene/`, `GRCh37/` and `GRCh38/`, plus `CYP2C19.haplotypes.fasta`. **No
  LICENSE, README or terms file in the archive.**
* The API is now closed: `GET https://www.pharmvar.org/api-service/genes/CYP2C19` →
  `{"errorMessage":"API Key is invalid or missing. The PharmVar API now requires a valid API key
  for access…","errorCode":401}`.
* **Licence/terms: UNVERIFIED.** `pharmvar.org/terms-of-use` and `/download` render only the string
  "PharmVar" without JavaScript; the licence text comes from a Storyblok CMS story
  (`stories/pharmvar/license`) behind a token endpoint I did not call, and Wayback has no snapshot
  of either URL (`archive.org/wayback/available` → `archived_snapshots: {}`).
* It is the only source of ready-made GRCh37 VCFs, but the chain-lift path removes the need, and
  shipping data whose terms we have not read violates Rule 11.

---

## Coordinates

### What each source offers

| Source | Build(s) | rsID present? | Normalised VCF REF/ALT? |
|---|---|---|---|
| CPIC API `sequence_location` | GRCh38 (`position`, `chromosomelocation` e.g. `g.94781859G>A`) + RefSeqGene (`genelocation`) | mostly — see gaps below | no (HGVS only) |
| CPIC `*_allele_definition_table.xlsx` | rows are "Position at NC_000010.11 (GRCh38.p2)" and "Position at NG_008384.3" + an `rsID` row | same | no |
| PharmCAT `pharmcat_positions_3.4.0.vcf` | GRCh38.p14 only (`##contig=<ID=chr10,assembly=GRCh38.p14>`) | yes, in ID | **yes** |
| PharmVar gene zip | **GRCh37 and GRCh38 and RefSeqGene** | yes | yes (one VCF per allele + `<gene>.NC_000010.10.haplotypes.tsv`) |

So GRCh37 *is* available, but only from PharmVar (unverified terms). Example PharmVar GRCh37 rows
for CYP2C19 (`CYP2C19-6.2.30/GRCh37/CYP2C19_{2,3,17,38}.vcf`), fetched today:

```
10  96541616  rs4244285   G  A  .  .  VI=splice_defect;      # *2
10  96540410  rs4986893   G  A  .  .  VI=W212X;              # *3
10  96521657  rs12248560  C  T  .  .  VI=expression;         # *17
10  96602623  rs3758581   G  A  .  .                         # *38  <-- note direction
```

### Recommended build-time pipeline (verified end to end today)

1. Take every defining position from the CPIC API per gene (`/allele_definition?…select=*,
   allele_location_value(*, sequence_location(*))`).
2. Take the normalised GRCh38 `REF`/`ALT` for that position from `pharmcat_positions_3.4.0.vcf`
   (1,226 data rows; `INFO=PX=<gene>`; `POI` flag marks positions of interest that are not part
   of a definition).
3. Lift `POS` with `ref/hg38ToHg19.over.chain.gz` (already a repo dependency).
4. Verify the lifted `REF` against the local GRCh37 FASTA; **fail loud** on any mismatch that is
   not in the hard-coded inverted-site list (next section).

Verification run today: of **595** single-nucleotide defining sites across CYP2C19, CYP2C9, TPMT,
SLCO1B1, NUDT15, DPYD, CYP3A5, VKORC1, CYP4F2, UGT1A1, CYP2B6, ABCG2, IFNL3, CACNA1S, NAT2 and
G6PD, **all 595 lifted 1:1 to the plus strand**, and the GRCh37 base (Ensembl GRCh37 REST
`POST /sequence/region/human`) equalled the GRCh38 base at **592** — the 3 exceptions are the
inverted sites below. A second pass over CYP2D6, RYR1, CFTR, MT-RNR1 (542 SNV sites) lifted cleanly
too, with 3 more inversions, all CYP2D6 (rs1135840, rs16947, rs1058164).

Indels and repeats have no parseable `g.…X>Y`, so step 2 is essential for them. All 13 non-SNV
sites in the v1 gene set resolved this way, GRCh38 REF matching the GRCh37 sequence at the lifted
anchor in every case: rs41303343 CYP3A5 *7 chr7:99652770 `T`>`TA` → chr7:99250393 (`TA` ✓);
rs3064744 UGT1A1 *28/*36/*37 chr2:233760233 `CAT`>`C,CATAT,CATATAT` → chr2:234668879 (`CATA` ✓);
rs746071566 NUDT15 *3/*6/*9 chr13:48037782 `AGGAGTC`>`A,AGGAGTCGGAGTC` → chr13:48611918 ✓;
rs72549303 DPYD chr1:97450065 `TG`>`T` → chr1:97915621 ✓; rs72549309 DPYD chr1:97740410
`GATGA`>`G` → chr1:98205966 ✓; rs759836180 TPMT chr6:18149032 `C`>`CT` → chr6:18149263 ✓;
rs9332131 CYP2C9 chr10:94949281 `GA`>`G` → chr10:96709038 ✓.

**rsID lookup via Ensembl GRCh37 REST works but is the weaker option**: it returns Ensembl's own
non-VCF spelling — rs41303343 is `7:99250394 A/AA`, rs3064744 is
`2:234668880 ATATATATATATATA/ATATATATATA/…` — neither left-aligned with an anchor base. Use it as
a cross-check only. It is also unusable for sites with **no rsID**: 10 in CYP2C9, 7 in TPMT, 2 in
NUDT15, 11 in CYP2D6, 105 in G6PD, 69 in RYR1, 11 in MT-RNR1
(CPIC `sequence_location.dbsnpid IS NULL`).

### Required demonstrations

| Allele | rsID | CPIC GRCh38 | lifted GRCh37 | REF/ALT (plus strand) |
|---|---|---|---|---|
| CYP2C19 *2 | rs4244285 | chr10:94781859 `g.94781859G>A` | chr10:**96541616** | G→A |
| CYP2C19 *3 | rs4986893 | chr10:94780653 `g.94780653G>A` | chr10:**96540410** | G→A |
| CYP2C19 *17 | rs12248560 | chr10:94761900 `g.94761900C>T` | chr10:**96521657** | C→T |
| TPMT *3A site 1 | rs1800460 | chr6:18138997 `g.18138997C>T` | chr6:**18139228** | C→T |
| TPMT *3A site 2 | rs1142345 | chr6:18130687 `g.18130687T>C` | chr6:**18130918** | T→C |

All five agree between the chain lift, Ensembl GRCh37 `/variation/human/<rs>` (`strand: 1`), and —
for the CYP2C19 three — PharmVar's own GRCh37 VCFs. TPMT *3A requires **both** rs1800460 and
rs1142345; *3B is rs1800460 alone, *3C is rs1142345 alone (CPIC definitions, verified).

---

## Gene table

Columns: **alleles** = rows in CPIC `allele_definition`; **sites** = distinct defining positions;
**non-SNV** = defining sites that are indels/repeats; **struct** = alleles flagged
`structuralvariation`. "Callable" judged conservatively for a 30x short-read SNV/indel VCF.

| Gene | alleles | sites | non-SNV | struct | Short-read SNV/indel VCF? | Notes |
|---|---|---|---|---|---|---|
| CYP2C19 | 49 | 43 | 0 | 3 (*36, *37, *42) | **partial — recommend v1** | *36/*37 are deletions/hybrids, *42 structural: cannot be called. 3 alleles use IUPAC wildcards. Inverted site rs3758581. |
| CYP2C9 | 94 | 88 | 3 | 0 | **partial — recommend v1** | 10 sites have no rsID; 3 small dels. Activity-score gene. |
| CYP2D6 | 184 defs / **208** named (copy-number variants) | 157 | 21 | 5 (*5, *13, *61, *63, *68) | **no** | Gene deletions/duplications/hybrids and copy number are undetectable from SNV calls; PharmCAT itself "does not currently support structural variants, including gene copy number". Minus strand; 3 inverted sites; 11 sites without rsID. **Exclude from v1, say so explicitly.** |
| CYP3A5 | 8 | 7 | 1 (rs41303343 dup) | 0 | **yes — recommend v1** | *3/*6/*7 all callable. rs776746 is **inverted** on GRCh37 (see below) — highest-risk site in the whole feature. |
| CYP2B6 | 49 | 48 | 0 | 2 (*29, *30 = CYP2B7-CYP2B6 hybrids) | partial | Defer: only 1 CPIC level-A drug (efavirenz) and hybrids are uncallable. |
| CYP4F2 | 23 | 20 | 0 | 1 (*16) | yes (single-variant report) | CPIC: "CYP4F2 diplotype to phenotype translation is not applicable to the warfarin guideline"; 0 rows in `/diplotype`. Report rs2108622 genotype + link. |
| VKORC1 | 2 ("rs9923231 reference (C)" / "variant (T)") | 1 | 0 | 0 | yes (single-variant report) | Not a star-allele gene; 0 rows in `/diplotype`; CPIC: "not applicable to the warfarin guideline". |
| SLCO1B1 | 47 | 35 | 0 | 2 (*48, *49) | **partial — recommend v1** | Many *N differ only at rs2306283/rs4149056; heavy unphased ambiguity (21 pairs in PharmCAT's Table 1/2). PharmCAT falls back to the rs4149056 genotype when no star call is possible — do the same. |
| TPMT | 49 | 45 | 2 (1 ins, 1 del) | 0 | **yes — recommend v1** | 7 sites without rsID. The *1/*3A vs *3B/*3C ambiguity is the canonical case. |
| NUDT15 | 23 | 20 | 4 (incl. a GAGTCG repeat) | 0 | **partial — recommend v1** | `*2` has **zero** defining variants in the CPIC API today and is absent from PharmCAT's `namedAlleles` — the loader must skip definition-less alleles and log it. |
| DPYD | 84 | 83 | 2 | 0 | **yes — recommend v1** | Not a star-allele gene: activity score from the two lowest-function variants. HapB3 needs the intronic rs75017182. |
| UGT1A1 | 9 | 4 | 1 (the TA repeat, rs3064744) | 0 | **partial — recommend v1** | *28/*36/*37 are TA6/8/9 at an STR; DeepVariant can emit this as `CAT`→`C/CATAT/CATATAT` but short-read STR genotyping is the weakest link — mark low confidence. |
| G6PD | 187 | 173 | 10 | 0 | partial, **X-linked** | 105 sites without rsID; 86 class-I alleles are rare. Males are hemizygous → one allele, and CPIC models this (`gene_result_lookup` rows like "A person with one X chromosome carrying a non-deficient (class IV) allele", `function2: "N/A"`). PharmCAT: "On haploid chromosomes, only the first allele will be used", and it drops `Mediterranean Haplotype` and `Villeurbanne` outright. **Defer — see Judgement calls.** |
| ABCG2 | 2 (rs2231142 ref/variant) | 1 | 0 | 0 | yes (single-variant report) | CPIC level A with rosuvastatin. |
| HLA-A / HLA-B | 1 / 3 | **0** | – | – | **no** | No sequence definition in CPIC at all; needs HLA typing. `lookupmethod: ALLELE_STATUS`. |

Deferred for reasons other than callability: **IFNL3** (2 alleles, 1 site — CPIC level **Retired**
for both peginterferon pairs); **CACNA1S** (3 alleles, 2 MH-associated variants — high-stakes,
low-yield); **RYR1** (347 alleles, 320 sites, 216 uncertain function, 69 sites without rsID, not a
diplotype gene); **CFTR** (104 alleles, "ivacaftor responsive"/"non-responsive", not a metabolizer
phenotype); **MT-RNR1** (25 alleles, mitochondrial, homoplasmy/heteroplasmy, 11 sites without
rsID); **NAT2** (59 alleles, 5 required positions, and PharmCAT needed a hand-curated
frequency-based priority list to break unphased ties).

CPIC currently tracks **574** gene–drug pairs over **121** genes; 96 are level A and 7 level A/B.
The level-A/A-B gene list fetched today is: ABCG2, CACNA1S, CFTR, CYP2B6, CYP2C19, CYP2C9,
CYP2D6, CYP3A5, CYP4F2, DPYD, G6PD, GBA, HLA-A, HLA-B, MT-RNR1, NAT2, NUDT15, POLG, RYR1,
SLCO1B1, TPMT, UGT1A1, VKORC1 — note **GBA** and **POLG** (level A, no guideline URL in
`pair_view`) which the brief did not list, and that **IFNL3/IFNL4 are Retired**.

CPIC `gene.lookupmethod` (verified): `ACTIVITY_SCORE` for CYP2C9, CYP2D6, DPYD; `ALLELE_STATUS`
for HLA-A, HLA-B; `PHENOTYPE` for everything else — including **CYP2C19 and SLCO1B1**, which are
phenotype-by-function-pair, *not* activity score. The product must key recommendations by the
right column per gene.

---

## Calling algorithm

### How PharmCAT's Named Allele Matcher works (`docs/methods/NamedAlleleMatcher-101.md`)

* The first definition row is the reference allele; "any non-reference named allele that does not
  contain a base call for a given position… will default to the reference row's base call".
* Unphased path: "Generate all possible combinations of genotypes for the positions of interest…
  Attempt to match each combination to a named allele… If there are matches, try to build
  diplotypes by making sure that the genotype combinations are possible… If multiple diplotypes
  are possible, they are scored and only the top-scoring diplotype(s) is returned."
* Scoring: an allele's score = number of positions at which its definition provides a base, so the
  reference allele always scores highest; a diplotype's score is the sum. The doc is explicit that
  this is arbitrary: *"They are assigned scores not because one is better than another, but so that
  we can consistently pick one over another when necessary… It is as arbitrary as sorting them
  alphabetically… For reliable diplotype calls, phased data is best."*
* Missing positions: "If the sample data has missing positions that are required by a named allele
  definition, the position will be dropped from consideration." This lowers scores and can turn one
  call into several equally-scored calls (their example: dropping rs1 turns `*1/*2` into `*1/*2`
  **and** `*1/*3`).
* Undocumented variation at a defining position → "Not called" for the gene, except for CACNA1S,
  DPYD, G6PD, NUDT15, RYR1 and TPMT, where such variants are forced to reference.
* Combinations (`[*6 + *14]`) and partials (`*2/[*17 + g.94781859G>A]`) are **research-use only**,
  attempted only when no normal call exists, and never produced for unphased data when a
  non-combination call is viable. Structural variants are ignored with a warning; `>2` GT alleles
  → first two only; haploid → first allele only.

### Simplest defensible algorithm for our unphased data

Per gene:

1. Resolve the person's plus-strand genotype at each defining site (see "Reference-assumed sites").
2. Treat an IUPAC wildcard in a definition as "any listed base matches". CPIC uses them: CYP2C19
   `*2` carries `R` at rs12769205, rs58973490 and rs3758581 plus `A` at rs4244285 — verified; 15
   CYP2D6 alleles and one each in CYP2C9/CYP2B6/SLCO1B1 do the same.
3. Enumerate unordered allele pairs and keep a pair iff, at **every** site, the two definition bases
   (blanks filled from the gene's reference row) can be arranged to equal the observed unordered
   genotype. Undetermined sites are **dropped** from the test and recorded. Exclude
   `structuralvariation` alleles and say which were excluded.
4. **Report every surviving diplotype** with PharmCAT's score, sorted — do not pick one.
   Confidence `single` when exactly one survives, `ambiguous` otherwise.
5. Map each surviving diplotype to a function pair, then to a phenotype via `gene_result_lookup` →
   `gene_result`. If all agree, report the phenotype; **if they disagree, report the set and no
   single phenotype** — the one place we are deliberately stricter than PharmCAT, which would
   silently return the top-scoring call.

Why this is defensible and small: O(n²) over ≤94 alleles per gene (≤4,465 pairs, trivially fast),
no phasing heuristics, ambiguity becomes output rather than being hidden, and
combination/partial calling — research-use-only in PharmCAT — is sidestepped entirely.

### The classic ambiguities (all verified from PharmCAT `docs/Disclaimers.md` Tables 1 and 2)

* **TPMT `*1/*3A` (Intermediate) vs `*3B/*3C` (Poor)** — the textbook case; PharmCAT: "the \*1/\*3A
  genotype is returned though the possibility of \*3B/\*3C cannot be ruled out". We report both and
  withhold the phenotype, because Intermediate vs Poor changes thiopurine dosing. Also TPMT
  `*1/*46` vs `*8/*33`.
* **NUDT15 `*1/*2` (Intermediate) vs `*3/*6` (Possible Intermediate)**;
  **UGT1A1 `*1/*80+*28` (Intermediate) vs `*28/*80` (Indeterminate)** (same for `*80+*37`).
* **CYP2C19**: `*1/*2` (Intermediate) vs `*2/*35` (**Poor**) — the *2-with-*35 case; `*2/*38`
  (Intermediate) vs `*1/*2`/`*2/*11` (Intermediate) vs `*2/*35` (Poor); `*1/*4` vs `*4/*17`;
  `*1/*35` vs `*15/*35`; three `*38/*4x` pairs.
* **SLCO1B1**: 10 pairs in Table 1 — incl. `*1/*15` vs `*5/*37` (both Decreased, neutral) and
  `*1/*40` (Indeterminate) vs `*5/*19` (Possible Decreased, **not** neutral) — plus `*1/*45`
  (Decreased) vs `*15/*45` (**Poor**) in Table 2.
* **CYP2C9** `*1/*71` vs `*10/*22`, `*1/*36` vs `*5/*36`; **CYP2B6** 5 pairs;
  **CYP4F2** `*1/*4` vs `*2/*3`; **CYP3A4** 2; **G6PD** 6.

### Phenotype assignment per gene

* **Phenotype by function pair** (CYP2C19, TPMT, SLCO1B1, NUDT15, CYP3A5, UGT1A1, G6PD…): join the
  two allele `clinicalfunctionalstatus` values through `gene_result_lookup` (`function1`,
  `function2`, `lookupkey`) to `gene_result.result`. Verified: CYP2C19 `*1/*17` → Increased+Normal
  → **Rapid Metabolizer**; TPMT `*3B/*3C` → No+No → **Poor Metabolizer**; SLCO1B1 `*1/*15` →
  Normal+No → **Decreased Function**. The whole lookup table is only **208 rows**, all genes.
* **Activity score** (CYP2C9, CYP2D6, DPYD): sum `activityvalue`. Verified: CYP2C9 `*1/*2` =
  1.0+0.5 = **1.5** Intermediate, `lookupkey: {"CYP2C9": "1.5"}`; `*1/*3` = 1.0+0.0 = **1.0**, also
  Intermediate. Recommendations are keyed by the score string, not by the phenotype name.
* **DPYD** (CPIC `gene.notesondiplotype`, verbatim): *"The DPYD phenotype is assigned using a gene
  activity score (DPYD-AS…), calculated as the sum of the two DPYD variants with the lowest variant
  activity value… If two decreased/no function variants are present, each decreased/no function
  variant is considered to be on a different gene copy."* PharmCAT's operational rules: with
  unphased, non-all-homozygous data it **refuses to call a diplotype**, lists the detected variants,
  and takes the two lowest-function ones; "effectively phased" (all-homozygous, or heterozygous at
  exactly one position) is treated as phased; HapB3 is scored from the intronic rs75017182 when
  available, falling back to the exonic rs56038477 with a warning. **Copy this exactly** — DPYD
  gets its own code path and no diplotype string.
* **Warfarin is not a phenotype lookup.** `recommendation_view?drugname=eq.warfarin` returns
  **0 rows** (`content-range: */0`), while e.g. simvastatin×SLCO1B1 has one row per phenotype, and
  CYP2C9/VKORC1/CYP4F2 all carry "diplotype to phenotype translation is not applicable to the
  warfarin guideline". Report the genotypes, link the guideline, invent no dose.

---

## Reference-assumed sites and inverted sites

### The risk

Our `variants` table holds only non-reference PASS calls, and the production genome has no coverage
track, so "no row" conflates *homozygous reference* with *not callable*. PharmCAT takes the
opposite position, stated three times:

* `docs/using/VCF-Requirements.md`: *"Any position not in the input VCF is assumed to be a 'no
  call'. Missing positions will not be interpreted as reference."* and *"A missing entry can mean
  that the reference base was detected OR the base was not assayed or has no call. PharmCAT will
  not make any assumptions."*
* `docs/Disclaimers.md` §A.3: *"PharmCAT does not assume any reference calls for positions missing
  from the submitted VCF file… For the most reliable allele determination, reference calls as well
  as variant calls in the VCF file for every queried position must be provided by the user."*
* Its preprocessor does offer `--absent-to-ref`/`--missing-to-ref`/`-0`, labelled **"DANGEROUS!"**;
  the FAQ: *"We suggest using this option for research purposes only. We recommend against using
  this option for reporting results or implementation."*

For a 30x WGS DeepVariant callset the assumption is nevertheless *usually* sound, and
`_determine_genotype` in `mcp_server/tools.py` already implements the honest version: a
`callable_regions` track decides when present; otherwise `_looks_like_wgs` + an
`assumed_reference_no_coverage_track` caveat; and `_ASSUMED_REF_MIN_FREQ = 0.02` refuses the
assumption where the reference genotype is rare. **Reuse that machinery**, plus two PGx-specific
hardenings: (a) the raw DeepVariant VCF beside `result.sqlite` has `RefCall` records, so a
defining site with a `RefCall` row is *confirmed* reference rather than assumed — a cheap accuracy
win; (b) emit a per-gene count of assumed-reference defining sites, because one such site at
rs4244285 is the difference between `*1/*1` and `*2/*2`.

### Inverted sites — the GRCh37 reference base IS the variant/star-allele base

Found by comparing the CPIC GRCh38 reference base at all 595 v1-candidate SNV sites against the
GRCh37 base at the lifted position. Exactly three, plus three more in CYP2D6:

| Gene | rsID | GRCh38 | ref38 | GRCh37 | **ref37** | What it means |
|---|---|---|---|---|---|---|
| **CYP3A5** | rs776746 | chr7:99672916 | T | chr7:**99270539** | **C** | C defines **\*3 (No function)**. On GRCh37, "no row" ⇒ C/C ⇒ **\*3/\*3 ⇒ Poor Metabolizer**, which is also the commonest European result (85.7%). Naive "no row ⇒ reference ⇒ \*1/\*1" would be wrong for ~86% of Europeans. 1000G EUR: C 0.943 / T 0.057. |
| **CYP2C19** | rs3758581 | chr10:94842866 | A | chr10:**96602623** | **G** | G defines **\*1**, A defines CPIC's reference allele **\*38**. Both Normal function, so no phenotype impact, but the diplotype *string* inverts. CPIC's reference row for CYP2C19 is `*38`, not `*1` — `*1` is itself a one-variant allele. 1000G ALL: G 0.951. |
| **DPYD** | rs1801265 | chr1:97883329 | A | chr1:**98348885** | **G** | G defines **c.85T>C (\*9A)**, A defines CPIC "Reference". Both Normal function (activity 1.0), so phenotype-neutral; cosmetic only. 1000G ALL: A 0.740 / G 0.260. |
| CYP2D6 | rs1135840, rs16947, rs1058164 | chr22:42126611 / 42127941 / 42129130 | C / G / C | chr22:42522613 / 42523943 / 42525132 | G / A / G | out of v1 |

**Design consequence.** Never store "the CPIC reference allele's base" as the fallback. Store the
**GRCh37 plus-strand reference base** per site in the bundle, derive "no row ⇒ that base", and
match against definitions afterwards. Then the inversions need no special case at call time — they
only need the build step to notice and record them (and a test for each). Also add an explicit
regression test: a genome with **no** CYP3A5 rows must return `*3/*3`, Poor Metabolizer.

### Related "reference is not the common allele" cases (not inversions, same trap)

* **VKORC1 rs9923231**: ref C in *both* builds; 1000G EUR T 0.388, EAS T 0.885. No row ⇒ C/C is
  correct, but in East Asians the reference homozygote is the minority — `_ASSUMED_REF_MIN_FREQ`
  matters here.
* **SLCO1B1 rs2306283**: GRCh37 ref A; 1000G ALL G 0.622 (EUR A 0.597). G alone is **\*37 (Normal
  function)** and G is part of **\*14/\*15/\*20/\*45**. Most non-Europeans carry \*37, so `*1/*1`
  should be uncommon — a good check that the site is being read at all.
* **UGT1A1 rs887829** (C ref, EUR T 0.298, defines \*80) and **IFNL3 rs12979860** (C ref, EUR
  T 0.309): a genome with zero UGT1A1 rows should be the minority outcome.
* **G6PD**: PharmCAT drops rs2230037 because *"the reference genotype in the Mediterranean
  Haplotype (G) does not align with the GRCh38 reference base (A)"* — the same class of bug,
  already stepped on once, in GRCh38.

---

## Drugs and guidelines

* **Where**: `GET /pair_view` → one row per gene–drug pair: `genesymbol`, `drugname`, `drugid`
  (RxNorm), `cpiclevel`, `clinpgxlevel`, `pgxtesting`, `guidelinename`, `guidelineurl`, `pmids`,
  `usedforrecommendation`, `provisional`. 574 rows; **52** level A/A-B/B pairs for the 11 v1 genes.
  Verbatim row: `{"genesymbol":"ABCG2","drugname":"rosuvastatin","cpiclevel":"A",
  "clinpgxlevel":"1A","guidelinename":"SLCO1B1, ABCG2, CYP2C9, and Statins",
  "guidelineurl":"https://www.clinpgx.org/guideline/PA166264281"}`.
* **Phenotype-specific prose**: `GET /recommendation_view` → `lookupkey`
  (`{"CYP2C19":"Poor Metabolizer"}` or `{"CYP2C9":"1.5"}`), `implications`, `drugrecommendation`,
  `classification` (Strong / Moderate / Optional / No Recommendation), `population`
  (`general`, `pediatrics`, `CVI ACS PCI`…), `guidelineurl`. 2,159 rows; 133 carry
  `{"CYP2C19":"Poor Metabolizer"}`. Verified sample — CYP2C19 Poor Metabolizer × clopidogrel,
  `CVI ACS PCI`, `Strong`: *"Avoid clopidogrel if possible. Use prasugrel or ticagrelor at standard
  dose if no contraindication."* Also available and not needed: `/test_alert`,
  `gene_result.consultationtext`, `gene_result.ehrpriority`.
* **Redistribution**: under CPIC's CC0 statement the prose *may* be redistributed verbatim; under
  the ClinPGx CC BY-SA reading it may be redistributed with attribution and share-alike but not
  sold. Either way CPIC asks for the URL, date accessed and version number.
* **Recommendation — bundle this, link that.**
  **Bundle** (tiny, stable, factual): `gene`, `drug` (+ RxNorm id), `cpiclevel`, `guidelinename`,
  `guidelineurl`, and for each phenotype/activity-score key the `classification` only.
  **Link, don't bundle**: `drugrecommendation` and `implications` prose — 1.0 MB for the v1 genes,
  it is clinical advice that goes stale between CPIC releases, and the product is explicitly
  "not clinical" (`pgx-star-alleles.spec.md` §Caveats). The tool returns the phenotype, the drug
  list with level, the guideline URL and the CPIC version; an assistant that wants the prose can
  follow the URL. Warfarin must be link-only because CPIC has no recommendation rows for it.

---

## Sanity targets

From CPIC's own `*_frequency_table.xlsx`, sheet "Phenotype frequency" (2026-10-26 artifacts).
Use these to sanity-check a European-ancestry result; they are Hardy-Weinberg estimates from
literature allele frequencies, and CPIC's own "Methods and Caveats" sheet warns the source studies
are not random population samples.

| Gene | European phenotype frequencies |
|---|---|
| CYP2C19 | Normal 0.3961, Intermediate 0.2611, Rapid 0.2712, Ultrarapid 0.0464, Poor **0.0239**, Likely IM 0.0011, Likely PM 0.0002. East Asian for contrast: Poor **0.1298**, IM 0.4593, Rapid 0.0253 |
| CYP2C9 (activity score) | 2.0 → 0.6285, 1.5 → 0.2076, 1.0 → 0.1377, 0.5 → 0.0199, 0.0 → 0.0058 |
| TPMT | Normal 0.9092, Intermediate 0.0873, Poor **0.0021**, Indeterminate 0.0013 |
| SLCO1B1 | Normal Function 0.6564, Decreased 0.2830, Poor **0.0292**, Increased 0.0299 |
| CYP3A5 | **Poor Metabolizer 0.8573**, Intermediate 0.1372, Normal 0.0055 — the number that catches the rs776746 inversion bug: get `*1/*1` for a European and the build is wrong |
| NUDT15 | Normal 0.9863, Intermediate 0.0136, Poor 0.00005 |

**At least one actionable variant.** Chanfreau-Coffinier et al., *JAMA Network Open* 2019;
PMID 31173123; doi 10.1001/jamanetworkopen.2019.5345 — abstract, verbatim: *"It was projected that
99% of VHA pharmacy users would carry at least 1 actionable pharmacogenetic variant"*, across
7,769,359 veterans, with *"4 259 153 (54.8%) received at least 1 level A drug"*. Corroborating,
genotyped rather than projected: Swiss hospital cohort, PMID 39263940 (2024) — *"most study
participants (97.3%) carrying at least one actionable pharmacogenetic variant"* in 13 pharmacogenes,
and 31% with a high-risk prescription; Hong Kong Chinese exomes, PMID 33600428 (2021) —
*"Nearly all (99.6%) subjects carried at least one actionable pharmacogenetic variant"*.

---

## Pitfalls

1. **rs776746 / CYP3A5.** The highest-impact bug available in this feature. Test it.
2. **CPIC's reference row is not always `*1`** — CYP2C19 `*38`, DPYD `Reference`,
   VKORC1/ABCG2/IFNL3 `"rsNNN reference (C)"`. Key off
   `allele_definition.matchesreferencesequence`, never off the name.
3. **IUPAC wildcards** (`R`, `Y`, `M`) appear in `allele_location_value.variantallele`; treating
   them as literal bases silently breaks CYP2C19 `*2`.
4. **Definition-less alleles**: NUDT15 `*2` has zero defining variants in the CPIC API today. Skip
   and log; do not let it match everything.
5. **CPIC changes often and silently.** `data.tsv` in `cpicpgx/cpic-data` has 933 change rows, e.g.
   2026-08-03 *"CYP2C19: added \*43-\*52; \*2 core allele definition changed"*, 2025-10-14
   *"SLCO1B1 DELETED HAPLOTYPE: \*3, \*7, \*12, \*13, \*38, \*46"*; the wiki warns *"Information
   served by the API may have been changed since the most recent release."* Pin the bundle to a date
   + CPIC version string and show both in the tool output. ClinPGx asks for ≤2 requests/second, so
   the build script should throttle and cache.
6. **`chr` prefix and strand.** CPIC `gene.chr` is `chr10`-style, PharmVar GRCh37 VCFs use bare
   `10`, our `variants` table is `chr`-prefixed. All CPIC definition bases are already plus-strand
   (PharmCAT: *"Nucleotide base calls are displayed on the positive chromosomal strand regardless
   of the gene strand"*), so no complementing — unlike the SNPedia path in `_alleles_match`.
7. **Indels need their own comparison.** The genome was normalised with `bcftools norm -f ref -m
   -any` and `pharmcat_positions` is in the same representation, so they line up — but
   `_classify_site_row` returns `ignore` for anchored indels today.
8. **Multi-allelic sites.** rs3064744 (UGT1A1) and rs746071566 (NUDT15) have 2–3 GRCh38 ALTs; the
   split-multiallelic genome stores them as separate rows, which must be read together to
   reconstruct the genotype. Both are STRs, so flag `low_confidence` regardless of DP/GQ.
9. **X-linkage.** If G6PD is added, a male genome yields hemizygous calls; CPIC's
   `gene_result_lookup` has one-allele rows with `function2: "N/A"` for exactly this, and our `gt`
   may be `1` or `1/1` rather than a true diploid genotype.
10. **Don't re-derive what CPIC computed.** `/diplotype` has 112,820 rows (G6PD 17,765; DPYD 3,570;
    CYP2C9 2,850) — too big to bundle; the 208-row `gene_result_lookup` gives the same answers.

---

## Unverified items

* **PharmVar terms of use / licence text.** The page is JS-only, the CMS story needs a token I did
  not fetch, the zip has no licence file, and Wayback has no snapshot. Verified only that the
  download endpoint serves files without a key and that the API now rejects keyless requests.
* **ClinPGx `page/dataUsagePolicy` prose.** JS-only shell; the CC BY-SA text quoted here comes from
  `LICENSE.txt` inside `s3.pgkb.org/data/drugLabels.zip` instead, which may be a summary of it.
* **Whether a table derived from PharmCAT's `*_translation.json` would be an MPL-2.0
  "Modification".** Legal question, not fetchable; avoided by deriving from CPIC instead.
* **Short-read caller accuracy at the UGT1A1 TA repeat and the NUDT15 GAGTCG repeat.** No benchmark
  found today; PharmCAT's docs only warn that consecutive hom-ref calls must not be read as a
  hom-ref indel, and suggest DeepVariant force-calling. Treat as low confidence.
* **CPIC API rate limit** — the 2/second figure is from the ClinPGx API page; no stated limit found
  for `api.cpicpgx.org` itself.
* **`pyliftover` is not installed here**, so the chain lifts above used a small chain parser written
  for this session. Results agree with Ensembl GRCh37 rsID positions and with PharmVar's GRCh37
  VCFs at every site checked, but the production path (`_lift_to_grch37`) was not exercised.
* **GBA and POLG** are CPIC level A with no `guidelineurl` in `pair_view`; not investigated.

---

## Judgement calls

1. **Licence story: CPIC CC0 or ClinPGx CC BY-SA.** (a) treat the bundle as CC0 and say so;
   (b) treat it as CC BY-SA with a share-alike notice; (c) bundle nothing, query CPIC at runtime.
   **Recommend (a) + attribution anyway**: ship under the repo's licence, with a bundle header
   naming CPIC, the CPIC version, the date accessed and the guideline URLs. (c) is out — it would
   make a personal-genome tool depend on an external service per call.

2. **Bundle CPIC recommendation prose?** (a) link only; (b) bundle `classification` +
   `implications`; (c) bundle everything (1.0 MB). **Recommend (a)**, with `classification` as the
   one bundled judgement word. The feature's own spec defers guideline prose to the external
   `lookup_pharmgkb` (`mcp.spec.md` §17.A).

3. **G6PD in or out of v1.** (a) out; (b) in, with hemizygous handling and a hard caveat.
   **Recommend (a)** — 187 alleles, 105 sites without an rsID, X-linked diplotype logic, 8 level-A
   drugs most people never take; it roughly doubles the bundle and the test surface. Say in the
   output that G6PD is not called, and why.

4. **CYP2D6: refuse, or report SNV-only calls with a caveat.** (a) refuse and explain;
   (b) report an SNV-only diplotype flagged "copy number unknown". **Recommend (a)** — CYP2D6 is
   the most-cited PGx gene, so the temptation is real, but an SNV-only `*1/*4` hides `*1/*4x2`
   (Ultrarapid vs Intermediate), and a wrong actionable answer is worse than none (Rule 11).

5. **Reference-assumed defining sites.** (a) reuse the fun-traits rule (assume hom-ref on a
   WGS-like genome, caveat it); (b) additionally confirm from the raw DeepVariant `RefCall`
   records; (c) refuse any gene with an undetermined defining site. **Recommend (a) for v1,
   (b) as the first follow-up.** (c) returns nothing useful for CYP2C9's 88 sites on any real
   genome. Always report the assumed-site count per gene.

6. **All consistent diplotypes, or PharmCAT's top-scoring one?** (a) all, with scores, and no
   phenotype when they disagree; (b) top-scoring with a note. **Recommend (a)** — PharmCAT's own
   docs call the tie-break "as arbitrary as sorting them alphabetically", and for TPMT that
   arbitrary choice is Intermediate vs Poor.

7. **DPYD and SLCO1B1 special cases.** (a) force both into the star-allele model; (b) give DPYD its
   own variant-list + activity-score path and let SLCO1B1 fall back to the rs4149056 genotype when
   no star call survives, as PharmCAT does. **Recommend (b)** — it is what the guidelines specify.

8. **How many genes in v1.** (a) the 9 star-allele genes + 2 single-variant reports recommended
   here; (b) start with 4 (CYP2C19, CYP2C9, TPMT, SLCO1B1) and grow. **Recommend (a)** — the
   marginal cost per gene is one bundle entry plus a test and the code is identical, while
   DPYD/CYP3A5/UGT1A1 carry real clinical weight. If the plan feels large, drop DPYD (its own code
   path) rather than the simple genes.
