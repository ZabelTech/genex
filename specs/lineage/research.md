# Research: `lineage()` data sources (mtDNA, Y, archaic, finer ancestry)

Date: 2026-12-10. Everything below was fetched this session unless marked **UNVERIFIED**.
Downloads (about 95 MB in total) went to the session scratchpad; every file over 5 MB was deleted afterwards. No genome data was sent
anywhere. Ensembl GRCh37 REST was queried only with public rsIDs and public coordinates.

## 1. Summary and recommendation

**Maternal line (mtDNA): build.** Source: HaploGrep's machine-readable PhyloTree Build 17
package `phylotree-rcrs` 17.3 (`tree.xml` 1.95 MB, `weights.txt` 4,560 rows, `rules.csv`,
hotspot list in `tree.yaml`; repository licence MIT). This tree is already rooted at the rCRS
(H2a2a1), so the person's chrM rows, which are differences from rCRS, can be scored directly
against each haplogroup's expected profile with HaploGrep's Kulczynski measure. That is about
60 lines of Python (§2.4). Limits: profile = homozygous-alt (`1/1`) rows only; normalize
indels; drop the 13 hotspots; "not available" when the genome has no chrM rows. One licence
caveat: phylotree.org itself states no licence (§6, judgement call J1).

**Paternal line (Y): build with limits.** No complete, cleanly licensed GRCh37 marker file
exists. ISOGG is "All Rights Reserved" and yhaplo's data is non-commercial only. Recommended:
a small marker table (estimate 2,000–6,000 SNPs, under 1 MB) produced once by a dev-time
script and then checked in:
- tree structure and SNP names from **YFull YTree v14** (CC BY 4.0, `current_tree.json`);
- GRCh37 positions and ancestral/derived alleles from **YBrowse `snps_hg19.csv`**. The YBrowse
  VCF header says "CC-BY-SA Thomas Krahn (2016)", but a third-party site says YBrowse "retain[s]
  full rights" (judgement call J3);
- only sites inside the **Poznik 2013 callable mask** (1000 Genomes, 42 intervals, 10.45 Mb);
- dropping any marker whose GRCh37 reference base is neither the ancestral nor the derived allele.

Report the major haplogroup plus a few levels (for example R-M269 > P312), not the leaf.

**Neanderthal heritage: build with limits.** Use a hand-curated panel (§4, 26 candidates)
with ref/alt-keyed outcomes, as in the fun-traits panel. Do **not** build "percent
Neanderthal" or an "N of M archaic alleles" count in v1 (§4.3). The Sprime catalog is CC BY 4.0
but could not be downloaded (Cloudflare), and a count mostly re-measures continental ancestry.

**Finer ancestry: do not build in v1.** The only small, open sources are the 26-population
1000 Genomes frequencies (from Ensembl REST per variant) and CC0 gnomAD. Published small AIM
panels (55 or 128 SNPs) are designed and validated for continental groups. Within-Europe
resolution in the literature used more than 500,000 SNPs and 3,000 reference people (Novembre
2008). An honest "nearest 1000G population" classifier would need an accuracy study first
(judgement call J7).

## 2. mtDNA

### 2.1 PhyloTree Build 17: where, format, notation
- Site: https://www.phylotree.org/ ("mtDNA tree Build 17 (18 Feb 2016)", "over 5,400 nodes").
  Requested citation: van Oven M, Kayser M. 2009. Hum Mutat 30(2):E386-E394, doi:10.1002/humu.20921.
  The Build 17 paper is van Oven 2015, FSI Genetics Suppl. 5 (as cited in HaploGrep's `tree.yaml`).
- Downloads on phylotree.org are HTML only, not machine-readable:
  `builds/mtDNA_tree_Build_17.zip` (421,842 B, one 14.5 MB .htm) and the rCRS-oriented
  `builds/mtDNA_tree_Build_17%20-%20rCRS-oriented%20version.zip` (400,781 B).
- **Machine-readable copy: HaploGrep trees.** Registry
  https://raw.githubusercontent.com/genepi/haplogrep-trees/main/trees.json lists:
  `phylotree-rcrs` latest 17.3
  (https://github.com/genepi/phylotree-rcrs-17/releases/download/17.3/phylotree-rcrs-17.3.zip,
  11,867,242 B, mostly annotations); `phylotree-fu-rcrs` 1.3 ("PhyloTree 17 - Forensic Update",
  Dür et al., 6,380 haplogroups); `phylotree-rsrs` 17.2; and FTDNA `mitotree-rcrs/rsrs`
  2026.05.06, described there as **"non-commercial use only"**, so do not use it.
- Files in the 17.3 zip that we need: `tree.xml` (1,949,319 B,
  sha256 5490d375…d85b1), `weights.txt` (130,364 B, 4,560 lines,
  sha256 d0962699…ab92a), `rules.csv` (2,433 B), `tree.yaml` (8,216 B; includes the hotspot
  list). The `annotations/` folder (MitImpact, gnomAD, about 11 MB) is not needed.
- Notation in the original Build 17 HTML (quoted from its header): "[ancestral base][position
  number][derived base], e.g. "G15043A". … transversion … lowercase … "C5178a". Insertions …
  "2156.1A". Deletions … "A249d" or "8281-8289d". … back mutations … (!) … (!!) …
  e.g. "A15301G!". … Mutations between brackets () are recurrent/unstable within the respective
  clade, or are yet uncertain". The original HTML has 131 parenthesised tokens and 69 `!!`.
- The rCRS-oriented page: "the rCRS represents the nodal haplogroup H2a2a1 sequence, and
  therefore H2a2a1 should serve as the starting point in this tree for reading off rCRS-based
  mutation lists"; transitions are given as position only and "@" marks "mutations toward an
  rCRS state (e.g. @263)".
- **HaploGrep `tree.xml` notation** (measured): 5,435 `<haplogroup>` nodes and 13,384
  `<poly>`. Each poly is `<pos><base>` (e.g. `263G`, `3010A`), `<pos>.<n><bases>` (77, e.g.
  `2156.1A`), `<pos>d` (271), or carries a `!` suffix (386). It has **no parentheses and no
  `@`**: unstable sites are already resolved. The XML is **re-rooted at H2a2a1 (rCRS)**: the
  root node `H2a2a1` has no polys, and walking toward any haplogroup accumulates that
  haplogroup's differences from rCRS. Fragment and paths, extracted with Python:
  ```
  <haplogroup name="H2a2a1"> <details accessionNr="NC_012920" reference="JQ703020"> </details>
   ... <haplogroup name="H2a2a"> ... <poly>263G</poly>
  <haplogroup name="H"> <details ...> <poly>1438G</poly> </details>
    <haplogroup name="H1"> <details accessionNr="HQ384174" ...> <poly>3010A</poly>
  path: H2a2a1[] > H2a2a[263G] > H2a2[8860G 15326G] > H2a[750G] > H2[4769G] > H[1438G] > H1[3010A]
  path: … > H[1438G] > HV[2706G 7028T] > R0[14766T] > R[73G 11719A] > U[11467G 12308G 12372A]
        > U5[16192T 16270T] > U5a'b[3197C 9477A 13617C] > U5a[14793G 16256T] > U5a1[15218G 16399G]
  path to L0 includes "263G!" "15301A!" "182T!": a "!" poly cancels the same mutation added
  earlier on the path.
  ```
  So H1's expected profile against rCRS is {263G, 8860G, 15326G, 750G, 4769G, 1438G, 3010A}.
- Back-mutation semantics, checked in HaploGrep source
  (https://github.com/genepi/haplogrep-core, Apache-2.0): `SearchResult.removeExpectedPolyWeight`
  strips the `!` flag and subtracts that mutation's weight. Walking root to node, add plain
  polys and remove the matching plain poly when you meet `X!`.
- `weights.txt` is tab-separated: mutation, weight (1.0–10.0), occurrences in the tree, then
  three copies of the weight. Examples: `16189C 2.0 110`, `16129A 2.6 76`, `73G 5.6 13`,
  `263G 8.8 2`, `3010A 5.4 15`, and `750G`/`1438G`/`8860G`/`15326G`/`2706G`/`7028T`/`14766T`/`285T`
  all 10.0 with 1 occurrence. Hotspots are not in the file, so they score weight 0.
  Weight distribution: 2,462 of 4,560 rows have weight 10.0.

### 2.2 HaploGrep: licence and metric (enough to reimplement)
- HaploGrep 3: https://github.com/genepi/haplogrep3, **MIT**. Core library haplogrep-core:
  **Apache-2.0**. Tree repos `phylotree-rcrs-17` and `phylotree-fu-rcrs`: **MIT** ("Copyright (c)
  2022 Institute of Genetic Epidemiology"). Papers: HaploGrep 2, PMID 27084951; HaploGrep 3,
  PMID 37070190.
- Kulczynski (docs/kulczynski.md and `KylczynskiResult.java`). For a candidate haplogroup *h*,
  with E = expected polys on h's path (after `!` cancellations, restricted to the sample range),
  S = the sample's polys, F = E ∩ S, and w() = weight from weights.txt (0 if absent):
  - `HaplogroupWeight = Σw(F)/Σw(E)`, which is 1 when Σw(E)=0;
  - `SampleWeight = Σw(F)/Σw(S)`, which is 0 when Σw(S)=0;
  - `quality = 0.5*HaplogroupWeight + 0.5*SampleWeight`.

  HaploGrep ranks every node and returns the top hit (default) or the top n. The docs' worked
  example (U1a2 = 0.928) has inconsistent intermediate sums (38.2 vs 41.5), so test against the
  formula, not that example. Quality bands from docs/errors-warnings.md: ≤0.80 "low" (error),
  0.80–0.90 "moderate" (warning). Other QC from the same page: "Common rCRS polymorphism not
  found! The sample seems not properly aligned to rCRS"; "The sample misses >2 expected
  polymorphisms"; ">2 global private mutation(s)".
- Simplest faithful reimplementation: precompute each node's expected set (a dict from node to
  a frozenset of mutations) at load time; score all 5,435 nodes; ties are broken by depth in
  HaploGrep (`super.compareTo`; exact rule **UNVERIFIED**, prefer the deeper node). Return the
  top hit, its quality, F ("supporting"), E−S ("expected but missing") and S−E split into
  "known elsewhere in tree" and "private". Those are HaploGrep's "local/global private" terms
  from docs/mutations.md.
- `--hetLevel` (docs/parameters.md): "Add heteroplasmies with a level > <value> from the VCF
  file to the profile (default: 0.9)". Our DB has no VAF (see 2.4), so we cannot apply this.

### 2.3 Positions to ignore, and why
- Hotspots in `tree.yaml` (both 17.3 and FU 1.3): `315.1C 309.1C 309.1CC 523d 524d 524.1AC
  524.1ACAC 3107d 16182C 16183C 16193.1C 16193.1CC 16519C`. Build 17 header: "The mutations
  309.1C(C), 315.1C, AC indels at 515-522, A16182c, A16183c, 16193.1C(C) and C16519T/T16519C were
  not considered for phylogenetic reconstruction and are therefore excluded from the tree."
- Why (from the rCRS sequence in the zip, `rcrs.fasta`, 16,569 bp):
  - 303–309 = `CCCCCCC`, T310, 311–315 = `CCCCC`, G316. These are homopolymer length
    polymorphisms (309.1C / 315.1C), so the length is unreliable in short reads.
  - 514–524 = `CACACACACA` (AC repeat; 523d/524d, 524.1AC).
  - 16184–16188 = `CCCCC`, T16189, 16190–16193 C-run (16182C/16183C/16193.1C create long
    poly-C tracts).
  - Position 3107 is `N` in rCRS, a placeholder kept to preserve the old numbering. Any call
    there is an artefact.
  - 16519 is a very recurrent site.
- **VCF vs PhyloTree indel placement.** VCFs are left-aligned; PhyloTree places indels at the
  3' (highest) position. HaploGrep's `rules.csv` maps one to the other; it has 112 rules,
  including `302.1C,309.1C`, `302.1CC,309.1C 309.2C`, `310.1C,315.1C`, `514d 515d,523d 524d`,
  `513.1CA,524.1AC`, `16189d,16189C 16193d` and `3106d 3107C,3107d`. Conversion from a
  variant row (one ALT):
  - SNV gives `{pos}{alt}`;
  - an insertion (ALT starts with REF) gives `{pos}.1{inserted bases}`;
  - a deletion gives `{p}d` for p in pos+1 … pos+len(REF)−1;
  - then apply `rules.csv` (whole-string match on the space-joined left-aligned set), then
    drop hotspots.

  So a DeepVariant row `chrM 310 T TC` becomes `310.1C`, then `315.1C`, then dropped; and
  `chrM 302 A AC` becomes `302.1C`, then `309.1C`, then dropped. The production genome's rows
  near 309–310 are therefore expected to be hotspots. HaploGrep's own VCF parser was not read
  (**UNVERIFIED** that it uses exactly this order).
- **Contig check (fail loud).** GRCh37 (Ensembl) MT is 16,569 bp (rCRS); UCSC hg19 `chrM` is
  16,571 bp (a different, Yoruba sequence), verified via api.genome.ucsc.edu. If the genome's
  chrM is the hg19 version, every position after about 310 is shifted. The orchestrator says
  this genome uses rCRS. The spec should still refuse (with a "not available" reason) if the
  upload's chrM length is known and is not 16,569. The webapp reads `##contig` lines at upload
  (`webapp.py:94`); whether the length is stored is **UNVERIFIED**.

### 2.4 Heteroplasmy, NUMTs and the diploid caller
- gnomAD mtDNA (Laricchia et al. 2022, Genome Res, PMID 35074858): "NUMT-derived
  false-positive variant calls … can account for the majority of putative heteroplasmies";
  gnomAD reports only "variants with heteroplasmy ≥10%"; "Homoplasmic variants account for most
  variant calls (98%)".
- Our DB stores GT, DP and GQ but **no AD/VAF**. `webapp.py` uses
  `bcftools query -f '%CHROM…%INFO\t[%GT][\t%DP][\t%GQ]'`, so a `0/1` chrM call from
  DeepVariant could be real heteroplasmy, NUMT mis-mapping or noise, and we cannot tell which.
- Recommendation: profile = chrM rows with `gt` in {1/1, 1|1} and FILTER PASS. List `0/1`/`1/0`
  rows separately as "uncertain (heteroplasmy or nuclear pseudogene reads)" and leave them out
  of scoring. This matches HaploGrep's default hetLevel 0.9 in spirit. Multi-allelic ALT
  (`A,G`) or `1/2`: take the allele that is called twice if any, else mark it uncertain.

### 2.5 Deriving the mutation list from a variant-only call set
- Every chrM row is a difference from rCRS. A missing row means the rCRS state, assuming chrM
  was called at all. A row with REF≠rCRS base means a different reference and must fail loud.
- Because the tree is rooted at rCRS = H2a2a1, nothing needs inverting. However, a genome with
  **zero** chrM rows would score H2a2a1 with quality 0.5 under the formula above
  (HaplogroupWeight=1, SampleWeight=0). Rule: zero chrM rows gives "not available: no
  mitochondrial calls in this upload".
- Six "common rCRS polymorphisms" are each single-occurrence, weight 10 in weights.txt and on
  the rCRS-to-H path: 263G, 750G, 1438G, 4769G, 8860G, 15326G. Almost everyone except H2a2a1
  carries them, which is HaploGrep's alignment check. If all six are absent while other chrM
  rows exist, chrM was probably aligned to a different reference.
- The fixed-range assumption: treat the whole 1–16569 as covered (30x WGS, chrM depth 150–350x
  on the production genome). There is no coverage track to prove it.

## 3. Y chromosome

### 3.1 Sources (fetched) and bundle-ability
| Source | What we fetched | GRCh37? | Licence / terms (quoted) | Bundle? |
|---|---|---|---|---|
| ISOGG Y-DNA Tree, https://isogg.org/tree/ | "Version: 15.73 Date: 11 July 2020"; data is in Google Sheets; SNP Index page "Last revision … 11 July 2020" | positions in sheets (not fetched) | "Copyright 2019. International Society of Genetic Genealogy. All Rights Reserved." | **No** |
| YBrowse, https://ybrowse.org/gbrowse2/gff/ | `snps_hg19.vcf.gz` 3,862,658 B (dated 2017-10-10), 256,373 rows; `snps_hg19.csv` 50,299,488 B (2017-12-17), 307,564 rows; hg38 files updated 2026-12-10 | yes (frozen 2017) | VCF header: `##copyright="CC-BY-SA Thomas Krahn (2016)."`. No licence page found on the site. ysnp.info/downloads (third party): "FTDNA, YFull, TheYTree, and YBrowse retain full rights to their data." | **Conflicting**, see J3 |
| YFull YTree, https://github.com/YFullTeam/YTree | `current_tree.json` 15,408,762 B, version 14.06.0 (site shows v14.07.00, 2 Nov 2026); 69,676 nodes; SNP **names only**, no positions | n/a | `LICENSE.md` = "Creative Commons Attribution 4.0 International Public License"; site footer links CC BY 4.0 | **Yes**, with attribution |
| Yleaf, https://github.com/genid/Yleaf | `yleaf/data/hg19/isogg_positions_hg19.txt` 3.8 MB, `yfull_v10_positions_hg19.txt` 5.0 MB, `ftdna_positions_hg19.txt` 33 MB; rows `chry NAME HAPLOGROUP POS ANC->DER ANC DER` | yes | code **GPL-3.0**; data derived from ISOGG/YFull/FTDNA, no separate data licence | Not cleanly: data rights belong upstream |
| yhaplo, https://github.com/23andMe/yhaplo | ships `isogg.2016.01.04.txt` (924 KB) | yes | "NON-COMMERCIAL RESEARCH PURPOSES … No Redistribution or Sharing" | **No** |
| pathPhynder, https://github.com/ruidlpm/pathPhynder | ships `data/211108.snps_isogg_curated.txt` (2.9 MB), `BigTree.Y_GRCh37.V2.250606.vcf.gz` (9.8 MB) | yes | code **MIT**; the ISOGG-derived files inherit ISOGG's rights | No for ISOGG files; BigTree origin **UNVERIFIED** |
| 1000 Genomes chrY (Poznik 2016, PMID 27111036), ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/chrY/ | `chrY_callable_regions.20130802.bed` (940 B, 42 intervals, 10,445,993 bp); `1000Y.Supplementary.Data.File.20160224.tar.gz` (6,293,894 B) with `snps.global.ancestral.alleles.txt` (60,555 GRCh37 positions + ancestral allele) and per-subtree `snps.unpolarized.{a1..e2}.txt` (branch, GRCh37 pos, anc, der) | yes | IGSR: "Data from the 1000 Genomes Project is now available without embargo"; cite | **Yes**, but branches are numbered, not named |

### 3.2 Quality checks done on YBrowse (important)
- **Use the CSV, not the hg19 VCF.**
  - In the VCF, 40,161 of 256,373 rows have REF `N`. Ensembl GRCh37 confirms `N` at, for
    example, 12,906,671, where the VCF places M242; the CSV has M242 at 15,018,582, where
    GRCh37 is C.
  - The VCF's `AA` (ancestral) field equals REF in only about 24% of rows, the same in every
    haplogroup, which is not plausible: the reference is ancestral for most non-R1b markers.
    The VCF also gives M122 a different position from the CSV.
- **CSV columns:** `seqid,source,type,start,end,score,strand,phase,Name,ID,allele_anc,allele_der,
  YCC_haplogroup,ISOGG_haplogroup,mutation,count_tested,count_derived,ref,comment`. It has
  301,974 SNV rows; 97,154 have an ISOGG haplogroup label (85,568 distinct positions).
- **Random check:** for 200 ISOGG-labelled CSV SNVs, the Ensembl GRCh37 base was the ancestral
  allele for 188 and the derived allele for 12. The 12 were mostly on the reference's own
  lineage (A0-T, BT, GHIJK, R1b1a…), plus a few odd ones: L32 (G2a2b), L1005 (A1), F18824
  (F2*). The CSV is usable after a consistency filter.
- **GRCh37 reference Y lineage:** derived at M168 (14,813,991 T), M89 (21,917,313 T), M9
  (21,730,257 G), M343 (2,887,824 A), M269 (22,739,367 C) and P312 (22,157,311 A); ancestral at
  L21 (15,654,428 C) and U106 (8,796,078 C). **Anomaly:** at M173 (R1, rs2032624,
  15,026,424) GRCh37 is A, which is ancestral according to both the CSV and yhaplo's ISOGG
  file. This conflicts with the reference being R1b. Possible reasons are a mosaic reference
  or a recurrent site (**UNVERIFIED**). Consequence: never assume "reference = ancestral"; use
  per-marker anc/der and drop markers that contradict the reference path at build time.
- **Coverage of YFull nodes:** YFull nodes with ≥1 YBrowse-positioned SNV inside the Poznik
  mask, and with ≥3:
  - depth 0–10: 130 and 115 of 209;
  - depth 11–20: 1,652 and 1,046 of 3,653;
  - depth 21–30: 6,379 and 2,833 of 19,272.

  Example depths: CT 5, E-M2 13, R 20, R1b 23, R-M417 27, R-M269 28, R-P312 34, R-L21 36. The
  2017 YBrowse hg19 snapshot covers major clades well and recent YFull branches poorly.

### 3.3 Method for a variant-only call set
1. **Callable mask:** keep only markers inside the 42 Poznik intervals (GRCh37, BED 0-based):
   ```
   chrY:2655000-2674000 2680000-2913000 6619000-6721999 6726000-7016000 7034000-7114000
   7127000-7140000 7144000-7431000 7519000-8003000 8007999-8905000 8976000-9156000
   9393000-9428000 9431000-9461000 9798000-9895000 13885000-13976000 13984000-14430000
   14447000-14960000 14965000-15213000 15253000-15284000 15303000-15636000 15643000-15666000
   15682000-16011000 16015000-16067000 16187000-17973000 18031000-18256000 18554000-19163999
   19188000-19381999 19391000-19483000 19493000-19551000 21049000-21150000 21158000-21744999
   21746000-21828000 21843000-21942000 21944000-22209999 22541000-22628000 22645000-23156000
   23242000-23637000 23746000-23898000 23958000-23991999 24373000-24386000 24388000-24480999
   28477000-28551000 28598000-28770999      (sha256 f065040f…7f6bfd)
   ```
   The README cites Poznik et al. 2013 Science (PMID 23908239). All classic backbone markers
   checked above fall inside it.
2. **Per marker, the observed base:**
   - row with `1/1`: ALT;
   - no row: the GRCh37 REF base (inside the mask at 30x, "no call" usually means reference,
     but nothing proves coverage; see J5);
   - row with `0/1`/`1/0`: **no call** (one copy of Y outside the PAR, so a het is a
     diploid-caller artefact);
   - multi-allelic or indel: no call.

   Then derived = (observed == allele_der), ancestral = (observed == allele_anc), else no call.
   The derived allele is often the REF base on the R1b path, which is why "no row" can mean
   *derived*.
3. **Placement:** score each node by (#derived, #ancestral). Walk from the root and descend
   into the child with derived ≥ 1 and the best derived−ancestral margin. Stop when no child
   has a derived call. Report the deepest node with **≥2 derived markers** (or 1 if the node
   has only one marker) and **0 ancestral** on that node. Also report any ancestral calls on
   path nodes as "conflicting". This is a simplified version of yhaplo's breadth-first
   approach; that tool's exact algorithm was not read (**UNVERIFIED**).
4. **Depth honesty:** cap the bundled tree at a depth where the 2017 positions are dense
   (≥3 positioned markers per node; roughly the major haplogroup plus 3–8 levels). Name the
   result as "R-P312 (or a descendant)", never as a leaf.
5. **Female / no-Y:** reuse the existing sex heuristic (`tools.py` `_variant_stats`,
   `Y_CALLS_MALE_MIN = 1000`, X het-ratio bands). Also require a minimum number of `1/1` rows
   inside the mask before calling a haplogroup. The threshold for a female genome is
   **UNVERIFIED**: no female genome was available. Females aligned to a reference with chrY
   can still produce a few chrY rows from X-transposed regions; the X-transposed region lies
   outside the mask. Reason text: "no Y chromosome detected".
6. **Heterozygous Y calls** (more than half of the production genome's chrY rows): ignore for
   placement, and report how many marker sites had a het call as a quality figure.

## 4. Archaic panel

### 4.1 Candidate table
Coordinates, alleles and frequencies come from Ensembl GRCh37 REST
`/variation/human/<rsid>?pops=1;phenotypes=1`. "Archaic allele" sources:
- **P** = the paper states the allele;
- **F** = inferred by matching the paper's stated archaic-allele frequency to Ensembl EUR or
  other superpopulation frequencies (the archaic allele is the derived allele in every F row);
- **D** = derived allele, low frequency, absent in AFR, on a haplotype the paper calls
  Neanderthal.

Frequencies are 1000G phase 3 frequencies of the archaic allele (AFR/AMR/EAS/EUR/SAS).
"Arch." = strength of the archaic-origin evidence; "Pheno" = strength of the phenotype
evidence (my grading, explained in 4.2).

| # | rsID | GRCh37 pos | REF/ALT(s) | Archaic allele (src) | Src | Claim (one sentence) | AF AFR/AMR/EAS/EUR/SAS | Arch. | Pheno | PMIDs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | rs10490770 | 3:45864732 | T/C | C (P: GWAS risk C; tag used by Zeberg & Pääbo) | Nea | Tags the ~50 kb Neanderthal chr3 haplotype that is the major genetic risk factor for severe COVID-19 | .004/.043/.005/.081/.296 | strong | strong | 32998156, 33593941 |
| 2 | rs35044562 | 3:45909024 | A/G | G (D; Ensembl gives no GWAS risk allele) | Nea | Lead SNP of the same chr3 haplotype (alternative tag to #1) | .004/.045/.005/.08/.296 | strong | strong | 32998156 |
| 3 | rs1156361 | 12:113375983 | C/T (anc C) | T (F: "almost completely absent in Africa", 25–30% elsewhere) | Nea | Tags the ~75 kb Neanderthal OAS1-3 haplotype that lowers the risk of severe COVID-19 (OR 0.78 per copy) | .011/.228/.252/.367/.284 | strong | strong | 33593941 |
| 4 | rs10774671 | 12:113357193 | G/A (anc G) | G (P: "protective (G) allele") | Nea in non-Africans only | OAS1 splice site; G gives longer, more active OAS1. G is ancestral and common in Africa, so it is archaic evidence only outside Africa | .64/.274/.255/.352/.29 | moderate | strong | 35027740, 33593941 |
| 5 | rs1042838 | 11:100933412 | C/A | A (F: "nearly 20%" non-Africans) | Nea | PGR V660L; carriers express more receptor and in UK Biobank have fewer miscarriages, less early-pregnancy bleeding and more sisters | .006/.137/.01/.179/.066 | strong | weak–moderate | 32437543 |
| 6 | rs12478318 | 2:167133540 | T/G | G (D) | Nea | SCN9A (Nav1.7) M932L, one of three Neanderthal substitutions that together raise pain sensitivity | .003/.128/.061/0/.013 | strong | moderate | 32707058, 37816865 |
| 7 | rs4369876 | 2:167129256 | C/A | A (D) | Nea | SCN9A V991L (same haplotype) | .003/.127/.061/0/.013 | strong | moderate | 32707058, 37816865 |
| 8 | rs3750904 | 2:167055393 | T/C | C (D) | Nea | SCN9A D1908G (same haplotype) | .003/.262/.136/0/.005 | strong | moderate | 32707058, 37816865 |
| 9 | rs117767867 | 17:6946330 | C/T | T (P: Sankararaman ED Table "Derived allele T") | Nea | SLC16A11 missense on the T2D-risk haplotype common in Mexicans (~50% Native American, ~10% East Asian) | .003/.242/.097/.017/.004 | strong | strong (in Mexicans) | 24390345, 24476815 |
| 10 | rs4129009 | 4:38774889 | T/C | C (P: "selected allele (C) … predominantly found on Neandertal-like core haplotype III") | Nea | TLR10 missense on an archaic TLR6-TLR1-TLR10 haplotype associated with TLR expression, allergy and H. pylori seroprevalence | .011/.14/.269/.207/.147 | strong | moderate | 26748514, 26748513 |
| 11 | rs2298080 | 1:119570095 | G/A (anc A) | A (P: Racimo table SEL=A; Altai, Vindija and Denisova all 2/2) | Den-like | TBX15/WARS2 haplotype at ~100% in Greenlandic Inuit, under selection. A is ancestral, so it is weak evidence alone | .011/.454/.464/.193/.117 | strong (haplotype) | weak | 28007980 |
| 12 | rs12030972 | 1:119574289 | G/A | A (P: Racimo table, Denisova 2, Altai 0, Vindija 0) | Den | Denisovan-specific allele on the same TBX15/WARS2 haplotype | .011/.452/.457/.194/.12 | strong | weak | 28007980 |
| 13 | rs10962612 | 9:16804167 | T/G | G (F: archaic AF 0.77 in UKB) | Nea | BNC2 haplotype associated with ease of tanning and childhood sunburn (UK Biobank); direction **UNVERIFIED** (GWAS Catalog lists T as "Low tan response") | .023/.353/0/.727/.176 | strong | moderate | 28985494, 24476815 |
| 14 | rs62543578 | 9:16904635 | C/G | G (F: 0.19) | Nea | Second BNC2 haplotype "strong associations with darker skin pigmentation" in British UKB participants | .008/.089/0/.188/.046 | strong | moderate | 28985494 |
| 15 | rs115127056 | 6:45553288 | C/T | T (F: 0.075) | Nea | Haplotype overlapping RUNX2 "significantly associated with lighter skin color" | .002/.03/.003/.065/.017 | moderate | moderate | 28985494 |
| 16 | rs62052168 | 16:89947203 | G/A | A (F: 0.097) | Nea | Haplotype over SPIRE2-MC1R associated with natural hair colour (p 3.7e-202) | .005/.024/.286/.069/.018 | moderate | moderate | 28985494 |
| 17 | rs77004437 | 14:92793206 | C/T | T (F: 0.089) | Nea | SLC24A4 haplotype associated with hair colour | .005/.095/.044/.104/.042 | moderate | moderate | 28985494 |
| 18 | rs75804782 | 2:239316043 | T/C | C (F: 0.12) | Nea | Archaic haplotype near ASB1 associated with being an "evening person" (p 3.6e-10) | .003/.046/.05/.127/.046 | moderate | moderate | 28985494 |
| 19 | rs112294410 | 10:94711457 | T/C | C (F: 0.017) | Nea | EXOC6 haplotype associated with daytime dozing/narcolepsy | .002/.017/0/.02/.012 | moderate | weak | 28985494 |
| 20 | rs3917862 | 1:169593113 | A/G | G (F: "6.5% EUR") | Nea | SELP intron SNP associated with hypercoagulable state in EHR data, replicated | 0/.036/.002/.058/.022 | moderate | moderate | 26912863 |
| 21 | rs901033 | 3:10962315 | C/T | T (F: "0.5% EUR") | Nea | SLC6A11 intron SNP associated with tobacco use disorder (EHR, replicated) | .001/.013/.17/.006/.081 | moderate | weak | 26912863 |
| 22 | rs11030043 | 11:3867350 | A/G | G (F: "9.0% EUR") | Nea | Upstream of STIM1, associated with incontinence/bladder phenotypes (EHR) | .005/.063/.001/.102/.035 | moderate | weak | 26912863 |
| 23 | rs12049593 | 1:234099819 | C/T | T (F: "5.0% EUR") | Nea | SLC35F3 intron SNP associated with protein-calorie malnutrition (EHR) | .002/.039/.171/.045/.091 | moderate | weak | 26912863 |
| 24 | rs3025343 | 9:136478355 | G/A | A (P: Sankararaman "Derived allele A") | Nea | Neanderthal-inferred allele at a smoking-behaviour GWAS locus | .008/.079/.002/.091/.016 | moderate | moderate | 24476815 |
| 25 | rs12488302 | 3:50341326 | C/T | T (P: "rs12488302-T and its associated alleles") | Nea | 3p21.31 (HYAL2) haplotype at 49–66% in East Asians, under selection (UV-B hypothesis) | .002/.267/.619/.012/.011 (GRCh38 record; the GRCh37 record lacks 1KG pops) | moderate | weak | 24336922 |
| 26 | rs2228479 | 16:89985940 | G/A | A (P: Ding 2014, "all … Neanderthal introgressive haplotypes carry the Val92Met variant") | Nea (claim) | MC1R V92M, loss of function, pigmentation/melanoma associations | .004/.023/.289/.069/.018 | **contested/unknown** | moderate (V92M itself) | 24916031, 28985494 |

Not tabled:
- **EPAS1** (Denisovan, Tibetans; PMIDs 25043035, 34050022). The papers give a 5-SNP motif
  "AGGAA" (Table S3, not fetched) and a core region chr2:46,550,132–46,600,661 (hg19); there is
  no verified rsID (**UNVERIFIED**).
- **POU2F3/keratin.** Sankararaman 2014 says high-Neanderthal regions are "enriched for genes
  affecting keratin filaments"; no tag SNP was verified.
- **STAT2.** Mendez 2013 (PMID 23315957) only mentions STAT2 as a prior introgressed locus; no
  tag SNP was verified.
- **rs71550011** (Dannemann). The paper's text calls it the EXOC6 chronotype tag, but its
  Table 1 places it at chr6:503,851 (EXOC2, hair colour). This is an internal inconsistency,
  so exclude it.
- **rs13342232** (SLC16A11 lead SNP). The risk allele G is at 0.378 in AFR, so it is not an
  archaic marker; use #9.
- **rs35455589** (HYAL2 missense G). Ancestral and 18% in AFR, described as "lost during the
  exodus … and reintroduced"; use #25 instead.

### 4.2 How strong is the evidence (rules I used)
- **Archaic origin "strong":** the paper did a dedicated haplotype/phylogenetic analysis
  matching archaic genomes (Zeberg ×4, Racimo, Dannemann TLR, SIGMA) or used an explicit
  Neanderthal-ancestry map (Sankararaman). **"moderate":** aSNP lists from map/S* resources
  reused in association scans (Dannemann & Kelso 2017; Simonti 2016), where the allele
  identity is inferred by frequency (F). **"contested/unknown":** MC1R. The orchestrator says
  the MC1R claim is now disputed. I found no published rebuttal (**UNVERIFIED**). Dannemann &
  Kelso 2017 state Neanderthals "appear not to carry any of the variants associated with red
  hair in modern humans", which is about red-hair variants, not V92M.
- **Phenotype "strong":** large replicated GWAS (COVID-19 HGI/GenOMICC; SIGMA T2D).
  **"moderate":** genome-wide-significant UK Biobank associations, or EHR associations
  replicated in a second cohort, or functional plus cohort evidence (SCN9A; TLR).
  **"weak":** single nominal associations, selection-only evidence, or a phenotype not measured
  in people (TBX15).
- **Ancestry caveat for every entry:** an allele is evidence of archaic ancestry only in
  populations where it sits on the introgressed haplotype. #4 is the clearest example: the
  allele is common in Africa. Reuse fun-traits D2's `outside_established_ancestry` caveat.
- **Variant-only DB:** in this table the archaic allele is the GRCh37 ALT everywhere except
  #4 (rs10774671), where it is the REF (G). There, a missing row means the person is
  homozygous for the archaic-like allele. Key outcomes by ref/alt genotype exactly as in the
  fun-traits D5 rules, and apply the whole-genome rule (fun-traits D1) to missing rows.

### 4.3 Genome-wide catalogs and an "N of M" count
| Catalog | Availability (fetched) | Size | Build | Licence |
|---|---|---|---|---|
| Sankararaman 2014 maps | Reich lab page "Datasets from the Neanderthal introgression map": `1.zip`…`5.zip` + README; "For access to the Neandertal ancestry calls, please contact the corresponding author" | 660 MB+1.10 GB+1.07 GB+689 MB+715 MB (≈4.2 GB) | hg19 (README: "physical position (hg19,1-based coords)", per-SNP derived/ancestral allele) | none stated |
| Sankararaman 2016 (Denisovan + Neanderthal) | only the paper PDF/supplement links seen on the same page | **UNVERIFIED** | — | none stated |
| Browning 2018 Sprime | Mendeley Data y7hyt83vxr v1 (2018-02-23): per-population `*_sprime_results.tar.gz`, e.g. CEU 2,278,487 B, GBR 2,169,187 B, BEB 3,547,368 B, Papuans 862,218 B | ~2–3.5 MB per population (compressed) | **UNVERIFIED** (likely GRCh37; 1000G phase 3) | **CC BY 4.0** (API: "You can share, copy and modify this dataset so long as you give appropriate credit") |
| Vernot 2016 | not found; raw data in dbGaP phs001085 (from a search result) | — | — | **UNVERIFIED** |
| Skov 2020 (Iceland) | not checked | — | — | **UNVERIFIED** |
| 23andMe Neanderthal marker list | not found publicly | — | — | **UNVERIFIED** |

Recommendation: **no count in v1.** It is feasible on size: one or two Sprime populations,
filtered to high-score segments with Neanderthal-matching alleles, would be well under 20 MB.
It is not honest enough:
1. The file format could not be inspected; the Mendeley download is behind a Cloudflare
   challenge.
2. A raw count mostly separates African from non-African ancestry. Among non-Africans the
   spread is narrow: Dannemann 2016 quotes 1.5–2.1% Neanderthal ancestry. Showing it as a
   personal trait invites over-reading.
3. It would need a per-population reference distribution (1000G) to mean anything, which adds
   a second dataset and a calibration step.

If the user wants it later, Sprime (CC BY) is the source to use, with a percentile against
1000G individuals of the same superpopulation.

## 5. Finer ancestry
- **1000 Genomes 26-population frequencies.** The phase 3 sites VCF
  (`ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz`, 1,458,224,240 B) has
  INFO `AF` plus only `EAS_AF EUR_AF AFR_AF AMR_AF SAS_AF`, so per-population frequencies are
  not published as a file. They are derivable from genotype VCFs plus the panel file, or
  available per variant from **Ensembl GRCh37 REST**. That returns all 26 populations
  (`1000GENOMES:phase_3:ACB … YRI`) plus 5 superpopulations and ALL; this was tested with
  POST `/variation/homo_sapiens?pops=1` for 2 IDs, e.g. rs16891982 G: CEU 0.980, GBR 0.978,
  IBS 0.818. A build-time fetch of a few thousand AIMs this way is practical. Licence: IGSR,
  "available without embargo"; Ensembl's own terms page was not fetched (**UNVERIFIED**).
- **gnomAD.** The terms (gnomad-browser `about/policies/terms.md`): "The primary data from the
  gnomAD exomes and genomes are available free of restrictions under the Creative Commons Zero
  Public Domain Dedication". gnomAD asks for attribution and for tools not to use "gnomAD" in
  their name. The v2.1.1 genomes sites VCF (494,919,055,754 B) header has `AF_nfe_nwe`,
  `AF_nfe_seu`, `AF_nfe_onf`, `AF_nfe_est`, `AF_fin`, `AF_asj`, `AF_eas`, `AF_afr`, `AF_amr`.
  The exome-only subpopulations (bgr, swe, eas_jpn, eas_kor, eas_oea) were **UNVERIFIED**.
  Ensembl returns `gnomADe:*` (v4 exomes, 9 groups), not v2 sub-populations.
- **gnomAD PCA loadings.** v2.1 lists "Principal component analysis (PCA) variant loadings"
  at `/release/2.1/pca/gnomad.r2.1.pca_loadings.ht` (a **Hail table**; `metadata.json.gz` is
  4,711 B) and a random-forest model `gnomad.r2.1.RF_fit.onnx`. It is GRCh37, but reading it
  needs Hail, and its labels are gnomAD's continental groups, so it adds no sub-continental
  resolution.
- **Published AIM panels.**
  - Kidd 55 (PMID 24508742): "55 SNPs analyzed on 73 populations".
  - Kosoy/Seldin 128 (PMID 18683858): "128 ancestry informative markers … continental origin".
  - EUROFORGEN Global AIM-SNP 128 (PMID 24631693): "five continentally defined population
    groups … The differentiation of European from Middle East or South Asian ancestries was not
    chosen".
  - Precision ID 165 is a commercial Thermo Fisher assay (Kidd + Seldin SNPs); its composition
    and licence are **UNVERIFIED**.

  rsID lists are facts, but the frequency tables (ALFRED, papers) were not checked for licence.
  These panels are continental by design.
- **Literature on resolution.** Novembre 2008 (PMID 18758442): 3,000 Europeans "genotyped at
  over half a million variable DNA sites"; geographic origin "often to within a few hundred
  kilometres". Lao 2008 (PMID 18691889) used 500K arrays for 23 European subpopulations. I found
  no fetched source on the accuracy of a small panel with 1000G populations (**UNVERIFIED**).
- **Recommendation:** do not build in v1. If built later (J7):
  - naive Bayes over 2,000–5,000 high-Fst SNPs (chosen from Ensembl 26-population frequencies,
    LD-thinned, all inside callable autosomes);
  - output "most similar 1000 Genomes population" with a confusion table measured on held-out
    1000G samples, shipped in the docs;
  - expected to separate superpopulations and some clusters (e.g. FIN vs other EUR, JPT vs
    other EAS; **UNVERIFIED**), not countries;
  - bundle about 5,000 × 26 frequencies ≈ 1–2 MB TSV.

  The current `infer_ancestry` already shows the failure mode: correlated markers make naive
  Bayes overconfident.

## 6. Licence summary
| Data | Licence text (quoted) / source URL | Open-source + hosted use |
|---|---|---|
| PhyloTree Build 17 (phylotree.org) | No licence or terms found on the homepage, tree index, rCRS-oriented page or the Build 17 HTML; only "Please cite the mtDNA tree as follows…" | **Unclear**; J1 |
| HaploGrep tree package phylotree-rcrs-17 / fu-rcrs | MIT, "Copyright (c) 2022 Institute of Genetic Epidemiology" (github.com/genepi/phylotree-rcrs-17/LICENSE) | OK with notice; underlying tree authorship is van Oven |
| HaploGrep 3 / haplogrep-core | MIT / Apache-2.0 (GitHub API) | OK (we reimplement, not vendor) |
| FTDNA Mitotree | "non-commercial use only" (haplogrep-trees `trees.json`) | **No (non-commercial)** |
| ISOGG Y tree | "Copyright 2019. International Society of Genetic Genealogy. All Rights Reserved." | **No** |
| yhaplo (incl. its ISOGG file) | "NON-COMMERCIAL RESEARCH PURPOSES … No Redistribution or Sharing" | **No (non-commercial, no redistribution)** |
| YBrowse hg19 SNPs | VCF header "CC-BY-SA Thomas Krahn (2016)."; ysnp.info: YBrowse "retain[s] full rights" | Probably yes as CC BY-SA (share-alike on the derived marker file); J3 |
| YFull YTree | CC BY 4.0 (`LICENSE.md`; site footer) | OK with attribution |
| Yleaf | GPL-3.0 (code); position data derived from ISOGG/YFull/FTDNA | Do not vendor its data |
| pathPhynder | MIT (code); bundles ISOGG-derived files | Do not vendor ISOGG files |
| 1000 Genomes (chrY mask, 1000Y files, frequencies) | IGSR: "available without embargo"; "Use of the data should be cited" | OK with citation |
| gnomAD | CC0 ("free of restrictions"); requests attribution, no "gnomAD" in tool name | OK |
| Sprime (Browning 2018) | CC BY 4.0 (Mendeley Data) | OK with attribution |
| Reich Neanderthal maps | none stated | Unclear; also 4.2 GB |
| Paper-derived facts (rsIDs, alleles, claims) | facts plus short quotes with citation (PNAS 2021 is CC BY 4.0) | OK |

Repo note: the worktree has **no LICENSE file** (checked with `ls`). Shipping a CC BY-SA data
file means it needs its own licence and attribution notice next to it.

## 7. Pitfalls
1. hg19 `chrM` (16,571 bp) is not rCRS (16,569 bp): the positions shift and the tree is
   wrong. Check before scoring.
2. rCRS is H2a2a1, so an empty chrM call set is not a haplogroup.
3. VCF left-aligned indels vs PhyloTree 3' placement: apply `rules.csv` before the hotspot
   filter.
4. `0/1` chrM calls are NUMT or heteroplasmy noise; there is no VAF in the DB.
5. Diploid calling on chrY: drop het rows. Outside the X-degenerate mask (ampliconic,
   X-transposed, PAR, centromere) calls are unreliable.
6. YBrowse **hg19 VCF** has N-reference rows and an unreliable AA field. Use the CSV and
   validate every marker against the GRCh37 base.
7. GRCh37 chrY is not ancestral everywhere: it carries derived alleles along an R1b path, so
   "no row" can mean *derived*. M173 is anomalous.
8. Marker names are many-to-one (e.g. `S1687,DF93`, `M5589,PF212`); join YFull and YBrowse on
   every alias.
9. Archaic alleles that are ancestral (#4, #11, rs35455589) or present in Africa are not
   evidence of introgression in African-ancestry genomes.
10. An archaic allele can be the GRCh37 REF (#4 here; on chrY many derived alleles are REF).
    Key all outcomes by ref/alt genotype; Ensembl `allele_string` gives REF first.
11. Dannemann & Kelso 2017 does not state alleles; allele identity in F rows is a frequency
    match and must be re-checked by the verifier. rs71550011 is internally inconsistent there.
12. Multi-allelic `alt` strings (`A,G`) and `1/2` genotypes exist in the DB format; handle
    explicitly (fun-traits D6: an unmatched row means undetermined).
13. YFull's tree updates monthly. Pin the version used (14.06.0 in the GitHub repo on this
    date) and record it in the bundle.

## 8. Unverified items
- PhyloTree data licence (none found). Whether van Oven permits redistribution.
- HaploGrep tie-breaking rule; whether its VCF importer applies `rules.csv` before or after
  hotspot removal.
- yhaplo's exact placement algorithm (not read).
- Reason for the M173 reference/ancestral conflict on GRCh37.
- Female-genome chrY row counts inside the Poznik mask (no female genome available).
- MC1R V92M "now disputed": no rebuttal found.
- BNC2 rs10962612 effect direction (paper does not state; the GWAS Catalog's "risk T = low tan
  response" suggests archaic G tans more easily).
- EPAS1 tag rsIDs (in Huerta-Sánchez Table S3, not fetched). STAT2 and POU2F3 tag SNPs.
- Sprime file format and build (download blocked). Vernot 2016, Skov 2020 and 23andMe catalogs.
- gnomAD v2.1.1 exome-only sub-population fields. Precision ID 165 composition/licence.
  Ensembl REST terms of use. Expected accuracy of small-panel 1000G population assignment.
- Whether the upload's contig lengths are stored in the genome DB.

## 9. Judgement calls
- **J1. mtDNA tree licence.**
  - Options: (a) bundle HaploGrep's `tree.xml` + `weights.txt` + `rules.csv` under its MIT
    notice and cite van Oven & Kayser; (b) fetch it at build/deploy time instead of checking
    it in; (c) ask the PhyloTree maintainer.
  - **Recommend (a)** (2.1 MB; MIT-licensed redistribution by HaploGrep already exists),
    noting in the bundle README that the tree content is PhyloTree Build 17.
- **J2. Which mtDNA tree.**
  - Options: PhyloTree 17 (17.3) or PhyloTree 17 Forensic Update 1.3 (HaploGrep 3's default in
    its examples; 6,380 haplogroups).
  - **Recommend 17.3**: the canonical names users will find in literature. FU is an easy
    later swap (same file format).
- **J3. Y marker source.**
  - Options:
    - (a) YFull (CC BY 4.0) structure + YBrowse CSV positions, shipped as a small CC BY-SA
      table;
    - (b) 1000Y/Poznik 2016 branch files (open; 60,555 GRCh37 SNPs with anc/der), plus naming
      branches from the 1000Y sample haplogroup labels (ISOGG-2014 names, more work);
    - (c) a hand-curated list of about 200–400 backbone SNPs transcribed from open papers, with
      positions verified against GRCh37.
  - **Recommend (a)** with a dev-time join script that is not shipped, because the YBrowse VCF
    header licence is explicit. Fall back to (b) if the user is uncomfortable with the
    ysnp.info "full rights" statement.
- **J4. Y depth.**
  - Options: report to the deepest supported node in the full tree, or cap at a pruned tree.
  - **Recommend capping** at nodes with ≥3 positioned markers, and say "or a descendant".
- **J5. Missing Y row = reference?**
  - Options: assume reference inside the mask on WGS-like uploads (fun-traits D1 analogue), or
    require a `callable_regions` track.
  - **Recommend assuming reference inside the mask, with a caveat**; use the track when it
    exists.
- **J6. Archaic panel scope.**
  - Options: ship only "strong/strong-or-moderate" rows (#1, #3, #5–10, #13–14, about 11
    traits; the SCN9A trio as one trait), or all 26 with grades.
  - **Recommend the first set for v1**. Keep F-inferred rows only after independent
    verification, as in the fun-traits process. Count haplotypes, not SNPs (#1/#2 and #6–8 are
    one signal each).
- **J7. Finer ancestry.**
  - Options: (a) not in v1; (b) a nearest-1000G-population classifier after a held-out
    accuracy study; (c) a gnomAD v2 sub-population classifier.
  - **Recommend (a)** now, and (b) as a separate feature if the user wants it.
- **J8. Archaic count.**
  - Options: none; or a Sprime-based count with a 1000G percentile.
  - **Recommend none** in v1 (4.3).
