# Lineage data: sources, licences and attribution

The `lineage()` tool (`mcp_server/lineage.py`, spec `specs/lineage/spec.md`) reads three
bundled data files. Nothing is downloaded at run time. The two derived bundles are produced
by `build_lineage_data.py` (repository root), which pins every source (URL, version, sha256,
licence) in its `SOURCES` table and refuses to write a bundle unless every source it used is
named here with its sha256.

## `lineage_mt.json` (maternal line)

- **Source name:** HaploGrep phylotree-rcrs-17 (PhyloTree Build 17)
- **URL:** https://github.com/genepi/phylotree-rcrs-17/releases/download/17.3/phylotree-rcrs-17.3.zip
- **Version:** 17.3 (PhyloTree Build 17, 18 Feb 2016), retrieved 2026-12-10
- **sha256 (zip):** 5278133257f519fb94572eb9e6266ea24b34546cab32f26587700291e0103736
- **sha256 of the inner files used:** `tree.xml`
  5490d3756503654001d07ed3a733bcfa8ee9ee225c50cd07c8c4260d239d85b1, `weights.txt`
  d0962699365c7fe6f0b41f7c1793513fa950597c971c859beeb7dc0e3f8ab92a (also read: `rules.csv`,
  `tree.yaml` hotspot list, `rcrs.fasta`)

**Licence.** The HaploGrep tree package is distributed under the MIT licence:

> MIT License
>
> Copyright (c) 2022 Institute of Genetic Epidemiology
>
> Permission is hereby granted, free of charge, to any person obtaining a copy of this
> software and associated documentation files (the "Software"), to deal in the Software
> without restriction, including without limitation the rights to use, copy, modify, merge,
> publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
> to whom the Software is furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all copies or
> substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
> INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
> PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
> FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
> OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
> DEALINGS IN THE SOFTWARE.

**PhyloTree itself publishes no licence statement.** phylotree.org asks only to be cited.
Redistribution here rests on HaploGrep's MIT-licensed machine-readable package of the tree
(decision D1); the tree content is the work of van Oven and Kayser.

**Citations (required attribution).**
- van Oven M, Kayser M. Updated comprehensive phylogenetic tree of global human
  mitochondrial DNA variation. Hum Mutat 2009;30(2):E386-E394. doi:10.1002/humu.20921.
- van Oven M. PhyloTree Build 17: Growing the human mitochondrial DNA tree. Forensic Sci
  Int Genet Suppl Ser 2015;5:e392-e394.
- Weissensteiner H et al. HaploGrep 2: mitochondrial haplogroup classification in the era
  of high-throughput sequencing. Nucleic Acids Res 2016;44:W58-W63. PMID 27084951.
- Schönherr S et al. Haplogrep 3. Nucleic Acids Res 2023;51:W263-W268. PMID 37070190.

**What we changed.** The re-rooting at the rCRS (haplogroup H2a2a1) is HaploGrep's. Ours:
the XML tree is flattened to a preorder node list; every multi-base insertion token
(`302.1CC`) is expanded to per-base tokens (`302.1C`, `302.2C`) in the tree, the weights
(each expanded token inherits the full weight of the original), the rules and the hotspot
list; weight rows for `X!` tokens are dropped (a profile never contains them); the 13
HaploGrep hotspot tokens and any token at position 3107 are removed from the tree and the
weights; malformed rule rows are skipped (listed in the bundle's provenance). The scoring
(weighted Kulczynski) is reimplemented, not vendored.

**Counts** (from the build run of 2026-12-10, also in the bundle's `provenance`): see the
"Build report" section at the end of this file.

## `lineage_y.json` (paternal line)

A marker table joined at development time from four public sources (decision D3) and
pruned to tree nodes with at least three confirmed markers (D4).

| Source name | URL | Version | sha256 | Licence |
|---|---|---|---|---|
| YFull YTree | https://raw.githubusercontent.com/YFullTeam/YTree/bdc9bb4d8db72abc7658362f258dbc2a63e34789/current_tree.json | 14.06.0 (commit bdc9bb4d8db72abc7658362f258dbc2a63e34789) | 98c6d8e0642533c01070142edad2a693c30ed86f972b1deb519218209a91df6d | CC BY 4.0 |
| YFull YTree version file | https://raw.githubusercontent.com/YFullTeam/YTree/bdc9bb4d8db72abc7658362f258dbc2a63e34789/current_version.txt | 14.06.0 | 0273ae4d6ed7798218c1f765048626684d200febdce157643920c1700123dc84 | CC BY 4.0 |
| YBrowse snps_hg19.csv | https://ybrowse.org/gbrowse2/gff/snps_hg19.csv | 2017-12-17 snapshot (hg19, frozen) | 9ebc0b217d906f39a0aa6c0df572e44daed17d415993896dff7dd4274ff111fa | see below |
| 1000 Genomes chrY callable regions (Poznik et al. 2013) | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/chrY/chrY_callable_regions.20130802.bed | 20130802 | f065040f8f416e2a8980024a1cd7d028fa5a76915709d5205bb2c0eafe7f6bfd | IGSR open data, cite |
| 1000 Genomes Y supplementary data (Poznik et al. 2016) | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/chrY/1000Y.Supplementary.Data.File.20160224.tar.gz | 20160224 | 55cb15ffb62dbd193932d750fc5c615f7820c6d361a5b78aa607432edeb35307 | IGSR open data, cite |
| Ensembl GRCh37 release 75 chromosome Y | https://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.chromosome.Y.fa.gz | GRCh37 release 75 | 9bc3b9bd01f6473f85bf2230ea1345f583c769cbab8eb74f5158eedecbb06fc5 | Ensembl open data |

**YFull YTree.** Tree structure and SNP names (with aliases). Licence: Creative Commons
Attribution 4.0 International (`LICENSE.md` of https://github.com/YFullTeam/YTree; the
YFull site footer links CC BY 4.0). Attribution: "YFull YTree v14.06.0, YFull
(https://www.yfull.com/tree/), CC BY 4.0". Changes: pruned (below) and joined with positions.

**YBrowse (positions and alleles).** GRCh37 positions and ancestral/derived alleles from the
CSV export (not the hg19 VCF, which has N-reference rows and an unreliable ancestral field).
**Licence situation, recorded as found:** the YBrowse hg19 VCF header states
`##copyright="CC-BY-SA Thomas Krahn (2016)."`; no licence page was found on ybrowse.org; a
third-party site (ysnp.info/downloads) states "FTDNA, YFull, TheYTree, and YBrowse retain
full rights to their data." This project treats the YBrowse data as CC BY-SA, so the derived
marker table in `lineage_y.json` carries YBrowse's share-alike obligation. **The repository
has no LICENSE file**; this notice is the licence and attribution statement for the file.
The owner can swap this source: every source choice is in one `SOURCES` table at the top of
`build_lineage_data.py` (decision D3).

**Confirmation (D3, tightened by D21).** A marker is shipped only if its GRCh37 position,
ancestral and derived
allele are confirmed by the 1000 Genomes Y-chromosome call set of Poznik et al. 2016 (a
`snps.unpolarized.*.txt` branch row agreeing on all three **and** `snps.global.ancestral.
alleles.txt` agreeing on which allele is ancestral; `confirmed_by: poznik_branch`),
or, where Poznik has no branch row at the position, by the GRCh37 base matching one of the
two alleles plus Poznik's `snps.global.ancestral.alleles.txt` giving the same ancestral
allele (`confirmed_by: poznik_ancestral+reference`). Two rules the source states about its
own data are honoured (D21): only rows whose column 5 is `.` are read, because the package's
`0.README.txt` defines that column as "Dot (.) if compatible, otherwise x" (4,425 of 84,682
rows are `x`), and the polarity check above is required because the same README says branch
assignments are made to unrooted subtrees and that root-splitting SNPs are assigned
"regardless of polarity" — so a branch row on its own does not establish which allele is
derived. A position whose only rows are `x` counts as having no branch row and may still be
confirmed by tier B, whose two facts do not depend on the branch assignment. Only sites
inside the Poznik et al. 2013 callable mask (42 intervals, 10.45 Mb) are kept.

**Not used, deliberately:** the ISOGG Y-DNA tree ("All Rights Reserved"), yhaplo's ISOGG
file (non-commercial research use only, no redistribution) and the YBrowse hg19 VCF (data
quality, above).

**Citations.**
- Poznik GD et al. Sequencing Y chromosomes resolves discrepancy in time to common ancestor
  of males versus females. Science 2013;341:562-565. PMID 23908239 (callable mask).
- Poznik GD et al. Punctuated bursts in human male demography inferred from 1,244 worldwide
  Y-chromosome sequences. Nat Genet 2016;48:593-599. PMID 27111036.
- The 1000 Genomes Project Consortium. A global reference for human genetic variation.
  Nature 2015;526:68-74. Data from IGSR ("available without embargo"; use should be cited).
- Ensembl release 75 (GRCh37), Genome Reference Consortium reference sequence.

**What we changed.** Joined YFull names to YBrowse records on every alias; dropped markers
with no or ambiguous record, non-SNV records, sites outside the mask, sites where the GRCh37
base is neither allele, unconfirmed or Poznik-contradicted markers, markers whose polarity
Poznik's global ancestral-allele list does not confirm, rows the source itself marks
incompatible with its tree, markers on the GRCh37
reference's own lineage where the reference shows the ancestral allele, and recurrent sites
(one position on several tree nodes); pruned to nodes with at least three markers (thinner
nodes kept only as pass-through ancestors of such nodes). The build has a size guard
(4,000,000 bytes, decision D10) that would remove whole reportable leaf nodes with the fewest
markers first; on these pinned sources it removed nothing (`size_pruned` 0), so depth is
decided by the evidence filters alone. Counts are in the "Build report" below and in the
bundle's `provenance`.

## `archaic_panel.json` (archaic heritage)

Content delivered by the orchestrator from the independently verified record
`specs/lineage/archaic.verified.json` (decision D6: only items with a keep or keep_corrected
verdict ship). Each item cites its own sources in `evidence.pmids`; allele frequencies are
1000 Genomes phase 3 superpopulation frequencies. The schema and loader are defined in
`specs/lineage/spec.md` (Section 3). No count or percentage of archaic ancestry is computed.
Two fields of the `tlr_cluster` item deliberately differ from the verified record, both
because the TLR6-TLR1-TLR10 haplotype's archaic origin is contested in the literature
(decisions D14 and D25): its `source` is `archaic_unspecified` rather than `neanderthal`, and
its title reads "Archaic-like immune-sensor genes" rather than "Neanderthal immune-sensor
genes". The item's `curator_note` records both divergences so that a rebuild from
`archaic.verified.json` cannot restore them unnoticed; a test compares every other shipped
field with the verified record.

## How to regenerate

```
python build_lineage_data.py --download-dir /path/outside/the/repo --download --only both
```

Without `--download` the script reads the files already in `--download-dir`. A run is
byte-identical for identical inputs. `--record-hashes` prints each source's sha256 and
writes nothing (use it when re-pinning a source, then update `SOURCES` and this file).

## Build report (2026-12-10)

`lineage_mt.json` (285,423 bytes): 5,435 nodes; 13,384 tree polys before insertion
expansion, 13,414 after (5 multi-base polys expanded); 4,457 weights (4,560 rows read, 123
`X!` rows dropped, 5 rows expanded into 35 tokens, 10 collisions resolved by the larger
weight); 121 rule rows, of which 118 used and 3 malformed rows skipped (`56.1TC 65d 66d`,
`3106N 3107C`, `315.1CG, 316C,317.1C`); 13 hotspots giving 15 per-base ignored tokens; 386
`X!` back-mutations, 0 `X!!`; deepest root-to-node path 31 names.

`lineage_y.json` (3,405,284 bytes): from 69,676 YFull nodes and 459,468 SNP name entries,
2,742 nodes of which 1,469 reportable (at least three markers), 24,625 markers: 24,490
confirmed by a compatible Poznik et al. 2016 branch row whose polarity the global
ancestral-allele list confirms (`poznik_branch`), and 135 by tier B
(`poznik_ancestral+reference`). Markers dropped per filter:
no YBrowse record 310,905; ambiguous alias or position 19,268; not an SNV 220; outside the
callable mask 25,125; reference base matches neither allele 17; Poznik disagrees 2,504;
Poznik polarity unconfirmed 40; not
confirmed 75,398; inconsistent with the GRCh37 reference's own lineage 21; on nodes too thin
to report 1,345. Size pruning removed nothing (`size_pruned` 0). Cross-check (decision
D3): 103,950 in-mask candidates, 28,378 with a compatible Poznik branch row, 25,870 of those
agree on position, ancestral and derived allele (91.16%) and 25,830 also agree with the global
ancestral allele; 25.00% of in-mask candidates are
confirmed. The GRCh37 reference itself places at R-L151. Longest emitted path: 50 steps
(the loader's limit is 50: 50 steps x 212 = 10,600 characters, decision D12). Every top-level haplogroup A to T
has at least one reportable node except M: its 20 YFull nodes have 392 in-mask markers, none
confirmed, because the 1000 Genomes Y call set (Poznik et al. 2016) has no M samples; with
no confirmation source D3 ships none of them.
