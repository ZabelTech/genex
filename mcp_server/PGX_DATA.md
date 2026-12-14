# `pgx_panel.json`: the pharmacogenomics reference bundle

Read by `mcp_server/pgx.py` (the `pharmacogenomics` tool). Built by `build_pgx_data.py` at
the repo root; the server never rebuilds it and never calls an outside service.
Spec: `specs/pharmacogenomics/spec.md`; binding decisions: `specs/pharmacogenomics/decisions.md`.

## What it holds

For 11 genes (D9): CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5, UGT1A1 as
diplotype genes; VKORC1, ABCG2, CYP4F2 as single-site reports. Per gene: every defining
site in GRCh37 plus-strand coordinates (with the GRCh38 record it came from, the minimal
VCF forms of each ALT, and flags `inverted`, `repeat`, `verified`); CPIC allele
definitions (reference allele dense, others sparse), CPIC clinical function, activity
value and allele frequency by population group (D19, display only); the function-pair or
activity-score to phenotype lookup; and the CPIC level A, A/B and B gene-drug pairs with
guideline URL and CPIC's one-word classification per phenotype (no guideline prose, D2).
CYP2C19 `*1` carries `score_dense: true`, which is how PharmCAT's `DataManager.fixCyp2c19`
scores it ("Copy any missing alleles from *1 from *38"); it changes match scores only, not
matching. The disclaimer and the never-advise sentence are **not** taken from this file:
they are constants in `mcp_server/pgx.py` (D23).

## Versions of the checked-in build

| item | value |
|---|---|
| CPIC | v1.61.0 (cpic-data release 2026-10-26), API accessed 2026-12-10 |
| PharmCAT positions | `pharmcat_positions_3.4.0.vcf` (64,934 bytes) |
| Liftover | UCSC `hg38ToHg19.over.chain.gz` via `pyliftover` |
| GRCh37 sequence check | public Ensembl GRCh37 REST endpoint (no local FASTA was available) |
| Size | 171,511 bytes |

Counts: 320 sites (307 SNV, 13 indel/repeat), all lifted 1:1 to the plus strand and all
reference-verified; 52 drug pairs (7 without a guideline URL); 231 alleles with CPIC
frequency data. The research prototype for 9 genes was about 90 KB; this file is larger
because each site also carries its GRCh38 record, minimal forms and flags, two more genes
are included, and every allele CPIC publishes a frequency for carries that map.

## Rebuild

```
python build_pgx_data.py --download-dir /some/dir/outside/the/repo --date-accessed YYYY-MM-DD
```

Options: `--fasta PATH` (indexed GRCh37 FASTA, read with `samtools faidx`; otherwise
Ensembl), `--pharmcat-positions PATH`, `--chain PATH` (default `$LIFTOVER_CHAIN` or
`ref/hg38ToHg19.over.chain.gz`, downloaded from UCSC when absent), `--output PATH`.
Responses are cached in the download directory, so a second run with the same
`--date-accessed` is offline and byte-identical. Exit codes: 0 ok, 1 runtime failure,
2 usage error.

## Attribution and licence position (for the owner to decide, D1)

- Source of all curated content: **CPIC** (Clinical Pharmacogenetics Implementation
  Consortium), `https://api.cpicpgx.org/v1/`, data release v1.61.0, accessed 2026-12-10;
  primary source `www.clinpgx.org` (ClinPGx). Content is subject to updates by CPIC.
  The CPIC logo is not reproduced.
- `cpic-data/LICENSE.md` says: "All curated content published by CPIC is available free
  of restriction under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication". Its
  clause 6 says the CPIC database and API "are also bound by these [licensing and terms
  of use]" pointing at ClinPGx's data usage policy, whose download licence
  (`LICENSE.txt` in ClinPGx downloads) is **CC BY-SA 4.0** with a share-alike and a
  no-sale condition. CC0 and CC BY-SA cannot both bind the same bytes; this file is
  attributed to CPIC/ClinPGx with version and date either way. The owner decides which
  reading applies. (ClinPGx's policy page itself is JavaScript-only and was not read.)
- **PharmCAT** (MPL-2.0) is used only for its positions VCF (normalised GRCh38
  REF/ALT, coordinate facts). Allele definitions are derived from the CPIC API, not
  from PharmCAT's translation JSON.
- **PharmVar** is not used (its terms could not be read).

## Accounting

- **Inverted sites** (GRCh37 reference base is itself a star-allele base): CYP2C19
  rs3758581 (G, the whole of `*1`), CYP3A5 rs776746 (C = `*3`), DPYD rs1801265
  (G = c.85T>C). A genome with no row there carries that allele. These three are an
  explicit allow-list in the build (`INVERTED_ALLOWED`, D24): at any other site a GRCh37
  base that differs from the GRCh38 REF fails the build (exit 1), even when it happens to
  equal a defined ALT, because that pattern is what a lifting or strand error looks like.
  A test asserts the bundle's inverted sites are exactly the allow-list.
- **Skipped alleles** (never matched): structural CYP2C19 `*36`, `*37`, `*42`, SLCO1B1
  `*48`, `*49`, CYP4F2 `*16`; NUDT15 `*2` (no defining variants in CPIC); CYP2C19
  `*43`-`*52` (D16 version skew: CPIC added them after PharmCAT 3.4.0, their sites are
  absent from the positions file; none is a core allele). The tool tells the user
  newer CYP2C19 alleles are not covered.
- **Alleles without a CPIC function** (kept for matching, never phenotyped, so a
  carrier is not silently read as `*1`): CYP2C19 `*40`, `*41`; CYP3A5 `*10`, `*11`;
  SLCO1B1 `*50`-`*58`; CYP2C9 `*76`-`*94`; VKORC1 and CYP4F2 (CPIC: "diplotype to
  phenotype translation is not applicable to the warfarin guideline").
- **Single-variant reduction**: VKORC1 rs9923231 and ABCG2 rs2231142 are single-site in
  CPIC; CYP4F2 is reduced to rs2108622 (`*1` and `*3` kept; 19 sites and 20 alleles
  dropped, listed in the gene's `skipped_alleles`).
- **Non-numeric activity values**: CYP2C9 58 alleles (39 `n/a` for uncertain/unknown
  function, 19 with no value); DPYD none.
- **Phenotype gaps**: none in this build (every function pair or activity sum the
  alleles can produce has a CPIC phenotype).
- **Frequencies**: CPIC's `allele.frequency` map, nulls dropped and values rounded to five
  decimal places, stored as fractions (not percentages). They are shown in
  `frequency_note` sentences on alternative candidates and never affect a call, a score or
  an order; `provenance.source_note` records that all of this came from the live API on
  the date accessed, which can be ahead of the release tag.

## Build adaptations to the real CPIC data

- CPIC gives indels and repeats at their 3'-shifted HGVS position, PharmCAT at the
  left-aligned anchor, so non-SNV sites are joined to the unique same-gene indel row
  whose anchor lies at most 20 bp upstream (SNVs join on the exact position).
- Indel wording is mapped with inserted/deleted blocks compared up to rotation
  (`insCGGG` = VCF `C>CGCGG`), a literal-difference rule (`G` vs `GG` = VCF `T>TG`)
  and an `X or Y` repeat form (NUDT15 `GAGTCG(3) or GAGTCG(4)`, stored as a wildcard).
- `phase_note` (DPYD) and `diplotype_note` (CYP2C9, VKORC1, CYP4F2) are CPIC's
  `gene.notesondiplotype` verbatim; CPIC publishes no separate activity-value note.
