# `data/finer_ancestry.db`: the finer-ancestry reference panel

Read by `mcp_server/finer_ancestry.py` (the `finer_ancestry` section of the `lineage`
tool). Built by `build_finer_ancestry.py` at the repo root, which runs the held-out study
`finer_ancestry_study.py`; the server never rebuilds it and never calls an outside service.
Spec: `specs/finer-ancestry/spec.md`; binding decisions: `specs/finer-ancestry/decisions.md`.

The db is **optional and is not in this repository**: it is built once and seeded onto the
Fly volume (DEPLOY.md). Until it is installed the section answers `available: false` with
the reason that the panel is not installed, and claims nothing.

## What it holds

One table of panel markers (chromosome, position, REF, ALT and the ALT-allele frequency of
each of the 26 1000 Genomes phase 3 populations, Laplace-smoothed and rounded to four
places), the 26 population codes with their verbatim phase 3 sampling descriptions, the 13
merged reference groups with their labels, the measured accuracy of every group under the
rule that ships, the reference-gap test (one population held out of the reference
altogether), and a `meta` table holding the release, the assembly, the build date, the
marker count, the sample count, the chromosomes the markers came from, the calibration
temperature, the abstention and between/outside thresholds, the long-range-LD setting and
the clustered-dropout curve. Every number the tool shows a user is read from this db; none
is written in the server's source.

## The 13 groups

The panel reports a **group of 1000 Genomes reference samples**, never a nationality, an
ethnicity or a personal origin. Thirteen groups, frozen (D23): the four-population West
African group (ACB, ASW, ESN, YRI), Gambia (GWD), Sierra Leone (MSL), Kenya (LWK), the
north-west South Asian group (BEB, GIH, PJL), the south Indian group (ITU, STU), the
Vietnam/south-China group (CDX, KHV), the Han Chinese group (CHB, CHS), Japan (JPT), the
British and Utah group (CEU, GBR), the Iberian and Tuscan group (IBS, TSI), Finland (FIN),
and the Americas group (CLM, MXL, PEL, PUR).

Populations are merged where the held-out study could not separate them reliably: the
partition is the resolution the measurement supports, not the finest one the data could be
cut into. Within a group the member populations cannot be told apart, and the tool says so
in words on every answer. The Americas group is the one group whose own definition is
recent admixture, which is why it is the only group reported when the between/outside check
fires (D19).

## What the accuracy figures mean, and where they are

Two different figures are measured, and they are never mixed:

- the accuracy **if every genome were given an answer** (the summed group posterior's
  argmax, with no flag and no abstention), and
- the accuracy **among the genomes the shipped rule answers** - the one the tool quotes,
  because it describes what a user is actually told.

Both come from five-fold held-out cross-validation: markers, LD pruning, informativeness
ranking and frequencies are all fitted on training folds only. The figures themselves are
not written in this document (D20/D31): they live in the db and in the generated region
below, so a stale number cannot be read as the shipped one.

No accuracy figure, however low, makes the section unavailable (D37 withdraws the hard floor
of D24): a weak group is reported, and the person placed in it is told the measured accuracy,
the confidence interval and the placed fraction **of their own group** - never an overall
figure, so nobody is shown a stronger group's number. Every group's figures are published
beside it, in the response caveats and in the generated region below, so the owner and the
reader both see the number rather than a silent pass. The per-group accuracy bar that
survives is a build-time one, and a question about which partition to ship: the bar a
candidate partition with *more* groups must clear to be adopted (D22/D24). The build prints a
notice naming any group below it, so whoever runs the build sees it and can weigh a different
partition; the notice says in so many words that the panel is written, the section ships and
the figure reaches the person. The bar never hides a result from the person it describes.

## What `between_or_outside_reference_groups: false` does and does not mean

`false` means the between/outside check did not fire on this genome. It does **not** mean
the genome is unadmixed (D12). The check is measured on simulated genomes with one
grandparent from another continent and on simulated genomes with one grandparent from a
different reference population on the same continent, both scored with the rule that ships
(the top-six two-population mixture search); the same-continent case is the harder one, and
the check catches a minority of it. Every answer the tool gives carries a sentence stating
both measured ranges, so `false` is never presented as a clean bill of health. The ranges
are measured figures and are therefore only in the db and in the generated region below -
this section states the basis in words, deliberately without a figure.

## Scan time of a genome's callable track

Not measured: no real genome with a `callable_regions` table was available when this
document was written. A synthetic track is not a substitute and no number from one is
quoted here.

## Long-range LD

The region list of Price et al. 2008 (AJHG, PMID 18606306) Table 1 was **not obtained**:
the article's full text is not open access, and the three sources tried on 2026-12-10 (PMC
HTML, the publisher's full-text page, and the Europe PMC REST full text) each refused or
had no full text to serve. Nothing was inferred from a secondary copy, because the region
list must be read with its source assembly stated in the paper (D10). The committed file
`ld_regions_price2008_grch37.txt` therefore does not exist, the builder stops rather than
silently building without the exclusion, and the owner passes `--ld-regions none`; a panel
built that way records `ld_regions_excluded: none` and `ld_effect: unmeasured`, and the
tool carries a caveat saying exactly that.

## Build

Not run on Fly and not in the Dockerfile: it needs a 14.4 GiB download of the phase 3
genotype VCFs, about 20 GB free, 4 GB of RAM and roughly 3-6 hours.

```
python build_finer_ancestry.py all --work /some/dir/outside/the/repo --ld-regions none
```

Stages, each runnable on its own: `fetch` (VCFs, strict accessibility mask, sample panel),
`extract` (per chromosome: biallelic SNVs inside the strict mask above the allele-frequency
prefilter, duplicate positions dropped, 1 kb thinning, optional long-range-LD exclusion,
MAF filter and LD pruning over all 2,504 samples, then four files plus `done.<c>.json`),
`build` (selects the shipped markers and their frequencies - the only code path that does),
`measure` (the held-out study, writing `results.json`), `write` (the sqlite panel).
`extract` is resumable per chromosome and verifies every file it reuses by size and
sha256; changing a parameter or the LD region list invalidates every chromosome.
`python build_finer_ancestry.py table` rewrites the generated region below from a built db.

## Sources, licence and attribution

- Genotypes: **1000 Genomes Project phase 3**, release 20130502, assembly GRCh37, from the
  AWS Open Data mirror of the IGSR release
  (`https://1000genomes.s3.amazonaws.com/release/20130502/`). The 1000 Genomes data are
  published for unrestricted use with no verification or warranty; the project asks that
  publications cite the project's publications (Nature 2015, PMID 26432245).
- Accessibility mask: `20140520.strict_mask.autosomes.bed` from the same release.
- Sample panel (population and superpopulation per sample):
  `integrated_call_samples_v3.20130502.ALL.panel`.
- Population descriptions: the IGSR phase 3 population README and the phase 3 populations
  table, transcribed verbatim (the exact strings are in
  `mcp_server/finer_ancestry.py POPULATION_DESCRIPTIONS`).
- The group partition and labels are this project's decision (D1), informed by the
  published snp2pop grouping (PMID 32179800) and by this study's own confusion matrix.

## Measured figures

Regenerated from a built db by `python build_finer_ancestry.py table`; everything between
the markers is generated, nothing outside them is.

<!-- measured-figures:begin -->
<!-- measured-figures:state=no-data-file -->
No panel db ships with this repository, so no measured figure is available here; build the
panel and run the table command to fill this region.
<!-- measured-figures:end -->
