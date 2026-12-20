# Offline comparisons and claim limits

The [independent evaluation protocol](../../../specs/plans/evidence-evaluation.md)
records the blocked claims. The input VCF, expected normalized rows and
tiny ID cache below descend from the same HG002 calls. The cache exercises
ID transfer during normalization. It cannot verify catalog identity.
Neither the mask nor the constructed cases establish representative
accuracy, sensitivity or abstention rates.

From the repository root, with the project dependencies and bcftools,
samtools, bgzip and tabix installed, run

```sh
export PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 GENOSCOPE_USAGE_LOG=off
export PYTHONDONTWRITEBYTECODE=1
sha256sum tests/data/evidence/* tests/data/finer_ancestry_parity.json
python -m tests.evaluate_evidence
python -m unittest -v tests.test_evidence_evaluation tests.test_independent_evidence tests.test_ancestry_parity \
    tests.test_finer_ancestry.ScorerParityTests \
    tests.test_prs.PrsAlleleMatchingTests.test_panel_vector_path_matches_genome_scalar_path \
    tests.test_review_prs.PrsRegressionTests.test_conflict_is_imputed_even_with_coverage_on_scalar_panel_and_cache
python -m evals.semantic_retrieval_eval --frozen
```

Use a disposable temporary directory for outputs and compare the hashes
with the freeze record. Review the source worksheets below before reading
the candidate results. The last command repeats the ranked retrieval gate.
All Python commands run offline. The synthetic evaluation exits zero on
software agreement and still reports independent validation as blocked.
A missing tool, file or comparison fails the run. Review any change to
sources, answers, sample counts, exclusions or tolerances before updating
[manifest.json](manifest.json) and its SHA-256 in the test. The tests never
rewrite the expected answers.

## One GRCh37 benchmark interval

[Genome in a Bottle on AWS](https://registry.opendata.aws/giab/) was accessed
on 2026-12-17. NIST's registry entry allows unrestricted use. The project
[describes the public reference materials](https://www.nist.gov/programs-projects/genome-bottle).
The chromosome 1 bases are from the Genome Reference Consortium via
[UCSC hg19](https://genome.ucsc.edu/goldenPath/credits) under the
[UCSC sequence data terms](https://genome.ucsc.edu/conditions.html).

The manifest lists two GIAB source files and one UCSC query. To verify the
slice independently, request bytes 0 through `prefix_bytes - 1` from each
GIAB URL and verify `prefix_sha256`. The MD5 values are upstream metadata
for the complete objects. Stop reading the BGZF stream after the first
record beyond this window, before the incomplete final block of the prefix.

* Take **every** HG002 record on chromosome 1 from 1,663,396 through
  1,667,371 inclusive. All 24 pass. Write CHROM, POS, ID, REF, ALT and
  sample GT, DP, GQ as tab-separated columns to obtain `truth.tsv`. These
  are source calls, independent of the application. The local annotation
  cache contains the same sites with nonmissing IDs and no genotypes.
* For `hg002.vcf.in`, prefix the chromosome with `chr`, remove IDs, INFO
  and all other sample fields and keep QUAL and FILTER. Move the insertion
  at 1,664,273 one base right. T → TATCG followed by A and T followed
  by A → ATCGA give the same alternate sequence TATCGA. A failure to
  normalize loses this match. The unannotated multiallelic 1/2 at 1,666,447
  must produce two records, one copy of each ALT, retaining the original
  allele order as 1/0 and 0/1.
* From the UCSC response take the uppercase `dna` string, check its hash
  without a newline, then slice `[13395:17371]` and wrap at 80 columns
  to reproduce `hg19.txt`. Leading Ns in the temporary FASTA preserve
  GRCh37 coordinates.
* The four complete GIAB high-confidence BED intervals in this window
  become `callable`. In `mask.bed` the three intervening gaps explicitly
  become `no_coverage`. This is a conservative test mask. An excluded
  GIAB base provides no benchmark answer and might still have reads.
  The tests check both sides of each interior boundary and two further
  absent loci. Seven must yield a reference call and seven must abstain.

The worksheet uses A/G sites 1,665,613 (observed), 1,665,632 (callable) and
1,665,659 (in a gap). Its synthetic additive weights and frequencies follow
[milestone 3](../../../specs/plans/test-quality.plan.md). The second pass
marks the third interval callable in a disposable copy. This counterfactual
only tests the arithmetic and replacement of cached scores. All counts
must agree exactly, raw contributions and sums to six decimals and
reported coverage to four decimals.

## Synthetic cross-chromosome worksheet, version 1

[placement.json](placement.json) is a hand-counted control for
[PLACE](../../../specs/plans/release-readiness.plan.md#place-resolve-ambiguous-variant-locations).
The authors specified one fictional sample, its coordinates, alleles, rsIDs and
depths for this test. GRCh37 labels exercise the upload contract. These bases
and placements make no claim about the reference sequence or dbSNP. The
GIAB benchmark and its counts above remain confined to chromosome 1.
The manifest pins the worksheet, [VCF](placement.vcf.in) and [BED](placement.bed).

To reproduce the answers before running the tests, read all three VCF rows.
Both PASS calls have G>T at position 103. Chromosome 1 carries one copy and
chromosome 2 carries two. Exclude only the LowQual call at chromosome 2
position 107 from the PASS store. Retain it in the raw input so it blocks
reference inference. Include every query in the worksheet.

* BED starts are zero-based. The first chromosome 2 interval covers bases
  99 through 101 inclusive at depth 9. Depth 10 is the minimum for a
  reference call. Bases 102 and 104 meet it on either side of the observed
  call. Base 105 falls in a gap. Bases 106 and 108 flank the failed call
  in a depth-31 interval. Depths 0, 1 and 10 cover one base each. Positions
  98 and 112 are outside the track. Expect five references and eight
  abstentions over 13 boundary queries, checking each depth where reported.
* For each fictional rsID, use reference G and the stated ALT at every listed
  site. Try every distinct ordering of the source rows. rs901 has one
  placement after removing aliases and duplicates. rs902 through rs906
  each require a coordinate lookup hint. A second site that is callable,
  shallow, missing, filtered or occupied by a different ALT still counts.
  rs907 must return both compatible observed calls exactly once. Count
  seven decisions (two matches and five abstentions) regardless of how
  many row orders are checked.

## Synthetic clinical and PGx controls

These four separate VCFs contain no benchmark genotypes. The clinical
catalog uses a minimal synthetic pathogenic record and inheritance row.
The following published rules determine the expected answers independently
of both the checked-in panel and the callers.

* [ClinVar RCV000308358.6](https://www.ncbi.nlm.nih.gov/clinvar/RCV000308358.6/)
  locates HFE C282Y at GRCh37 chr6:26093141 G>A.
  [ACMG SF v3.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12318660/)
  lists C282Y homozygotes. One copy produces a finding outside that rule.
  Two copies meet it.
* [PharmVar GeneFocus](https://pmc.ncbi.nlm.nih.gov/articles/PMC9399309/)
  and the [2023 consensus](https://pmc.ncbi.nlm.nih.gov/articles/PMC10565868/)
  identify CYP3A5 rs776746 at GRCh37 chr7:99270539. The reference C
  corresponds to `*3` and T to `*1` with all other panel sites reference.
  The [CPIC 2015 table](https://pmc.ncbi.nlm.nih.gov/articles/PMC4481158/)
  maps `*3/*3` to poor and `*1/*3` to intermediate metabolism.
  Check the first pair with a direct `0/0` row and separately with only
  supplied callable coverage at rs776746. Both accompany one HFE copy.
  Only the direct row measures that genotype. The intermediate case has
  a direct heterozygote and two HFE copies.
* In the fourth case, equally supported incompatible genotypes at each
  site preclude resolution. The clinical response must say so. PGx must
  leave the site and phenotype undetermined.

These are software checks. They do not validate clinical use.

## Frozen literature mirror

All thirteen titles, abstracts and IDs are fictional. The TSV supplies
cache status as well as text and MeSH terms. Rebuilding the two SQLite
indexes on each run keeps the corpus fixed across SQLite versions.
The four preselected queries are in
[the evaluation](../../../evals/semantic_retrieval_eval.py).

| Query | Required PMIDs in the first ten | Route |
|---|---|---|
| oxytocin | 91000001 through 91000010 | Text, tied BM25 and year, ascending PMID |
| empathy | 91000001 | MeSH only |
| heart attack | 91000013 | Lay wording in the title |
| Myocardial Infarction | 91000012 and 91000013 | MeSH reformulation |

91000011 matches three queries but lacks cached full text. It must stay
absent. The two five-hit pages at offsets 0 and 5 must equal the ten-hit
response in order, without abstracts, duplicates, truncation or changed
totals.

## Ancestry model or panel changes

For every candidate, compare the scorer with the six frozen prototype cases
in [finer_ancestry_parity.json](../finer_ancestry_parity.json). The file
records the source hash for [prototype_panel.py](../../../specs/finer-ancestry/prototype_panel.py).
The small study test uses 24 held-out synthetic calls. One intentionally
mislabelled sample and one mixture give 22 correct placements, one
incorrect placement and one abstention. FIN has 2 correct out of 3 placed.
It must still receive its own accuracy and Wilson interval under D37.
The test repeats all 18 dropout conditions twice with the study seed.

Also run the full study when the ancestry model or reference panel changes.
At freeze compare the runtime scorer and placement rules, builder, study
and panel inputs with the reference revision. Check the SHA-256 of any
separately supplied panel against its reviewed copy. An unchanged Git tree
alone cannot verify an external database. If a change requires the study
and any inputs are unavailable, leave that comparison open and list what
is missing. The six cases and small study cannot establish full-panel accuracy.

For the full check, record SHA-256 hashes of all inputs before running.

* `EXTRACT` is the [builder](../../../build_finer_ancestry.py) work directory
  for 1000 Genomes Phase 3 (20130502, GRCh37). Include `samples.txt` in
  extraction order, `shipped_panel.json`, and for each chromosome 1–22
  the corresponding `done.N.json`, `h0.N.npy`, `h1.N.npy`, `pos.N.npy` and
  `alleles.N.tsv`. The done files record the extraction settings, LD
  exclusions and hashes of each chromosome's data.
* `SAMPLE_PANEL` is `integrated_call_samples_v3.20130502.ALL.panel`
  for those 2,504 samples. `PANEL_DB` is the candidate panel database.
* `REVIEWED_RESULTS` is a separately reviewed baseline from the builder's
  `measure` stage for the same study design, with the shipped rule and
  dropout results. Keep it outside the candidate work directory.

The old
five-chromosome prototype in `specs/finer-ancestry/results.json` predates
the shipped rule and dropout study and cannot supply this baseline.

```sh
python -m evals.ancestry_parity --work "$EXTRACT" --sample-panel "$SAMPLE_PANEL" \
    --baseline "$REVIEWED_RESULTS" --db "$PANEL_DB"
```

This uses seed 20130502 to remeasure the five folds and three dropout schemes over six
fractions and 20 repetitions per cell. It checks group membership,
counts and abstentions exactly. Placement rates, accuracy and confidence
limits must agree at the displayed precision of 0.1 percentage point.
The runtime's structured fractions must match to four decimal places.
The study publishes aggregate rates for dropout and per-group counts
and confidence intervals for the complete panel. Its 2,504-sample
extraction and full baseline are external inputs.
