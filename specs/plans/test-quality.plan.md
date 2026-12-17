# Genoscope test plan for a 10/10 rating

**Status — proposed.** Baseline [`65cca69`](https://github.com/ZabelTech/genex/commit/65cca690317c224d21e44f91cec74ed6a999698d)
passed 1,725 discovered tests and nine standalone upload checks. The current
[CI workflow](../../.github/workflows/tests.yml) runs both on Python 3.12.

Award 10/10 when all five milestones below have reproducible evidence for the
same release candidate. The question is whether a plausible wrong result would
stop a release. Test count and line coverage alone cannot answer it. This rates
engineering assurance for a single-user research tool. It does not certify
clinical validity.

Land milestone 1 first. Milestones 2–4 can then proceed independently. Use
milestone 5 to make the proven checks mandatory. Each PR should link the
failure it reproduces, the smallest useful fixture and the command to rerun it.

## 1. Make a green run trustworthy

- [x] Keep the full-panel result and deterministic scan-count assertions in
  [test_finer_ancestry.py](../../tests/test_finer_ancestry.py) on every run.
  The five-second cold and warm limits now run nightly and on demand with
  `GENOSCOPE_CHECK_TIMING=1`. The cold call took 2.0 to 2.6 seconds in five
  solo runs on a development machine.
- [ ] Test the upload gate in this repository. `test_webapp_auth.py` left with
  the shared auth package, so nothing here checks that the assembled app rejects
  an anonymous upload. With authentication enabled, send `/upload` and `/mcp`
  absent, invalid and expired credentials. Require rejection, and require that a
  rejected upload creates neither a job nor files. Include a valid credential as
  a positive control.
- [ ] Keep both runners. The functions in [test_upload.py](../../tests/test_upload.py)
  are invisible to unittest discovery. Add one local and CI entry point that
  reports collected, passed, failed and skipped cases separately for each.
  Fail required CI on an empty suite, a skipped required test or an unexpected
  loss of collected test IDs. Review intentional removals in the same PR.
- [ ] Preflight `bcftools`, `samtools`, `bgzip` and `tabix`. Record versions,
  commit, dependency versions and random seeds. Use disposable data directories.
  Allow only loopback traffic during tests and supply local responses for NCBI.
- [ ] Collect Python branch coverage for both runners together. Inspect uncovered
  decisions in call resolution, publication, coverage and PRS cache invalidation
  first. For each changed decision there, exercise both outcomes or document why
  one cannot happen. Include child processes or flag them as unmeasured.

**Acceptance.** Demonstrate that hiding `bcftools`, omitting the upload runner
and skipping a required case each turn the check red. Bypassing the upload gate
must also turn it red. A clean checkout must pass without retries on CI and on a
development machine. Until the shared entry point lands, run both suites
from the repository root with the CI dependencies installed.

```sh
GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v &&
GENOSCOPE_USAGE_LOG=off GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py
```

## 2. Prove the tests catch the mistakes we care about

The 17 December 2026 trial caught the first five faults and the early return
in findings. Two further changes survived. Checking only the first two GQ
values produced a wrong call in two of six orders. Skipping schema validation
when a score cache existed returned 2.0 for an incompatible genome. The
refresh command already rejected that schema, but the reader needed its own
test. Keep adding cases when a plausible fault escapes.

- [x] Cover all six orders for both callers and test the public
  `polygenic_scores` response before and after removing the upload's GQ column.
- [x] Automate nine faults across seven risks in
  [check_candidate.py](../../tests/check_candidate.py). Run the clean controls
  first, then apply each change separately in a disposable copy. Reproduce
  a run from the repository root with `python -m tests.check_candidate`
  after setting `PYTHONHASHSEED` to the logged value.
- [ ] Run a mutation testing tool over
  [call_quality.py](../../mcp_server/call_quality.py), then the genotype
  resolution in [clinical.py](../../mcp_server/clinical.py) and
  [pgx.py](../../mcp_server/pgx.py), and the scoring functions in
  [tools.py](../../mcp_server/tools.py). This finds faults nobody thought to
  write a test for. For each survivor, add a minimal deterministic regression or
  record why the change cannot alter a result.

| Risk and existing tests | Behavior to protect | Deliberate fault the test must catch | Trial |
|---|---|---|---|
| Clinical and PGx conflicts, `test_review_clinical.py` | All six orders of three conflicting observations. Cover a unique PASS winner at both DP and GQ maxima, a tie, split maxima and missing quality. Check both tools. | Pick the first row on a tie or compute maximum GQ from only the first two rows. | Both caught |
| Split gVCF records, `test_review_ingest.py` and `test_review_clinical.py` | Normalize an actual multi-allelic indel. Change DP, GQ or FILTER individually on a reference observation and compare with the matching placeholder case. | Discard every reference placeholder. | Caught |
| Frequencies, `test_allele_frequencies.py` | Contrast zero with a missing population rate. Count the latter as `no_reference` and preserve a valid global rate. | Substitute zero for missing data. | Caught |
| LD grouping, `test_review_evidence.py` | Supply distinct maps for two populations, then remove the requested one. Expect ungrouped findings with a warning. | Silently use European LD blocks. | Caught |
| Maternal lineage, `test_lineage.py` | Remove the last weighted marker, then separately contradict coverage with support still present. Expect no label in the first case and capped confidence in the second. | Allow an unweighted marker to name a lineage. | Caught |
| Findings, [test_discover.py](../../tests/test_discover.py) | Keep a qualifying genoset while filtering out every individual hit by magnitude. Repeat with a site-specific filter that excludes genosets. | Return early when the single-variant result is empty. | Caught |
| Cached scoring, `test_review_prs.py` | Replace a same-size catalog, change coverage and supply an incompatible upload schema separately. Check freshness and the served result. | Bypass upload validation separately in `--if-stale` and when serving a cached score. | Both caught |

For example, take three conflicting PASS calls with (DP, GQ) pairs (40, 30),
(30, 50) and (20, 20). No row wins both measures. All orders must give an
undetermined call. Raising the first GQ to 50 must make the first observation
win in every order. This positive control catches an implementation that
always abstains.

**Acceptance.** Every listed fault must fail a relevant result assertion, and
every mutation survivor in the named code must have a regression or a recorded
reason. Import errors, timeouts and faults that no longer apply are failures of
the experiment.

## 3. Check results against independent evidence

- [ ] Add a small, redistributable GRCh37 reference subset with known genotypes
  and callable intervals. Pin source, release, checksums, expected loci, sample
  count, exclusions and licensing in a manifest under `tests/data/`. Include
  reference, alternate, multiallelic, indel and uncallable cases. Keep personal
  genomes, production credentials and private logs out of fixtures and CI.
- [ ] Feed raw input through annotation, SQLite publication and MCP. Compare
  allele states with the independent reference. Derive expected clinical and
  PGx interpretations separately from pinned rules, including a reference
  inversion and an undetermined case. Never generate expectations with the
  production caller.
- [ ] Hand-score a small polygenic risk model with signed weights, a reference
  effect allele and a missing site. Check both live and precomputed paths
  against the worksheet. Require exact variant counts and agreement at the
  six decimals returned by `polygenic_scores`. Avoid rounding ties.
- [ ] Extend [retrieval evaluation](../../evals/semantic_retrieval_eval.py)
  beyond candidate recall. On a frozen corpus, preselect required papers for
  synonym, MeSH and exact-term queries. Exercise `search_literature` with its
  cache and paging. Require each designated paper in the first ten hits and
  the same ordered IDs for two five-hit pages as for one ten-hit page, with
  no duplicates.
- [ ] On ancestry model or panel changes, rerun the held-out and dropout
  experiments in [the ancestry study](../../finer_ancestry_study.py). Compare
  per-group sample counts, placement rates, accuracy and confidence intervals
  with the shipped disclosures at published precision. Preserve
  [decision D37](../finer-ancestry/decisions.md) by checking faithful reporting
  without adding a minimum ancestry accuracy threshold.

**Acceptance.** Fail on missing fixtures, empty comparisons, unexpected
exclusions or any unexplained difference. Report denominators alongside
matches, mismatches and abstentions. Review changes to sources, expected
answers and tolerances explicitly before updating a baseline.

## 4. Exercise the service as a client

- [ ] Start the real app on loopback with authentication enabled, ephemeral
  test keys and synthetic data. Use an MCP client with redirects disabled.
  Initialize, list tools and call `query_variant` at both `/mcp` and `/mcp/`.
  Require identical typed results. Milestone 1 covers rejected credentials.
- [ ] Build the [image](../../Dockerfile) with the candidate SHA and a fresh
  disposable `/data` volume. Verify the non-root process and `/health` commit.
  Upload synthetic genome A, wait for publication with a bounded timeout,
  restart on the same volume and verify `/current` and an MCP query recover A.
- [ ] Start B with a distinct allele. Interrupt the worker before publication
  using a deterministic barrier. After restart the UI may show interrupted B
  while MCP must still serve A. Resubmit B, pause a summary after it reads A,
  publish B, then resume the summary. It must contain only A and the next
  request only B. In a separate case, reject an incompatible
  published database explicitly, without silently selecting an older genome.

**Acceptance.** Start each independent scenario with a fresh volume and
preserve it across restarts. Require zero MCP redirects, unauthorized reads,
mixed results or partial publications.
Use bounded waits on observed state and capture sanitized failure diagnostics.

## 5. Keep the evidence repeatable and affordable

Use two levels of checks. The table describes the target coverage.

| When | Required evidence |
|---|---|
| Every push and PR | Both runners, upload gate checks, small independent fixtures, deterministic permutations, coverage report and authenticated HTTP checks. |
| Nightly, on demand and before deployment (timing only nightly and on demand) | Candidate image and restart checks, the listed faults, mutation testing, varied test order and hash seeds, publication races, full reference comparisons, and the scale and timing checks. |

For the scale check, freeze a generated whole-genome-sized workload and runner
profile. Measure upload time, peak memory and query latency over the same
query set. Establish a baseline with five clean runs. Flag a median regression
over 20% for review and fail on timeouts, memory exhaustion or result changes.
The 20% threshold is an initial investigation trigger.

[The tests workflow](../../.github/workflows/tests.yml) calls
[Candidate checks](../../.github/workflows/candidate.yml) on every push to
`main`. This covers publication, genotype calling and scoring changes even
when a merge creates a new SHA or a previous run was cancelled. The candidate
job verifies the checkout SHA, logs the seed and fixture checksums, and runs
the publication cases and nine fault experiments. Extend this same workflow
as the remaining checks land. Keep machine-dependent timings on scheduled
and manual runs only.

[Deployment](../../.github/workflows/deploy.yml) requires a successful
`tests` push run on `main` and uses its exact head SHA. A green run on a PR,
another commit or a nightly schedule cannot satisfy this requirement.

**Acceptance.** Demonstrate that a failed candidate job blocks deployment even
after a successful nightly run. Require zero unexplained skips or retries.
Record the SHA, seed and fixture checksums for each result. Reopen the affected
milestone when a new defect escapes its checks.
