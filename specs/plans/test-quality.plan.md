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
and skipping a required case each turn the check red. A clean checkout must pass
without retries. Until the shared entry point lands, reproduce today's baseline
from the repository root with the CI dependencies installed.

```sh
GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v &&
GENOSCOPE_USAGE_LOG=off GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py
```

## 2. Prove the tests catch the mistakes we care about

Extend the [existing regressions](../../tests/test_review_ingest.py). Keep a
small versioned list of deliberate, one-line faults. Apply each separately in
a disposable checkout, run its named test and restore the clean tree. Start
with the first row as a complete example before adding the others.

| Risk and existing tests | Cases to exercise | Deliberate fault the test must catch |
|---|---|---|
| Clinical and PGx conflicts, `test_review_clinical.py` | All six orders of three conflicting observations. Cover a unique PASS winner at both DP and GQ maxima, a tie, split maxima and missing quality. Check both tools. | Pick the first row on a tie. |
| Split gVCF records, `test_review_ingest.py` | Normalize an actual multi-allelic indel. Change DP, GQ or FILTER individually on a reference observation and compare with the matching placeholder case. | Discard every reference observation. |
| Frequencies, `test_allele_frequencies.py` | Contrast zero with a missing population rate. Count the latter as `no_reference` and preserve a valid global rate. | Substitute zero for missing data. |
| LD grouping, `test_review_evidence.py` | Supply distinct maps for two populations, then remove the requested one. Expect ungrouped findings with a warning. | Silently use European LD blocks. |
| Maternal lineage, `test_lineage.py` | Remove the last weighted marker, then separately contradict coverage with support still present. Expect no label in the first case and capped confidence in the second. | Allow an unweighted marker to name a lineage. |
| Findings, `test_e2e_ingest.py` | Keep a qualifying genoset while filtering out every individual hit by magnitude. Repeat with a site-specific filter that excludes genosets. | Return early when the single-variant result is empty. |
| Cached scoring, `test_review_prs.py` | Replace a same-size catalog, change coverage and supply an incompatible upload schema separately. Check freshness and the served result. | Serve a cached score before validating the upload. |

For example, take three conflicting PASS calls with (DP, GQ) pairs (40, 30),
(30, 50) and (20, 20). No row wins both measures. All orders must give an
undetermined call. Raising the first GQ to 50 must make the first observation
win in every order. This positive control catches an implementation that
always abstains.

**Acceptance.** Every listed fault must fail a relevant result assertion.
Import errors, timeouts and faults that no longer apply are failures of the
experiment. Record the test ID and observed difference for each. Save any new
counterexample as a minimal deterministic regression.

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
  Require identical typed results. Reject absent and expired credentials.
  An anonymous upload must create neither a job nor files.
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

| When | Required evidence |
|---|---|
| Every push and PR | Both runners, small independent fixtures, deterministic permutations, coverage report and authenticated HTTP checks. |
| Before deployment | Candidate image and restart checks plus the fault experiments. Run the larger reference and scale checks when their inputs or relevant code change. |
| Nightly and on demand | Vary test order and hash seeds, repeat publication races, run the full reference comparisons and track runtime and memory. |

For the scale check, freeze a generated whole-genome-sized workload and runner
profile. Measure upload time, peak memory and query latency over the same
query set. Establish a baseline with five clean runs. Flag a median regression
over 20% for review and fail on timeouts, memory exhaustion or result changes.
The 20% threshold is an initial investigation trigger.

Keep mandatory jobs inside [`tests`](../../.github/workflows/tests.yml) so
[deployment](../../.github/workflows/deploy.yml) waits for them. Use a separate
workflow name for scheduled runs. Reuse an expensive result only when its input,
code and environment hashes match. Missing evidence must block the gate.

**Acceptance.** Demonstrate ten consecutive clean runs of the fast suite and
publication races with distinct recorded seeds, zero unexplained skips and no
retries. Attach a sanitized report to the candidate with the SHA, fixture
hashes, commands, results, fault detections and benchmark deltas. A reviewer
must be able to reproduce a failure from that report. Reopen the affected
milestone when a new defect escapes its checks.
