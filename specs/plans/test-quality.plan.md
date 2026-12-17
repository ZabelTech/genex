# Genoscope test plan for a 10/10 rating

**Status — in progress.** At [`904fb5b`](https://github.com/ZabelTech/genex/commit/904fb5b9b40d70bd3f69fad89061de1c6c5e5b8f),
1,727 discovered tests and nine standalone upload checks passed locally.
[CI](../../.github/workflows/tests.yml) runs both on Python 3.12. The counts
describe that revision. They cannot establish that the right cases ran.

Award 10/10 only when all five milestones have reproducible evidence for the
same commit, including a scheduled or manual timing run on that commit. A
successful deployment alone is insufficient. This rating covers engineering
assurance for a single-user research tool and makes no claim of clinical validity.

Finish milestone 1 next. Develop the remaining checks in milestones 2–4
independently and add them to the workflows in milestone 5 as they pass.
Each regression should include the failure, a minimal fixture and a rerun command.

## 1. Make a green run trustworthy

- [x] Keep the full-panel result and scan-count assertions in
  [test_finer_ancestry.py](../../tests/test_finer_ancestry.py) on every push and PR.
  Scheduled and manual runs also require a cold call and the fastest of three
  warm calls each to take less than five seconds on the synthetic panel.
- [ ] Exercise the assembled app with authentication required and redirects
  disabled. Use a valid multipart upload and a valid MCP initialization request
  so malformed input cannot explain rejection. Run the following cases with
  local test keys and a configured allowlist. For the expired token case,
  set expiry at least one minute in the past to exceed the clock tolerance.

  | Credentials | POST `/upload` | POST `/mcp` and `/mcp/` |
  |---|---|---|
  | Absent, invalid signature, or expired | 401 | 401 with a Bearer challenge |
  | Valid bearer for a subject outside the allowlist | 401 | 403 |
  | Valid bearer for an allowed subject | 202 and one job ID | Successful initialization |
  | Valid web session cookie only | 202 and one job ID | 401 with a Bearer challenge |

  Isolate cookies and MCP sessions between cases. A rejected upload must
  create no job, directory, file or worker submission. A rejected MCP request
  must never reach the transport. A redirect or server error fails the case.
- [ ] Add a single entry point for local runs and CI. Keep unittest discovery
  and the bare functions in [test_upload.py](../../tests/test_upload.py) in
  separate processes. Disable auth only for the standalone runner. Reject
  optimized Python because it removes the standalone assertions. Report
  collected IDs, passes, failures, errors and skips for each runner. Compare
  IDs against a reviewed inventory and require explicit updates for removals
  or renames. Fail on a missing runner, empty suite or skipped required case.
- [ ] Preflight `bcftools`, `samtools`, `bgzip` and `tabix`. Record tool and
  dependency versions, commit and seeds. Use disposable storage without a
  developer's `.env`, data paths or uploads. Allow only loopback traffic in
  tests and their child processes. Serve NCBI fixtures locally.
- [ ] Combine Python branch coverage for both runners. Exercise both outcomes
  of each changed decision in call resolution, publication, coverage and PRS
  cache invalidation or document why one is unreachable. Include child
  processes or flag them as unmeasured.

**Acceptance.** In separate runs hide `bcftools`, omit the upload runner,
skip a required test, replace a test while keeping the count constant, and
bypass each auth gate. Each change must turn the check red for the expected
reason. Require a clean run without retries on CI and a development machine.

Until the shared entry point lands, run both suites from a clean checkout
with the CI dependencies installed.

```sh
GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v &&
GENOSCOPE_USAGE_LOG=off GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py
```

## 2. Prove the tests catch wrong results

Two faults survived the original trials. Considering only the first two
genotype quality values gave a wrong call in two of six orders. Trusting
the score cache after dropping the upload's GQ column returned 2.0 for an
incompatible genome. The refresh command already rejected that schema.
The public reader needed its own test.

- [x] Exercise all six orders for both callers. For PASS observations with
  (DP, GQ) pairs (40, 30), (30, 50) and (20, 20), require an undetermined
  result. Raising the first GQ to 50 must make that observation win. Also
  check tied maxima and missing quality.
- [x] Change the catalog and the coverage track separately. Before rebuilding,
  require the public reader to return a `prs_precomputed` error. After rebuilding,
  require the new score. An incompatible upload must produce a `genome` error
  even when the catalog signature still matches.
- [x] Run nine deliberate faults across seven risks with
  [check_candidate.py](../../tests/check_candidate.py). Run the clean controls
  first, then apply one change at a time in a disposable copy. Require the
  designated assertion in the named test to fail. The runner's
  [own tests](../../tests/test_check_candidate.py) cover wrong assertions,
  surviving faults and failures during setup and cleanup.

| Risk | Observable result | Fault detected |
|---|---|---|
| Clinical and PGx conflicts | Both callers agree in every order. | Choose the first tied row or use only two GQ values. |
| Split gVCF records | Preserve both real indels after normalization. A reference placeholder with different DP, GQ or FILTER can still change a call. | Discard every reference placeholder. |
| Frequencies | Preserve a valid global rate and distinguish measured zero from `no_reference`. | Substitute zero for a missing population rate. |
| LD grouping | Use the requested map or leave findings ungrouped with a warning. | Always use European blocks. |
| Maternal lineage | Withhold a label without weighted support. Cap confidence when coverage contradicts support. | Let an unweighted marker name a lineage. |
| [Findings](../../tests/test_discover.py) | Keep a qualifying genoset when magnitude excludes all single-site hits. Exclude it under a site filter. | Return early when the single-site result is empty. |
| [Cached scoring](../../tests/test_review_prs.py) | Refuse an incompatible upload in the refresher and the public reader. | Bypass schema validation independently in `--if-stale` and the cached read. |

- [ ] Pin a mutation tool, version and operators. Start with
  [call_quality.py](../../mcp_server/call_quality.py), then
  [`_resolve_genotype`](../../mcp_server/clinical.py),
  [`resolve_site`](../../mcp_server/pgx.py) and the PRS functions
  `_effect_dosage`, `_split_dosage`, `_score_models` and `_prs_percentile`
  in [tools.py](../../mcp_server/tools.py). Record generated, detected,
  surviving, untested and invalid mutations per target. Investigate every
  survivor and every untested mutation. Add a deterministic regression or
  document why the change cannot affect a result.

**Acceptance.** Every deliberate fault must be detected and every mutation
target exercised. Fail the experiment on import errors, fixture failures,
timeouts, missing targets or unmatched source edits. When refactoring, review
the replacement and the expected assertion together. Preserve a minimal
counterexample whenever a new fault escapes.

## 3. Check results against independent evidence

- [ ] Version a redistributable GRCh37 subset with independently known calls
  and callable intervals. Pin source, release, checksums, license, loci, sample
  counts and exclusions in a manifest under `tests/data/`. Keep personal
  genomes, production credentials and private logs out of fixtures and CI.
- [ ] Pass raw input through annotation, SQLite publication and MCP. Compare
  normalized alleles and genotypes, including a multiallelic site and an
  indel. At absent loci distinguish `homozygous_reference` from `no_coverage`
  using the known intervals. Derive clinical and PGx expectations separately
  from pinned rules, including a reference inversion and an undetermined
  case. Never use the production caller to generate expected results.
- [ ] Compare the worksheet below with `_score_models`, the stored precompute
  and the public `polygenic_scores` result. The public tool only reads
  precomputed scores. Use three mapped A/G sites with reference A, additive
  weights and a measured coverage track.

  | Observation | Effect allele | Weight | Dosage | Contribution |
  |---|---|---:|---:|---:|
  | A/G call | G | 0.40 | 1 | 0.40 |
  | No row, callable | A | −0.10 | 2 | −0.20 |
  | No row, uncovered, G frequency 0.20 | G | 0.75 | 0.40 imputed | 0.30 |

  Require a raw score of 0.50, two variants used out of three and reported
  coverage of 0.6667. Leave the first two sites unchanged, mark the third
  callable and rebuild. Its dosage becomes zero, giving a score of 0.20,
  three variants used and full coverage. Compare counts exactly and raw
  scores rounded to six decimals.
- [ ] Extend the [retrieval evaluation](../../evals/semantic_retrieval_eval.py)
  with a frozen corpus, text and MeSH indexes, and a full-text manifest.
  Preselect required PMIDs for exact terms, MeSH-only hits and a synonym
  paired with its formal reformulation. Record which query must find each
  paper. Require the designated hits in the first ten results. Include a
  matching uncached paper that must stay absent from search.
- [ ] For paging, use at least ten eligible papers, a tied rank across the
  page boundary and `include_abstract=False`. Require two full five-hit
  pages at offsets 0 and 5 to match one ten-hit page in order, without
  duplicates, truncation or a change in `total_matches`.
- [ ] For ancestry model or panel changes, rerun held-out and dropout
  experiments in [the ancestry study](../../finer_ancestry_study.py).
  Compare per-group counts, placement rates, accuracy and confidence
  intervals at published precision. Preserve [D37](../finer-ancestry/decisions.md)
  by checking the figures shown for each placed group without reinstating
  an accuracy threshold for withholding results.

**Acceptance.** Fail on missing fixtures, empty comparisons, unexpected
exclusions or unexplained differences. Report denominators alongside
matches, mismatches and abstentions. Review changes to sources, expected
answers and tolerances before updating a baseline.

## 4. Exercise the service as a client

- [ ] Start the real app on loopback with ephemeral keys and synthetic data.
  Disable redirects. From a fresh MCP session at each of `/mcp` and `/mcp/`,
  initialize, list tools and call `query_variant`. Check the expected tool
  and the known genotype in both typed responses. Require identical results.
- [ ] Build the [image](../../Dockerfile) with `GIT_COMMIT_SHA` set to the
  candidate. Seed a fresh disposable `/data` volume before each independent
  scenario. Adapt the [ingest fixtures](../../tests/test_e2e_ingest.py) with
  `chr1,length=249250621` in the input and dbSNP headers for build detection.
  Seed indexed `GRCh37_chr.fa.gz`, `dbsnp_GRCh37_chr.vcf.gz` and
  `1000G_phase3_sites_GRCh37_chr.vcf.gz` under `/data/ref` to avoid a
  missing reference or a catalog download. Supply a local
  `/data/data/snpedia_rsid2pmid.sqlite` with no matches for the smoke test.
  Keep worker traffic local and clear `GENOME_DB` to test automatic selection.
- [ ] Verify non-root operation and both `commit` and `dbsnp_ready` at
  `/health`. Upload genome A and follow its job through `/status/{job_id}`.
  Check the publication stamp and the specific artifacts being tested.
  Optional enrichment can fail while the job still reports `done`. Declare
  expected skips per fixture, such as metadata when the local index gives
  zero PMIDs. Restart on the same volume and verify `/current` identifies A
  and an authenticated query returns A's allele.
- [ ] Upload B with a distinct allele. Stop the worker at a deterministic
  barrier before publication. After restart the UI may show interrupted B
  while MCP must serve A. Resubmit B, pause a summary after it reads A,
  publish B, then resume. Use two independent fields that differ between
  genomes to prove that the summary contains only A and the next request
  only B. In a separate case, publish A then B, remove a required column
  from B and require a genome error on an authenticated variant query.
  Returning A instead must fail the test.

**Acceptance.** Use bounded waits on observed state and capture sanitized
diagnostics. Require zero MCP redirects, unauthorized reads, mixed results
or partial publications.

## 5. Keep the evidence repeatable and affordable

| Trigger | Runs today | Remaining work |
|---|---|---|
| Every push and PR | Both Python runners | Milestone 1 safeguards, branch coverage, small independent fixtures and authenticated HTTP checks |
| Every push to `main`, nightly and on demand | Three publication tests and nine fault experiments with a recorded hash seed and shuffled controls | Image and restart checks, publication races, broader mutation testing, full reference comparisons and varied full-suite order |
| Nightly and on demand only | Five-second synthetic ancestry benchmark | Whole-genome workload and performance baseline |

[The tests workflow](../../.github/workflows/tests.yml) calls
[Candidate checks](../../.github/workflows/candidate.yml) on each push to
`main`. [Deployment](../../.github/workflows/deploy.yml) uses that push's
head SHA only after both jobs succeed. PRs and pushes to other branches
skip the candidate job. Nightly and manual runs cannot authorize deployment.
Run the candidate checks locally before merging changes to publication,
genotype calling or scoring. Keep machine-dependent timings in scheduled
and manual runs.

For the scale check, freeze the generated workload, runner profile and query
set. Establish a baseline with five clean runs. Compare medians of five
candidate runs for upload time, peak memory and query latency. Flag a
regression over 20% for review. Fail on timeouts, memory exhaustion or
result changes.

To reproduce the current candidate checks, use a clean checkout of the logged
SHA and the recorded seed. Substitute that seed for 37 below.

```sh
PYTHONHASHSEED=37 python -m tests.check_candidate
GENOSCOPE_CHECK_TIMING=1 python -m unittest tests.test_finer_ancestry.SizeAndSpeedTests.test_full_size_panel_returns_a_result_or_reason
```

**Acceptance.** Replace the deploy command with a harmless test stub. Verify
that a failed candidate job blocks release even after a successful nightly
run and that a successful main push passes its exact SHA to the stub. Require zero
unexplained skips or retries. Record the SHA, seed, fixture checksums and
rerun commands for each result. Reopen the affected milestone when a new
defect escapes its checks.
