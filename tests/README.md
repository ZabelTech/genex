# Running the required suites

Use Python 3.12 in a virtual environment with Git, bcftools, samtools, bgzip
and tabix installed. From the checkout root install the same application and
development requirements as CI.

```sh
python -m pip install -c constraints.txt -r requirements.txt -r requirements-dev.txt
python -m pip check
```

Run the required suites from the checkout root.

```sh
python -m tests.run_suite
python -m tests.run_suite --shuffle 37
```

The first command keeps discovery order and uses seed 37. The second sets
both the hash seed and the shuffle seed. It shuffles modules, classes and
methods while keeping shared fixtures together. For a CI reproduction,
check out the recorded commit, match the logged versions and use the exact
rerun command from `test-results/versions.json`.

Each runner gets a new directory containing only tracked working files.
Stage new tests, sources and fixtures before running. The runner excludes
`.env`, root data, references and uploads, resets the environment and
disables auth only for the standalone upload functions. The Python socket
guard also loads in children inheriting `PYTHONPATH`. Native programs and
processes that clear the environment need OS isolation for the same
guarantee. Use a loopback-only network namespace as in CI for that boundary.

Review collected IDs and outcomes in `test-results/{unittest,upload}.json`.
The reviewed inventory contains 2,250 unittest cases and 9 standalone
upload cases.
A skip, a missing result, a duplicate ID or a changed inventory fails the
run. When a change is intentional, collect both suites without running them,
review every added and removed line and commit the inventory with the tests.

```sh
python -m tests.run_suite --update-inventory
git diff -- tests/inventory.txt
```

`test-results/coverage.json` combines branch data from both processes and
Python children inheriting the startup environment. Terminated pool workers
and the SIGKILL journal test may not flush coverage. Inspect
`executed_branches` and `missing_branches` for changed decisions and record
a reason for any unreachable outcome. The focused command
`python -m unittest tests.test_run_suite` exercises the gate on disposable
fixtures, including an outcome only the Python child covers.

## Single-tab upload and cleanup

The separate [browser job](../.github/workflows/tests.yml) runs on pushes
and pull requests. It uses Node 26.15.0 to install the full Chrome for
Testing build and to check the page handlers. On a disposable Linux test
runner with the prerequisites above, install the browser before isolating
the tests. Use an unprivileged account and a clean checkout of the test
revision, without local data or service settings.

```sh
python -m pip install -c constraints.txt -r tests/requirements-browser.txt
python -m pip check
prefix=$(mktemp -d)
npm install --prefix "$prefix" --ignore-scripts --no-audit --no-fund playwright-core@1.59.1
core="$prefix/node_modules/playwright-core"
node "$core/cli.js" install --with-deps --no-shell chromium
browser=$(node -p 'require(process.argv[1]).chromium.executablePath()' "$core")
test -x "$browser"
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 \
  python -m tests.test_upload_browser --handlers
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 \
  python -m tests.browser_upload --browser "$browser" --browser-version Chrome/147.0.7727.15
```

Use on-disk scratch with enough free bytes and inodes for the
[upload reservation](../specs/plans/upload-capacity.md). This also applies
to the Python suites. When necessary, set `TMPDIR` to a private directory
on that filesystem for each runner.

The exercise checks the exact DevTools version before submitting two
synthetic subjects to a loopback backend. It verifies both summaries,
permissions, pending edits, retries, confirmation and the displayed
selection after cleanup failures and late replies. It forces individual
frequency and summary failures, skips, timeouts and unverified reloads. It disables the browser
sandbox inside this isolated runner and creates a temporary profile. Use
only disposable fixtures. A missing browser or a version mismatch fails
the job. The ordinary Python suites collect the page contract tests without
needing Node or a browser.

## Lint and type checks

After setup, run the same offline command as the required push and pull request job.

```sh
python -m tests.check_static_scope && python -m ruff check && python -m mypy
```

The [configuration](../pyproject.toml) discovers root Python files and
recursively checks the server, OAuth and liftover packages. The static scope
check compares tracked and on-disk files with the default Ruff and mypy
targets, currently 91 Python files and 4 stubs. Ruff runs Pyflakes,
flake8-bugbear and McCabe (`F`, `B`, `C901`, maximum complexity 20).
The scope check audits seven registration imports and two `B010` SDK hooks
by file, rule and symbol. Mypy requires typed definitions and checks bodies.
The offline [import boundary tests](test_import_boundaries.py) exercise
29 auto-discovered root builders and 44 helper modules in fresh processes.

## Focused checks

Run each command individually from the root of a prepared, clean checkout
using the environment and native tools above. Keep the runner quiet and run
other suites separately. The target is under 60 seconds per command. Use a
shell without genome, catalog or service overrides. Transport tests need
loopback. Set up the Python offline guard and disable usage logging for the
synthetic fixtures below.

```sh
export PYTHONPATH="$PWD/tests/isolated:$PWD" GENOSCOPE_USAGE_LOG=off PYTHONHASHSEED=37
```

| Area | Regression exercised | Cases |
| --- | --- | ---: |
| [Assembly](#assembly) | Reject a marked wrong-build database and a PASS REF mismatch without changing selection. | 2 |
| [Coverage recovery](#coverage-recovery) | Refuse historical contradictions, lost intervals and incomplete restores. Check legacy upgrades, backups and rollback. | 14 |
| [IDs](#ids) | Keep legacy and wrong-site submitted IDs out of verified lookup, summaries and outbound enrichment. | 10 |
| [Score eligibility](#score-eligibility) | Compare 89, 90 and 91 supported sites out of 100 published, check the cutoff in client descriptions, exercise both transports and reject stale or partial caches. | 9 |
| [Paging](#paging) | Reject replay after a new score revision with identical scores, check mid-request source changes, and exercise both transports. | 12 |
| [Host guidance](#host-guidance) | Check initialization, prompts, skill and README, including shallow coverage and medication guidance in a prompt-only client. | 10 |

The [decision map](../docs/architecture.md#decision-map) links to the owners
and explains the expected migration and cache changes.

### Assembly

```sh
python -m unittest -v \
  tests.test_active_publication.ActivePublicationTests.test_bad_build_rejected_before_publication_or_legacy_adoption \
  tests.test_reference_bundle.ReferenceBundleTests.test_pass_reference_mismatch_keeps_prior_publication
```

### Coverage recovery

```sh
python -m unittest -v tests.test_coverage_recovery
```

To create an independent pre-upgrade input, run the current generator
with the **old** imports in a disposable, loopback-only checkout. The
destination must be new. This creates a synthetic bad job with cached
scores and a healthy trackless neighbor. Preserve the original and make
copies for [recovery and rollback](../DEPLOY.md#1-freeze-and-inventory).

```sh
candidate=$PWD
scratch=$(mktemp -d)
mkdir "$scratch/old"
git archive a55072c1d66e4bfdfee66df83fff086ae36ceb49 | tar -xf - -C "$scratch/old"
(
  cd "$scratch/old"
  PYTHONPATH="$PWD/tests/isolated:$PWD" GENOSCOPE_REQUIRE_AUTH=0 \
    python -B "$candidate/tests/test_coverage_recovery.py" "$scratch/volume"
)
```

### IDs

```sh
python -m unittest -v tests.test_variant_identity \
  tests.test_reference_bundle.ReferenceBundleTests.test_wrong_site_submitted_id_cannot_be_a_public_match \
  tests.test_reference_bundle.ReferenceBundleTests.test_submitted_id_cannot_start_remote_enrichment
```

### Score eligibility

Start at [`test_published_denominator_applies_before_filtering_collapse_and_summary`](test_score_evidence.py#L155)
for a mixed-support fixture and independent expected counts and ranks.
If the approved 90% policy changes, revisit the hand-calculated expectations
just below, at and above the cutoff in that fixture and in
[`test_rank_gate_uses_unrounded_published_fraction_before_filtering`](test_decisions.py#L292).
Recheck the [mixed-score control](test_decisions.py#L278), where an assumed
site changes the raw sum but adds no support. Keep the expected boundaries
and ranks independent of the production constant. Update the agreed
[scoring specification](../specs/implemented/prs-scoring.spec.md#design) and
[MCP contract](../specs/mcp.spec.md#8-tools-in-scope--local-data-only) for the
intentional change. The [description test](test_steering_text.py#L289) tries a
different value in a fresh interpreter to check both tool descriptions
and the schema text.

```sh
python -m unittest -v tests.test_score_evidence tests.test_prs_store.PrsPrecomputeFreshnessTests \
  tests.test_steering_text.ToolContractTests.test_percentile_descriptions_match_support_gate
```

For tail decisions, change [`TAIL_PERCENT`](../mcp_server/score_stability.py#L8)
and check [both boundaries](test_check_candidate.py#L37) and the independent
[completion oracle](test_score_stability.py). A raw rank can remain visible
when selection is unsafe. For PGx provenance wording start with
[`SiteCounts.supplied_note`](../mcp_server/pgx_evidence.py#L44).
Check the [decision record](../specs/plans/evidence-policy.md) before
changing either rule. Keep independent labels and synthetic controls
separate under the [evaluation protocol](../specs/plans/evidence-evaluation.md).

```sh
python -m unittest -v tests.test_check_candidate tests.test_score_stability
python -m unittest -v tests.test_pharmacogenomics.NonWgsTests tests.test_pgx_boundaries
python -m unittest -v tests.test_evidence_evaluation tests.test_client_privacy
```

### Paging

Start at [`test_new_revision_invalidates_identical_scores`](test_pagination.py#L136)
for an equal-count refresh with a stable catalog. It replays successfully
before the rebuild and requires `invalid_continuation` afterward.

```sh
python -m unittest -v tests.test_pagination tests.test_publication_sessions.SessionTransportTests
```

### Host guidance

```sh
python -m unittest -v tests.test_steering_text.HostGuidanceTests
```

### Broader regression groups

Run `python -m unittest -v` followed by the module or class names below.
The upload group includes a POSIX process-group test.

```sh
python -m unittest -v tests.test_decisions tests.test_review_clinical
```

| Change | Starting points | Modules and classes to run | Cases |
|---|---|---|---:|
| Resolving contradictory observations | `mcp_server/genotypes.py`, `mcp_server/lineage.py`, `mcp_server/call_quality.py`, `mcp_server/clinical.py`, `mcp_server/pgx.py`, `mcp_server/pgx_evidence.py` | `tests.test_decisions` `tests.test_review_clinical` `tests.test_review_loci` `tests.test_lineage` | 201 |
| Loci and coverage provenance | `mcp_server/variant_lookup.py`, `mcp_server/genome_context.py`, `mcp_server/trait_panel.py`, `mcp_server/ancestry.py`, `mcp_server/ancestry_inference.py`, `mcp_server/genotype_calls.py`, `mcp_server/coordinates.py`, `mcp_server/genotypes.py`, `mcp_server/loci.py`, `mcp_server/coverage.py`, `mcp_server/finer_ancestry.py`, `build_callable_regions.py`, `estimate_callable_regions.py` | `tests.test_coordinates` `tests.test_ancestry_parity` `tests.test_genotype_calls` `tests.test_call_validation` `tests.test_locus_decisions` `tests.test_coverage_decisions` `tests.test_review_coverage` | 55 |
| PRS scoring or cache validity | `mcp_server/trait_rules.py`, `mcp_server/scoring.py`, `mcp_server/score_stability.py`, `mcp_server/prs_store.py`, `build_prs_precomputed.py`, `mcp_server/prs_lock.py`, `build_prs_distributions.py`, `mcp_server/prs_refresh.py`, `mcp_server/polygenic_scores.py` | `tests.test_decisions.ScoreTests` `tests.test_decisions.SplitTests` `tests.test_prs_store` `tests.test_review_prs` `tests.test_independent_evidence` `tests.test_prs_lock` `tests.test_prs.PrsAutoRefreshTests` `tests.test_score_stability` | 102 |
| Summary reads or pagination | `mcp_server/findings.py`, `mcp_server/finding_evidence.py`, `mcp_server/rarity.py`, `mcp_server/summary_checks.py`, `mcp_server/availability.py`, `mcp_server/variant_stats.py`, `mcp_server/sqlite_checks.py`, `build_genome_summary.py`, `mcp_server/genome_summary.py`, `mcp_server/tool_guard.py`, `mcp_server/pagination.py`, `mcp_server/resources.py` | `tests.test_review_ingest.IngestReview.test_summary_cannot_mix_genomes_during_publication` `tests.test_review_evidence` `tests.test_tool_guard` `tests.test_pagination` `tests.test_variant_stats` `tests.test_summary_hooks` `tests.test_api_upgrades` `tests.test_sqlite_checks` | 208 |
| Upload state or startup | `webapp.py`, `upload_jobs.py`, `mcp_server/admission.py`, `mcp_server/publication.py`, `mcp_server/config.py`, `mcp_server/artifacts.py`, `sqlite_export.py` | `tests.test_active_publication` `tests.test_review_ingest` `tests.test_publication_decisions` `tests.test_prepare_catalogs` `tests.test_allele_frequencies.WiringTests` `tests.test_reference_bundle` `tests.test_optional_outputs` `tests.test_sqlite_download` `tests.test_enrichment_policy` `tests.test_migration` `tests.test_admission` `tests.test_writer_lifetime` | 169 |
| Public MCP surface | `mcp_server/discovery.py`, `mcp_server/discovery_ranking.py`, `mcp_server/literature.py`, `mcp_server/retrieval.py`, `mcp_server/server.py`, `mcp_server/app.py` and registrations in `mcp_server/resources.py` and `mcp_server/tools.py` | `tests.test_discover` `tests.test_retrieval` `tests.test_service_auth` `tests.test_publication_sessions` `tests.test_steering_text` `tests.test_import_boundaries` `tests.test_interface_contract` | 193 |
| Held releases and measurements | `tests/check_image.py`, `tests/check_release.py`, `tests/rehearse_migration.py`, `tests/check_prs_scale.py`, `tests/check_scale.py` and `tests/check_scale_gate.py` | `tests.test_release` `tests.test_release_smoke` `tests.test_check_image` `tests.test_migration` `tests.test_prs_scale` `tests.test_scale_gate` | 51 |

Counts refer to the reviewed IDs in [inventory.txt](inventory.txt).
For the carried-citation and rank-key rules, run the focused cases directly.

```sh
python -m unittest -v \
  tests.test_review_evidence.EvidenceReview.test_keyword_mesh_only_match_requires_a_carried_citation \
  tests.test_discover.PureHelperTests.test_lens_keys_distinguish_magnitude_grade_and_id_ties
python -m unittest -v tests.test_claim_evidence tests.test_claim_evidence_review
```

Run `python -m unittest -v tests.test_usage tests.test_auth_wiring tests.test_release`
for access expiry, refresh, event privacy and stale releases. The enrichment
matrix in `tests.test_enrichment_policy` launches worker children and records
attempted destinations. It uses stubbed responses and a second run with
requests blocked. No external account or catalog is required.

The [operator rehearsal](../DEPLOY.md#deploying-the-current-upload-format)
runs separately from the offline suite. It compares copies of a disposable
synthetic volume and leaves the rollback pair available for another run.
Keep the original image paired with its own data. Never exercise an old
selector against a mixed installation.

For changes to interpretation or availability, record the old failure,
the input that exposed it and the expected public result in the regression.
For a pure move, compare before and after results on the same fixtures and
update the table's starting points in the commit that moves the rule.

Run `python -m tests.run_suite` for the standalone functions in
`tests/test_upload.py`. The runner launches them in a separate process with
auth disabled and checks their reviewed IDs and outcomes alongside unittest
discovery. For the container restart and recovery probes, commit the files
under test and run `python -m tests.check_image` with Docker as described
below. The probe scripts and build context both come from Git HEAD.

## Comparing public interfaces

Use two clean checkouts and the same pinned test environment. Set `BEFORE`
and `AFTER` to their absolute paths. Run the same script against each
checkout, including when the older revision predates the script.

```sh
out=$(mktemp -d)
script="$AFTER/tests/interface_contract.py"
(cd "$BEFORE" && python "$script" capture "$out/before")
(cd "$AFTER" && python "$script" capture "$out/after")
python "$script" compare "$out/before" "$out/after"
```

The captures use synthetic metadata, both refresh outcomes and fresh stdio
and mounted HTTP processes. Review each reported field, including list order,
schema defaults and both representations of tool results. Keep reviewed
captures separate from the candidate. To isolate a package change, first
compare the same checkout under each environment.

## Updating dependencies and release inputs

Generate a proposed `constraints.txt` with Python 3.12 on Linux. Keep direct
requirements in `requirements.txt` and development tools in
`requirements-dev.txt`. Keep the OAuth source commit in `requirements.txt`.
The constraints lock the versions selected from those requirements for both
the CI runner and the Python 3.12 slim image.

```bash
set -euo pipefail
mkdir -p test-results
work=$(mktemp -d test-results/dependencies.XXXXXX)
python3.12 -m venv "$work/resolve" "$work/runtime" "$work/test" "$work/conflict"
"$work/resolve/bin/python" -m pip install -r requirements.txt -r requirements-dev.txt
"$work/resolve/bin/python" -m pip check
{
    echo '# Python 3.12 on Linux. Update procedure in tests/README.md.'
    echo '# The OAuth source commit is in requirements.txt.'
    "$work/resolve/bin/python" -m pip list --exclude pip --format=freeze | LC_ALL=C sort -f
} > "$work/constraints.txt"
diff -u constraints.txt "$work/constraints.txt" || test "$?" -eq 1
```

Review the changed versions and upstream releases, then copy the proposed
file to `constraints.txt`. From the same shell, check the solution in two
fresh environments and compare all installed runtime package versions.

```bash
"$work/runtime/bin/python" -m pip install -c constraints.txt -r requirements.txt
"$work/test/bin/python" -m pip install -c constraints.txt -r requirements.txt -r requirements-dev.txt
for target in runtime test; do
    "$work/$target/bin/python" -m pip check
    "$work/$target/bin/python" -m pip list --exclude pip --format=freeze |
        LC_ALL=C sort > "$work/$target.txt"
done
LC_ALL=C comm -23 "$work/runtime.txt" "$work/test.txt" > "$work/differences.txt"
cat "$work/differences.txt"
test ! -s "$work/differences.txt"

sed 's/^fastapi==.*/fastapi==0.114.2/' constraints.txt > "$work/conflict.txt"
if "$work/conflict/bin/python" -m pip install -c "$work/conflict.txt" -r requirements.txt \
        > "$work/conflict.log" 2>&1; then
    echo 'Expected the conflicting FastAPI constraint to fail' >&2
    exit 1
fi
grep -F '(constraint) fastapi==0.114.2' "$work/conflict.log"

"$work/test/bin/python" -m unittest -v tests.test_independent_evidence \
    tests.test_ancestry_parity tests.test_release
```

After committing, run `"$work/test/bin/python" -m tests.check_image`. It
builds the candidate at HEAD, imports `tests.service_client` using only the
image dependencies and compares the image packages with the test environment.
The Python package inventory is saved to `test-results/image-runtime.json` before the
publication and restart probes. Keep the prior dependency inputs in Git so
the previous commit can be rebuilt or the dependency change reverted.

[Deploy](../.github/workflows/deploy.yml) stops even a successful current
main push before any provider action. Run `tests.test_release` and
`tests.test_release_smoke` after changing the hold or private readiness.
The [offline drill](../DEPLOY.md#collect-offline-drill-and-measurement-receipts)
requires a retained image and protected receipts. A successful local
comparison leaves provider verification and operator approval open.

## Candidate checks

Use a clean checkout with Docker and the same dependencies as the required
suite. For complete network isolation on Linux, prefix each Python command
except the Docker check with `tests/offline.sh`. This uses sudo to create
a network namespace with only loopback, then restores the invoking user.
Docker needs network access to build the image. The test containers run
with `--network=none` and fresh volumes.

```sh
PYTHONHASHSEED=37 python -m tests.check_candidate
PYTHONHASHSEED=37 python -m tests.check_mutations
python -m tests.run_suite --shuffle 37
python -m tests.check_image
```

Substitute the candidate job's seed for 37. The first command requires
the named assertion to fail for each of the 18 deliberate faults, including
the retraction filter in `finding_evidence.pmid_findings` and the clump lead
in `discovery_ranking.rank_genotypes`. The second runs
the in-repository mutation tool v1 on CPython 3.12. It negates equality
and membership comparisons, toggles inclusive bounds and replaces score
multiplication with addition. The reviewed
[operator and expression inventory](data/interface/mutations.tsv) contains
102 cases, including repeated sites. The expected report is 99 detected and
3 equivalent (one clinical and two PGx). Check both edges of the shared
tail rule, dosage stability, PGx counts, and the percentile window and
tolerance helpers. The zero ratio guard has its own assertion that
nonpositive weights are unusable without taking their logarithms.
Review the explanations in [check_mutations.py](check_mutations.py) when
changing these functions. Invalid, unexecuted and unexplained changes fail
the check. By default the image check builds Git HEAD, verifies the
commit through the running service and removes its test tag on exit. For
release verification, run `python -m tests.check_image --image-id "$image_id"`
with the retained image's full local `sha256:` ID. The checker verifies the
configured commit against Git HEAD and runs the same package and service
checks, including `/health`, on fresh volumes. It leaves the image available
for the migration rehearsal.

The suite includes the [independent comparisons](data/evidence/README.md).
For a model or panel change, also follow the full ancestry instructions
there. The 24-sample synthetic experiment only checks the study machinery
and published reporting rules.

One defensive outcome in the changed genoset code is unreachable from
a real upload. In `findings.genoset_findings`, a row from
`genotype_calls.resolved_genotypes`
always yields exactly two alleles. `loci._one_call` has already rejected
unparseable and non-diploid calls with the same decoder. Check the
resolver's rejection paths in [test_locus_decisions.py](test_locus_decisions.py)
and [test_review_loci.py](test_review_loci.py).

## Scheduled and manual performance checks

Run SCALE from a clean checkout of the frozen candidate with both comparison
commits available locally. Use Ubuntu 24.04, Python 3.12 and the same pinned
Python and native tool versions throughout. Reserve a dedicated runner or
wait for VERIFY and DRILL to finish on a shared host. Use the same two CPUs
for both comparisons. The commands below use the first two available CPUs.

```bash
set -o pipefail
mkdir -p test-results/scale
scale_cpus=$(python -c 'import os; print(",".join(map(str, sorted(os.sched_getaffinity(0))[:2])))')
```

Run the synthetic ancestry timing check. The limit is five seconds for each
of the cold call and the fastest of three warm calls.

```sh
taskset -c "$scale_cpus" tests/offline.sh env GENOSCOPE_CHECK_TIMING=1 PYTHONHASHSEED=37 \
  python -m unittest -v tests.test_finer_ancestry.SizeAndSpeedTests.test_full_size_panel_returns_a_result_or_reason \
  2>&1 | tee test-results/scale/ancestry.log
```

Run each upload comparison as a separate command. The first uses the
scheduled job's default baseline, `7dda8acef33527ac997a03a8239eba7dea2f1887`.
Run the second comparison outside the scheduled job's time budget.

```sh
taskset -c "$scale_cpus" tests/offline.sh python -m tests.check_scale \
  2>&1 | tee test-results/scale/7dda8ac.log
taskset -c "$scale_cpus" tests/offline.sh python -m tests.check_scale \
  --baseline 12ce32d1d9d02051c576012bdd353cfd964ad151 \
  2>&1 | tee test-results/scale/12ce32d.log
```

Each comparison alternates five baseline and candidate pairs using the
candidate's runner, fresh Git archives, hash seed 37 and the same fixture
files. The generator creates four million synthetic A>G rows across 22
autosomes with one catalog rsID per chromosome. Compare the logged SHA-256
checksums for the VCF, reference files and local catalog inputs across runs.
Each trial submits an authenticated multipart upload through FastAPI's
in-process test client. Both historical and current upload paths must
publish and select the new database, write the expected row and rsID counts,
and report the expected outcomes for their declared phase layout.
Historical runs expose nine live rows and none on restart. The current
layout includes allele frequency and genome summary in its eleven rows. The trial checks
66 typed `query_variant` results at the first, second and final site on each
chromosome. Connected MCP sessions are covered by VERIFY.

The current fixture pads chr1 to its GRCh37 reference length for preflight.
Use fresh pairs for both baselines so every revision gets that fixture. The
candidate's upload includes durable selection work. With an empty local PMID
index, the historical revisions start the metadata and full-text scripts to
record skips. The candidate records those skips within the worker.

The report compares the median of five trial values for each revision.

- `upload_s` measures elapsed seconds from the multipart POST to the first
  observation of the terminal job after publication. The runner polls the
  internal job registry every 50 ms.
- `query_s` is the median of the 66 direct, awaited tool calls in a trial.
  It includes genome selection, lookup and tool-level response checks, such
  as measuring the serialized result to enforce the size limit. MCP wire
  encoding and transport are outside the timed interval.
- `peak_kib` is the largest individual process peak RSS in KiB through the
  trial, using Linux `ru_maxrss` for the worker and reaped children.

Keep the raw trial logs and dependency versions with the frozen SHA.
Recompute the reported medians and investigate each warning over 20% slower
or larger. An incorrect result, failed phase, process failure or 25-minute
trial timeout fails the comparison. Record the failed pair and any timeout.
For a rehearsal, append `--variants 2200` to each upload command and use
separate logs. The row count changes while the same checks and number of pairs
apply.

### Score-enabled upload benchmark

Run on an isolated Linux runner with the prepared test environment, two
available CPUs, a systemd user bus with cgroup v2 memory accounting, and
scratch space on disk. Set `PRS_SCRATCH` to an absolute path on that disk.
The benchmark starts a fresh unit per trial with an 8 GiB hard memory cap
and no swap, and checks a 6 GiB peak budget.

Rehearse the checkout at HEAD with a 2,200-row synthetic upload.

```bash
set -o pipefail
mkdir -p test-results/scale
python -m tests.check_prs_scale --scratch "$PRS_SCRATCH" --baseline HEAD --case smoke \
  | tee test-results/scale/prs-smoke.jsonl
```

For LOAD use the [collection commands](../DEPLOY.md#collect-offline-drill-and-measurement-receipts)
from a clean checkout at F. Pin each `--prepare` file before timing.
Keep raw JSON Lines and runner receipts separately. Use five matched
pairs per row in this table.

| Profile | Historical SHA | Synthetic shape at four million variants |
| --- | --- | --- |
| `4m` | `65d5c7f9f3b45e3678af89d946da6cb104056c70` | 2,697 scores, 22 intervals |
| `4m-fragmented` | `a55072c1d66e4bfdfee66df83fff086ae36ceb49` | Same scored truth, 250,030 intervals |
| `4m-model-mix` | `a55072c1d66e4bfdfee66df83fff086ae36ceb49` | Signed supplemental models with 32, 256 or 4,096 terms, EUR and AFR panels |

Both archive layouts use scoring and panel version 4. The old 19-column
cache uses coverage epoch 2. Current code uses 20 columns, coverage epoch 5
and origin checks. The revision selects the expected layout even when
HEAD occupies the baseline slot. A version mismatch stops the comparison.

Validate each report with `python -m tests.check_scale_gate REPORT --expect
PREPARED_JSON --sha256 APPROVED_REPORT_SHA256` using independent receipts.
Check upload, concurrent lookup, stale continuation, first ready score,
warm restart, memory pressure events and disk samples. The scored peak
covers the entire cgroup. The lightweight comparison reports individual
process RSS and skips score precomputation.

For each median regression above 20%, repeat the original comparison
with `--start candidate`. Collect a separate `--start candidate
--gc-diagnostics` block. Both drivers keep roles and baseline revisions
fixed. Preserve every block, recompute medians and follow the
[repeat rule](../specs/plans/evidence-and-operations.plan.md#scale-protocol).
A scored warning keeps the local decision open. The scheduled lightweight
run alone cannot clear release or establish target machine capacity.

## Offline tellmeGen source checks

Use this check for **literal quotations from an English tellmeGen summary**.
It establishes agreement between two views from the same provider. Agreement
does not validate a Genoscope calculation, an interpretation, a clinical
claim or a release. The [independent evaluation](../specs/plans/evidence-evaluation.md)
has separate admission rules.

Run the synthetic tests from the checkout root with Python 3.12. They require
no report files, network access or PDF utilities.

```sh
python -m unittest tests.test_tellmegen
```

For a local check, install Poppler's `pdftotext` and supply an existing
snapshot **outside the checkout**. Keep the PDFs, web captures, manifest,
index and candidate statements out of Git, CI artifacts and build contexts.
The checker reads only the explicitly supplied directory and claims.
It never imports a private helper script or calls an external service.

```sh
python -m tests.check_tellmegen --snapshot "$SNAPSHOT" --verify
python -m tests.check_tellmegen --snapshot "$SNAPSHOT" --check "$CLAIMS"
```

Set `SNAPSHOT` to the directory containing the reviewed `manifest.json`
(relative filename to SHA-256) and `reference.json` (ordered reference rows).
The manifest covers a PDF and a matching `.web.json` for each of
`traits`, `wellness`, `pharmacology`, `vulnerability`, `hereditary` and
`ancestry`, plus `originals/ancestry-browser-check.pdf`. The English export
layout and capture format are illustrated by the [synthetic fixture](test_tellmegen.py).
A new layout requires separate review. Keep an independently retained copy
of the snapshot. Local checksums detect changes against the manifest and
cannot authenticate the issuer.

Both modes parse the verified bytes, compare headers, reconcile all rows
and check the saved reference before returning any verdict. The table join
uses unique titles after removing the web badges “Ultra” and “Ultra New”.
Pharmacological action is part of the context. The lineage rows in this export
report parent groups. Detailed lineage claims always require review.
A missing or inconsistent source stops the run. The checker never rewrites
a reference. Verification prints only counts for exact and parent-only
rows and the claim type. The [implementation plan](../specs/plans/tellmegen-quality.plan.md)
describes the reviewed source schema and layout constraints.

Set `CLAIMS` to a JSON Lines file outside the checkout or use `--check -`
for stdin. Use one quotation per line with exactly these fields. Replace
the synthetic values with the cited PDF's hash, one-based page, row label
and the actual wording supplied by the answer under review. Copying expected
values from the index only tests the checker itself.

```json
{"claim_type":"tellmegen.summary.exact","report":"traits","sha256":"<pdf-sha256>","page":1,"label":"Example","action":null,"value":"Candidate text"}
```

Use the middle column verbatim for `action` in pharmacology and `null`
elsewhere. Output contains only line number, status and reason. A `matched`
value agrees after Unicode NFC and whitespace normalization. A `different`
value may be a paraphrase or a genuine discrepancy. Missing context, a
different scope and malformed rows yield `review`. Exit codes are 0 for
success, 1 for any discrepancy or review, and 2 for empty input, an
unusable snapshot, invalid arguments or a failed check. Discard partial
output on exit 2. Keep the snapshot read-only during a run. Use regular
files and avoid symbolic links in the snapshot.
