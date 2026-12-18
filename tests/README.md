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

## Lint and type checks

After setup, run the same offline command as the required push and pull request job.

```sh
python -m ruff check && python -m mypy
```

The explicit path lists in [pyproject.toml](../pyproject.toml) cover the
shared decisions, discovery and findings request handling, their ranking
and evidence modules, and the upload endpoints and job state. Add each new
shared module to both lists as it lands. To check a proposed configuration
change, run the commands above in disposable checkouts with one fault at a
time. Renaming the imported `phase_view` in `webapp.py` to `phase_views`
should flag the undefined use in Ruff and the missing import in mypy.
Passing `len(kept)` as the second argument to `rank_genotypes` in
`mcp_server/discovery.py` should report an incompatible argument in mypy.

## Focused checks

Use the Python environment and command-line tools above. Run from the root of
a clean checkout with synthetic fixtures and no local genome data or service
credentials. The upload group includes a POSIX process-group test and the
service tests need access to loopback. Run each group with
`python -m unittest -v` followed by its module or class names. For example, to check a
change to how contradictory observations are resolved, run

```sh
python -m unittest -v tests.test_decisions tests.test_review_clinical
```

| Change | Starting points | Modules and classes to run | Cases |
|---|---|---|---:|
| Resolving contradictory observations | `mcp_server/genotypes.py`, `mcp_server/lineage.py`, `mcp_server/call_quality.py`, `mcp_server/clinical.py`, `mcp_server/pgx.py` | `tests.test_decisions` `tests.test_review_clinical` `tests.test_review_loci` `tests.test_lineage` | 188 |
| Loci and coverage provenance | `mcp_server/variant_lookup.py`, `mcp_server/genome_context.py`, `mcp_server/trait_panel.py`, `mcp_server/ancestry.py`, `mcp_server/ancestry_inference.py`, `mcp_server/genotype_calls.py`, `mcp_server/coordinates.py`, `mcp_server/genotypes.py`, `mcp_server/loci.py`, `mcp_server/coverage.py`, `mcp_server/finer_ancestry.py`, `build_callable_regions.py`, `estimate_callable_regions.py` | `tests.test_coordinates` `tests.test_ancestry_parity` `tests.test_genotype_calls` `tests.test_call_validation` `tests.test_locus_decisions` `tests.test_coverage_decisions` `tests.test_review_coverage` | 49 |
| PRS scoring or cache validity | `mcp_server/trait_rules.py`, `mcp_server/scoring.py`, `mcp_server/prs_store.py`, `build_prs_precomputed.py`, `mcp_server/prs_lock.py`, `build_prs_distributions.py`, `mcp_server/prs_refresh.py`, `mcp_server/polygenic_scores.py` | `tests.test_decisions.ScoreTests` `tests.test_decisions.SplitTests` `tests.test_prs_store` `tests.test_review_prs` `tests.test_independent_evidence` `tests.test_prs_lock` `tests.test_prs.PrsAutoRefreshTests` | 71 |
| Summary reads or pagination | `mcp_server/findings.py`, `mcp_server/finding_evidence.py`, `mcp_server/rarity.py`, `mcp_server/summary_checks.py`, `mcp_server/availability.py`, `mcp_server/variant_stats.py`, `mcp_server/sqlite_checks.py`, `build_genome_summary.py`, `mcp_server/genome_summary.py`, `mcp_server/tool_guard.py`, `mcp_server/pagination.py`, `mcp_server/resources.py` | `tests.test_review_ingest.IngestReview.test_summary_cannot_mix_genomes_during_publication` `tests.test_review_evidence` `tests.test_tool_guard` `tests.test_pagination` `tests.test_variant_stats` `tests.test_summary_hooks` `tests.test_api_upgrades` `tests.test_sqlite_checks` | 201 |
| Upload state or startup | `webapp.py`, `upload_jobs.py`, `mcp_server/publication.py`, `mcp_server/config.py`, `mcp_server/artifacts.py`, `sqlite_export.py` | `tests.test_active_publication` `tests.test_review_ingest` `tests.test_publication_decisions` `tests.test_prepare_catalogs` `tests.test_allele_frequencies.WiringTests` `tests.test_reference_bundle` `tests.test_optional_outputs` `tests.test_sqlite_download` `tests.test_enrichment_policy` `tests.test_migration` | 111 |
| Public MCP surface | `mcp_server/discovery.py`, `mcp_server/discovery_ranking.py`, `mcp_server/literature.py`, `mcp_server/retrieval.py`, `mcp_server/server.py`, `mcp_server/app.py` and registrations in `mcp_server/resources.py` and `mcp_server/tools.py` | `tests.test_discover` `tests.test_retrieval` `tests.test_service_auth` `tests.test_publication_sessions` `tests.test_steering_text` `tests.test_import_boundaries` `tests.test_interface_contract` | 179 |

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
The image manifest is saved to `test-results/image-runtime.json` before the
publication and restart probes. Keep the prior dependency inputs in Git so
the previous commit can be rebuilt or the dependency change reverted.

Update the two Fly pins in `.github/workflows/deploy.yml` together as needed.
Review `setup-flyctl/action.yml` and the installer at the proposed upstream
commit, then put the full commit SHA after `setup-flyctl@`. Select a published
stable CLI release and put its numeric version in `with.version`. Verify the
commit and tag with `git ls-remote` and check that the Fly resolver returns the
release's Linux x86_64 asset for that exact version. Re-run `tests.test_release`
in the clean test environment to rehearse the successful-main-push filter,
checkout SHA and build argument with the credential-free shell stub.
[Fly action source](https://github.com/superfly/flyctl-actions/tree/master/setup-flyctl)
[CLI releases](https://github.com/superfly/flyctl/releases)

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
the named assertion to fail for each of the 11 deliberate faults, including
the retraction filter in `finding_evidence.pmid_findings` and the clump lead
in `discovery_ranking.rank_genotypes`. The second runs
the in-repository mutation tool v1 on CPython 3.12. It negates equality
and membership comparisons, toggles inclusive bounds and replaces score
multiplication with addition. It checks all 68 mutation sites against the reviewed
[operators and expressions](data/interface/mutations.tsv), including repeated
sites. It records each target's totals and fails
on invalid, unexecuted or unexplained changes. Review the four equivalent
expressions in [check_mutations.py](check_mutations.py) when changing
these functions. By default the image check builds Git HEAD, verifies the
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
and report the same completed and skipped pipeline phases. The trial checks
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
