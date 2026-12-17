# Running the required suites

Use Python 3.12 in a virtual environment with the repository requirements,
`coverage==7.10.7`, Git, bcftools, samtools, bgzip and tabix installed.
From the checkout root run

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
the named assertion to fail for each deliberate fault. The second runs
the in-repository mutation tool v1 on CPython 3.12. It negates equality
and membership comparisons, toggles inclusive bounds and replaces score
multiplication with addition. It records each target's totals and fails
on invalid, unexecuted or unexplained changes. Review the four equivalent
expressions in [check_mutations.py](check_mutations.py) when changing
these functions. The image check builds Git HEAD and verifies the commit
through the running service. It never uses an existing data volume.

The suite includes the [independent comparisons](data/evidence/README.md).
For a model or panel change, also follow the full ancestry instructions
there. The 24-sample synthetic experiment only checks the study machinery
and published reporting rules.

One defensive outcome in the changed genoset code is unreachable from
a real upload. In `_genoset_findings`, a row from `_resolved_genotypes`
always yields exactly two alleles. `loci._one_call` has already rejected
unparseable and non-diploid calls with the same decoder. Check the
resolver's rejection paths in [test_locus_decisions.py](test_locus_decisions.py)
and [test_review_loci.py](test_review_loci.py).

## Scheduled and manual performance checks

```sh
GENOSCOPE_CHECK_TIMING=1 PYTHONHASHSEED=37 python -m unittest -v \
  tests.test_finer_ancestry.SizeAndSpeedTests.test_full_size_panel_returns_a_result_or_reason
python -m tests.check_scale
```

The ancestry limit is five seconds for each of the cold call and the
fastest of three warm calls. The upload benchmark uses Ubuntu 24.04,
two CPUs, Python 3.12 and hash seed 37. It alternates five clean archives
each of baseline `7dda8acef33527ac997a03a8239eba7dea2f1887` and HEAD
on the same runner. Both revisions must exist locally. The generator
creates four million synthetic A>G rows on 22 autosomes and one catalog
rsID per chromosome. The input, references and indexes are checksummed.
Each trial includes a fresh authenticated multipart upload, publication,
exact row counts, expected pipeline outcomes and 66 typed variant queries
at the first, second and final site on each chromosome.

The report compares median upload-to-publication time, largest individual
process peak RSS in KiB (Linux `ru_maxrss`, including completed children)
and median per-trial query latency. Over 20% slower or larger raises a
warning. An incorrect result, failed phase, process failure or 25-minute
trial timeout fails the job. For a short rehearsal run
`python -m tests.check_scale --variants 2200`. Keep that result separate
from the four-million-row baseline.
