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
