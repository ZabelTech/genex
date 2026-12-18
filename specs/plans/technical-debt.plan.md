# Technical debt retirement plan

**Goal** — remove known failure paths and contradictory operating instructions
while keeping current uploads readable and existing client behavior stable.
The findings below refer to
[3ea682c](https://github.com/ZabelTech/genex/commit/3ea682c2bd320eaec36d55407b8de90c100b18fe).
Use the [shared rollout](engineering-roadmap.md) for merge order and rollback.

| Priority | Debt | Risk | Completion evidence |
|---|---|---|---|
| First | T1 · PRS lock failure | Two expensive writers can proceed without serialization | Lock failure and two-process tests |
| First | T2 · Background refresh lifecycle | A hung refresh can block later work for that genome | Timeout, cleanup and retry tests |
| Parallel | T3 · Conflicting runbooks | Operators can plan around the wrong lifetime, uptime or recovery time | Verified settings and a clean rehearsal |
| Next | T4 · Build inputs | A rebuild can silently resolve different dependencies | Clean Python and Docker builds with reviewed inputs |

## T1 · Preserve one writer per genome

[The builder](../../build_prs_precomputed.py) opens a sidecar lock and takes
`flock`. An `OSError` currently sets the lock to `None` and execution
continues. The [PRS specification](../implemented/prs-scoring.spec.md)
and [deployment guide](../../DEPLOY.md) rely on serialization between
the upload worker and background refresh. In the baseline rehearsal,
both a simulated open failure and a failed `flock` reached the mocked
writer when the freshness check returned false. A fresh result took the
read-only path and still validated the schema.

- [ ] Reproduce failures to open the sidecar and acquire the lock separately
  with a synthetic existing genome and catalog. Spy on the scoring call.
  Assert that neither failure can reach a writer.
- [ ] Hold a context-managed lock across the freshness recheck and write.
  Close the handle even if acquisition fails. Never unlink the sidecar
  while another process could hold it. Catch lock errors at acquisition
  so a later I/O error cannot be mistaken for a lock failure.
- [ ] Implement this CLI behavior matrix. Prove the write count with a spy
  and check the database contents separately.

  | Condition | Exit | Writes |
  |---|---:|---|
  | Existing genome, missing catalog | 2 | None |
  | Lock unavailable, unconditional rebuild or stale cache | 1 | None |
  | Lock unavailable, `--if-stale`, fresh cache and compatible genome | 0 | None |
  | Fresh cache, `--if-stale`, incompatible genome, with or without a lock | 1 | None |
  | Lock acquired and stale cache rebuilt successfully | 0 | One atomic replacement |

  A read-only check after lock failure may report success only if freshness
  and schema validation both succeed. Use one read-only validator for both
  lock outcomes. If the schema check moves, update the corresponding edit
  in [check_candidate.py](../../tests/check_candidate.py) in the same change.
  Verify it matches exactly once and the incompatible genome test still
  detects the injected fault. A failed lock acquisition must never lead to
  scoring. The upload worker still treats PRS enrichment as best effort.
- [ ] Coordinate two real processes using observable barriers. Hold one
  inside the lock before the PRS commit. Have the second process signal
  its lock attempt during `--if-stale`. Release the first only after that
  signal. Bound all waits and clean up both children on failure. Require
  one calculation, a fresh result and no second cache write. Repeat with
  the first process terminated before commit. The next writer must recover.
- [ ] Retain the final transaction's genome identity, catalog signature and
  coverage revision checks. Exercise replacement of each input separately.

**Close when** no unlocked write is possible, stale work cannot overwrite
newer inputs and the prior committed cache survives injected failures.
Document the sidecar permission requirement. A lock failure must leave
the original genome intact. Report a failed PRS phase if a required write
was blocked.

## T2 · Make refresh failure bounded and observable

[The refresher](../../mcp_server/prs_refresh.py) launches a subprocess
without a timeout, ignores its exit status and retains finished threads by
genome path. The upload worker already enforces a six-hour limit per script.
The deployment guide records a 112-minute refresh on one machine.

- [ ] Cover the existing behavior first. With a mocked child exit of 1, the
  baseline retained a finished thread and supplied no subprocess timeout.
  Preserve the immediate return to the caller while supervising the child.
- [ ] Use the worker's six-hour limit as the proposed initial background bound,
  including time waiting on the lock. Use one shared limit for PRS work
  without importing `webapp` into the refresher. Leave the five-second
  ancestry benchmark alone. Use a short injected limit in tests. On timeout stop
  and reap the child, release the keep-awake context and leave the last
  committed tables untouched if the transaction has not completed. If the
  child committed just before timeout, recheck freshness on the next trigger
  before scheduling more work. Never roll back a completed publication by
  deleting the cache.
- [ ] Record start, success, intentional skip, failure, timeout and inability
  to open the local log. If the file cannot be opened, use the application
  logger for a sanitized error. Exclude credentials, subject data and
  filesystem paths from new diagnostics.
- [ ] Remove a completed thread from `_refreshing` under the lock only if
  the entry still belongs to that thread. Cover thread start failure.
  Replace the direct dictionary lookup in
  [PrsAutoRefreshTests](../../tests/test_prs.py) with a deterministic wait
  for completion. Two requests for the same genome must start one worker.
  A subsequent trigger after failure must be able to start a new one.
- [ ] Preserve the public error entity `prs_precomputed` and the distinction
  between a missing score, an empty query and an incompatible upload.
  Replace the fixed 30-minute retry suggestion with wording that reflects
  the actual trigger result. Keep the current partial-match behavior in
  the PRS specification.

**Close when** tests cover success, nonzero exit, spawn error, timeout,
repeated requests and retry. Require no abandoned child, retained completed
entry or keep-awake reference. Run the existing PRS and publication trials
against the same commit.

## T3 · Reconcile the operating instructions

- [ ] Check the pinned OAuth adapter and [configuration](../../mcp_server/config.py)
  against [the auth tests](../../tests/test_auth_wiring.py). The current
  access lifetime setting defaults to 31,536,000 seconds and the refresh
  setting to 2,592,000 seconds. [fly.toml](../../fly.toml) and the
  [deployment guide](../../DEPLOY.md) still mention one hour. Distinguish the
  session cookie, access token and refresh token. Check both states of
  `GENOSCOPE_AS_REFRESH_ENABLED`. The pinned package prefers the host's
  `as_access_ttl()` in both cases. Correct the misleading fallback in the
  `as_token_ttl()` docstring. Keep the eight-hour cookie default and verify
  all three overrides. Limit claims to the repository settings.
- [ ] Reconcile the always-on description in the
  [original deployment spec](../implemented/public-mcp-deploy.spec.md)
  with the idle-stop configuration in both Fly files, including
  [fly.rz2.toml](../../fly.rz2.toml). Record which guidance is superseded.
  Describe interrupted work and the difference between selecting a
  published genome and showing an incomplete job.
- [ ] Link the current [candidate commands](../../tests/README.md#candidate-checks)
  from the runbook. Include the Docker, shuffled and mutation checks.
  Document PRS wait, lock and recovery behavior as T1 and T2 land.
  Keep the original genomic input and any supplied coverage track until
  a replacement upload is verified.

**Close when** a contributor can follow the guide against a disposable
image, confirm the served SHA, publish a synthetic sample, restart it and
recover the expected result. The documentation revision must leave parsed
Fly configuration and authentication behavior unchanged.

## T4 · Make dependency changes reviewable

- [ ] Reuse the development file from M2. Compare the
  [runtime requirements](../../requirements.txt), the
  [test installer](../../.github/actions/setup-tests/action.yml) and the
  [Docker build](../../Dockerfile). Declare packages imported directly by
  the tests, including PyYAML for the release rehearsal. Keep development
  checks separate. Preserve the existing OAuth commit pin. Check imports
  from [service_client.py](../../tests/service_client.py) inside the image
  too. The Docker probe runs against the runtime installation.
- [ ] Generate reviewed Python 3.12 constraints from clean environments for
  the supported CI and container platforms. Keep compatible direct ranges
  in the source requirements. Install common runtime packages at the same
  versions in both environments. Copy the constraints before the Docker
  install layer and include them in the CI cache key.
- [ ] Replace the mutable `setup-flyctl@master` reference in
  [deploy.yml](../../.github/workflows/deploy.yml) with a reviewed commit.
  Pin the flyctl version separately if the action resolves it at runtime.
  Record how to update both. Preserve the successful-main-push filter,
  exact SHA checkout and build argument. Rehearse with the existing stub.
- [ ] Document a repeatable update command. On a clean rebuild compare
  package versions, use `python -m pip check`, rerun the independent
  comparisons and build the candidate image. Deliberately introduce a
  conflicting constraint in a disposable copy and require installation
  to fail.

**Close when** two clean installations agree on the reviewed runtime
versions, the Docker probes pass and the release rehearsal still blocks
a failed candidate. Keep the previous constraints available for rollback.

## Decisions to preserve

- An incompatible upload is reprocessed from its original inputs. Do not
  add an in-place migration, discard old uploads or silently serve an older
  genome on a schema error.
- Keep documented compatibility paths with distinct meanings, including
  the single legacy LD population spelling and the missing-panel-frequency
  fallback. Removing one requires a fixture, an inventory of affected
  formats and a recovery path.
- Token lifetimes, client metadata host policy, deletion schedules and
  scientific thresholds are separate owner decisions. The work above
  makes their current behavior explicit without changing those policies.
