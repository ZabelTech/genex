# Engineering roadmap

**Active run** — The [evidence and operations roadmap](evidence-and-operations.plan.md)
addresses the review of `a55072c`. Its [task list](evidence-and-operations-tasks.json)
covers containment, interpretation, upload limits and release verification.

**Five-project follow-on** — The [five-project roadmap](engineering-evidence.plan.md)
and [task manifest](engineering-evidence-tasks.json) cover reproducible scores,
consistent pagination, recoverable removal, evaluation of generated changes
and [scoped performance optimization](engineering-evidence.plan.md#performance-findings).
The active run at `f5965a1` is held at LOAD. The follow-on traces 19 persistent
regressions and four mixed results, then repeats the complete verification
batch on a new candidate. PROFILE reached a refresh-time lookup failure on
`381e361`. The operator prioritized the read-availability repair before further
timing comparisons. The earlier LOAD hold remains open.

The [implementation status and offline examples](../../docs/engineering-status.md)
record the five follow-on decisions, including the test-only scope for
upload removal and the outstanding measurement and image checks.

The [correctness and maintainability roadmap](maintainability-roadmap.plan.md)
addresses the review of `9d60ca7`. It includes a corrective release, a
[task list](maintainability-tasks.json) and ten checks for reassessment.

The [release readiness roadmap](release-readiness.plan.md) covers the earlier
review of `12ce32d`. The plan below preserves the original scope and baseline.

**Status** — proposed work on `codex/genoscope-review-fixes`, reviewed
against [3ea682c](https://github.com/ZabelTech/genex/commit/3ea682c2bd320eaec36d55407b8de90c100b18fe).
The [earlier assessment](codebase-assessment.md) rated architecture and
maintainability at 6.5/10 and technical debt at 7.5/10. Use the observable
outcomes below to reassess them after implementation.

| Plan | Outcome |
|---|---|
| [Architecture](architecture.plan.md) | Builders run independently of MCP. A change to a transport leaves scoring, publication and public results intact. |
| [Maintainability](maintainability.plan.md) | Small changes have clear owners, focused tests and enforceable checks. The upload worker shows which failures block publication. |
| [Technical debt](technical-debt.plan.md) | PRS refresh is serialized, bounded and diagnosable. Runbooks agree with the code and builds use reviewed versions. |

Use the [implementation plan](engineering-implementation.plan.md) for worktree
assignments, file ownership, dispatch briefs and checks at each handoff.

## Suggested sequence

Start with **T1**. With a simulated stale cache, the PRS builder reached
the mocked writer after a failure to open the lock file and again after
a failure to acquire the lock. Fixing this concurrency risk is independent
of reorganizing the modules.

| Order | Work that can proceed together | Before moving on |
|---|---|---|
| 1 | T1 lock failure tests and fix, M1 focused commands, T3 runbook corrections | Demonstrate a single writer, preserve a valid read-only fast path and verify the test map. |
| 2 | T2 refresh lifecycle, M2 initial lint and type checks, A0 dependency test design | Finish T3 refresh instructions. Record the intended retry wording separately from mechanical moves. |
| 3 | T4 build inputs after M2, M3 upload worker after T2 | Verify clean installs and restart behavior. Refresh the A0 interface baseline using those dependencies. |
| 4 | A1 scoring, A2 statistics, A3 reverse imports, A4 feature moves in order | Apply M2 checks and M4 test updates within each move. Review one feature family per change. |

The rows show dependencies. Work on unrelated files can start sooner.
Keep each behavior change separate from mechanical moves. Merge the M2
development requirements before T4 adds constraints. Finish the M3
publication test before retargeting the summary pause in A2. Take the
initial mutation inventory before M2 touches call quality. Refresh the
interface baseline only after reviewing the intentional T2 wording change
and any package differences.

## Verification and rollback

1. Reproduce the original failure or save the pre-change contract. Use
   disposable tracked files, local keys and synthetic or versioned public
   fixtures. Stage new files before using the shared suite. Review the
   test inventory diff, including replacements that leave counts unchanged.
2. Run the relevant [focused checks](maintainability.plan.md#m1-focused-verification)
   and `python -m tests.run_suite`. The current inventory has 1,785 discovered
   tests and nine uploads. Require every reviewed ID exactly once, zero
   unexpected skips and no retries. Compare changed decision coverage with the
   [test quality plan](test-quality.plan.md). Preserve a reason for any
   unreachable outcome.
3. For each integrated candidate run the [candidate checks](../../tests/README.md#candidate-checks)
   at a clean commit. Compare normal and shuffled IDs, deliberate faults,
   mutations, independent results, Docker restart and publication behavior.
   Record the SHA, rerun commands, seed, versions, fixture hashes and results.
   Keep the five-second and full-scale measurements on their existing
   [scheduled or manual path](../../tests/README.md#scheduled-and-manual-performance-checks).
4. Reject an unexplained response, score, schema, selection or coverage
   change. Revert the affected change and its test moves together, retain
   the failing example and repeat the comparison. Preserve the last good
   published database and input files. None of these plans needs a data
   migration, a production deployment or a change to authentication policy.

## Review evidence

The six groups in M1 passed in clean copies of the reference revision.
The following commands also passed in separate copies with Python 3.12
and hash seed 37. These are starting checks for future implementation.

```sh
python -m unittest -v tests.test_prs.PrsAutoRefreshTests
python -m unittest -v tests.test_auth_wiring tests.test_release tests.test_run_suite
python -m unittest -v tests.test_independent_evidence tests.test_ancestry_parity
```

For each step record the changed rule, its negative control, the result
and the revision. Reopen the step if that control stops detecting the
failure. Keep the full external ancestry study conditional on a model or
panel change as specified in the test plan.
