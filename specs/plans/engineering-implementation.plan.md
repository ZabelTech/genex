# Engineering implementation plan

**Astra + High · parallel worktrees with one integration owner.** The hardest
decision is where to separate shared calculations from their callers without
changing a score, serving a mixed genome or making a test pass against dead
code. Use three concurrent subagents at peak, four sessions including the
lead. Start with **T1**, **M1** and **T3a** while the lead records the
baseline. Give each shared caller one writer and switch it once per move.

This is a proposal for the [engineering roadmap](engineering-roadmap.md) on
`codex/genoscope-review-fixes`. The [architecture](architecture.plan.md),
[maintainability](maintainability.plan.md) and [technical debt](technical-debt.plan.md)
plans define the acceptance criteria. The schedule below assigns all 13
milestones. It adds no release, deployment or policy change.

[Task diagram](engineering-order.svg) · [Schedule](#schedule) ·
[File ownership](#write-ownership-and-handoffs) ·
[Verification](#verify-the-combined-revision) · [Dispatch briefs](#dispatch-briefs)

## Cost and risk

Most document and tooling changes are easy to verify. Concurrency failures,
late imports, patch targets and arithmetic mutations need deliberate failure
cases. Keep the tests with each move and separate review from authorship at
integration. Reusing the same owners across related changes saves context.
Expect roughly **1.3–1.6 times solo model usage** for the extra worktree
context, handoffs and reviews. This is a planning estimate assuming stable
interfaces, three available slots and one set of expensive checks per
integrated candidate. Large design changes would increase it.

The **lead** owns the integration worktree, contract decisions, shared edits,
acceptance evidence and final integration. Runtime, Delivery and Contracts
are three reusable assignments. The model families and efforts below are
preferences. Use inherited settings where required. Release a slot before
assigning its next job. A fresh reviewer can occupy a released slot.

## Track implementation

Use one lead session with `$orchestrate-plan` and the
[task manifest](engineering-tasks.json). It expands the 13 milestones into
70 assignments, including one set of checks per candidate and separate
reviews for each A4 family. M4 travels with each move. The proposed paths
for new modules and tests can be refined before dispatch. The implementation
briefs and acceptance criteria below remain authoritative.

Keep the run in the lead worktree at `test-results/roadmap/`. Its
`ledger.json` holds the frozen plan, decisions and handoffs. Its
`progress.svg` shows the last refresh, active stages and elapsed times.
These local files are excluded from Git and Docker. Keep the lead worktree
available across sessions. Give workers the base revision, brief and paths
for their assignment.

From the fixes worktree, initialize once if no ledger exists. The other
commands work on the existing run.

```sh
tool="${CODEX_HOME:-$HOME/.codex}/skills/orchestrate-plan/scripts/run.py"
run=test-results/roadmap
if [ ! -e "$run/ledger.json" ]; then
  python3 "$tool" "$run" init specs/plans/engineering-tasks.json
fi
python3 "$tool" "$run" status
python3 "$tool" "$run" next
python3 "$tool" "$run" render
```

The lead dispatches jobs through the active session. The commands above
only prepare or inspect the tracker. Use `log` with a task ID for its
changes and decisions. The static [task diagram](engineering-order.svg)
remains a reference for the overall sequence.

## Start from a reproducible revision

1. Confirm the fixes worktree and compare its HEAD with the reviewed
   `3ea682c2bd320eaec36d55407b8de90c100b18fe`. Inspect intervening changes
   before reusing earlier results. The plans were untracked when written.
   Include them in a local planning commit before branching for implementation,
   or attach a single read-only copy of all five documents to every assignment.
   A new worktree only sees committed files. Leave unrelated worktrees alone.
2. Start a local integration branch from that revision, including any
   planning commit. Record the full SHA as **B**. Allocate one worktree
   per active worker. Set `BASE` to the integrated SHA with the job's
   prerequisites, `JOB` to a unique short name and `DIR` to an unused path.
   Run `git worktree add -b "codex/roadmap-$JOB" "$DIR" "$BASE"`.
   After a handoff, reuse a clean worktree for the next job with
   `git -C "$DIR" switch -c "codex/roadmap-$JOB" "$BASE"` using fresh
   values for `JOB` and `BASE`. Keep data and logs separate by job. Isolate
   changing package sets. Never reuse real uploads, credentials or volumes.
3. At B, the lead records the original mutation expressions and operators by
   logical target, current fault anchors and the reviewed test IDs. Capture
   the public interface and sample responses on both transports using the A0
   rules. Save the fixture hashes, commands and Python package versions.
   Do this while the first three jobs run. Keep B available for comparisons.
   Hand the capture command and raw output to Contracts for A0 so the
   harness builds on the original work.

## Schedule

Each linked job opens its [dispatch brief](#dispatch-briefs). The lead's
own assignments stay in the table. C1 through C4 each use the same
[verification jobs](#verify-the-combined-revision).

B is available as soon as the starting revision is fixed. Start a row when
its prerequisites are integrated and its owner is free. Independent rows
can overlap across phase numbers. T2 can start as soon as T1 lands. T4 can
start as soon as M2 lands. M3 needs both T2 and M2.

| Phase · job | Needs | Owner · preferred setting | Output and acceptance check |
|---|---|---|---|
| 0 · B and snapshots | Reviewed fixes revision | Lead | Snapshot above, including the original 65 mutation trials and 1,785 discovered plus nine upload IDs. |
| 1 · [T1](#t1) | B | Runtime · Astra High | Serialize writes. Demonstrate lock failures, contention and interrupted-writer recovery. |
| 1 · [M1](#m1) | B | Delivery · Sol Medium | Six runnable groups in the test guide. Verify collected IDs against the starting inventory. |
| 1 · [T3a](#t3a) | B | Contracts · Sol Medium | Correct operational guidance. Verify effective settings, unchanged auth behavior and parsed Fly files. |
| 2 · [T2](#t2) | T1 | Runtime · Astra High | Bound refresh and handle retry. Supply the precise public response diff and cleanup evidence. |
| 2 · [M2](#m2) | M1 and original mutation record | Delivery · Sol High | Typed pilot, development pins and CI checks. Two deliberate errors fail for the intended reasons. |
| 2 · [A0](#a0) | T3a and original records | Contracts · Astra High | Interface comparison, import checks and explicit PRS mutation selection. Prove a wrong import and dropped operator are detected in disposable copies. |
| 3 · T3b | T3a, T1, T2 | Lead | Finish lock, wait and recovery guidance using the observed exit and retry outcomes. Reserve the restart rehearsal for C1. |
| 3 · [M3](#m3) | T2 and M2 | Runtime · Astra High | Test order before splitting the worker. Verify 11 outcomes, nine UI rows, typed job records and publication failures. |
| 3 · [T4](#t4) | M2 | Delivery · Sol High | Constrained installs, reviewed release inputs and update procedure. Compare versions and exercise a conflicting pin. |
| 3 · [A0 comparison](#a0-comparison) | A0, T2 and T4 | Contracts · Astra High | Compare B and the integrated code under identical pinned packages. Isolate package differences from T2 wording. Recheck on C1 with M3. |
| 3 · C1 | All preceding jobs | Lead | Verify the combined worker, build and service. Freeze the reviewed interface for mechanical moves. |
| 4 · A1 base | C1 | Lead | Extract SQLite predicates first, then genotype decoding, complement map and the scoring version. Publish exact imports and callback signatures. |
| 4 · [A1 score](#a1-score) | A1 base | Runtime · Astra High | Scalar scoring and its direct tests. Preserve multiallelic, reference and missing calls. |
| 4 · [A1 track](#a1-track) | A1 base | Delivery · Sol High | Callable lookup and finer ancestry. Prove the lookup is used and absence differs from a gap. |
| 4 · [A1 store](#a1-store) | A1 base | Contracts · Sol High | Cache signature, projection, frequency SQL and freshness. Test catalog and coverage invalidation. |
| 4 · A1 switch | All three A1 patches | Lead | Switch builders, refresh and public callers together. Block MCP imports and compare worksheet, vectorized and cached results. |
| 5 · [A2 stats](#a2-stats) | A1 switch | Runtime · Astra High | One version 3 statistics implementation and builder. Check stored, live and stale-frequency cases. |
| 5 · [A2 race](#a2-race) | A1 switch and M3 | Delivery · Sol High | Exercise the live summary pause and prove that broken request pinning is detected. |
| 5 · A2 switch and C2 | Both A2 patches | Lead | Switch all remaining consumers, retarget any changed pause lookup and verify all three builders plus the publication race. |
| 6 · A3 base | C2 | Lead | Move guard, paging and caps. Assign each shared function and its direct tests to one destination. |
| 6 · [A3 calls](#a3-calls) | A3 base | Runtime · Astra High | Extract resolved calls, strand, quality and frequency operations. Preserve domain-specific rules. |
| 6 · [A3 coordinates](#a3-coordinates) | A3 base | Delivery · Sol High | Extract coordinate normalization and liftover. Exercise the missing-chain error. |
| 6 · [A3 text](#a3-text) | A3 base | Contracts · Sol High | Extract PubMed, retractions, keyword and FTS parsing. Check existing retrieval examples. |
| 6 · A3 helpers | Three A3 extractions | Lead | Join the extractions, then move upload, panel and genotype context and shared trait, grade and direction rules. Make imports executable before distributing consumer changes. |
| 6 · [A3 clinical](#a3-clinical) | A3 helpers | Runtime · Astra High | Clinical and PGx callers preserve independent interpretation and restore nested scope. |
| 6 · [A3 ancestry](#a3-ancestry) | A3 helpers | Delivery · Sol High | Lineage and finer ancestry use shared operations. Check cached and live reads. |
| 6 · [A3 retrieval](#a3-retrieval) | A3 helpers | Contracts · Sol High | Vocabulary, resources and evaluation use the right owners. Preserve guarded calls and retrieval results. |
| 6 · C3 | Three A3 patches | Lead | Remove obsolete aliases and deferred reverse imports. Verify registration, usage events, errors and scope restoration. |
| 7 · A4 | C3, then the previous accepted move | Lead | Move one family per commit in the order below. Keep seven adapters and the four existing external tools. |
| 7 · [A4 scan](#a4-scan) | C3, then the current family base | Contracts · Sol Medium | Trace remaining consumers for the next family while the lead moves the current one. Hand off only references that need action. |
| 7 · [A4 review](#a4-review) | Each integrated family commit | Reviewer · Astra High | Check that family against the frozen interface and consumer map before accepting the next move. |
| 7 · C4 | All seven moves reviewed | Lead | Final candidate checks, clean dependency graph, no stale private references and complete evidence for the checked SHA. |

**M4 runs inside A1 through A4.** Each code owner moves the corresponding
tests, retargets patches where names are looked up and proves the patch ran.
The lead updates shared tests, the M1 guide, the M2 checked paths and the
fault and mutation definitions in the same logical change. Avoid a later
repository-wide test migration.

## Write ownership and handoffs

Use the briefs below as the file assignments. Paths to server modules
are relative to `mcp_server/` unless stated otherwise. At dispatch,
supply the exact base SHA, worktree path, relevant plan sections and named
predecessor output. Record the allowed paths, including new modules and
direct tests, before editing. The lead resolves overlap before either
writer starts. If two proposed helper groups depend on one another, move
the common dependency into the base first or sequence those two jobs.

| Shared artifact | Exclusive writer in order |
|---|---|
| `mcp_server/tools.py` | Runtime for T2 retry wording only, then the lead for all moves |
| `webapp.py` and `mcp_server/prs_refresh.py` | Runtime for T2, then Runtime for the M3 worker and the lead for A1 refresh imports |
| `tests/README.md`, development pins and CI setup | Delivery through M1, M2 and T4, then the lead for move-specific updates |
| `DEPLOY.md` and PRS specification | Contracts for T3a deployment guidance, then the lead for T3b and moved names |
| `tests/check_mutations.py` | Contracts for A0, then the lead for moved targets and equivalent expressions |
| `tests/image_service.py` and `tests/check_scale.py` | Runtime if needed for M3, then Delivery for the A2 image pause, then the lead at consumer switches |
| `tests/inventory.txt`, `tests/check_candidate.py`, unassigned shared tests and integration history | Lead throughout. Owners supply exact ID changes, replacement fault anchors and evidence. |

- Keep local patches small. Send the lead the base and patch SHAs, files,
  commands, observed failures and passes, new or retired test IDs, any
  missing checks and dependencies outside the assigned paths. Never merge
  another worker's branch into yours. Leave pushes and deployment out of
  these jobs.
- The lead checks `git diff --name-only "$BASE" "$PATCH"` against the
  job's assigned paths and `git diff --name-only "$BASE" HEAD` in the
  integration worktree. Check overlapping paths and changed contracts.
  Integrate independent patches in completion order. If a shared assumption
  changed, refresh only the affected job from the new integrated base and rerun its
  focused checks. Resolve an overlapping edit with its owner before applying
  it. Never silently choose one side.
- For extractions, workers produce destination code and direct tests only
  unless explicitly assigned a caller. The lead applies patches without
  committing, deletes old definitions, switches callers and adjusts shared
  checks before committing a coherent move. Keep temporary imports only
  for named remaining callers. No duplicate implementations survive a move.
  In A1, publish the version in `scoring.py` before the three forks. The
  store job needs only that version from scoring. The scoring job uses
  the existing `coverage.chrom_key` and takes a callback for callability.
- Stage new files. When IDs change, the lead runs
  `python -m tests.run_suite --update-inventory` once for the combined
  change, reviews `git diff -- tests/inventory.txt` against the handoffs
  and includes the reviewed inventory with those tests. A count match
  cannot establish that the same cases ran.
- In A4 the lead starts with variant lookup. Continue with findings and
  genosets, literature, ancestry, polygenic scores, summary, then discovery.
  The scan runs at most one family ahead. Recheck references touched by
  the preceding move. Review the current commit while the lead prepares
  the next diff locally. Apply it only after the current review passes.
  Keep the live summary pause and evaluation imports aligned with callers.

## Verify the combined revision

Use four checkpoints. **C1** covers behavior, dependencies and the runbook,
**C2** covers the three offline builders, **C3** covers shared operations
and reverse imports, and **C4** covers all feature moves. Run focused tests
on each patch. Run the following jobs together on each clean candidate SHA.
They replace the three implementation jobs for that checkpoint. Use separate
checkouts because the two suite runs overwrite `test-results/`.

| Job | Owner · preferred setting | Required evidence on the same SHA |
|---|---|---|
| Ordered suite and integration | Lead | Run M2, the A0 comparison and `python -m tests.run_suite`. Inspect changed branches, independent results and every reviewed ID. |
| [Controls](#controls) | Verifier · Sol High | Run the nine deliberate faults, mutations and shuffled suite. Require the intended assertions, an explained operator inventory and zero unexpected skips. |
| [Image](#image) | Service verifier · Sol High | Check the built SHA, upload, publication, restart and interruption using clean Docker volumes. Include the short scale rehearsal at C1 and after affected changes. |
| [Review](#review) | Reviewer · Astra High | Independently inspect that checkpoint's highest-risk changes, reproduce a counterexample if possible and verify the stated invariants. |

The lead supplies the seed (37 locally, or the logged CI seed), the
candidate SHA, B records, accepted expectations and the runbook checklist.
Use the [runner guide](../../tests/README.md#candidate-checks) for isolation
and the exact commands. Save artifacts by revision and job, including seed,
fixture hashes, versions and command lines. Reuse matching evidence from the
same SHA, inputs and environment. The [push workflow](../../.github/workflows/tests.yml)
automatically calls the candidate workflow on pushes to main. A green
fixes-branch push alone does not establish candidate coverage.

Compare the two suites by ID, outcome and multiplicity. Reject omissions,
duplicates, unreviewed skips, unexplained coverage loss and retries that
mask failures. Keep the five-second ancestry check and four-million-row
benchmark on the [existing performance schedule](../../tests/README.md#scheduled-and-manual-performance-checks).
Trigger the full external ancestry study only for a panel or model change.

**Correction loop.** Return each reproducible defect to its owner with the
input and failing check. The lead integrates the fix, records a new SHA and
returns it to the reviewer for the original reproduction and affected
checks. Repeat the candidate checks on the corrected SHA. Hold dependent
work while an assumption is broken. Revert a failed move and its matching
test changes together if necessary. Only the lead closes the checkpoint
after reports agree on one revision. Mark unavailable checks open with an
owner. Stop for user input if a fix would require a change in public policy,
scientific behavior or data compatibility.

## Dispatch briefs

Paste the following instruction with **one** job brief and the named
inputs. The lead supplies the paths and SHA from the handoff above.
For returning owners, send only the updated inputs and the next brief.

> Work from the supplied SHA in your assigned worktree. Follow the attached
> roadmap and named milestone. Use synthetic or versioned public fixtures.
> Only edit the assigned paths. Keep review jobs read-only. Report the SHA,
> patch or findings, exact commands, results, ID changes, uncertainties and
> unrun checks to the lead. If another file or input is needed, identify it
> and continue independent work. Leave integration, inventory, pushes and
> deployment to the lead.

### Runtime

#### T1

**Implementer · Astra High**

> Fix the one-writer guarantee in `build_prs_precomputed.py` and dedicated
> lock tests. Exercise every T1 exit and write count. Inject open and flock
> failures separately. Test two processes with bounded barriers, including
> killing the first writer before commit. Preserve schema checks on the
> fresh read-only path and final input rechecks. Return any new schema
> fault anchor and sidecar permission requirement.

#### T2

**Implementer · Astra High**

> Starting from integrated T1, change `mcp_server/prs_refresh.py`, PRS timeout
> wiring in `webapp.py`, the retry response in `mcp_server/tools.py` and
> refresh tests in `tests/test_prs.py`. Share the proposed six-hour PRS bound.
> Test timeout, spawn and thread-start failure, nonzero exit, deduplication,
> retry and cleanup with deterministic waits. Cover a commit just before
> timeout. Preserve the error entity. Send the lead sanitized log examples
> and the exact before and after response for each trigger outcome.

#### M3

**Implementer · Astra High**

> On integrated T2 and M2, replace the source-order check in
> `tests/test_prepare_catalogs.py` with recorded calls and prove a reversal
> fails. Then refactor the worker in `webapp.py`, its job types, ingest and
> publication tests and both UI and backend specs named in M3. Retain the
> actual publication barrier, process cleanup and restart behavior. Verify
> all M3 failure cases and nine displayed rows from 11 outcomes. Preserve
> both benchmark revisions. Tell the service verifier what to exercise at C1.

#### A1 score

**Implementer · Astra High**

> Use the lead's A1 base decoder, chromosome key, version and lookup
> signature. Extract the four PRS arithmetic targets into `scoring.py`
> and move their direct tests in `tests/test_decisions.py`. Keep the lookup
> injectable. Compare scalar and panel results for the same calls. Return
> the old and new qualified names and the multiplication sites. Leave the
> builders, mutation script and original definitions to the lead.

#### A2 stats

**Implementer · Astra High**

> After the A1 switch, extract the statistics operations specified by A2
> into `variant_stats.py`. Switch `build_genome_summary.py` and direct
> statistics tests. Compare serialized version 3 results, row limits and
> stale frequency fallback. Return the call map for clinical, lineage
> and live summary reads. Leave the image pause to Delivery.

#### A3 calls

**Implementer · Astra High**

> From A3 base, extract the assigned resolved genotype, plus-strand, quality
> and frequency operations and direct tests. Preserve the distinct clinical,
> PGx and evidence rules. Keep `loci.py` importable without MCP. Give the
> lead the exported names, any missing dependencies and differential cases.

#### A3 clinical

**Implementer · Astra High**

> On the joined A3 helpers revision, migrate `clinical.py` and `pgx.py` in
> `mcp_server` and their dedicated regression tests. Include local imports.
> Exercise conflicting calls, weak references, placeholders and failed
> nested calls. Report any remaining private adapter references or changed
> fault and mutation anchors.

### Delivery

#### M1

**Contributor guide · Sol Medium**

> Add the six M1 groups and a runnable example to `tests/README.md`. Check
> collection against the baseline inventory. Reuse earlier passing logs
> only if the revision and environment match. Explain which uploads require
> the separate runner and which probes require committed files and Docker.
> Return the test groups and any discrepancies.

#### M2

**Tooling implementer · Sol High**

> Use M1 and the lead's original mutation record. Own development
> requirements, lint and type settings, setup action, required tests job,
> runner guide and the three M2 pilot modules with their direct checks.
> Keep coverage pinned and registration intact. Provide one offline command,
> initial and final diagnostics and evidence that both deliberate mistakes
> fail. Give T4 the resulting package inputs and the lead any fault edits.

#### T4

**Build implementer · Sol High**

> From integrated M2, own the requirement and constraint files, Dockerfile,
> CI setup and cache key, deployment workflow, release tests and dependency
> update instructions in the test guide. In `tests/check_image.py`, collect
> runtime package versions before image cleanup, without exposing secrets.
> Preserve the OAuth pin and release filter. Check clean Python installs,
> package agreement, pip check, an intentional conflict and the release stub.
> Send the service verifier the runtime manifest and probe imports for the
> combined image build.

#### A1 track

**Implementer · Sol High**

> On A1 base, move callable lookup to `coverage.py` and switch
> `finer_ancestry.py` to it and `chrom_key`. Update focused coverage and
> finer ancestry tests. Keep `coverage.py` independent of config. Confirm
> the counting patch fired, distinguish absent, gapped and filtered data,
> and preserve nonstandard contig handling. Supply the callable API.

#### A2 race

**Tester · Sol High**

> Starting with the A1 switch and M3 publication test, own the summary
> pause in `tests/image_service.py` and the corresponding ingest race test.
> Identify the exact lookup between A's metadata read and the next
> connection. Show the barrier fires and disabling pinning breaks the test
> in a disposable copy. Hand the lead the lookup and reproduction for the
> switched code. Reuse working hooks if the consumer has not changed.

#### A3 coordinates

**Implementer · Sol High**

> Use the A3 base assignment to extract coordinate normalization and
> liftover and their direct tests. Preserve strict public ID handling and
> missing-chain errors. Return the region and variant caller map to the
> lead. Leave resources and adapters untouched.

#### A3 ancestry

**Implementer · Sol High**

> Use the joined A3 helpers to switch `lineage.py`, `finer_ancestry.py` and
> their focused tests. Check panel cache keys, live and stored reads,
> missing data and lineage weighting. Return the old and new lookup names
> and verify that neither module imports private tool helpers.

### Contracts

#### T3a

**Runbook editor · Sol Medium**

> Reconcile `DEPLOY.md`, the deployment spec, Fly comments and the
> `as_token_ttl()` docstring with the pinned adapter and auth tests. Check
> both refresh settings, three lifetimes, overrides and idle-stop behavior.
> Compare parsed Fly settings before and after. Leave the PRS recovery
> section for the lead after T2. Return an isolated restart checklist.

#### A0

**Contract tester · Astra High**

> Use B and the lead's original records to add dedicated discovery tests,
> interface fixtures and the A0 changes to `tests/check_mutations.py`.
> Compare both transports, representative responses and all registrations.
> Cover local and relative imports in fresh processes. Activate prohibitions
> as dependencies disappear. Demonstrate detection of a prohibited import
> and missing multiplication. Report the logical mutation map, including
> four equivalents, and a repeatable comparison command.

#### A0 comparison

**Verifier · Astra High**

> Use the A0 command, original B fixtures, reviewed T2 output and T4 pins.
> Run B with the original and new packages, then compare B and integrated
> code with the same new packages. Use separate processes. Return a
> field-level diff for schemas, 11 tools, two resources, five templates,
> 13 prompts and sample responses. Keep this comparison read-only.
> Do not approve new differences by
> regenerating the expected data. Give the lead the reviewed comparison
> inputs for C1 and subsequent moves. The lead reruns the comparison on
> C1 if the integrated SHA changed.

#### A1 store

**Implementer · Sol High**

> Use the A1 base version and SQLite predicates to extract the shared
> projection, signature, frequency SQL and freshness into `prs_store.py`
> with direct tests. Preserve scoring v3 and coverage v1. Check changed
> catalogs, coverage revisions and distribution mismatch. Give the lead
> the call map for both builders, the query, summary and deferred refresh.

#### A3 text

**Implementer · Sol High**

> From A3 base, extract the assigned PubMed, retraction, keyword and FTS
> helpers with their direct tests. Preserve query interpretation and the
> frozen retrieval inputs. Return the public operations to use for
> literature, findings, vocabulary, resources and evaluation.

#### A3 retrieval

**Implementer · Sol High**

> Use joined A3 helpers to change `vocabulary.py`, `resources.py`,
> `evals/semantic_retrieval_eval.py` and focused retrieval tests. Keep
> guarded public calls and their usage accounting. Switch private lookups
> to the declared owners. Report retrieval comparisons, any unavailable
> evaluation inputs and evidence for error, paging and truncation behavior.

#### A4 scan

**Read-only researcher · Sol Medium**

> Trace the one upcoming A4 family named by the lead from the supplied
> revision. Return only still-active private callers, shared helpers,
> string patches, fault anchors, documentation or probes that need changing,
> with file and symbol references. Flag dependencies on the current move.
> Use previous maps and check their deltas. Do not prepare a competing diff.

### Verification assignments

#### A4 review

**Read-only reviewer · Astra High**

> Review the supplied single-family commit against its parent and the
> accepted C1 interface. Trace the new call path, registration, consumer
> patches and failure handling. Check for dropped callers and duplicate
> implementations. Return the reviewed SHA and any concrete defect with
> a minimal reproduction. Recheck that case on the lead's corrected commit.

#### Controls

**Read-only verifier · Sol High**

> From a clean checkout of the candidate SHA, follow the candidate section
> of `tests/README.md`. Run `tests.check_candidate`, `tests.check_mutations`
> and the shuffled suite with the supplied seed. Set `PYTHONHASHSEED`
> for the first two commands and pass the same seed to `--shuffle`. Check all nine
> named assertions, the per-target operator map against B, the original
> 61 detections and four equivalents, and the reviewed inventory. Return
> the shuffled outcome files, coverage, seed, versions and any unexplained
> difference. Never repair expected values in this job.

#### Image

**Read-only service verifier · Sol High**

> With the candidate SHA and a clean Docker environment run
> `python -m tests.check_image`. Verify the served SHA, service imports,
> publication and restart against the supplied runbook checklist. At C1
> also compare the image packages with T4's manifest before image cleanup and run
> `python -m tests.check_scale --variants 2200` with both HEAD and
> `7dda8acef33527ac997a03a8239eba7dea2f1887` available. Repeat the short
> rehearsal for affected changes. Return logs and distinguish missing
> prerequisites from observed failures. Use no deployed service or data.

#### Review

**Independent reviewer · Astra High**

> Inspect the named integrated candidate in a fresh context. Use the
> milestone requirements and actual diff. At C1 challenge lock failure,
> post-timeout publication and restart. At C2 challenge score parity and
> cross-genome reads. At C3 check reverse imports, guard order and usage.
> At C4 look for stale private paths across families and compare both
> transports with C1. Use existing evidence and target gaps. Report the
> checked SHA, file locations, input, expected and actual outcome, impact
> and remaining uncertainty. Separate hypotheses from reproduced defects.
> Rerun each original failure on the corrected SHA.

## Capacity alternatives

- **Lower usage** — keep Runtime and one Sol High worker. The second worker
  alternates Delivery and Contracts jobs as prerequisites land. Let the lead run
  the controls and image commands in isolated checkouts. Retain a fresh
  review in a freed slot. This saves context setup and costs elapsed time.
- **More assurance** — before C2, give a fresh verifier the fixed input
  calls and scoring rules without the candidate output. Have them derive
  expected boundary cases independently and compare only after recording
  their results. Use the free third slot during A2. This adds independent
  evidence where scalar and vectorized paths could share a mistake.
