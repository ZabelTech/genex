# Genex engineering roadmap to release readiness

**Proposed · 18 December 2026 · Recommendation to hold release**

Start with the [engineering review](../../docs/reviews/12ce32d/README.md)
of `12ce32d`. Commit `208d2df` added the review and its synthetic probes.
It is the reference for this follow-up to the [earlier roadmap](engineering-roadmap.md).
The target is a single-operator service where a new upload can replace the
active genome while a client is connected.

**First regression test** — Keep a client connected to Alpha while an upload publishes
Beta between pages. Both HTTP and stdio currently return Beta under
Alpha's instructions. A second failure can silently bring Alpha back if
Beta's database becomes unreadable. Fix both before trusting downstream answers.

| Milestone | Tasks | Review findings | Evidence required to finish |
|---|---:|---|---|
| [1. Correctness](#1-correctness) | 8 | 1–4 and the PR check in 13 | One publication per session. Contradictions and placement order cannot create a confident call. |
| [2. Reliability and privacy](#2-reliability-and-privacy) | 12 | 5–13 | Downloads survive concurrent writes, failures are explicit, data flows are controlled and stale releases are rejected. |
| [3. Maintainability and presentation](#3-maintainability-and-presentation) | 4 | Follow-up work | A new contributor can run a synthetic example and trace a decision to its implementation and tests. |
| [4. Production readiness](#4-production-readiness) | 8 | Final proof for 12–13 and the review's verification limits | One candidate passes a migration and rollback rehearsal, independent comparisons and full-scale measurements. |

The [owner schedule](release-readiness-owners.md) gives the recommended
model and effort, handoffs and assignment prompts. The
[task manifest](release-readiness-tasks.json) maps each task ID below to
its proposed owner, dependencies and files. Keep changes on the fixes
branch through G4 because successful pushes to main can deploy automatically.
Each checkpoint verifies the combined revision. Keep records by commit in
`test-results/release-readiness/`, separate from the previous roadmap.
This plan ends with a release recommendation.

For orchestration, select `specs/plans/release-readiness.plan.md`,
`specs/plans/release-readiness-tasks.json` and `test-results/release-readiness/`
explicitly. The default paths belong to the previous roadmap. Compare the
starting commit with `208d2df` before reusing its evidence. Give each file one writer.
Use synthetic or versioned public fixtures, disposable volumes and local test
keys. Keep secrets and personal data out of reports.

**Proposed compatibility changes** — Existing clients will need to reconnect
after a switch and echo a continuation token for later genome pages. Uploads
will initially accept the deployed GRCh37 bundle. New defaults would shorten
access tokens, omit usage arguments and keep enrichment local. Each change
needs a documented upgrade path and a regression for the previous behavior.

## 1. Correctness

### BASE Capture the failures

Reproduce the [synthetic observations](../../docs/reviews/12ce32d/observations.txt)
in a disposable checkout. Save both [transport captures](../../tests/README.md#comparing-public-interfaces)
and the reviewed test inventory. The initial inventory has 1,863 unittest
cases and nine upload cases. Use the [probe script](../../docs/reviews/12ce32d/genex_probes.py)
as a source of fixtures. Its later cases rely on the earlier fallback to
Alpha, so split them before turning them into regression tests. Extend the
baseline with a live session on each transport using the existing
[interface harness](../../tests/interface_contract.py). Capture a tool call,
a resource read and two pages of literature across a publication change.

After BASE, run ACTIVE → SESSION → PAGES alongside PLACE → CONFLICT and PRCHECK.
ACTIVE owns the selection API. CONFLICT owns the score builder. Check their
interaction at G1, including recovery of a pending SQLite journal. Introduce
each regression with its fix and show it fails on the affected revision.

### PRCHECK Test the image before merge

Bring the Docker interruption and recovery checks from
[candidate.yml](../../.github/workflows/candidate.yml) into pull request
verification early (finding 13). Keep the existing main checks and scheduled
benchmarks. Extend [the release tests](../../tests/test_release.py) to check
the PR event, permissions and failure propagation. Rehearse a failing publication
locally without deployment credentials. Record any later hosted run separately.

### ACTIVE Give the active genome a durable identity

For finding 2, replace directory ranking in [config.py](../../mcp_server/config.py)
and [webapp.py](../../webapp.py) with a shared registry on the persistent
volume, outside job directories. Commit and verify the result with an opaque
publication ID, then durably advance the registry in one atomic operation.
Serialize activation, rollback and cleanup. Each switch gets a fresh generation,
including rollback. The UI may show a running job while MCP serves the prior
publication. Label these separately.

- Interrupt before and after the registry update. A committed result awaiting
  activation stays inactive. An activation that survived a crash remains in
  effect even if the worker never returned success.
- Remove or corrupt the registry, replace the selected database or mismatch
  their IDs. Return an explicit unavailable state across restart. Never select
  an older subject automatically.
- Distinguish an empty volume, an intentional clear, a busy database and a
  populated volume requiring migration. Recheck the ID on each opened database.
  Exercise rollback, cleanup racing a new upload and unrelated malformed files.
  Keep earlier completed jobs accessible by explicit ID.
- Provide an explicit operator action for activation and rollback. Validate
  the target before switching and preserve the current selection on failure.
- Keep direct `GENOME_DB` selection independent. Test same-path replacement,
  a missing file and a normal score refresh. A replacement must invalidate
  existing sessions. A cache write must preserve their identity.

### SESSION Bind clients to one publication

For finding 1, remove mutable demographics from initialization instructions.
Bind each HTTP and stdio session at initialization, including the empty state.
Test a publication between initialization and the first call. Allow catalog-only
operations without a genome. Require a new session for genome reads after a
switch, including the first upload. Return a structured reconnect instruction.

Pin the verified selection for nested tools, worker threads, direct resource
handlers that bypass the tool guard and the selected job's literature databases.
Exercise explicit and global literature overrides alongside job-local data.
Keep a shared corpus distinct from the selected job's full-text manifest.
An in-flight read must finish on Alpha while its inputs remain valid. If those
inputs disappear, stop explicitly. Never mix Alpha and Beta.
Test two simultaneous sessions, a new client after publication,
rollback to Alpha, session disposal and a process restart. Preserve the
in-flight assertion in [the image scenario](../../tests/image_service.py#L225)
and change its next-call expectation alongside the
[initialization contract](../../tests/test_interface_contract.py#L44).

### PAGES Keep continuations on the same genome

Finish finding 1. Require an opaque continuation bound to the activation,
query and next offset for later genome pages. Reject a missing, mismatched
or stale continuation before reading rows. Keep first pages and genuinely
global catalog queries usable. Test an old page after reconnect and after
Alpha → Beta → Alpha.

Exercise findings, literature, scores, discovery, clinical variants and
vocabulary, including the genome-specific MeSH vocabulary. Update generated
calls in `more_results`, `next`, truncation text, prompts and the
[client recipes](../../skills/genoscope/recipes.md). Include the
custom [clinical](../../mcp_server/clinical.py) and
[vocabulary](../../mcp_server/vocabulary.py) cap logic. Measure the final
payload with its continuation. Follow the emitted calls on both transports
and recover the uncapped sequence without gaps or duplicates. Use stable
fixture identities or compare opaque values by their verified relationships.

### PLACE Resolve ambiguous variant locations

For finding 3, normalize chromosome aliases and duplicate placements before
consulting coverage. Infer a reference genotype only at one defensible site
with adequate measured coverage and no incompatible observation. Return an
unresolved result with a coordinate lookup hint for ambiguous cases. Preserve
valid raw multi-record results. Retain all candidate locations until the
ambiguity decision, even if a different allele occupies one of them.

Permute the candidate rows in [variant lookup](../../mcp_server/variant_lookup.py).
Include covered and uncovered sites, aliases, occupied sites, filtered calls,
gaps and estimated coverage. Every permutation must produce the same decision.

### CONFLICT Use one rule for contradictory observations

For finding 4, reconcile [trait reduction](../../mcp_server/genome_context.py)
with [catalog matching](../../mcp_server/loci.py) before feature-specific
grading. Equally supported `0/0` and `0/1` for the same alternate allele must
withhold the call. A split row for a different unused allele must preserve
the valid observation.

Run both row orders, duplicates, placeholders and conflicting non-reference
calls through traits, findings, lineage and scoring. Preserve independently
tested clinical and pharmacogenomic quality rules. Verify that conflict stays
distinct from an absent row through coverage inference and score imputation.
Compare scalar, vector and cached paths on their shared inputs. Invalidate
affected genome caches. A change to shared panel scoring also needs new
reference distributions before serving percentiles.

### G1 Verify correctness

Require regression evidence for findings 1–4 and the [shared checks](#shared-checks).
Review the exact differences in instructions, error payloads, paging and
inferred answers. Unaffected raw results and in-flight request consistency
must survive. Hold the milestone on any silent subject change or unsupported call.

## 2. Reliability and privacy

One owner handles the upload path in `webapp.py`. Run WORKER alongside
ACCESS, then REFERENCE. DIRECT also needs INPUT and CACHE because it updates
their fixtures. Follow DIRECT with ARTIFACTS → EXPORT → EGRESS. MIGRATE
uses the resulting format and the safeguards from RELEASE.

### WORKER Guarantee a terminal job state

Cover finding 9 at the outermost worker boundary, including keep-awake setup,
executor submission and future completion. Validate a finite positive interval
when enabled. Reject invalid configuration before accepting work. Inject a
failed thread launch and a rejected submission. Release the reservation or
persist a terminal error, balance the keep-awake counter and allow cleanup
and a later upload. Preserve a committed activation on a teardown failure.

### REFERENCE Match preflight to annotation

For finding 6, initially limit uploads to the deployed GRCh37 reference
with `chr` prefixes. Pass the validated FASTA and dbSNP paths explicitly
to [the annotator](../../annotate_vcf.sh). Exercise a tiny real bundle,
missing indexes, mixed chromosome names and a mismatched bundle even when
an alternate cache exists. Reject unsupported inputs before launching the
annotator. Retain supported GRCh38 coordinate queries through liftover.

### DIRECT Check the assembly of direct databases

Finish finding 6 by checking `meta.build` before serving `GENOME_DB`. For
missing or incompatible metadata, return a typed error with a reprocessing
path. Inventory direct fixtures before changing validation. Add explicit
builds to supported examples, including transport captures. Retain tests for
missing, unknown and mismatched builds. Keep staged inputs usable by builders.

### ARTIFACTS Publish only completed outputs

For finding 7, stage resumable work privately. The PMID, metadata and
full-text scripts can exit successfully after individual requests fail.
Record requested, completed, unavailable and failed items for each stage.
Distinguish legitimate no-hit results from failed requests. Publish verified
files and their completion record together. Status, direct downloads and
MCP literature reads must agree after restart.

Test a partially successful batch, failed archive creation and cancellation.
When the worker survives an optional failure, publish the core genome and
withhold incomplete artifacts. When the whole worker dies before activation,
keep the prior selection. A restart must never promote partial work.

### EXPORT Serve consistent SQLite snapshots

For finding 5, use a SQLite backup or an immutable export. Verify publication
identity and integrity before serving. Hold a writer open in WAL mode and
refresh scores concurrently. The downloaded copy must open without sidecar
files, include the commit made before backup and reflect one consistent state.
Resume ranges only for the same snapshot validator. On mismatch send a fresh
complete response. Exercise cancellation, space exhaustion and cleanup after
interrupted responses and restarts.

### INPUT Validate public queries consistently

For finding 10, require exactly one lookup form, validate positive bounded
coordinates and check region order before liftover or SQL. Use matching typed
errors for tools and resources. Exercise mixed inputs, `10**20`, reversed
intervals and valid reverse-strand mappings. For the separate discovery
error path, exercise a damaged SNPedia database through individual lenses
and decks. Require one structured failure and one usage event per call.

### CACHE Reject impossible summary counts

For finding 8, check nested types, nonnegative totals, subgroup bounds and
the sum of per-contig rows in [stored statistics](../../mcp_server/variant_stats.py).
Fall back to the live calculation on damage. A one-row genome with an empty
cached chromosome list must report one. Verify valid caches retain their fast path.

### ACCESS Limit retained data and credential lifetime

For finding 11, propose metadata-only usage events and a one-hour access
token default. The existing one-year lifetime and argument logging are
deliberate operator choices. Document overrides, retention and handling of
previously issued tokens. A shorter default applies to new tokens. Rehearse
expiry with refresh enabled and disabled, reauthentication and emergency
key rotation with local credentials. Document the impact on all clients.
Verify that synthetic argument values and continuations stay out of default
usage events on success and failure.

### EGRESS Make remote enrichment explicit

Default new uploads to local-only enrichment. Show the identifiers each
remote stage would send. Persist explicit choices per job and enforce them
server-side, including API uploads with omitted fields and resumed jobs.
Cover both, either and neither local index. A successful local join must
never implicitly enable remote metadata or full-text lookups. Skip automatic
catalog downloads when offline using the
[catalog preparer's](../../prepare_catalogs.py) `--skip-sites` option.

Record attempted calls inside subprocesses and repeat with external traffic
blocked. Distinguish the service's keep-awake health request from enrichment.
Require zero external enrichment attempts by default and only the selected
stages in opt-in fixtures. This closes the second part of finding 11.

### RELEASE Reject stale automatic releases

Finish finding 13 in [deploy.yml](../../.github/workflows/deploy.yml).
Check the tested SHA against the current main tip immediately before a normal
deployment. A successful rerun of an older commit, a failed tip lookup or a
PR event must never invoke the deploy command. Rehearse with a stub. Keep
rollback explicit. Test two releases finishing out of order. An old rerun
must neither deploy nor cancel the current release before the tip check.

### MIGRATE Prepare the upgrade and rollback procedure

For finding 12, extend the [upload migration guide](../../DEPLOY.md#deploying-the-current-upload-format)
with a dry-run inventory of old and marked jobs, source VCFs, coverage files,
catalog versions and disk headroom, including room for snapshots and rollback.
Reprocess unmarked inputs on a copy. For a compatible marked result without
a registry, verify identity and explicitly activate it with an ID. Withhold
optional files lacking proof of completion. Never infer the selection from
timestamps or silently repair a damaged registry.

Rehearse empty, marked, unmarked and mixed volumes, a second run, missing
inputs, insufficient space, pending jobs and a failed switch. Prove the dry
run leaves the source untouched. Preserve a matching old image and isolated
data copy. Include direct database upgrades in the operator guide.

### G2 Verify reliability and privacy

Require evidence for findings 5–13, including the early PR check, all failure
injections and the synthetic migration. Record the chosen operator defaults,
client upgrade steps and changes to existing installations. Repeat G1 scenarios
and the shared checks. Leave the full candidate rehearsal for milestone 4.

## 3. Maintainability and presentation

### EXTRACT Separate independently changing decisions

Move one decision at a time out of [discovery](../../mcp_server/discovery.py)
and [findings](../../mcp_server/findings.py). Start with evidence filtering
and ranking, keeping request handling separate. Give each rule one owner
and a focused test. Preserve result order, pagination, usage events, error
behavior and score outputs. Compare each move against the G2 contract.

### TYPES Expand enforceable checks

Extend [the checked paths](../../pyproject.toml) to new modules and the
remaining discovery, findings and upload boundaries. Resolve diagnostics
by feature. Avoid blanket suppressions. Verify that disposable checks detect
a broken import and an invalid typed call. Update focused checks,
fault targets and mutation locations as ownership moves.

### GUIDE Make the repository approachable

Write a root README with a synthetic quickstart, supported inputs, limits on
interpretation, data leaving the system and links to test and operator guides.
Add a diagram following upload through publication, session reads, enrichment
and export. Explain how to diagnose an unavailable selection, stale session
and ambiguous result. Reconcile stale paths and policies in the active specs.

### G3 Verify the contributor experience

Follow the README in a clean checkout with no personal genome, credentials
or production catalogs. Run a synthetic query, reproduce a failure and
locate its owning test. Require working links, passing lint and type checks,
the shared checks and zero unexplained public differences from G2.

## 4. Production readiness

Prepare EVIDENCE, IMAGE and BENCH in parallel. FREEZE combines their changes
before the read-only verification tasks. Keep the candidate fixed even if a
test has to be retried on another machine.

### EVIDENCE Broaden independent comparisons

Extend the [independent fixtures](../../tests/data/evidence/README.md) beyond
the current single-chromosome interval. Add another chromosome, ambiguous
placements and coverage boundaries. Record source versions, checksums,
expected calls, abstentions and exclusions before running the candidate.
Compare retrieval, scoring and ancestry with their existing independent
checks. A model or panel change also requires the documented full ancestry
study. Report missing external inputs and keep the affected claim open.
These checks support specific software behaviors and cannot establish clinical validity.

### IMAGE Reuse the exact image under test

The [image checker](../../tests/check_image.py) currently builds a new image
and removes its tag on exit. Keep that default for CI. Add a path to verify
an existing immutable local image ID, check its reported commit and run the
same package and service scenarios without rebuilding or deleting it. Reject
an unexpected ID or commit. Exercise both paths on synthetic volumes before
freezing the candidate.

### BENCH Prepare a comparable performance baseline

The [scale runner](../../tests/check_scale.py) currently fixes the baseline
at `7dda8ac`. Preserve that default and support an explicit comparison
revision. Rehearse both baselines at 2,200 rows with the same checksummed
inputs. Confirm both old and new upload contracts produce the expected
rows, phase outcomes and queries before starting the expensive measurements.
The runner calls internal upload helpers and queries tools directly. Test
both historical revisions with the current runner. Preserve equivalent work
and report changes in what is measured. Keep connected-session checks in VERIFY.

### FREEZE Identify the release candidate

Integrate EVIDENCE, IMAGE and BENCH. After the last inventory update, freeze
the clean commit, dependencies, catalogs, fixture hashes and effective settings
without secrets. Build once from its tracked archive. Record the immutable
local image ID and any available registry digest separately. Make this image
available to VERIFY and DRILL until both finish. A change to the candidate
requires a new freeze and a repeat of all three checks.

### VERIFY Repeat the release checks

Run the shared checks on the frozen revision using IMAGE's existing-image
path for the Docker step. Compare all expected decisions,
counts and abstentions against independent fixtures using the documented
precision. Reconcile every public change since BASE with its regression test.

### DRILL Rehearse migration and rollback

Use the frozen image on isolated volumes. Exercise the
[migration procedure](#migrate-prepare-the-upgrade-and-rollback-procedure)
with representative legacy and current jobs. Check subject identity, variant
counts, coverage provenance, score freshness and downloaded snapshots before
switching. Interrupt and restart. Deliberately roll back to the saved image
and matching volume, then verify the old result. Record elapsed recovery
time and peak disk use. Keep old modification-time selectors away from mixed data.

### SCALE Measure production-sized workloads

Run the [scheduled performance checks](../../tests/README.md#scheduled-and-manual-performance-checks)
on the frozen revision. Use a dedicated runner or wait until VERIFY and DRILL
finish on a shared host. For each of `7dda8ac` and `12ce32d`, alternate five
baseline and candidate pairs at four million rows with 66 correct lookups
per trial. Use the same two CPUs and inputs within each comparison. Measure
median upload time, direct lookup latency and peak process RSS. Investigate
every warning above 20%. Enforce the five-second ancestry checks for the
cold call and fastest of three warm calls. Keep the second comparison separate
from the scheduled job's time budget. Record failures and timeouts.

### G4 Issue the release recommendation

Recommend release only when VERIFY, DRILL and SCALE cover the same candidate,
all 13 findings have evidence and performance warnings have a recorded
disposition. Hold on any wrong subject, unsupported confident call, incomplete
export, unexpected outbound data, failed recovery or missing required check.
Report a hold immediately if a prerequisite is blocked. Leave G4 open until
the evidence is complete. Reopen FREEZE and its dependent checks whenever
the candidate changes.
For each review finding, link its regression or rehearsal, result and candidate
ID. Record the rollback target and remaining limitations. Scope the decision
to the tested revision and image. A different merge commit or Fly rebuild
does not inherit this evidence. State which checks need repeating before
promotion. Keep live migration and deployment outside this roadmap.

## Shared checks

Use the [test guide](../../tests/README.md) for pinned setup and isolation.
Run focused cases with each change. At G1, G2, G3 and FREEZE the
lead stages new tests and fixtures, runs `python -m tests.run_suite --update-inventory`
when IDs change, reviews the inventory diff and commits the integrated inputs.
The runner copies tracked files. Image tests read Git HEAD. VERIFY uses only
the frozen revision.

At G1, G2, G3 and VERIFY, use a clean integrated commit. Save the four
reports from each order separately because the runner replaces them on
every invocation. Retain the output from failed attempts before retrying.

```sh
set -eu
run=test-results/release-readiness
mkdir -p "$run"
out=$(mktemp -d "$run/$(git rev-parse --short HEAD).XXXXXXXX")
printf '%s\n' "$out"
run_review_suite() {
  order=$1
  shift
  mkdir "$out/$order"
  result=0
  python -m tests.run_suite "$@" || result=$?
  for report in unittest upload coverage versions; do
    file="test-results/$report.json"
    if [ -f "$file" ]; then
      cp "$file" "$out/$order/"
    elif [ "$result" -eq 0 ]; then
      result=1
    fi
  done
  return "$result"
}
python -m ruff check
python -m mypy
run_review_suite default
run_review_suite shuffled --shuffle 37
PYTHONHASHSEED=37 python -m tests.check_candidate
PYTHONHASHSEED=37 python -m tests.check_mutations
```

Run `python -m tests.check_image` at G1–G3. At VERIFY use the frozen
image mode added by IMAGE. Preserve logs, package versions, test IDs,
coverage and the [interface comparisons](../../tests/README.md#comparing-public-interfaces)
for both HTTP and stdio under both refresh outcomes.

Review additions and removals in the test inventory. Require each reviewed
case exactly once per order, zero skips, the intended failure for every
deliberate fault and an explanation for every surviving mutation. Compare
both transports against the previous checkpoint. If a check fails, retain
the fixture, correct the owning change and rerun the affected checkpoint.
