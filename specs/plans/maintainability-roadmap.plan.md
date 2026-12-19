# Genoscope engineering roadmap · Correctness and maintainability

**Proposed 19 December 2026** · Reviewed revision `9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5` · [Task list with owners and dependencies](maintainability-tasks.json)

**First deliverable** — An upload with no evidence at the only site in a
polygenic score must never produce a fully covered, grade B finding. Demonstrate
the failure through the uploader and MCP before changing the calculation.
Keep the working controls alongside it.

**Release recommendation** — Hold broader use of the affected features.
Prepare a corrective release first. Keep routine refactoring out of that release.
Retain the [single-operator architecture](../../docs/architecture.md), SQLite,
atomic publication, session binding, verified downloads and local-first processing
from the [previous roadmap](release-readiness.plan.md).

**Maintainability target** — The hiring review rated this sample 7/10.
A 10/10 recommendation requires all [ten checks](#maintainability-scorecard)
on one candidate and an independent reviewer who can safely change a rule.
The scorecard is a proposed standard for this repository. A passing test count
alone cannot establish the rating.

## Delivery sequence

| Milestone | Work and accountable role | Exit evidence | Engineer-days |
|---|---|---|---:|
| 1 · Establish the baseline | Lead runs BASE. Quality introduces GUARD. | Reproductions, current contracts and a check against new debt | 2–4 |
| 2 · Repair decisions | Ingest, scoring and service owners deliver BUILD through UPGRADE. Lead runs SAFE. | All five review findings closed on a correction candidate or an explicit hold | 15–24 |
| 3 · Bound the scoring workload | Performance owns PROFILE and BOUND. | Whole-service memory and time measured with scoring enabled | 5–10 |
| 4 · Reduce change cost | Feature owners deliver the seven packages below. Quality owns ENFORCE and a maintainer owns GUIDE. | Full static coverage, focused tests and a current contributor guide | 25–40 |
| 5 · Reassess independently | Lead freezes one revision. Reviewers run VERIFY, DRILL, LOAD and CHANGE. | Separate release and maintainability decisions | 4–7 |

Allow **51–85 engineer-days** initially, assuming two engineers with access
to a product owner and an independent reviewer. Re-estimate after BASE and
PROFILE. External review delays and dedicated benchmark time are separate.
Milestones 3 and 4 can overlap after SAFE. Performance owns score code until
BOUND hands it to the scoring maintainer.

```mermaid
flowchart TD
    BASE --> GUARD --> SAFE
    BASE --> BUILD --> IDENT
    BASE --> REF --> IDENT
    BASE --> SCORE --> STORE
    IDENT --> STORE --> PAGES --> UPGRADE
    BASE --> POLICY --> UPGRADE --> SAFE
    SAFE --> Performance["PROFILE → BOUND → PRSTYPES"]
    SAFE --> Other["Six other maintenance packages"]
    Other --> ENFORCE
    Performance --> ENFORCE
    ENFORCE --> GUIDE --> FREEZE
    FREEZE --> Evidence["VERIFY · DRILL · LOAD · CHANGE"] --> REVIEW
```

### Findings and priorities

| Review finding | Priority | Tasks | Proof required |
|---|---|---|---|
| 1 · Unsupported scores | P0 | [SCORE](#score), [STORE](#store) | A missing site differs from an observed reference through lookup, score, summary and discovery. |
| 2 · Reference conflicts and unverified IDs | P0 | [REF](#ref), [IDENT](#ident) | One invalid upload fails before activation. A separate incorrect ID cannot produce a verified match. |
| 3 · Opposing user guidance | P0 | [POLICY](#policy) | One recorded decision covers the README, host instructions, prompts, skill, tools and client examples. |
| 4 · Pagination during refresh | P1 | [PAGES](#pages) | Each traversal is coherent or explicitly restarts, including changes with an unchanged total. |
| 5 · Wrong assembly at adoption | P1 | [BUILD](#build), [UPGRADE](#upgrade) | Every path rejects incompatible data without changing the prior selection. |
| Scoring omitted from the scale test | P1 | [PROFILE](#profile), [BOUND](#bound), [LOAD](#load) | The scoring phase runs, results match and peak memory fits the target machine. |
| Partial checks and costly changes | P2 | [GUARD](#guard), [seven packages](#maintenance-packages), [ENFORCE](#enforce), [GUIDE](#guide), [CHANGE](#change) | A new module cannot evade checks. A second contributor can change a rule locally. |

P0 work starts immediately. P1 work closes before a broader rollout. P2 work
can proceed separately. Until SAFE, avoid relying on unsupported ranks or
unverified ID matches, suspend legacy adoption and restart result lists after
a refresh. If a capability cannot be isolated reliably, hold that use case.
These are interim operating recommendations.

## 1. Establish the baseline

### BASE

Use a clean checkout of the reviewed revision, the [pinned environment](../../tests/README.md)
and synthetic inputs. Capture both [MCP transports](../../tests/README.md#comparing-public-interfaces)
and the reviewed test inventory. The original run passed 1,979 unit and
integration cases plus nine standalone uploads with zero skips and 88.84%
combined Python statement and branch coverage. Tests detected all 11
deliberate faults and 64 of 68 mutations. The project classifies the four
survivors as equivalent.

Recreate the cases below from the named tracked fixtures. The original local
observations, when available, are in `test-results/cto-review-9d60ca7/`.
No step depends on that ignored directory. Record the old output, intended
new output and an unchanged positive control for each case. Use the real
upload worker, including enrichment, and isolated local data. The
[reference fixture](../../tests/test_reference_bundle.py) stubs enrichment
during setup, so restore it for scoring tests. Start with the one-site case
in [SCORE](#score). Prove that the new assertion fails on `9d60ca7` for the
unsupported rank while both observed calls still pass.

Keep a record per revision under `test-results/maintainability/<sha>/`.
Include commands, versions, inputs, intended interface changes and failed
attempts. Use no personal records, production credentials or external
enrichment. One integration lead reviews shared test inventory, mutation
inventory and interface fixture changes at each handoff. Keep new tests and
the corresponding inventory change together. Use the [task list](maintainability-tasks.json)
for file ownership. Confirm new output paths before assignment and keep
one writer per file. Use a fixes branch during implementation because a
successful push to main can [trigger deployment](../../.github/workflows/deploy.yml).

### GUARD

Reproduce the following in a clean checkout with the pinned tools. The
expanded commands intentionally report debt on the reviewed revision.

```sh
python -m ruff check && python -m mypy
python -m mypy *.py mcp_server/*.py
python -m ruff check --select F,B,C901 --statistics *.py mcp_server/*.py
```

| Scope at baseline | Result |
|---|---|
| [Configured checks](../../pyproject.toml) | 36 directly checked files and four Ruff rules, clean |
| All 32 root and 52 server Python files | 643 mypy diagnostics in 39 files, including 483 untyped definitions and 66 missing variable annotations |
| Clinical, pharmacogenomics and lineage modules alone | 193 of the 643 diagnostics, including 168 annotation issues |
| Expanded Ruff | 4 Pyflakes and 45 Bugbear diagnostics, plus 73 functions above complexity 10, of which 21 exceed 20 |

The diagnostics identify review work. Confirm suspected behavior with a
failing test. Start by adding the nine already clean mypy targets, taking
direct coverage to **45/84**. Enable the current four Ruff rules on all 84
and remove the two unused imports in [build_pgx_data.py](../../build_pgx_data.py#L38)
and [prs_catalog_build.py](../../prs_catalog_build.py#L11).

Have CI compare discovered source paths with the checked scope. During the
transition, keep a reviewed list of outstanding files, diagnostic categories
and counts. Reject new unchecked files, added errors per file and new
functions over complexity 20. Require fixes to reduce the recorded allowance
in the same review. Prove the checks detect a new unlisted module, an
undefined name and a wrong return type. Remove the allowance at ENFORCE.

## 2. Repair decisions

Start BUILD, REF, SCORE and POLICY from BASE. REF and BUILD precede IDENT.
SCORE and IDENT precede STORE so the public schemas have one writer at a
time. PAGES uses the revision contract from STORE. Integrate the four paths
at UPGRADE. GUARD runs independently.

### BUILD

**Publication owner** · Reuse the [direct database check](../../mcp_server/publication.py#L60)
as one storage-build validator. Apply it inside the write transaction before
any mutation in `_switch`, on selected reads, during explicit job validation
and in export and migration checks. Keep query-coordinate conversion separate.

With [a marked legacy job](../../tests/test_active_publication.py#L42), set
`meta.build=GRCh38` and add a row at chromosome 1 position 100. Direct access
currently rejects it, yet adoption exposes it under GRCh37. Exercise missing,
blank, duplicate, unknown and incompatible metadata through direct access,
publication, adoption, rollback and restart. Verify the prior registry,
generation and candidate contents remain unchanged on rejection. A corrupt
active selection stays unavailable. A verified GRCh37 job still works,
including supported GRCh38 coordinate queries. Supply valid build metadata
in success fixtures that currently omit it. Keep explicit omission cases.

### REF

**Ingest owner** · In the synthetic VCF, change the reference base at
`chr3:5` from A to C. Today the pipeline logs `REF_MISMATCH`, activates
the job and returns its input `PASS` filter. Make reference disagreement a
hard error during [normalization](../../annotate_vcf.sh#L140). Propagate it
through [the worker](../../webapp.py#L794) distinctly from its recoverable
zero-new-ID warning. Preserve a clear reason and phase in job status.

Publish a valid A, then try the faulty B. Require a terminal failed B, no
eligible B downloads or enrichment and A still current for UI and MCP after
restart. Test mixed valid and invalid rows, both annotation paths and the
unchanged valid upload. A filter assigned upstream cannot certify reference
agreement.

### IDENT

**Ingest owner** · The fixture catalog places `rs1801133` at `chr1:10`.
Replace the sample with one unmatched row at `chr3:6 T>G` carrying that ID.
[Direct lookup](../../mcp_server/variant_lookup.py#L79) currently returns
the wrong location. Keep original identifiers separately from verified
matches. Clear the working ID before catalog annotation in both worker
paths. Only promote an allele-compatible normalized match from the selected
bundle. Record source, bundle version and match status.

Use the verified field for counts, lookup, joins, follow-up links and
literature requests. Preserve raw provenance for coordinate inspection and
describe it in annotated downloads. An input-only ID cannot become a
verified hit even when optional catalogs are missing. Test the wrong site,
wrong allele, aliases, merged or multiple IDs, split records, valid multiple
placements and a missing ID that annotation legitimately fills. Assert zero
outbound requests for the faulty ID even with remote enrichment allowed.

### SCORE

**Scoring owner** · Change the [whole-genome assumption](../implemented/prs-scoring.spec.md#L147)
and [scoring decision](../../mcp_server/scoring.py#L192) together. Use a typed
result for site evidence. Classify each mapped contribution exactly once as
observed, reference supported by a supplied callable interval, assumed,
imputed or unusable. Track estimated coverage separately as provenance.
A row count, estimated interval or absence from a sparse upload cannot
establish a measured call. Preserve explicit calls, split-record conflict
rules and the arithmetic for supported inputs.

**Proposed policy for review** — Set `variants_used` to observed plus
supplied-coverage-supported sites. Divide by the published count before
rounding. Withhold a rank on an invalid denominator, inconsistent counts,
no support or less than 90% supported coverage. The 90% proposal reuses
the current [discovery threshold](../../mcp_server/discovery.py#L672) and
needs product and domain review. A lower caller filter cannot override rank
eligibility. Return the reason and contribution counts even when a low
filter permits inspection of the raw result. Explain residual assumptions
on mixed scores. Retain stricter existing caveats. Quantify lost availability
for variant-only whole-genome uploads and document the supplied-coverage path.

Use `UPLOAD_VCF` with only `chr1:10` and a fictional one-site score at
`chr3:5`. For reproducibility, the test score has effect G, reference A,
weight 1, frequency 0.8 and 25 sorted EUR panel values (one zero, eight
ones, sixteen twos). Query `polygenic_scores` at both filters and
`discover(lens="polygenic_extremes", population="EUR", min_evidence="B")`.
The reviewed system returned a second-percentile grade B finding in the
first case.

| Change to the sample | Required score at `min_coverage=1` | Required behavior with the default filter |
|---|---|---|
| No coverage file, estimator skipped | Excluded | Zero supported sites, no percentile or highlight |
| BED marks `chr3 [4,5)` as `no_coverage` | Excluded | Gap reported, no percentile or highlight |
| Explicit reference call `0/0` | 1/1 used, second percentile | Observed call, eligible for discovery |
| Explicit call `0/1` | 1/1 used, 20th percentile | Observed call, outside the extremes |
| Supplied callable interval at the absent site | 1/1 supported | Reference inferred from coverage, distinguishable from an observation |
| Estimated depth alone, a filtered site or a conflicting observation | Excluded | Distinct reason for each, no confident reference |

Add mixed scores just below, at and above the approved cutoff, missing
catalog rows and a representative whole-genome control. Compare counts and
ranks with hand-calculated expectations independent of production helpers.

### STORE

**Scoring owner** · Persist the evidence counts and a completed refresh
revision in the same transaction as the rows. Update the [score store](../../mcp_server/prs_store.py),
[builder](../../build_prs_precomputed.py), reader, public schemas, tool
descriptions, summary, grading and discovery. Keep one eligibility decision
for every consumer, including best-per-trait selection. Distinguish withheld
results from a successful search with no extremes.

Advance `COVERAGE_VERSION` for genome-side changes. Advance `SCORING_VERSION`
and regenerate reference distributions if shared panel arithmetic changes.
Treat old, incomplete or inconsistent rows as stale. Withhold stale ranks
during rebuild. Prove the existing writer lock, coverage revision check and
catalog recheck still reject stale writes. Test a read-only database, a
crash mid-refresh, coverage replacement, restart and successful retry.
Run the SCORE table from multipart POST to MCP response and summary.

### POLICY

**Product owner and service owner** · Record a decision superseding the
conflicting parts of [O10](../original-feel/decisions.md#L86). The proposed
policy keeps the [README commitment](../../README.md#L71). Ask clients to
state what was observed and what was inferred, separate quoted published
guidance from personal instructions and direct health or medication decisions
to a qualified clinician for confirmation. Keep prescriptive use on hold
pending agreement.

Align [initialization](../../mcp_server/app.py#L24), [prompts](../../mcp_server/prompts.py),
[the client skill](../../skills/genoscope/SKILL.md), tool text, related
specifications and [steering tests](../../tests/test_steering_text.py#L740).
Replace the blanket prohibition with positive and negative checks. Preserve
citations, grade explanations and individual quality limitations. Record
reviewed synthetic responses for an absent site, a supported result, an
ambiguous match and a medication question. Record host, model, date and
prompt version. A host that ignores the guidance must be reported separately.
Static string tests cannot certify the generated answer.

### PAGES

**Service owner** · Run [the discovery fixture](../../tests/test_discover.py#L375)
with `prs=_PRS_MINI` and `precompute=False`. In one session request
`discover(lens="highlights", population="EUR", limit=4)`, let a real refresh
complete, then replay each returned call. At baseline the total changed
from 14 to 16, `rs107` repeated and `PGS030` disappeared. Keep the fixture
eligible under SCORE so this race still occurs.

Extend [page binding](../../mcp_server/pagination.py#L53) to cover the
ordered result or all mutable inputs affecting membership and order.
Include unavailable-to-ready transitions and replacement with the same
catalog signature. Bind to the state actually read while building the page.
If that state changes mid-request, discard the page. Return
`invalid_continuation` on stale replay and instruct the client to restart.
Keep `reconnect_required` for a changed subject.

Exercise both HTTP and stdio with a controlled barrier, identical totals
but reordered IDs, a failed refresh, response truncation and stable sources.
After a restart at page one, concatenated identities and order must exactly
match a fresh complete result. Check all affected paginated tools and
preserve existing global offset behavior.

### UPGRADE

**Recovery owner** · Extend the [operator runbook](../../DEPLOY.md#deploying-the-current-upload-format)
and [rehearsal](../../tests/rehearse_migration.py). Inventory active,
retained and direct databases, source availability, assembly, reference
bundle, ID provenance, score versions and disk headroom on copies.
Reprocess unverified uploads from originals. Without originals, preserve
the old data for recovery and block unverifiable interpretations. Never
stamp old IDs as verified or relabel an assembly to pass validation.

Rebuild affected scores, invalidate derived summaries and literature
artifacts where their inputs changed, then compare subject, known rows,
counts, grades and downloads before explicit activation. Preserve the prior
image, catalogs, registry and volume as a matched rollback set. Rehearse an
interruption and rollback to that set on isolated storage. Record time,
disk use, affected results, reconnect instructions and how operators notify
users of changed answers. Stop on any unexplained change.

### SAFE

**Integration lead** · Run the [shared checks](#shared-checks), upgrade
rehearsal and client examples against the integrated correction candidate.
Require every P0 and both P1 functional fixes, including positive controls,
with no open policy conflict. Record a separate decision for limited use.
Unverified client behavior or migration remains an explicit hold for that
use. Broader rollout also needs LOAD. No deployment is part of this plan.

## 3. Bound the scoring workload

### PROFILE

**Performance owner** · Keep the existing [four-million-row comparison](../../tests/README.md#scheduled-and-manual-performance-checks).
It [requires a skipped score phase](../../tests/check_scale.py#L129).
The separate review measurement with four tiny models rose from 140 MiB
at 250,000 sites to 468 MiB at one million. These single-process samples
cannot predict the service peak.

Add a second, explicitly score-enabled scenario. Use fixed synthetic
250k, 1M and 4M samples, measured and missing coverage, a small model and a
model matching the largest supported catalog shape. Pin model sizes,
fixture hashes, versions and CPU settings. Require real score rows and a
completed phase. Time initial precompute, an invalidated refresh with
concurrent reads and a warm restart that must reuse the cache. Record peak
memory for the entire process group using a dedicated cgroup, plus elapsed
time, temporary disk, lookup latency and correctness. Keep the 2,200-row
smoke scenario small enough for routine checks.

### BOUND

**Performance owner** · The [builder](../../build_prs_precomputed.py#L115)
retains all calls and materializes each model. If the measured workload
exceeds the budget, prototype bounded reads by
ordered genomic range, keeping all records at a position together. Stream
model rows, preserve accumulation order and retain a consistent coverage
snapshot, stale-writer checks and atomic replacement. Compare with the
corrected scalar implementation across window boundaries and interruption.
Keep the current implementation if it already meets all budgets. Record
the results and leave the benchmark in place either way.

**Proposed budget** — On a machine capped at 8 GiB, matching the
[deployment configuration](../../fly.toml), require a whole-service peak
of at most 6 GiB in every scored trial. Allow 2 GiB for headroom. No
out-of-memory exit, unexpected skip, partial cache or unexplained count,
percentile or ordering change is acceptable. Investigate time, memory or
latency regressions over 20% against the corrected baseline. A failed
baseline run is a capacity failure, never an omitted sample. Document
supported workload limits before claiming readiness.

## 4. Reduce change cost

### Maintenance packages

Each package owns a group of source files for static coverage. The manifest
lists the paths. Change only the files that need work. Count diagnostics
again after SAFE. The baseline totals below partition all 84 files and all
643 diagnostics without overlap. Each package can land in small reviews.

| Package | Files | mypy diagnostics | Primary design change and proof |
|---|---:|---:|---|
| CLINICAL | 2 | 68 | Split [clinical orchestration](../../mcp_server/clinical.py#L1066) into typed match, interpretation and rendering steps. Verify missing values, contradictions, redaction and stable output. |
| PGX | 2 | 90 | Separate [bundle validation](../../mcp_server/pgx.py#L236), site resolution and gene-specific rules. Check unsupported data, partial calls and full panel parity. |
| LINEAGE | 2 | 161 | Separate [panel parsing and validation](../../mcp_server/lineage.py#L349) from marker evidence and section rendering. Verify missing sections, defaults and abstentions. |
| ANCESTRY | 3 | 165 | Type the study input, comparison and report records. Split the study entry point into independently tested steps. Preserve the frozen comparisons and tie handling. |
| PRSTYPES | 13 | 62 | After BOUND, type coverage readers, catalog builders and cache writes end to end. Separate [score loading](../../mcp_server/polygenic_scores.py#L161), eligibility and presentation. Replay SCORE and refresh races. |
| SERVICE | 45 | 35 | Cover remaining server and web paths. Separate trait validation and evidence filtering from [discovery assembly](../../mcp_server/discovery.py#L1353). Test authentication, error mapping, pagination and registration. |
| BUILDERS | 17 | 62 | Type remaining offline readers and writers. Isolate input validation, aggregation and I/O in allele frequency and literature jobs. Compare outputs on malformed, empty and resumed inputs. |

**Rules for every package**

1. Start with behavior tests at the public boundary. Move code in a separate
   commit from any changed decision. Keep SQL, file access and network
   operations outside pure decisions. Use explicit typed records where
   tuples or dictionaries obscure missing values or provenance. Decode
   SQLite and external inputs once at their boundaries.
2. Keep one owner for each shared decision. In particular, reuse the build
   validator, verified-ID rule, score eligibility and stable-page checks.
   Preserve feature-specific interpretation. Extend the [fresh-process
   import tests](../../tests/test_import_boundaries.py) so builders and
   decision modules stay independent of server registration and FastAPI.
3. Review all 73 complexity warnings. Refactor the 21 functions above 20
   around independently testable decisions. Examples include the ancestry
   study entry point (65), PGx gene validation (40) and score reading (32).
   Retain straightforward code in the 11–20 range where extraction would
   obscure a rule. Moving branches into anonymous callbacks earns no credit.
4. Address optional values and incompatible argument types before missing
   annotations. Use narrow adapters or checked stubs for untyped libraries.
   For each `zip`, decide whether unequal lengths are valid and test it.
   Preserve framework behavior when resolving Ruff diagnostics. Reject broad
   ignores, blanket casts and unvalidated `Any` at a decision boundary.
5. For each handoff, the lead updates the checked scope, removes resolved
   allowances and reviews affected inventories. Require the focused tests,
   clean checks on that package and unchanged interface captures for pure
   moves. Create a separate corrective change for a confirmed runtime defect.

### ENFORCE

**Quality owner** · Make [the required CI job](../../.github/workflows/tests.yml)
and local command check all current root and server Python sources,
including future modules and subpackages. Confirm discovery against tracked
files. Keep typed definitions and checked bodies. Expand Ruff to Pyflakes
and Bugbear, with complexity 20 as the upper bound. Remove temporary debt
lists. Allow only specific, documented framework exceptions reviewed with
a test. Prove a newly added unchecked module, invalid return, omitted call
argument, excessive complexity and an offline import of the server each fail
the intended check. Keep registration side effects tested.

### GUIDE

**Maintainer** · Update the [decision map](../../docs/architecture.md),
[focused test table](../../tests/README.md#focused-checks) and upgrade
instructions as changes land. For assembly, IDs, score eligibility, paging
and host guidance, list the rule, owning function, public contract, smallest
failing example, fast command and any cache or migration consequence.
Provide one local command per area. On a prepared checkout, each should
run a meaningful regression within 60 seconds. Keep container and scale
checks separate. Verify links, test IDs and commands from a new checkout.

## 5. Reassess independently

### Shared checks

Apply these at SAFE and VERIFY. At each step record the exact revision,
the test IDs, intentional differences and evidence directory.

- Follow the [inventory procedure](../../tests/README.md#running-the-required-suites)
  for new tests. Run `python -m pip check`, `python -m ruff check`,
  `python -m mypy`, `python -m tests.run_suite` and
  `python -m tests.run_suite --shuffle 37`. Preserve each order's reports
  before the next overwrites them. Every reviewed ID must pass exactly once
  per order with zero skips. Inspect changed branches, including rejection
  paths. Explain each unreachable branch and any coverage decline.
- Run the [candidate checks](../../tests/README.md#candidate-checks),
  `python -m evals.semantic_retrieval_eval --frozen` and the
  [independent reference comparisons](../../tests/data/evidence/README.md).
  Preserve existing fault coverage. Add a deliberate regression for each
  of the six failure modes, counting the two ingest defects separately.
  Require the expected assertion to fail. Review all surviving mutations.
- Compare both transports with BASE, including errors, list order, public
  descriptions, schema defaults and caps. Approve an explicit list of
  intentional changes. Verify recovery with the exact candidate image.
  Keep a failing example and reopen its owning task on any unexplained
  difference. Repeat affected checks on the corrected revision.

### FREEZE

**Lead** · Integrate all packages. Record one clean commit, retained image
ID, dependency versions, fixture hashes and settings. Pin all four checks
below to that candidate. Changes after freeze require fresh evidence.
Use isolated storage for each run and a quiet host for timing.

### VERIFY

**Independent reviewer** · Repeat the shared checks, all six negative
cases, supported controls, static scope and client transcripts. Check the
approved policy against both host instructions and actual synthetic
responses. Mark unavailable checks as open.

### DRILL

**Recovery reviewer** · Repeat UPGRADE on copies using the retained image.
Verify interruption, prior selection, terminal job state, explicit rollback,
fresh and stale scores, incompatible builds and a missing source. Record
recovery time and disk usage against the runbook.

### LOAD

**Performance reviewer** · Run the existing full scale comparisons and
ancestry timing limits. Run five paired trials of the score-enabled 4M
workload against SAFE with identical inputs. Report each peak and the
medians. Verify the budget and explain every warning. Report the workload
as synthetic if a representative catalog is unavailable. Leave capacity
for that catalog unverified.

### CHANGE

**Contributor unfamiliar with these changes** · From a clean checkout,
use the guide to locate the score eligibility rule and the continuation
check within 15 minutes. In a disposable branch, add a failing mixed-coverage
case and change one eligibility boundary. In a second exercise, simulate a
source refresh that preserves the result count. Within 90 minutes total,
demonstrate both failures, the focused reruns, the minimal owning changes
and the expected compatibility impact. Exclude environment installation
and long suites from the clock. Record time, edits, questions and any help.
Repeat after addressing any undocumented dependency or duplicated rule.
Discard the exercise changes.

### Maintainability scorecard

Award one point for each demonstrated condition. An unrun check earns no
point. The original 7/10 was a review judgment. Record the first measured
score separately.

| Point | Required evidence at the frozen revision |
|---|---|
| 1 · Decision ownership | A reviewer traces all five mapped decisions to one owner each. Changing eligibility changes every relevant consumer consistently. |
| 2 · Dependency boundaries | Fresh-process import checks pass. An intentional server import in offline code fails. |
| 3 · Type safety | All production and builder Python files are direct mypy targets with zero errors and no temporary exclusions. |
| 4 · Readability | Expanded lint passes. No function exceeds complexity 20. A reviewer can name the responsibility of each extracted unit. |
| 5 · Regression strength | Both suite orders pass. Every review failure has a positive control and an effective negative test. No unexplained mutation survives. |
| 6 · Stable interfaces | Both transport comparisons show only approved changes. A refreshed list cannot silently lose or duplicate findings. |
| 7 · Safe upgrades | The independent drill proves old data is validated, affected results rebuilt or withheld, and rollback works. |
| 8 · Predictable resource use | The scored workload meets its memory budget and every performance warning has a recorded disposition. |
| 9 · Contributor experience | A clean checkout passes the guide checks and both timed change exercises without undocumented assistance. |
| 10 · Lasting enforcement | CI catches a new unchecked file and planted violations. The owner map, tests and decision records agree with the code. |

### REVIEW

**Lead** · Prepare an internal assessment with the revision, a link to
each result, open risks, owner and next check. Record the release decision
and the score separately. Recommend **10/10** only at ten demonstrated
points with all review findings closed. Reassess on the next two changes
to shared rules. Reopen any criterion that no longer holds.
