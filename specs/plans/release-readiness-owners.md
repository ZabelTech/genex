# Release readiness ownership

**Astra + High · One integration lead with up to three concurrent specialists.**
The most consequential errors let a correct-looking result refer to the
wrong genome. Keep activation, sessions and pagination with Publication.
Give the final checks to people or agents who did not implement the changes.

These are proposed assignments for the [roadmap](release-readiness.plan.md).
The [task manifest](release-readiness-tasks.json) records the owner and
preferred settings for each task. Use inherited settings when required.
The manifest uses `xhigh` for Extra High. A single worker can cover compatible
roles in successive waves. Release their slot at handoff.

## Decisions and handoffs

- **Lead** owns integration, shared inventory changes, G1–G3, the candidate
  record and the G4 recommendation. The lead verifies the combined revision,
  assigns one writer per file and resolves disagreements with a failing
  example or a comparison against primary evidence.
- **Publication and Genotypes** need the most judgment. Recovery must
  distinguish a failed switch from a committed one. Contradictory calls can
  look like valid split records. The checks use interrupted activation,
  two connected sessions and permutations of observations.
- **Ingest** keeps the worker, reference checks, optional artifacts,
  snapshots and outbound policy together. **Privacy** handles credentials
  and usage data. **Contracts** checks public inputs, cache integrity, direct
  databases and static analysis. **Delivery** owns workflows, the migration
  procedure, contributor guide and image tooling.
- **Evidence** develops reference cases separately from Genotypes.
  **Performance** prepares the benchmark. Assign **Reviewer**, **Recovery**
  and **Measurement** to three fresh reviewers with read-only access for VERIFY, DRILL
  and SCALE. They receive the frozen inputs and commands. Collect their
  results separately before comparing them. These checks are independent
  of authorship. The published review and fixtures make them nonblind.

Budget roughly **1.3–1.6 times solo model usage** for isolated contexts,
handoffs and independent checks. This planning estimate assumes stable
interfaces and one shared set of checks per integrated candidate. It excludes
compute for Docker, benchmarks and external studies. Parallel work is most
useful for disjoint code paths and separate verification. The upload chain
stays sequential to avoid conflicting edits.

**Lower-usage option** — Keep one implementation owner at a time, reuse
context across related tasks and run the independent checks sequentially
with fresh reviewers. This saves coordination work at the cost of elapsed
time. Retain the same acceptance tests.

## Schedule

Use each row’s prerequisites to decide when work can start. Rows sharing a
wave can run together. Wave numbers show one feasible order. A later task
may start once its prerequisites are integrated and its owner, files and
worker slot are free. Reserve separate resources for SCALE or run it after
VERIFY and DRILL. The lead uses Astra + High throughout.

| Wave | Task | Needs | Owner | Preference | Deliverable and check |
|---:|---|---|---|---|---|
| 1 | [BASE](release-readiness.plan.md#base-capture-the-failures) | Reviewed tip | Lead | Lead default | Pin the reference and capture the failure on both transports, including a switch between pages. |
| 2 | [PRCHECK](release-readiness.plan.md#prcheck-test-the-image-before-merge) | BASE | Delivery | Sol + Medium | Prove a publication fault fails the PR check and existing main and scheduled checks still run. |
| 2 | [ACTIVE](release-readiness.plan.md#active-give-the-active-genome-a-durable-identity) | BASE | Publication | Astra + Extra High | Make activation durable. Kill the worker on either side of the switch and corrupt the selected result. |
| 2 | [PLACE](release-readiness.plan.md#place-resolve-ambiguous-variant-locations) | BASE | Genotypes | Astra + High | Show every placement permutation produces the same defensible answer or abstention. |
| 3 | [SESSION](release-readiness.plan.md#session-bind-clients-to-one-publication) | ACTIVE | Publication | Astra + Extra High | Keep concurrent HTTP and stdio sessions isolated through replacement, restart and rollback. |
| 3 | [CONFLICT](release-readiness.plan.md#conflict-use-one-rule-for-contradictory-observations) | PLACE | Genotypes | Astra + Extra High | Distinguish contradictions from unused alleles across consumers and check score freshness. |
| 4 | [PAGES](release-readiness.plan.md#pages-keep-continuations-on-the-same-genome) | SESSION | Publication | Astra + High | Replay capped continuations across all six tools and reject stale or mismatched pages. |
| 5 | [G1](release-readiness.plan.md#g1-verify-correctness) | PAGES, CONFLICT, PRCHECK | Lead | Lead default | Integrate the selection and scoring paths. Recheck journal recovery, interface changes and findings 1–4. |
| 6 | [WORKER](release-readiness.plan.md#worker-guarantee-a-terminal-job-state) | G1 | Ingest | Sol + High | Exercise failed submission, startup and teardown. Check cleanup and the next upload. |
| 6 | [INPUT](release-readiness.plan.md#input-validate-public-queries-consistently) | G1 | Contracts | Sol + High | Match tool and resource errors, including reversed intervals and damaged-catalog reporting. |
| 6 | [ACCESS](release-readiness.plan.md#access-limit-retained-data-and-credential-lifetime) | G1 | Privacy | Astra + High | Check token expiry, existing credentials and value-free usage events against the documented policy. |
| 7 | [REFERENCE](release-readiness.plan.md#reference-match-preflight-to-annotation) | WORKER, ACCESS | Ingest | Sol + High | Use the same reference bundle through preflight and annotation. Reject mismatches early. |
| 7 | [CACHE](release-readiness.plan.md#cache-reject-impossible-summary-counts) | G1 | Contracts | Sol + Medium | Reject inconsistent summaries, prove live fallback and retain the valid fast path. |
| 7 | [RELEASE](release-readiness.plan.md#release-reject-stale-automatic-releases) | G1 | Delivery | Astra + High | Replay out-of-order completions and tip lookup failures against a deployment stub. |
| 8 | [DIRECT](release-readiness.plan.md#direct-check-the-assembly-of-direct-databases) | REFERENCE, INPUT, CACHE | Contracts | Sol + High | Verify direct database assembly checks against positive and negative fixtures and staged builds. |
| 9 | [ARTIFACTS](release-readiness.plan.md#artifacts-publish-only-completed-outputs) | DIRECT | Ingest | Astra + High | Withhold partially successful outputs after restart across status, downloads and literature reads. |
| 10 | [EXPORT](release-readiness.plan.md#export-serve-consistent-sqlite-snapshots) | ARTIFACTS | Ingest | Astra + High | Verify a standalone snapshot under concurrent writes, interrupted transfers and low disk space. |
| 11 | [EGRESS](release-readiness.plan.md#egress-make-remote-enrichment-explicit) | EXPORT | Ingest | Astra + High | Check opt-in choices through subprocesses. Count attempts for every index combination. |
| 12 | [MIGRATE](release-readiness.plan.md#migrate-prepare-the-upgrade-and-rollback-procedure) | EGRESS, RELEASE | Delivery | Astra + High | Rehearse the upgrade twice on copies. Prove the original data and rollback pair survive. |
| 13 | [G2](release-readiness.plan.md#g2-verify-reliability-and-privacy) | MIGRATE | Lead | Lead default | Integrate the upload, API and policy changes. Recheck G1 and require evidence for findings 5–13. |
| 14 | [EXTRACT](release-readiness.plan.md#extract-separate-independently-changing-decisions) | G2 | Genotypes | Sol + High | Move filtering and ranking separately. Match G2 output and exercise each new code path. |
| 15 | [TYPES](release-readiness.plan.md#types-expand-enforceable-checks) | EXTRACT | Contracts | Sol + High | Expand static checks and catch two deliberate faults without losing mutation coverage. |
| 15 | [GUIDE](release-readiness.plan.md#guide-make-the-repository-approachable) | EXTRACT | Delivery | Sol + Medium | Write a working synthetic quickstart and diagram showing data flows and recovery paths. |
| 16 | [G3](release-readiness.plan.md#g3-verify-the-contributor-experience) | TYPES, GUIDE | Lead | Lead default | Run the guide from a clean checkout, check links and reconcile the G2 contract. |
| 17 | [EVIDENCE](release-readiness.plan.md#evidence-broaden-independent-comparisons) | G3 | Evidence | Astra + High | Record independently derived fixture expectations, provenance and external study requirements. |
| 17 | [IMAGE](release-readiness.plan.md#image-reuse-the-exact-image-under-test) | G3 | Delivery | Sol + High | Verify a retained image by ID and commit. Reject a mismatch and preserve default CI behavior. |
| 17 | [BENCH](release-readiness.plan.md#bench-prepare-a-comparable-performance-baseline) | G3 | Performance | Sol + High | Rehearse both comparison revisions at 2,200 rows with identical inputs and full correctness checks. |
| 18 | [FREEZE](release-readiness.plan.md#freeze-identify-the-release-candidate) | EVIDENCE, IMAGE, BENCH | Lead | Lead default | Record one clean SHA, retained image ID, dependencies, catalogs, configuration and fixture hashes. |
| 19 | [VERIFY](release-readiness.plan.md#verify-repeat-the-release-checks) | FREEZE | Reviewer | Astra + High | Independently check the frozen contracts, shared suites, image and reference outcomes. |
| 19 | [DRILL](release-readiness.plan.md#drill-rehearse-migration-and-rollback) | FREEZE | Recovery | Astra + High | Rehearse forward migration, interruption and rollback. Verify the restored result and recovery cost. |
| 19 | [SCALE](release-readiness.plan.md#scale-measure-production-sized-workloads) | FREEZE | Measurement | Sol + High | Run the full comparisons and ancestry timings. Recompute the metrics from individual trials. |
| 20 | [G4](release-readiness.plan.md#g4-issue-the-release-recommendation) | VERIFY, DRILL, SCALE | Lead | Lead default | Reconcile all three reports against FREEZE and issue the release or hold recommendation. |

## Review and corrections

Send each owner the integrated base SHA, the linked brief, the manifest
entry and the prerequisite outputs. Use a separate checkout per active
assignment. The lead reviews file ownership, patch and evidence before
releasing dependents. For read-only checks, use the same frozen revision
and identify the image used for service checks.

When a check fails, the original owner corrects the defect. Lead integrates
the fix, issues the new candidate record and returns the original reproducer
to the reviewer. After any candidate change, repeat VERIFY, DRILL and SCALE
before G4. If evidence is unavailable, name the gap and its owner, report
a hold and keep the affected checkpoint open. G4 is a recommendation only.

## Assignment prompts

Each expandable brief is for a future authorized assignment. Use local keys,
synthetic or versioned public inputs and isolated test volumes. The six lead
tasks stay in the schedule.

<details>
<summary>PRCHECK · Delivery · Sol + Medium</summary>

> Genex PRCHECK. Use the integrated SHA and outputs supplied by Lead after BASE (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for PRCHECK. Using the candidate workflow and release tests, add the image and interruption check to pull requests with read-only permissions. Inject a publication fault in a disposable copy. Demonstrate failure locally and preserve main and scheduled checks. Distinguish rehearsal results from hosted evidence. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>ACTIVE · Publication · Astra + Extra High</summary>

> Genex ACTIVE. Use the integrated SHA and outputs supplied by Lead after BASE (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for ACTIVE. Give the web UI and MCP resolver a shared durable active selection. Keep the publication ID distinct from each activation generation. Test both commit boundaries, missing or corrupt results, a busy database, cleanup racing an upload and same-path replacement. Return the resolver contract for SESSION and the recovery case for G1. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>PLACE · Genotypes · Astra + High</summary>

> Genex PLACE. Use the integrated SHA and outputs supplied by Lead after BASE (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for PLACE. Resolve aliases and duplicate placements before interpreting coverage. Keep incompatible observations in the ambiguity decision. Permute covered, uncovered, filtered and occupied locations. Show that raw multi-record lookups survive and that ambiguous sites never imply reference. Supply the decision cases to CONFLICT. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>SESSION · Publication · Astra + Extra High</summary>

> Genex SESSION. Use the integrated SHA and outputs supplied by Lead after ACTIVE (Publication). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for SESSION. Use ACTIVE’s selection contract to bind a publication at initialization on HTTP and stdio. Check empty, simultaneous and stale sessions, nested reads, resources and literature overrides. Publish between initialization and the first call and during a read. Return the reconnect contract and demonstrate rollback isolation for PAGES. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>CONFLICT · Genotypes · Astra + Extra High</summary>

> Genex CONFLICT. Use the integrated SHA and outputs supplied by Lead after PLACE (Genotypes). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for CONFLICT. Use the placement cases and original observation rows to distinguish a contradiction on the same allele from an unused split allele. Test both orders through traits, findings, lineage and scoring. Verify cache freshness and report any changed score semantics, required distribution versions and remaining uncertainty for G1. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>PAGES · Publication · Astra + High</summary>

> Genex PAGES. Use the integrated SHA and outputs supplied by Lead after SESSION (Publication). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for PAGES. Use SESSION’s generation contract to bind later genome pages to the original query and offset. Exercise all six paged tools, including custom clinical and vocabulary caps. Replay the emitted calls on both transports, check response sizes and gaps, and reject stale pages after reconnect and rollback. Preserve global catalog access. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>WORKER · Ingest · Sol + High</summary>

> Genex WORKER. Use the integrated SHA and outputs supplied by Lead after G1 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for WORKER. Trace the upload from executor submission through keep-awake teardown. Inject rejected submission, bad configuration and thread failure. Prove cleanup and a later upload succeed, the counter is balanced and a completed activation survives teardown. Return lifecycle expectations for REFERENCE. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>INPUT · Contracts · Sol + High</summary>

> Genex INPUT. Use the integrated SHA and outputs supplied by Lead after G1 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for INPUT. Make variant and region validation consistent before SQL and liftover. Exercise mixed forms, oversized coordinates, reversed input and valid reverse mappings. Check the damaged SNPedia prelude through individual lenses and decks for one typed error and one usage event. Return the relevant fixtures for DIRECT. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>ACCESS · Privacy · Astra + High</summary>

> Genex ACCESS. Use the integrated SHA and outputs supplied by Lead after G1 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for ACCESS. Evaluate the proposed one-hour lifetime and metadata-only telemetry against existing client behavior. Implement and document the selected policy in the candidate. Exercise expiry, refresh on and off, old tokens, overrides and emergency rotation with local keys. Search default events for synthetic argument and continuation values. Hand the effective configuration to REFERENCE. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>REFERENCE · Ingest · Sol + High</summary>

> Genex REFERENCE. Use the integrated SHA and outputs supplied by Lead after WORKER (Ingest) and ACCESS (Privacy). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for REFERENCE. Use the new worker boundary and configuration to pass the exact preflight reference paths to annotation. Run a tiny GRCh37 reference end to end and reject an unsupported build, mixed naming or missing index before annotation. Preserve GRCh38 query liftover. Give DIRECT the assembly metadata contract. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>CACHE · Contracts · Sol + Medium</summary>

> Genex CACHE. Use the integrated SHA and outputs supplied by Lead after G1 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for CACHE. Validate stored nested statistics and fall back to live calculation when the data is inconsistent. Reproduce the one-row genome reporting zero, test impossible subgroup counts and prove a complete cache avoids a live scan. Hand the supported and damaged fixtures to DIRECT. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>RELEASE · Delivery · Astra + High</summary>

> Genex RELEASE. Use the integrated SHA and outputs supplied by Lead after G1 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for RELEASE. Use the checked workflow triggers and a credential-free stub. Rehearse a newer successful main push followed by an old successful rerun, a failed tip lookup and a PR event. Verify only the current push reaches the stub and the stale run cannot cancel it. Give MIGRATE the release and rollback conditions. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>DIRECT · Contracts · Sol + High</summary>

> Genex DIRECT. Use the integrated SHA and outputs supplied by Lead after REFERENCE (Ingest) and INPUT (Contracts) and CACHE (Contracts). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for DIRECT. Use the reference contract and the input and cache fixtures to validate assembly metadata in direct database mode. Update verified positive fixtures and preserve explicit missing and mismatched cases. Recheck both transports and staged builder inputs. Report the reprocessing path and compatibility impact. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>ARTIFACTS · Ingest · Astra + High</summary>

> Genex ARTIFACTS. Use the integrated SHA and outputs supplied by Lead after DIRECT (Contracts). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for ARTIFACTS. Stage literature outputs privately and track completion per stage. Include a zero exit with failed requests, legitimate no-hits, an interrupted batch and failed archive creation. After restart compare status, direct downloads and MCP reads. Distinguish optional failure from a killed worker before activation. Give EXPORT the public artifact rules. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>EXPORT · Ingest · Astra + High</summary>

> Genex EXPORT. Use the integrated SHA and outputs supplied by Lead after ARTIFACTS (Ingest). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for EXPORT. Use the completed-artifact rules to provide a consistent SQLite snapshot. Commit in WAL mode with the writer open and refresh concurrently. Verify the copy in isolation, test range validators and exercise cancellation, low space and cleanup after restart. Record the expected storage overhead for MIGRATE. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>EGRESS · Ingest · Astra + High</summary>

> Genex EGRESS. Use the integrated SHA and outputs supplied by Lead after EXPORT (Ingest). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for EGRESS. Enforce explicit upload choices for outbound stages with local-only defaults. Use test doubles and blocked external traffic, including child processes. Check both indexes, either index and neither, missing reference sites, omitted API fields and resumed jobs. Supply attempted-call counts and the policy needed for migration. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>MIGRATE · Delivery · Astra + High</summary>

> Genex MIGRATE. Use the integrated SHA and outputs supplied by Lead after EGRESS (Ingest) and RELEASE (Delivery). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for MIGRATE. Use the integrated format, outbound policy and release safeguards to write the upgrade and rollback procedure. On synthetic copies inventory legacy, mixed and direct installations twice. Check missing sources, insufficient space, failed switches and untouched originals. Return a runnable rehearsal, source checksums and a matching rollback pair for DRILL. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>EXTRACT · Genotypes · Sol + High</summary>

> Genex EXTRACT. Use the integrated SHA and outputs supplied by Lead after G2 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for EXTRACT. Use the G2 contract as the baseline. Separate evidence filtering and ranking in independently testable changes. Demonstrate the new code runs and compare ordering, pagination, errors, score outputs and usage events. Send the ownership map and focused test commands to TYPES and GUIDE. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>TYPES · Contracts · Sol + High</summary>

> Genex TYPES. Use the integrated SHA and outputs supplied by Lead after EXTRACT (Genotypes). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for TYPES. Use the extracted module map to extend Ruff and mypy across the remaining boundaries. Resolve diagnostics by feature. Demonstrate that disposable broken-import and invalid-call examples fail for the intended reason and that fault and mutation targets still exercise the moved code. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>GUIDE · Delivery · Sol + Medium</summary>

> Genex GUIDE. Use the integrated SHA and outputs supplied by Lead after EXTRACT (Genotypes). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for GUIDE. Use the integrated feature map and operating policies to write the root quickstart and architecture diagram. Show a synthetic query, how to trace a decision, which data leaves the service and how to recover from a stale session or unavailable result. Return clean-checkout commands and link checks for G3. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>EVIDENCE · Evidence · Astra + High</summary>

> Genex EVIDENCE. Use the integrated SHA and outputs supplied by Lead after G3 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for EVIDENCE. Derive expectations from versioned external records or independently specified fixtures before comparing candidate output. Add a second chromosome, ambiguous placements and coverage boundaries. Record exclusions, checksums and study prerequisites. Identify whether the full ancestry study applies. Return the frozen inputs and limitations for VERIFY. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>IMAGE · Delivery · Sol + High</summary>

> Genex IMAGE. Use the integrated SHA and outputs supplied by Lead after G3 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for IMAGE. Add a way to verify a retained immutable image ID and commit through the original package and service scenarios. Test mismatches, prove the retained image survives and preserve the ordinary CI build and cleanup path. Return the exact build and reuse commands to FREEZE. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>BENCH · Performance · Sol + High</summary>

> Genex BENCH. Use the integrated SHA and outputs supplied by Lead after G3 (Lead). See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Edit only the files reserved for BENCH. Keep the legacy scale baseline and allow explicit revision selection. Rehearse 7dda8ac and 12ce32d against the candidate at 2,200 rows with identical checksummed inputs. Compare processing phases and all queries. Provide SCALE with commands, required revisions and a metric definition, including direct tool latency. Send Lead the patch, tested SHA, checks and any gaps or blockers. No push or live deployment.

</details>

<details>
<summary>VERIFY · Reviewer · Astra + High</summary>

> Genex VERIFY. Use Lead’s FREEZE record with the exact SHA and image ID. See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Work independently in a read-only checkout with disposable outputs. Independently review the frozen revision against the review requirements and primary fixtures. Derive expected outcomes before comparing the recorded results. Repeat the shared checks, retained-image scenarios, interface comparisons and applicable ancestry study. Report exact mismatches with reproducing inputs and distinguish missing evidence from demonstrated failures. Send Lead the tested SHA, evidence, unrun checks and blockers. No push or live deployment.

</details>

<details>
<summary>DRILL · Recovery · Astra + High</summary>

> Genex DRILL. Use Lead’s FREEZE record with the exact SHA and image ID. See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Work independently in a read-only checkout with disposable outputs. With the retained image and the isolated rollback pair, rehearse the documented migration on representative synthetic volumes. Check identity, counts, coverage, scores and snapshots before switching. Interrupt, restart and restore the old image with its matching volume. Return verified results, peak storage, recovery time and any reproducible failure. Send Lead the tested SHA, evidence, unrun checks and blockers. No push or live deployment.

</details>

<details>
<summary>SCALE · Measurement · Sol + High</summary>

> Genex SCALE. Use Lead’s FREEZE record with the exact SHA and image ID. See `specs/plans/release-readiness.plan.md` and `specs/plans/release-readiness-tasks.json`. Work independently in a read-only checkout with disposable outputs. Use the frozen checkout and benchmark commands on isolated resources, or wait for other checks on a shared host. For each baseline run five alternating pairs at four million rows and validate 66 lookups per trial. Recompute medians, check both ancestry timing limits and investigate warnings above 20%. Return raw trials, timeouts and comparisons. Send Lead the tested SHA, evidence, unrun checks and blockers. No push or live deployment.

</details>
