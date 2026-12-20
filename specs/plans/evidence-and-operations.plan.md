# Genoscope evidence and operations roadmap

**Proposed on 20 December 2026 for the single-operator service.** First stop unsupported results and wrong subject details from reaching an operator. Then make inferred evidence visible, bound upload work and prove which release and data can be trusted. The near-term decision is whether the corrections are safe to integrate. Production release and interpretation approval have separate owners.

[Findings](#findings) · [Baseline recipes](#baseline-recipes) · [Milestones](#milestones) · [Assignments](#assignments) · [Briefs](#briefs) · [Scorecard](#scorecard) · [Review record](#review-record) · [Task manifest](evidence-and-operations-tasks.json) · [Roadmap index](engineering-roadmap.md)

**Execution at a glance.** The 31 tasks address 25 findings and preserve four controls. [Start with BASE](#base). Make [EXIT](#exit) the first decision on whether to integrate the containment changes. [DECIDE](#decide) requires a second, fully integrated revision and separate evidence for each remaining hold. The graph reaches five simultaneous delegated jobs.

Both the nine-pass review of 20 December and this planning baseline refer to `a55072c1d66e4bfdfee66df83fff086ae36ceb49` on `codex/genoscope-review-fixes`. The tree was clean before these planning files. The [previous roadmap](maintainability-roadmap.plan.md) addressed an earlier revision. Its run and scorecard remain historical. Reserve `test-results/evidence-and-operations/` for a new run. No work has started under this plan.

The source is the local CTO review, sections 1–6, engineering assessment, verification and loop notes in `test-results/cto-review-a55072c/review.md`. This ignored record and its probes are optional. The cases below work without access to private notes. The final two reviews added corroboration. No claim is made that the codebase has no other defects. No item below is known fixed at the planning revision. Repeated examples share a row only when the remedy and test coincide.

Keep one operator, one service writer, one machine and the existing public transports. Exclude multi-tenant scaling, unrequested module rewrites, live data changes, external searches, publication and deployment. Treat prior results relying on contradictory coverage as suspect pending inventory. Keep uncertain score promotions under review. Until the form is corrected, verify subject information afresh on each upload and recheck selection after a failed cleanup.

## Findings

P0 blocks reliance on affected evidence. P1 covers wrong-person, misleading-output, destructive-operation, privacy and release risks. P2 limits maintainability, claims or expansion. C is containment, E is evidence and clients, O is operation, R is release preparation and F is independent verification. Arrows lead from responsible work to proof. Short Python filenames in evidence references refer to the preceding package. The grade, labels and numbers are observed software outputs or proposed test inputs. They convey no clinical conclusion.

| ID | Priority · milestone | What the review established at the baseline | Work → proof required |
|---|---|---|---|
| F01 | P0 · C | `build_callable_regions.py:65–92,170–230` accepts explicit callable with zero depth. The explicit-status behavior predates this branch on local main. Thresholds also permit zero. | [TRACK](#track) → [PROBE](#probe) rejects contradictions before replacement, preserves legal forms and old state. |
| F02 | P0 · C | `mcp_server/coverage.py:77–136`, `variant_lookup.py:109` and `scoring.py:219–231` turn that row into a reference and an eligible 9/10 score. `tests/test_review_coverage.py:87` already guards other failed replacements. | [TRACK](#track), [GUARD](#guard) → [PROBE](#probe), [RESULT](#result) compare scalar and batch calls, raw sums, ranks, previous selection and cache. |
| F03 | P0 · C | `mcp_server/pgx.py:278–284` can turn 45 such sites with no rows into a moderate-confidence TPMT phenotype. | [GUARD](#guard) → [PROBE](#probe), [RESULT](#result) prevent this for imports and existing databases and retain genuine positive controls. |
| F04 | P0 · C | Older evidence and derived results can persist. `mcp_server/prs_store.py:15–27` versions cache inputs. How many volumes, exports or users are affected is unknown. | [MAP](#map), [GUARD](#guard) → [PROBE](#probe), [DRILL](#drill) classify each path, isolate affected or unverifiable data, prove a clean rebuild and safe rollback. Operator inventory remains separate. |
| F05 | P1 · E | `mcp_server/pgx.py:278,726,1106`, `specs/pharmacogenomics/spec.md:542` and `tests/test_pharmacogenomics.py:875` count inferred reference as measured even on valid supplied regions. The confidence cap matters. A regional mean does not record a site genotype. | [RULES](#rules), [PGX](#pgx), [GUIDE](#guide) → [RESULT](#result) distinguish evidence in counts, messages, grade and actionability under D23(b) in `specs/claim-evidence/decisions.md:117`. Track domain concurrence separately. |
| F06 | P1 · E | `mcp_server/scoring.py:235,308`, `polygenic_scores.py:269–282`, `discovery.py:712` apply the documented count rule. A 95% supported but weight-sensitive score can still earn a grade B extreme. `tests/test_prs.py:593` tests the flag and `tests/test_discover.py:1466` tests exclusion. | [RULES](#rules), [TAIL](#tail), [GUIDE](#guide) → [RESULT](#result) test counterfactual stability and keep stable controls, raw arithmetic and range warnings. |
| F07 | P2 · E | `mcp_server/pgx.py:6,957–998` promises unanimity and all diplotypes. D18 in `specs/pharmacogenomics/decisions.md:88` and `tests/test_pharmacogenomics.py:292,327,1738` support a unique best with alternatives and caps. The preamble is stale and the registered tool at `pgx.py:1515` also overpromises. | [PGX](#pgx) → [RESULT](#result), [CHANGE](#change) reconcile preamble, related spec, executable examples and current decision. No policy reversal from prose alone. |
| F08 | P1 · C | `templates/index.html:265–297` retains name, sex and age while resetting permissions. `webapp.py:896` and `mcp_server/genome_summary.py:189` faithfully store and expose them. `tests/test_upload.py:102` omits fields by hand. | [TAB](#tab) → [BROWSER](#browser), [OPERATE](#operate) verify two files, two summaries, pending edits, failure and retry in one tab. |
| F09 | P1 · C | `webapp.py:1296–1323` can clear selection durably then return 503. `templates/index.html:358–381` retains the old served and ready messages. See `specs/userinterface.spec.md:97`. | [TAB](#tab) → [BROWSER](#browser), [OPERATE](#operate) reconcile 409, partial deletion, network loss and late polls. No unverified ready link. |
| F10 | P1 · C | That same cleanup action deletes all jobs. The user needs explicit scope and a way to cancel. | [TAB](#tab) → [BROWSER](#browser) require confirmation of scope and zero requests after cancellation. |
| F11 | P2 · E | `mcp_server/discovery.py` and `pgx.py` contain 1,889 and 1,535 lines and multiple decisions. Size signals review cost. Policy duplication is the testable concern. | [RULES](#rules), [TAIL](#tail), [PGX](#pgx), [GUIDE](#guide) → [CHANGE](#change) perform two narrow changes without duplicating decisions. Extract only a seam the change needs. |
| F12 | P2 · E | `tests/test_independent_evidence.py:97` and `tests/data/evidence/README.md:41–52` cover 24 source records, 25 normalized rows, one HG002 chromosome 1 interval. Expected rows and the tiny annotation catalog share a truth file. | [CASES](#cases) → [RESULT](#result) preserve the normalization test and independently establish catalog provenance and broader coverage or hold those claims. |
| F13 | P1 · E | `tests/data/evidence/README.md:104–126` uses constructed clinical and PGx controls. Representative accuracy, abstention and sensitivity remain unmeasured. | [CASES](#cases), [RULES](#rules) → [RESULT](#result) require independent labeled conflicts, sparse assays, multiple populations and reasons for abstaining before broader claims. |
| F14 | P1 · O | `webapp.py:185–190,276,1296` uses process-local busy state. A second interpreter can delete the running owner's job. This is outside the topology in `specs/userbackend.spec.md:12`. | [LOCK](#lock) → [OPERATE](#operate), [DRILL](#drill) deny a second writer before recovery and verify ownership across kill and restart. |
| F15 | P1 · O | `webapp.py:1130–1238` saves files before submission. One worker and a 500 MiB per-file limit leave queued work and multipart spool use unbounded. | [LIMIT](#limit), [BOUND](#bound) → [OPERATE](#operate) refuse over-budget work before spooling and prove concurrent accounting and release. |
| F16 | P1 · O | `DEPLOY.md:837` and `fly.toml` describe tens of GB per job on a shared 80 GB volume. Expansion, snapshots, completed jobs and inode pressure have no collective bound. | [LIMIT](#limit), [BOUND](#bound) → [OPERATE](#operate), [LOAD](#load) enforce limits across filesystems and preserve previous results during exhaustion. |
| F17 | P1 · O | Busy cleanup refuses work and interrupted long uploads can require replay. See `webapp.py:276,1296` and `tests/test_review_ingest.py:653`. | [LOCK](#lock), [LIMIT](#limit), [BOUND](#bound) → [OPERATE](#operate), [DRILL](#drill) reclaim reservations, report interruptions, retry deliberately and protect selection and permissions. |
| F18 | P1 · O | `webapp.py:535,925–949` records outcomes. `upload_jobs.py:67–78` omits allele frequency and genome summary from final phase rows under `specs/userbackend.spec.md:304`. Optional failure can disappear. | [PHASE](#phase) → [OPERATE](#operate), [LOAD](#load) require explicit outcomes after restart and exact old and new benchmark projections. |
| F19 | P1 · R | `tests/check_image.py:137` removes the test image. `.github/workflows/deploy.yml:32` triggers a fresh remote build with floating inputs in `Dockerfile:5–20`. The main-tip check protects source identity. Actual image divergence is unknown. | [ROUTE](#route), [SHIP](#ship) → [DRILL](#drill) deny a switched digest, wrong run, untrusted event and stale tip. Prove what runs or hold promotion. |
| F20 | P1 · R | `fly.toml:29`, `webapp.py:1095` and `DEPLOY.md:630` allow liveness 200 with upload readiness false. This preserves reads. | [ROUTE](#route), [SHIP](#ship) → [DRILL](#drill) check actual build, selection, known result and upload readiness privately, including a deliberate mismatch for each. |
| F21 | P1 · R | `DEPLOY.md:614–710` requires matching data and image. Two archived synthetic upgrade and rollback exercises provide partial evidence. They cannot certify the next release or retained copies. | [GUARD](#guard), [ROUTE](#route), [SHIP](#ship) → [DRILL](#drill), [DECIDE](#decide) verify the pair, old layouts, migration interruption and isolation of unsafe evidence on restore. |
| F22 | P2 · R | `tests/check_prs_scale.py:89` and the archived pairs below show a 23.8% higher first score latency after refresh. Follow-up timing varied. The 22-interval workload leaves fragmented coverage, model mix and deployment capacity open. | [BENCH](#bench) → [LOAD](#load) repeat on controlled hardware, isolate cause before optimizing and retain an explicit capacity hold where inputs are missing. |
| F23 | P1 · R | `.github/workflows/candidate.yml:52` invokes `tests/check_scale.py:129,199`, which skips score precomputation and warns above 20%. A green scheduled run cannot certify scoring. | [BENCH](#bench), [SHIP](#ship) → [LOAD](#load), [DRILL](#drill) reject lightweight-only or mismatched release evidence and enforce the scored budget. |
| F24 | P1 · E | `mcp_server/app.py:84–92`, `prompts.py:357`, `skills/genoscope/SKILL.md:124` and `tests/test_steering_text.py:692` call for web search on substantive answers without bounding identifiers. No disclosure was demonstrated. | [SEARCH](#search), [GUIDE](#guide) → [HOST](#host) restrict content, reconcile O3/O14 and the O10 override in `specs/original-feel/decisions.md:158`, and test refusal. |
| F25 | P1 · E | The README data-flow section explains that clients see results. Server permissions cannot establish what each assistant host sends. | [SEARCH](#search) → [HOST](#host) require observed synthetic queries per supported client and version. Keep unsupported entries held. |

### Controls and exclusions

| ID | Evidence to preserve or qualify | Disposition and proof |
|---|---|---|
| K1 | `mcp_server/publication.py:337,385`, `config.py:252`, `tests/test_active_publication.py:203`, `tests/test_publication_sessions.py:301,471` separate completion from synced activation and reject stale session results. | P0 · C/F. [GUARD](#guard), [LOCK](#lock) → [PROBE](#probe), [OPERATE](#operate), [DRILL](#drill) test crash on either side, HTTP and stdio switches, disappearance during a read and reconnect. |
| K2 | `upload_jobs.py:22`, `webapp.py:682`, `tests/test_enrichment_policy.py:146`, `mcp_server/variant_identity.py:33`, `usage.py:68` preserve three independent permissions, verified ID boundaries and opt-in argument logging. | P1 · E/F. [SEARCH](#search), [BOUND](#bound) → [HOST](#host) retain all 32 permission/index combinations, fail local after restart, keep copied, malformed or missing records local and unverified IDs out of remote requests. |
| K3 | `mcp_server/tools.py:145`, `tests/test_import_boundaries.py:158`, `tests/test_score_evidence.py:154` and history `dc0fae8` then `5e069d1` protect thin adapters, offline imports and a shared support threshold. | P1 · E/F. [GUIDE](#guide), [PIN](#pin) → [VERIFY](#verify), [CHANGE](#change) keep both descriptions, 89/90/91 cases, offline checks and altered-threshold controls. |
| K4 | Green suites, synthetic drills and mutation counts have scope limits. Browser, shuffled order, CI namespace, new load runs and a live deployment were outside the review executions. | P1 · F. [PIN](#pin) → [VERIFY](#verify), [OPERATE](#operate), [DRILL](#drill), [LOAD](#load) close local gaps. No real genome, clinical or live-service claim. |
| X1 | Commit totals, co-author trailers, merge history and repository scale cannot establish individual ownership, productivity or leadership. | Outside product scope. Human follow-up covers a chosen change and collaborators, rejected alternatives, the zero-depth patch, running-upload restart, weight sensitivity and a witnessed staged rollout. [DECIDE](#decide) records operational sign-off separately. |

## Baseline recipes

Use disposable archives of the planning SHA, synthetic inputs only and [test prerequisites](../../tests/README.md). Never open the developer's data, uploads, environment files or production credentials. Where the private kit exists, Node and `bash test-results/cto-review-a55072c/reproduce.sh` from the exact clean review commit provide twelve observations. It archives that revision, masks optional enrichment in the upload probe and uses simulated browser handlers. A successful script exit only records behavior. Turn each failure below into a baseline-sensitive assertion on the candidate.

1. With `tests.test_reference_bundle.ReferenceBundleTests` and `UPLOAD_VCF`, POST the VCF plus a tab-delimited BED to `/upload`. First line is `chr1 0 1` plus one of the tails below. Second line is `chr1 1 9 30`. Wait for completion, verify `/status/{job_id}` and `/current`, then build scores explicitly using `build_prs_precomputed.main`. Use `build_prs_models.create_schema` and `tests.test_prs._stamp_current` for one GRCh37 beta score with chr1 positions 1 through 9 and 11, effect C, other T, weight 1, frequency 0.25, reference C. EUR reference sums are 10, 15, 17, 18, 19. Query chr1 position 1 and score with minimum coverage zero. Every baseline upload completed and was selected.

| Tail after the end coordinate | Lookup | Supported | Raw sum | Percentile |
|---|---|---:|---:|---:|
| `0` | no coverage | 8 | 17 | withheld |
| `callable 0` | reference, mean zero | 9 | 18.5 | 80 |
| `callable` | supplied reference | 9 | 18.5 | 80 |
| `callable 30` | supplied reference | 9 | 18.5 | 80 |

2. With `tests.test_pharmacogenomics.PgxCase.make_genome(wgs=False)`, create single-base BED rows from all 45 TPMT panel sites using `pos37 - 1` and `pos37`. No variant rows. Call the PGx tool for TPMT after each build. Depth-only zero produced zero measured and no phenotype. Both explicit zero and 30 produced 45 measured and “Normal Metabolizer” at moderate confidence. After correction the zero contradiction must fail and old contradictory results must be withheld. Do not prescribe a phenotype for a new provenance policy without review.
3. Build a GRCh37 database with `webapp.DDL`, chr1 positions 1–19, PASS A/G calls `0/1`, DP 30, GQ 99, no track. Use a beta model with G vs A weight 1 at each plus position 20 A vs G weight 12. All REF A and frequency 0.5. Compare a missing last term with a twentieth identical heterozygous call. For EUR sums 12, 22, 31, 34, 41 query scores and `discover(lens="polygenic_extremes")`. Assumed two copies yield 43, percentile 100 and one grade B finding. Observed one yields 31, percentile 50 and none. Evidence and outside-range warnings exist. At 19/20, support passes 90%, avoids the below-95% warning and only 5% of effects equal REF against a 30% sensitivity flag.
4. Submit A with fictitious name, female, age 36, one permission and a heterozygous call. Wait for success, then change only the file to B with a homozygous alternate. Compare submitted fields, job identities and summaries. The form simulation and API replay give B the same subject and no prior permission. Separately, fail directory removal after a durable clear in `/clean`. Observe 503, cleared `/current`, remaining files and stale ready text. Test late responses. Confirm in a real browser before closing.
5. On a disposable upload root with an empty reference directory, record health 200 and `dbsnp_ready=false`. Reserve a synthetic job under `publication.writer`, create a marker and set running state in the owner. Its cleanup refuses with 409. A second interpreter with the same root calling `webapp.clean()` deleted the marker while the owner still reported running. This models unsupported topology with a simulated job. Repeat with actual startup and concurrent work.

**History used to interpret the cases.** The five-field form exists on local main (`434631b` in history). Recheck the parser changes in `11573f6`, published score evidence in `665bd85`, consent defaults in `a7f757f` and the deploy guard in `ae6b2f0`. Keep the intent of each control. Local main `a1e56ba`, the scored benchmark baseline and the planning SHA are different references.

## Milestones

| Exit | Decision and limiting work | Planning allowance |
|---|---|---|
| C | After BASE, pair TRACK with MAP while TAB works independently. GUARD needs both input and old-data evidence. SAFE freezes C. EXIT needs independent PROBE and BROWSER. | 5–9 engineering days |
| E | After EXIT the shared consumer edits run RULES → TAIL → PGX. TAIL also takes LOCK’s refresh and CLI contract. CASES and SEARCH join at GUIDE. Keep wider claims and unobserved clients held. | 7–12 days |
| O | LOCK and LIMIT feed BOUND. PHASE follows in the same service files. This is the start of the longest dependency chain after C. | 5–9 days |
| R | ROUTE can start after EXIT. BENCH needs PHASE, TAIL and PGX to exercise the integrated status and score formats. SHIP needs both the benchmark evidence format and the handoff decision. | 4–8 days |
| F | PIN joins GUIDE and SHIP. Five independent checks precede exclusive DRILL and LOAD windows. DECIDE integrates the evidence. | 4–7 days plus runner time |

Allow roughly 25–45 person-days including lead review, assuming familiarity with this service, reusable fixtures and one correction cycle. E overlaps O and R. Hardware availability, new licensed evidence, client access and external approvals have separate lead times. The numbers are estimates of human work. They do not predict model runtime.

The manifest owns the graph, file reservations and settings. This diagram and the table below are projections of its `after` edges. An arrow requires accepted input. The longest paths pass through GUARD and EXIT, then RULES/LOCK → TAIL → PGX or LOCK/LIMIT → BOUND → PHASE. Both feed BENCH → SHIP, followed by PIN and the exclusive final checks. Faster parallel work cannot remove those dependencies.

```mermaid
flowchart TD
  BASE --> TRACK
  BASE --> MAP
  BASE --> TAB
  TRACK & MAP --> GUARD
  GUARD & TAB --> SAFE
  SAFE --> PROBE
  SAFE --> BROWSER
  PROBE & BROWSER --> EXIT
  EXIT --> RULES
  RULES & LOCK --> TAIL
  TAIL --> PGX
  RULES --> CASES
  EXIT --> SEARCH
  EXIT --> LOCK
  EXIT --> LIMIT
  LOCK & LIMIT --> BOUND
  BOUND --> PHASE
  EXIT --> ROUTE
  PHASE & TAIL & PGX --> BENCH
  ROUTE & BENCH --> SHIP
  PGX & SEARCH & CASES --> GUIDE
  GUIDE & SHIP --> PIN
  PIN --> VERIFY
  PIN --> RESULT
  PIN --> OPERATE
  PIN --> HOST
  PIN --> CHANGE
  VERIFY & RESULT & OPERATE & HOST & CHANGE --> DRILL
  DRILL --> LOAD
  LOAD --> DECIDE
```

## Assignments

One integration **Lead** uses **gpt-6.3-astra high** throughout. The manifest spells out **Astra** as `gpt-6.3-astra` and **Sol** as `gpt-6.2-sol`. Use separate sessions for every parallel job. Continue the named session at identical settings with a compact handoff if unavailable. “From” requires a new session with the verified input. Independent jobs start fresh even if the same role checked C. Record actual settings and context at dispatch.

The planning session offered 17 slots including the lead. With 16 available for delegation the preview peaks at five workers. Eleven slots are unused even at peak. Recheck availability per dispatch. There is no permanent worker cap. Prefer a single integrator over competing edits to shared policy, tests or release workflows. Reserve one quiet runner each for the browser and combined suite if concurrent, then exclusively reserve the Docker host followed by the benchmark machine. Use separate disposable roots and loopback ports for every job.

**Selection evidence.** The classify-task snapshots of 18 December 2026 only measure Astra Medium among Sol Medium, Sol High, Astra Medium and Astra High on the selected Coding and Work frontiers. The indices are 1367 and 1313 on separate boards. The 11 December effort study suggests modest general improvement at High. Missing pairs give no ranking. In the 19 December local usage reports, related Sol High coverage and storage extractions averaged 5.83 Standard credits per acceptance for two tasks. Three Astra High scoring extraction and release edits averaged 33.90. Two Astra High release checks averaged 132.12 including rework. Different tasks, tiny samples and unknown context preclude a price or success forecast.

Sol Medium is the ordinary baseline. Use Sol High for bounded work with strong, cheap controls such as TRACK and TAB and Astra Medium for the short independent CHANGE exercise. Prefer Astra High for uncertain policy, cross-version data, resource ownership, delivery and reviews where a plausible wrong result can pass tests. The maintenance trial in the classification guide found issues even on green runs. Budget roughly 1.5–2.5 times a solo implementation's model usage for separate context, independent checks, integration and retries, a planning assumption only. A leaner run can fold bounded edits into lead time with a revised graph, retaining independent checks. Reduce concurrency to conserve simultaneous resources. Escalate a repeated, evidenced failure with a concise handoff after fixing missing inputs or environment issues. Record failed attempts and compare accepted-task usage and elapsed critical-path time separately.

| Task | Owner | After | Preference | Context | Deliverable |
|---|---|---|---|---|---|
| [BASE](#base) | Lead | — | Lead | Lead | Pin inputs and reproduce the public failures |
| [TRACK](#track) | Coverage | BASE | Sol high | Fresh | Reject impossible callability before replacement |
| [MAP](#map) | Recovery | BASE | Astra high | Fresh | Trace persisted and exported evidence |
| [TAB](#tab) | Interface | BASE | Sol high | Fresh | Bind subject fields to one submission and reconcile cleanup |
| [GUARD](#guard) | Recovery | TRACK, MAP | Astra high | Continue MAP | Contain pre-fix evidence and prove recovery |
| [SAFE](#safe) | Lead | GUARD, TAB | Lead | Lead | Integrate the containment candidate |
| [PROBE](#probe) | Evidence audit | SAFE | Astra high | Independent · containment | Verify the input boundary and old volumes |
| [BROWSER](#browser) | Browser audit | SAFE | Sol high | Independent · containment | Verify identity and cleanup in one real tab |
| [EXIT](#exit) | Lead | PROBE, BROWSER | Lead | Lead | Decide containment and carry forward holds |
| [RULES](#rules) | Interpretation | EXIT | Astra high | Fresh | Set evidence categories and a promotion test |
| [TAIL](#tail) | Scoring | RULES, LOCK | Astra high | From RULES | Check whether unresolved weights can change promotion |
| [PGX](#pgx) | Interpretation | TAIL | Astra high | Continue RULES | Separate site provenance and correct phenotype documentation |
| [CASES](#cases) | Evaluation | RULES | Astra high | From RULES | Define independent evaluation sets and a claim boundary |
| [SEARCH](#search) | Privacy | EXIT | Sol high | Fresh | Limit client search contents across all entry points |
| [LOCK](#lock) | Runtime | EXIT | Astra high | Fresh | Fence the service writer before recovery |
| [LIMIT](#limit) | Capacity | EXIT | Astra high | Fresh | Derive admission limits and restart behavior |
| [BOUND](#bound) | Runtime | LOCK, LIMIT | Astra high | Continue LOCK | Enforce work, space and retention budgets |
| [PHASE](#phase) | Runtime | BOUND | Astra high | Continue BOUND | Expose frequency and summary outcomes after completion |
| [ROUTE](#route) | Delivery | EXIT | Astra high | Fresh | Prove release handoff feasibility without publishing |
| [BENCH](#bench) | Benchmarks | PHASE, TAIL, PGX | Sol high | From PHASE | Make scored and fragmented workload evidence enforceable |
| [SHIP](#ship) | Delivery | ROUTE, BENCH | Astra high | Continue ROUTE | Guard promotion by digest and private readiness |
| [GUIDE](#guide) | Contracts | PGX, SEARCH, CASES | Sol high | Continue SEARCH | Align public guidance and maintenance checks |
| [PIN](#pin) | Lead | GUIDE, SHIP | Lead | Lead | Integrate and freeze one delivery candidate |
| [VERIFY](#verify) | Quality audit | PIN | Sol high | Independent · candidate | Re-run contracts, failure controls and regressions |
| [RESULT](#result) | Evidence audit | PIN | Astra high | Independent · candidate | Audit evidence and interpretation end to end |
| [OPERATE](#operate) | Operations audit | PIN | Astra high | Independent · candidate | Challenge writer ownership, pressure and browser behavior |
| [HOST](#host) | Privacy audit | PIN | Astra high | Independent · candidate | Check outbound boundaries and client support |
| [CHANGE](#change) | Contributor | PIN | Astra medium | Independent · candidate | Test a small change from the contributor’s perspective |
| [DRILL](#drill) | Release audit | VERIFY, RESULT, OPERATE, HOST, CHANGE | Astra high | Independent · candidate | Rehearse image identity, upgrade and rollback |
| [LOAD](#load) | Performance audit | DRILL | Astra high | Independent · candidate | Measure latency, scored capacity and recovery costs |
| [DECIDE](#decide) | Lead | LOAD | Lead | Lead | Close engineering scope and assign remaining holds |

## Briefs

Read each brief with its manifest entry, finding rows, baseline recipes and the scorecard. The exact `files` array for the ID is its complete permitted write set. Empty means read-only. Proposed new paths are reservations, never a requirement to add a file. Verify paths, aliases and starting SHA on dispatch. If a necessary output falls outside the reservation, return the precise gap to the lead for a revised plan before editing. The lead alone merges into the integration tree. The lead collects sanitized evidence outside source in the reserved run directory by SHA and task.

For every producer, start from accepted prerequisites, show a failing control before fixing a demonstrated defect, include a healthy neighbor and run the relevant focused commands below. Return exact revisions, files changed, setup, commands, results, uncertainties, owner decisions and rollback implications to the next task. A handoff carries the verified contract and fixtures, including new invocations. Avoid unrelated changes. For independent reviews send the frozen revision, public behavior, objective pass rules and test prerequisites only. Do not send producer reasoning or conclusions. These are fresh assessments, with no promise of blindness to published docs. Experiments on temporary copies must leave the checkout unchanged.

### BASE

**Pin inputs and reproduce the public failures.** Compare execution HEAD and the planning SHA, including pending files, intervening decisions and any new baseline failures. Record a clean reference and the integration starting point separately. Run the baseline recipe below, the required suite and static checks. Capture the old public contract on HTTP and stdio. Check browser, Node, disk, Docker, prior commits, offline dependencies and controlled runner availability now.

List missing external inputs and their owners in parallel. Isolate mismatches to a version, fixture or environment and revisit the affected brief before changing behavior. Flag affected existing outputs for the operator. Do not touch live volumes.

**Acceptance** — Record the exact base, isolated environment, hold list and failing and passing controls for each reproduced path.

### TRACK

**Reject impossible callability before replacement.** Use F01–F03 and the ten-site recipe. Compare plain and gzip, CLI and upload, signed and exponential zero, aliases, late bad rows, empty and dot depths, nonfinite values, reversed or zero thresholds, mixed and overlapping regions, filters and gaps. Reject explicit callable with numeric zero, prevent depth-only zero from ever becoming callable and preserve legal status-only, positive and estimated inputs with their provenance. Test estimated generators before tightening.

Preserve the existing low-positive contract pending review. Exercise old-track replacement and failed job publication. Return the input matrix and before/after DB and public results to GUARD.

**Acceptance** — Contradiction and zero-threshold bypass fail before replacement. Legal controls retain their original semantics. Failed import leaves the old revision, cache and selection intact.

### MAP

**Trace persisted and exported evidence.** Construct a pre-fix database and cache with the old builder. Trace F04 through active, inactive, direct and legacy databases, catalog signatures, point and batched reads, genome://variants and region resources, missing-row trait and model paths, session binding, paging, exports, downloads, summaries and restart. Include valid trackless controls and a missing-original case. Compare a verified open-time check with a versioned proof and bounded offline scan.

Establish where old rows are distinguishable, what cannot be revoked and which old releases bypass the check. Measure scan cost on synthetic input and choose a fail-closed boundary with explicit unknown handling. Hand a path and test matrix to GUARD.

**Acceptance** — Return a reproduction of historical exposure or proof of isolation for each entry point and a compatible containment and rebuild decision.

### TAB

**Bind subject fields to one submission and reconcile cleanup.** Implement F08–F10 in the existing form. Clear submitted values when accepted, invalidate inherited values on file change and protect newer edits from late responses. Allow explicit re-entry and a same-file retry after rejection. Follow the actual accepted job to both summaries. Cover keyboard submit, pending change, empty or invalid input, lost replies and duplicate clicks. Cancel or ignore stale polls.

Refresh authoritative selection and status on success and all ambiguous paths, with a safe unknown state if refresh fails. Distinguish a busy refusal and a partial clear. Add fast handler/API tests and a separately runnable, pinned loopback browser exercise with disposable fixtures and a real partial deletion failure. Keep the required suite free of optional browser skips. Supply setup and exact invocation to SAFE.

**Acceptance** — Two uploads have independent identity and permission values. An ambiguous cleanup never displays unverified readiness. Destructive scope is confirmed before any request.

### GUARD

**Contain pre-fix evidence and prove recovery.** Apply MAP’s verified minimal boundary to F01–F04. Test the TPMT recipe, raw reads, missing-row calls in fun traits and models, genome://variants and region resources, fresh and cached scores, both transports, direct paths, process restart, switch during a read and interrupted rebuild. Make the offline inventory read-only and idempotent. Maintain per-job decisions and hashes inside the controlled copy as required by DEPLOY.md. Only aggregate affected, clean and unknown counts leave that boundary. Keep inventory target versions and tests/test_migration.py in sync at C and pass those version checks to TAIL and PGX.

Document how to isolate each affected job and prior export, re-ingest verified originals with appropriate permissions, issue fresh revisions, rebuild derived state and validate before reactivation. Never edit signatures to mark data safe. Unavailable originals stay held. Rehearse a rollback on copies with bad records still isolated and a proven clean neighbor still available. Keep policy redesign in PGX and TAIL.

**Acceptance** — Old contradictory and unverifiable evidence cannot produce affected results or fresh exports. Clean controls survive and a corrected rebuild invalidates old caches and pages.

### SAFE

**Integrate the containment candidate.** Review TRACK, GUARD and TAB together. Wire the isolated browser check into CI with its own prerequisites. Reconcile only the shared checks and docs described under integration.

Include the observed public controls and a pre-fix fixture generator in the test handoff. Run the integration commands and freeze the containment revision C for both checks. No feature or deployment work during this batch.

**Acceptance** — Reconciled inventories, combined tests and browser setup all correspond to one recorded containment SHA.

### PROBE

**Verify the input boundary and old volumes.** From the BED contract, public score and PGx APIs, construct fresh intervals and a pre-upgrade volume. Predict results before querying. Compare valid, contradictory, filtered and missing values across replacement, cold and warm cache, interrupted rebuild, reconnect and export. Probe the missing-row path in genome_context, trait and model surfaces and both variant and region resources.

Verify invalidation even if the visible ordering stays the same. Use an old reader against the isolated rollback copy with quarantined content absent from serving paths. Report any path that still returns an unsupported result and the exact fixture, SHA and command.

**Acceptance** — Independent old and new fixtures show the required public results, failure atomicity and safe rollback on C.

### BROWSER

**Verify identity and cleanup in one real tab.** Use a pinned browser, independent synthetic subjects, one tab and distinct genotypes. Inspect both submissions and public summaries including absent fields, mid-flight edits, retry and permission reset. Cancel deletion, exercise busy refusal, then force partial deletion, network loss and a stale poll.

Assert the displayed selection and ready link against server truth in place before any reload, after a late poll, after a failed state refresh and again after reload. Return redacted assertions, browser build and job outcomes. DOM mocks alone cannot pass.

**Acceptance** — A clean browser session and real loopback backend demonstrate correct summaries, confirmation, refusal and ambiguous cleanup state on C.

### EXIT

**Decide containment and carry forward holds.** Challenge both independent checks and review crash and rollback evidence. Reject any silent reuse, stale readiness, contradictory result or unguarded upgrade path. Apply the correction protocol for failures.

Accept C only for continued integration. Keep promotion of uncertain results, client expansion, wider deployment and release ownership gated separately. Do not make deployment a prerequisite for the next tasks.

**Acceptance** — Both reports and combined checks match C. Record containment scope, residual holds and the accepted integration base.

### RULES

**Set evidence categories and a promotion test.** Resolve F05–F07 and F11 with the current PGx decisions, score thresholds and all public call sites. Document which facts are observations, where regional depth is the only evidence and how the contract handles missing fields. Predict stable and unstable tails on paper for positive, negative, transformed, missing, filtered and unsupported terms, ties and multiple populations. Define the independent oracle, output compatibility, invalidation and old-client behavior.

Prepare promotion, labeling and regional evidence for domain review. Use the conservative defaults below for isolated implementation while recording pending decisions. Approval and execution are separate.

**Acceptance** — A versioned decision table predicts direct and inferred calls, supported scores, promotion, withholding and migration for every named control.

### TAIL

**Check whether unresolved weights can change promotion.** Translate RULES into one promotion predicate before top selection, grouping, grading, highlights and paging. For each unresolved term bound possible dosage contributions in scoring units, including signs, transformed effects and missing inputs. Compare endpoint ranks and exact tail ties using each reference distribution. Distinguish mapped unresolved terms from published but unmapped weights. Block promotion when bounds are unknown, even if every mapped row is supported, and keep clearly labeled raw arithmetic, evidence counts, stated support threshold and range warnings. Use an exhaustive small-model oracle independent of production code, a near-threshold stable control, an unstable would-be winner with a stable runner-up of the same trait, and a covered control. Confirm the right score survives collapse and reconcile the base-rate denominator, tail counts, warnings and pagination after exclusions.

Keep observed cases and valid eligible raw ranks compatible per decision. Update the RiskFactor schema description in mcp_server/schemas.py. Version changed cached semantics, reconcile inventory target versions and invalidate old continuations. Justify distribution reuse separately. Check stale or partial caches, rebuild, both transports, grade and summary behavior. Return the decision record and output delta to PGX and GUIDE.

**Acceptance** — The 43 versus 31 fixture loses its unstable headline. Stable tails remain eligible. Direct, cached, summary, discovery and paged results agree.

### PGX

**Separate site provenance and correct phenotype documentation.** Continue RULES with TAIL’s merged consumer paths. Trace site lookup, totals, confidence, matched alleles, drug implications and discovery. Preserve direct support separately from explicit supplied, depth-derived reference, estimated, assumed, filtered and unknown evidence where the source allows. The stored status and depth alone can lose whether callability was explicit or computed. Preserve that distinction on new ingestion if used by the rule. Mark historical ambiguity and verify schema and cache compatibility. Do not recast missing sites as direct or upgrade a confidence cap. Show approved provenance on the gene and site views and avoid an unqualified actionable headline on inference alone. Test TPMT positives with and without rows, true covered references, mixed, sparse, low quality, ties, unknown candidates, unique best, truncation and abstention.

Reconcile D23(b) in the claim-evidence spec with the new counts. Use an explicit synthetic gene stub to force a non-typical inference-only phenotype and a direct positive through both highlights and actionable lenses. A new supplied-only bucket must never silently award grade A or prescribing. Correct both stale preamble claims and the public MCP promise of every diplotype using D18 and the executable examples. Verify old pages cannot resume across a changed policy even with identical ordering, particularly actionable pages without a PRS revision. Keep unrelated cursors valid. Keep only the relevant policy seams separate. Send cross-tool examples and compatibility changes to GUIDE.

**Acceptance** — Direct, supplied-reference and unsupported counts and messages reconcile across tools. The preamble, D18 and tie, cap and abstention tests agree.

### CASES

**Define independent evaluation sets and a claim boundary.** Address F12–F13. Record provenance, licensing, redistribution and permitted evaluation scope before considering new fixtures. Separate normalization, catalog identity, interpretation and promotion endpoints. Predeclare metrics, denominators, minimum counts, adjudication, tolerances and subgroup floors before examining labels. Require independent truth and a separately sourced catalog. Exercise discordant annotations, sparse assays, multiple populations, assay types, abstention reasons and the high-weight example.

Add a synthetic runner that refuses missing provenance, duplicate source lineage, changed hashes and empty strata. Keep the 24-to-25 normalization check. If suitable approved materials already exist, evaluate offline against locked labels. Otherwise return the exact missing inputs and an explicit blocked evaluation. No acquisition or fabrication of validation evidence.

**Acceptance** — The protocol separates truth, inputs and catalog ancestry. A known mismatch and reused truth fail. Each unavailable stratum has an explicit claim hold.

### SEARCH

**Limit client search contents across all entry points.** Resolve F24–F25. Start with the connection guide in templates/connect.html and document which requests can be observed for each listed platform. Align initialization, prompts, recipes, README and the original-feel decisions on general topics only. Deny raw outputs, genotypes, coordinates, variant and subject identifiers, quoted unique text and combinations that single out a person. Default to no search and explain when safe generalization is impossible.

Keep general sourcing guidance and existing answer style. Add synthetic canaries, a recording fake search adapter with a positive general-topic request, and a per-client capture protocol for HOST. Document which hosts cannot be controlled or observed. Preserve bounded server permissions and argument logging defaults. Return the supported-version matrix and wording to GUIDE.

**Acceptance** — Prompt-only, full and skill-only examples omit sensitive query details or abstain. A synthetic identifier leak fails the capture check. Server consent tests stay intact.

### LOCK

**Fence the service writer before recovery.** Use F14 and the process recipe. Acquire a per-volume process-lifetime guard before any startup mutation and retain it through worker shutdown. Guard cleanup and direct mutation entry points even if called outside startup. Separate this from the short publication lock. Specify lock order and authority for CLI activation and rollback, coverage replacement, service-owned PRS subprocesses, readers and exports. Keep the intentional live CLI switch under an explicit safe coordination protocol or route it through the owner and refuse unsafe standalone writes.

Preserve the migration runner’s live reconnect proof. Demonstrate that owner-launched children can complete, orphaned writers cannot overlap restart and blocking waits cannot deadlock. Exercise two real interpreters, two different roots, directory aliases, startup races, inherited descriptors, subprocess death, a busy 409, CLI conflicts and owner kill with child work outstanding. Use barriers and bounded waits. Keep read-only paths working and prove the losing service never recovers or deletes jobs. Return a lock-order and crash matrix.

**Acceptance** — Only the service owner can recover or remove shared jobs. Explicitly coordinated CLI and child writes remain safe. A second process cannot remove a job. Clean exit and real owner death allow exactly one safe restart.

### LIMIT

**Derive admission limits and restart behavior.** Trace F15–F17 from request parsing and temp directories through expansion, normalization, annotation, DB and journal creation, derived products, snapshots and retention. Identify bytes and inodes on every distinct filesystem. Compare the documented 80 GB scenario with concurrent requests and the previous result. Measure safe disposable fixtures, specify conservative caps for queued, processing and retained work, hard containment for unknown expansion, available-space rechecks and atomic admission accounting. Include abandoned jobs and crash recovery.

Recommend explicit refusal when capacity is exhausted. Never prune silently. State what needs actual operator capacity figures and how to measure it. Hand a small injectable budget and acceptance matrix to BOUND.

**Acceptance** — Specify finite limits, accounting equations, per-filesystem headroom, failure responses and an operator retry procedure with a worst-case worksheet.

### BOUND

**Enforce work, space and retention budgets.** Combine LOCK with LIMIT. Enforce admission before automatic multipart spooling, including concurrent or chunked requests, incorrect lengths, temp files and multiple parts. Bound actual bytes, inodes and work through expansion and snapshots using enforceable quotas or an equivalent hard stop. Check headroom again before costly writes. Provide distinct busy and insufficient-space outcomes, visible recovery instructions, safe retention limits and confirmation for deletion.

Never auto-prune an active result, in-use snapshot or running job. Test request cancellation, partial files, submit failure, unexpected disk exhaustion, process termination mid-job and retry without double release or lost permissions. Reconcile reservations on restart, surface interrupted jobs for deliberate replay and protect the old selection. Use a test quota or fault injection, never fill the host disk.

**Acceptance** — Concurrent intake, retained outputs, expansion and interruption stay inside configured bounds or fail safely with a retry path and prior selection intact.

### PHASE

**Expose frequency and summary outcomes after completion.** Continue BOUND for F18. Change the status projection and stepper contract together. Persist safe outcomes where recoverable, indicate unknown for legacy or incomplete records and avoid log contents, paths and stale links. Force nonzero exit, exception, timeout and skip independently in the frequency and summary builders. Check final API response, reload, browser rows, available downloads and optional-use behavior.

Preserve hard failure on required stages. Update the active and recovered projections in tests/test_publication_decisions.py and tests/image_service.py for new and historical layouts. Adapt both historical benchmark projections to check each declared version exactly, with a negative control for a missing candidate row. Hand the old and new fixtures to BENCH.

**Acceptance** — Both steps are individually visible on success, skip, timeout and failure, including restart or explicit unknown. Core success and unavailable products remain distinguishable.

### ROUTE

**Prove release handoff feasibility without publishing.** Trace F19–F21 and F23 from workflows, image checks, pinned tool capabilities, deployment contract and rollback runbook. Establish trust boundaries, available artifact provenance, permissions, retention, main-tip recheck, concurrency, protected contexts, private smoke access and provider reports. Use local docs, existing tools and fake payloads only. Compare verified provider support with a manual held release.

Record prerequisites for externally verified evidence and acceptable keyless or protected alternatives. Do not guess provider flags, read secrets or hit a service. Hand a positive fixture and mismatch cases to SHIP.

**Acceptance** — Map one trusted artifact to the tested SHA, registry digest, machine identity, score report and rollback snapshot, or document the specific blocker and a fail-closed fallback.

### BENCH

**Make scored and fragmented workload evidence enforceable.** Start with PHASE’s projection fixtures. Address F22–F23. Preserve the historical scored fixture and add deterministic fragmentation with unchanged site truth plus a predeclared representative model mix. Record intervals, models, density, scratch usage and source hashes. Supply exact new invocation and a report validator tied to candidate, harness, runner and inputs. Exercise smoke fixtures, repeated refresh, order, support, page invalidation and negative tests with missing trials, wrong version, old schema on candidate, swapped roles, bad timings and absent scores. Preserve the lightweight comparison as a distinct check.

Test old and candidate cache and distribution versions explicitly, preserving the same mathematical model even when serialization differs. Select the exact oracle by declared revision and schema, including the HEAD smoke run in the baseline slot. Block comparisons if truth is not identical. Never restamp incompatible distributions. Provide reverse starting order without swapping labels and separate GC diagnostics with full invocations for both drivers. Keep large measurements for LOAD. Send SHIP the required report schema and PIN the commands.

**Acceptance** — The checker detects missing, unscored, wrong-revision and over-budget runs. Historical and candidate oracles each reject a faulty phase or score.

### SHIP

**Guard promotion by digest and private readiness.** Continue ROUTE with BENCH’s report checker. Preserve PR isolation, main push success, queue serialization and tip recheck immediately before promotion. Carry a tested immutable image through a trusted handoff. Bind the appropriate platform manifest, config ID, source SHA, run, dependencies, scored evidence and snapshot. Record resolved build inputs and avoid a second build. Deny missing or unrelated evidence, untrusted artifacts and stale reruns.

If provider support is unknown, disable automatic promotion in the proposal and test a documented hold. Keep public liveness minimal. Implement authenticated, private verification against a supplied expected selection, version and read-only known result, including empty and direct modes, and require upload readiness where enabled. Simulate wrong digest, stale data and false readiness independently. Document stop, isolate, restore and re-probe with the matching image and volume. Use workflow stubs, no real registry or deployment.

**Acceptance** — A release rehearsal either proves the same artifact and required evidence through rollback or stops before promotion. Healthy reads alone never authorize release.

### GUIDE

**Align public guidance and maintenance checks.** Reconcile SEARCH with the approved or provisional RULES table, PGX, TAIL and CASES. Keep server instructions and prompt-only clients consistent, explicitly qualify unsupported interpretations and separate direct from inferred evidence. Update the polygenic_scores and discover descriptions in mcp_server/tools.py. Verify the tool threshold and TAIL’s RiskFactor schema text together against the single source in scoring.py.

Test a changed threshold, the 89/90/91 boundary, abstentions, truncated results and reconnect advice. Link to the current decision records, surface claim limits and avoid historical spec drift. Provide the expected contract differences and a walkthrough of where a contributor would change each rule. Return any logic issue to its owner.

**Acceptance** — Public evidence labels, threshold, caution and privacy wording agree across both transports, prompts, recipes and examples, with no change to unrelated contracts.

### PIN

**Integrate and freeze one delivery candidate.** Review merges against C. Pay special attention to shared webapp and template behavior, lock order, old fixtures versus new cache semantics, score invalidation, new source scope and deployment checks. Incorporate the integration checks below and review every public interface difference. Record known external holds separately.

Freeze one commit F and give independent checks the source, fixture prerequisites and neutral contracts. Keep systems idle for isolated measurement windows. No edits to F while checks run.

**Acceptance** — One clean SHA includes all accepted changes, versioned reference inputs, reviewed registry and inventory deltas, no check waivers and complete integrated evidence.

### VERIFY

**Re-run contracts, failure controls and regressions.** From a clean checkout run the integration commands below. Independently inspect discovery versus inventory, skipped or missing tests, mutation exceptions, runtime dependencies and public protocol snapshots. Inject an extra erroneous condition in an isolated copy for each changed eligibility and permission boundary and verify the intended assertion fails. Report any weakened oracle or incompatible output with a minimal reproducer. Keep comparison copies separate.

**Acceptance** — Both suite orders, lint, types, fault checks, frozen retrieval and permitted interface differences are independently accounted for on F.

### RESULT

**Audit evidence and interpretation end to end.** Use the public contracts, predeclared evaluation protocol and new fixtures of your own. Derive calls and score extrema by enumerating small examples before looking at results. Vary evidence origin, weight sign, number of unknowns, support cutoffs, ties and reference populations. Include a non-typical inferred-only PGx stub and a direct control. Compare grade and prescribing status on highlights and actionable.

Check every exposed surface, fresh and stale data, old pre-fix inputs and independent versus shared provenance. If approved independent materials exist, repeat the evaluation offline and return subgroup denominators, disagreements and abstentions. Otherwise list each blocked claim and missing input. Never infer accuracy from synthetic passes.

**Acceptance** — Independently derived public outcomes match the locked evidence criteria and supported validation scope on F. Unmeasured claims are held.

### OPERATE

**Challenge writer ownership, pressure and browser behavior.** Design your own race, low-budget, interrupted upload, old job and partial deletion cases. Observe actual files, processes, reservations and rendered state across restart and replay. Measure spool and retained use under concurrent, chunked and expanding inputs on disposable quotas. Force each optional failure.

Repeat the two-subject test with different values and explicit cancellation, and verify denial does not consume permission or change selection. Exercise active exports and PRS refresh against the writer fence. Return resource maxima, switch evidence and a decision per failure path.

**Acceptance** — Real subprocesses and a browser demonstrate isolation, bounded use, retry and truthful status at F without losing an earlier result.

### HOST

**Check outbound boundaries and client support.** Independently construct synthetic canaries for an ordinary request, a rare combination, unsafe direct requests, missing permissions and restart. Exercise the 32 combinations in a subprocess, plus copied and malformed records, and inspect usage and ID treatment. Capture mock web tool calls and arguments before egress in every locally available supported host and version, including prompt-only mode. Include the listed Claude connector and mobile paths, ChatGPT web and Gemini web and mobile from templates/connect.html, recording version and visibility limits. The detector must catch a deliberately injected canary and allow a benign query.

An observed host leak fails that host’s clearance. Record a matrix of real host captures, simulations and unobservable cases. No external traffic or secrets. Withhold support where actual behavior cannot be observed.

**Acceptance** — Synthetic captures pass for each claimed client mode and the server permission matrix. Unsupported or opaque hosts remain explicitly unverified.

### CHANGE

**Test a small change from the contributor’s perspective.** With only the checkout, public change requests and test guide, identify the governing decision and narrowest edit for a different score tail boundary and a changed PGx provenance explanation. First predict affected and unaffected surfaces. In disposable copies only, write a failing focused test, exercise each edit and rerun surrounding contract tests.

Return elapsed effort, files touched, duplicate sources, any implicit coupling and proof that unrelated results stay fixed. No changes to the candidate. A blocked or sprawling edit reopens the relevant policy owner.

**Acceptance** — Two small experiments on throwaway copies locate the correct policy, fail a focused assertion, pass after a local change and leave unrelated public results intact.

### DRILL

**Rehearse image identity, upgrade and rollback.** Use the drill commands below in an exclusive Docker window. Use synthetic scored report stubs for gate wiring only. Retain the candidate image manifest, build and snapshot identifiers for DECIDE. Independently inspect release dispatch, including stale tip, untrusted event, substituted image, missing scored evidence, wrong configuration and data mismatch. Check authenticated private smoke and unauthenticated liveness separately.

Exercise both old layouts and loss of power before and after activation. Repeat rollback using the recorded old pair on a separate clone. Include quarantined and unknown data, recovery time, disk peak and absence of mutation of source copies. Distinguish provider simulation from actual promotion evidence. Leave remote services untouched.

**Acceptance** — Two isolated migration paths, image and volume binding, negative release gates and private smoke outcomes are verified on F.

### LOAD

**Measure latency, scored capacity and recovery costs.** Run the exclusive scale protocol below. Verify revisions, harness, output correctness and cgroup accounting independently. Recompute baseline and candidate medians from all paired observations, inspect distributions, GC and variance, and separate first score after refresh from warm requests. Include a negative bad report.

Follow the repeat rule on any breach, documenting whether a regression persists. Return hashes, absolute and relative metrics, confidence limits, resource maxima and the first failing phase. Block release on a required missing or failing measurement.

**Acceptance** — Paired measurements and correctness assertions for all required synthetic profiles are reproducible at F. Every threshold breach has a decision and representative capacity gaps stay held.

### DECIDE

**Close engineering scope and assign remaining holds.** Require both checkpoints and every final batch member at its own pinned revision. Run SHIP’s validator offline on the actual LOAD evidence and DRILL image and snapshot record for F. Verify the positive local binding and reject changed, incomplete and mismatched inputs. Keep missing provider proof as an external hold. Review all adverse results, public changes, unsafe fallbacks and residual uncertainty.

Reopen any defective producer under the correction rules. Distinguish technical readiness from domain validation, host clearance, capacity on the intended hardware and operational authorization. Return a per-finding proof index, prioritized blockers and stop or proceed recommendation for each scope. Require an accountable operator to demonstrate rollback with a paired reviewer before independent ownership. End without publication or deployment.

**Acceptance** — The final decision lists each finding, exact revision and proof or hold, owner and next evidence. Any failed mandatory check keeps engineering acceptance open.

## Scorecard

Use the following pass rules for this roadmap. They define proposed engineering gates. The review did not award a future score.

| Check | Baseline | Target and independent evidence |
|---|---|---|
| Input and existing results | Five-field zero accepted, 8 → 9 supported, 0 → 45 measured | PROBE and RESULT require zero contradictory evidence in public outputs, caches and new downloads. No damage to prior clean selection or valid coverage. |
| Identity and cleanup | One mock tab reused all three fields. Ready status survived 503. | BROWSER and OPERATE require zero unintended field carryovers, zero calls on cancel, zero stale ready indications, correct genotype and selected subject. |
| Interpretation | One unstable grade B headline, ambiguous measured count and conflicting preamble | RESULT requires no unstable promotion, exact agreement with a small independent oracle, retained stable controls, explicit provenance and an approved decision or hold. |
| Independent evaluation | One shared-source locus set and synthetic controls | RESULT requires every claimed stratum to pass predeclared floors with distinct provenance. A missing stratum excludes its claim. No synthetic substitution. |
| Privacy and resource limits | Strong server controls, unknown host behavior, second writer bypass, unbounded retention | HOST and OPERATE require zero canaries in observed outbound arguments, 32 server combinations, a single writer, all configured ceilings met and truthful phase outcomes in every tested state. |
| Regression and change cost | Review ran 2,109 unit/integration plus 9 standalone, zero skips, 91.69% combined statement/branch coverage, 92 static targets and 14/14 frozen matches on four queries. | VERIFY accounts for every ID and new file, zero unexpected outcomes or waived failures, all frozen matches and paging. Investigate any coverage drop and require exercised changed branches. CHANGE needs two localized edits with no second policy source or unrelated behavior change. |
| Fault detection | 18 deliberate faults, 83/86 mutations detected and three documented equivalences | VERIFY requires every intended assertion, no new unexplained survivors, justified retained equivalents and reviewed new targets. Coverage excludes some child and native paths. |
| Delivery | Tip recheck, separate build, health 200 when unready, earlier two synthetic rollback exercises | DRILL requires all mismatch controls to stop release, successful local image and volume recovery for both old layouts and private probes. Unproved provider support blocks actual promotion. |
| Capacity | Prior scored pairs and shorter scheduled check below | LOAD requires full scored checks, representative profile or documented claim hold, peak budget and resolved timing decisions. Missing required synthetic results block F. |

### Integration commands

Use a clean Python 3.12 environment with Git, bcftools, samtools, bgzip and tabix as in [tests/README.md](../../tests/README.md). In isolated working copies only, use the Python guard below for focused checks. For example, run each relevant group with targeted new tests. The browser check needs its own pinned setup from TAB.

```sh
export PYTHONPATH="$PWD/tests/isolated:$PWD" GENOSCOPE_USAGE_LOG=off PYTHONHASHSEED=37
python -m unittest -v tests.test_review_coverage tests.test_reference_bundle tests.test_score_evidence
python -m unittest -v tests.test_pharmacogenomics tests.test_pgx_boundaries tests.test_prs tests.test_discover tests.test_decisions
python -m unittest -v tests.test_claim_evidence tests.test_claim_evidence_review tests.test_traits_v2 tests.test_api_upgrades tests.test_pagination
python -m unittest -v tests.test_active_publication tests.test_publication_decisions tests.test_publication_sessions tests.test_prs_lock tests.test_sqlite_download
python -m unittest -v tests.test_review_ingest tests.test_optional_outputs tests.test_health tests.test_enrichment_policy
python -m unittest -v tests.test_steering_text tests.test_interface_contract tests.test_independent_evidence tests.test_prs_scale
python -m unittest -v tests.test_release tests.test_check_image tests.test_migration
```

The standalone upload functions require the full runner. SAFE and PIN own the shared test inventory, architecture map, import and static scope, mutation and fault anchors, interface registrations and test guide. Stage new tracked inputs in the integration checkout during future execution before collecting tests. Run `python -m tests.run_suite --update-inventory` and inspect `git diff -- tests/inventory.txt` before staging the inventory. Account for deletions and renames. Never accept refreshed expected data just because it matches the implementation. Preserve the fault injected at each changed code anchor and the original assertion intent. Use application configuration changes only to retain strict coverage of new sources.

Freeze a clean commit, record its full SHA, fixture hashes and tool versions, then run these commands serially from a fresh environment at that SHA. On a prepared Linux CI runner use the documented `tests/offline.sh` loopback namespace for Python checks. A Python socket guard alone cannot certify native isolation. Keep each result set before the next overwrites it. Missing namespace evidence stays open. Use the actual seed for CI replay.

```sh
python -m pip check
python -m tests.check_static_scope
python -m ruff check
python -m mypy
python -m tests.run_suite
python -m tests.run_suite --shuffle 37
PYTHONHASHSEED=37 python -m tests.check_candidate
PYTHONHASHSEED=37 python -m tests.check_mutations
python -m evals.semantic_retrieval_eval --frozen
```

### Release drill

Use [DEPLOY.md](../../DEPLOY.md) and [the image guide](../../tests/README.md) to prepare tracked-archive images, full local image IDs, source SHAs, disposable keys and fresh synthetic volumes. Set `NEW_SHA` to F, `NEW_IMAGE` to the retained candidate, and repeat for each `OLD_SHA` and `OLD_IMAGE` pair, one pre-registry (`12ce32d1d9d02051c576012bdd353cfd964ad151`) and one registry-aware (`9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5`). Build or obtain prerequisites separately with authorized access. Tests use isolated containers. Never pass a real snapshot to the fixture runner.

```sh
python -m tests.check_image --image-id "$NEW_IMAGE"
python -m tests.rehearse_migration rehearse "$OLD_IMAGE" "$NEW_IMAGE" \
  --old-commit "$OLD_SHA" --candidate-commit "$NEW_SHA"
```

Keep config IDs distinct from registry manifest digests. Verify their relationship and tested platform. Drill the old and new selection, upload during planned cutover, drain or explicit replay, kill before and after activation, old sessions, invalid caches, downloads and known result. Confirm source manifest unchanged and use separate cloned volumes. Stop on mismatch. Restore a verified matching pair on an isolated copy, maintain quarantines even for older readers and repeat smoke and reconnect checks before considering traffic. Never point older code at migrated data by default.

### Scale protocol

At the reviewed SHA the archived five pairs against `65d5c7f` used 4 million synthetic variants, 2,697 scores and 22 coverage intervals. Median scored upload changed from 129.92 to 119.84 s, first score after refresh from 106.75 to 132.13 ms and maximum whole-trial peak from 3.683 to 3.686 GiB. Separate historical direct lookup rose from about 1.14 to 2.77 ms against `7dda8ac` and `12ce32d`. Track this control separately and preserve selection checks. The review inspected archived results. It did not repeat the trials. The higher first-call median did not establish a persistent cost.

Use a dedicated Linux host, two CPUs, systemd user bus, cgroup v2, no swap, 8 GiB hard cap, on-disk scratch at absolute `PRS_SCRATCH`, full local history and identical dependencies. Follow [the test guide](../../tests/README.md) for ancestry timing and send each run to its own evidence file. The two lighter comparisons use distinct historical baselines. Do not mix their memory accounting with whole-cgroup peaks.

```sh
python -m tests.check_scale
python -m tests.check_scale --baseline 12ce32d1d9d02051c576012bdd353cfd964ad151
python -m tests.check_prs_scale --scratch "$PRS_SCRATCH" --baseline HEAD --case smoke
python -m tests.check_prs_scale --scratch "$PRS_SCRATCH" --candidate HEAD --case 4m --pairs 5
```

Also run BENCH’s predeclared fragmented and representative synthetic cases, with five matched pairs on each comparable workload against the planning SHA. Preserve every trial. Check first call, warm restart, upload, refresh contention, stale continuation, completeness, phase truth, disk and peak memory. Require peak at most 6 GiB per scored trial, no OOM or failed assertion. Investigate any median slowdown over 20% including unscored warnings. Repeat the flagged comparison with pair order reversed and separately capture GC and non-GC time. If both blocks exceed 20%, require a scoped fix or a recorded owner decision on absolute latency, intended workload and safety cost. Mixed blocks need an explicit variance finding and follow-up measurement. No silent acceptance of an unresolved warning. Reopen the responsible producer only after localization. A needed change outside the graph requires a revised plan. Synthetic capacity does not clear a target machine without its own measurement.

### Failure handling and open decisions

A failed mandatory check stops its checkpoint. Record the minimal failing control and preserve the failed attempt. Reopen the responsible task and affected dependents, re-integrate, re-pin and repeat the **entire** affected batch on one new SHA, including serialized members. An edit affecting C invalidates its downstream evidence too. Use the same reviewer for correction follow-up where feasible and a separate fresh reviewer for a new independent opinion. Never transfer success between commits or change a frozen run's graph in place.

| Owner decision | Recommended default while pending | What stays blocked |
|---|---|---|
| Product and qualified domain owner | Keep positive-depth and status-only compatibility, distinguish direct and inferred evidence, suppress unstable or unsupported headlines. Review any new positive-depth cutoff and evidence labels explicitly. | Final policy adoption, clinical interpretation and broader promotion. Engineering can test the conservative proposal. |
| Evidence custodian | Supply approved, independently labeled and separately sourced materials against predeclared criteria. | Accuracy and population claims for unmeasured strata. |
| Operator | Inventory approved offline copies, locate verified originals and track past exports outside this run. Obtain deployment-specific space, concurrency and retention constraints. | Reactivation of questionable data, actual reprocessing and unsupported capacity claims. Released copies may need owner notification. |
| Privacy and client owners | Use general queries only and disable search when separation cannot be established. Require synthetic captures for each supported version. | Expanded support for unverified clients. |
| Release owner | Require immutable handoff, protected evidence, matching volume, service identity, approved absolute budgets and a witnessed rollback. Keep the release closed if any are unavailable. | Promotion and independent release ownership. A live check needs separate authorization. |

Record external holds as named limitations, never as passing checks. An implementation task may deliver a tested refusal and a documented external hold only where its brief explicitly allows this. Missing required browser, Docker, isolation or scored runner evidence blocks the applicable checkpoint. No task authorizes external publication, contact, access to personal data or production operations.

## Review record

**Reviewed roadmap · 20 December 2026.** The two independent draft reviewers used fresh contexts. They checked the local review, repository and in-memory schedule. Both rechecked the corrections and reported no remaining blockers in their review scope.

| Challenge | Correction verified in the draft |
|---|---|
| Reload could hide stale readiness. Other inference consumers could escape the coverage fix. | BROWSER now observes state before reload, after late responses and after reload. GUARD and PROBE include traits, resources, pages and old exports. |
| A new PGx category could silently bypass grade and prescribing limits. The score test could miss a stable second choice. | PGX covers D23(b), both public descriptions and a non-typical synthetic control. TAIL covers unmapped terms, same-trait competition and base rates. GUIDE verifies schema and tool text. |
| Missing client captures, phase assertions and early migration tests could leave gaps. | HOST starts with every listed platform. PHASE owns status and image fixtures. GUARD has the migration test at C and limits shared inventory evidence to aggregates. |
| A blanket writer lock could break authorized children and the live rollback exercise. | LOCK reconciles service, CLI and subprocess ownership before TAIL and BOUND. |
| BENCH could miss a new score schema or pass commands to a concurrent worker. DRILL precedes the measured report. | BENCH takes PHASE, TAIL and PGX inputs, prepares both timing drivers and hands commands to PIN. DECIDE checks the genuine LOAD record with DRILL’s identity evidence. |

The installed `create-roadmap/scripts/check_plan.py` passed from the repository root with `specs/plans/evidence-and-operations-tasks.json --capacity 16`. The serial preview reaches one worker and the 16-slot preview reaches five. The links, anchors, task rows, graph edges, command modules, shell syntax and write path parents were cross-checked locally. The preview assumes success, available sessions and a single simulated revision. It cannot certify hardware access, real concurrency, timings, domain outcomes, provider support or actual integration. All execution evidence and decisions in the scorecard remain outstanding.
