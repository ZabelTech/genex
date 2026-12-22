# Five engineering decisions a reviewer can reproduce

**Revised proposal · 21 December 2026 · [Executable task manifest](engineering-evidence-tasks.json)**

**Execution change · 22 December 2026.** On baseline `381e361`, the first
fragmented PROFILE block completed five predecessor trials and four baseline
trials. A lookup on the baseline returned a busy error during score refresh.
Keep that block incomplete. The operator moved the read-availability repair
and its contention and full-size functional checks ahead of additional timing
blocks. Record the repair in `test-results/engineering-availability/`.
Give subsequent measurements fresh run IDs and identify the repaired commit.
The previously completed blocks describe their original revisions.

One human operator, assisted by local agent sessions, should be able to rebuild a rank, finish a query, remove an upload, judge a proposed patch and measure the cost of the same work before and after optimization using only a clean checkout and synthetic inputs. Show the failing old behavior, a decision between alternatives, the outcome and the cost. The first experiment is small enough to abandon an expensive design before migrating any data.

| Project | Question that decides it | Evidence for a reviewer |
|---|---|---|
| 1 · Scoring | Can a worker count, an uncertain dosage or a stale cache change the headline? | Principal engineer · a numerical contract shared by builders, storage and consumers, with a measured migration |
| 2 · Pagination | Can a result change while every ID stays in order? | Staff engineer · a small change across sources, query code and two transports, preserving unaffected callers |
| 3 · Recovery | What may resume after a deletion, including on an older image? | Director · a costed decision about risk, downtime and the scope to keep offline |
| 4 · Engineering judgment | Did a generated change catch anything a cheaper check missed? | Independent consultant · a reproducible engagement with an acceptance boundary, negative results and a clean handoff |
| 5 · Performance | Can we recover the slow paths without losing a check, result or recovery guarantee? | Matched trials, corruption and race controls, a new image rehearsal and an independent decision for every warning |

Use the [milestones and decisions](#delivery-and-decisions) to plan the work, the [assignment graph](#assignments) to dispatch it and the [proposed scorecard](#scorecard) to review all five. Local results cannot establish adoption, mentorship, people management, commercial delivery, clinical accuracy or operational performance elsewhere.

> **Performance remains on hold.** The earlier LOAD found 19 persistent regressions. This proposal adds diagnosis, conditional changes and fresh verification to the follow-on. It grants no timing waiver or execution authority. The earlier TAIL work landed. Recheck the signed middle-dose example at NREF against the current implementation.

## Scope and baseline

The 20 December competency study used `35bc79b12f76a8afcc9922e5e433088c01605eaf` with selected replays at `ccfb157f432917bec4ceba31a40b9c120af2ae8d`. Its local summary `test-results/competencies-35bc79b/findings.md` picked these four projects from 16 competencies. The proposals overlap. This plan consolidates them by decision and leaves the other prototypes out. The recipes below replace any dependency on ignored study files.

The original draft used `aec8933bfbc32237dc37853d1e246c6fa5e23c1d`, subsequently rejected for stale exports. The [evidence and operations plan](evidence-and-operations.plan.md) addressed `a55072c` and accepted containment at `36875fb2d0d59f0f250d34695a31302723fee1f2`. On 21 December its integrated candidate **R** was **`f5965a158ba26d79456e8c2bd7b02ff368899c2b`** on `codex/genoscope-review-fixes`. R is this revision's planning baseline. The three pending planning files here are the index, plan and manifest. At proposal time the engineering-evidence run had not started. The prior ledger recorded 29/31 done with LOAD awaiting an owner decision and DECIDE pending. The prior run's F is R here. All task IDs, acceptance decisions and future receipts are local to their own run.

- `ccfb157` addressed zero depth. `1ba2a5e`, `bfd0c0c` and `ee39a55` added coverage safeguards across reads and exports. `1f6b4b4`, `6e90c1b`, `cda6ee9` and `aec8933` improved single-tab behavior and its tests. Retain these as regression controls. None proves the remaining cross-request cases.
- This is a separate follow-on. Obtain a clean, exclusive branch and runner handoff with the earlier run parked or finished. Previous performance acceptance is not a prerequisite for planning or measuring the correction. Keep R's hold visible. Never run two writers on this branch. Leave the prior manifest, ledger and evidence untouched. Reserve `test-results/engineering-evidence/` for a separately requested execution. BASE records the actual clean descendant **B**. Use B for before and after controls. Require B to match R on executable inputs, harness, dependencies and public contracts, allowing reviewed plan-only changes. Performance also retains the [fixed historical comparisons](#resource-protocol). A divergent branch or materially changed inputs require a revised and rechecked proposal before execution.
- Reuse the earlier rank, writer, admission, transport and release work where proven. No new hosting, distributed coordination service, deployment, live uploads, real snapshots, external reviewers, model leaderboard experiment or production measurement. Catalog curation, clinical benchmarking, general packaging or access redesign and unrelated competency proposals have separate outcomes and stay out.

## Findings and proof

P0 blocks accepting the affected safety or correctness claim. P1 protects consistency, evidence quality and handoff. **Observed** in the original nine findings means a local synthetic replay at draft intake. The current score stability, coverage guards, exact support ordering, admission and phase handling changed since then. Original observations require confirmation at B. The [performance findings](#performance-findings) use fresh measurements from R. **Modeled** includes isolated functions, constructed edits and earlier study results. A model establishes a question for discovery. Reproduce the affected path or prove its exclusion before changing it. The listed gates are cumulative.

| ID | Priority and evidence at intake | Disposition and milestone | Proof owner and required outcome |
|---|---|---|---|
| N1 | P0 observed · [distribution builder](../../build_prs_distributions.py) `_accumulate` and parallel merge vs [scoring](../../mcp_server/scoring.py) `score_evidence` and `prs_percentile`. Existing [short ties](../../tests/test_review_prs.py) miss long sums. | M1 NREF → M2 BUILD, CACHE | VNUM, COST · same independent raw and lattice results, midrank and support for every partition |
| N2 | P0 observed · the [eight-unit rule](../implemented/prs-scoring.spec.md) changes at a power of two. [Selection](../../mcp_server/trait_rules.py) after grade changes is a second, modeled hazard. | M1 NREF → M2 PROMOTE → M3 WIRE. Reuse earlier TAIL if it passes. | VNUM · zero unsafe signed or joint winners, stable controls retained and all unnecessary holds counted |
| N3 | P0 modeled · panel labels and regional columns in the builder, repeated terms in [model import](../../build_prs_models.py), [versioned store](../../mcp_server/prs_store.py) and [refresh](../../mcp_server/prs_refresh.py). History `542c2dd` and `665bd85` informs the existing convention. | M1 NREF → M2 BUILD, CACHE, GUARD → M3 DRILL | VNUM, VOPS · reject conflicting identities without partial publication, no obsolete rank through refresh or rollback |
| P1 | P0 observed · [catalog binding](../../mcp_server/page_sources.py) omits GWAS accessed by [discovery](../../mcp_server/discovery.py) despite order and coverage checks in `29965a3` and `1ba2a5e`. | M1 PMAP → M2 READ → M3 WIRE | VPAGE · affected stale continuation rejected, unrelated one finishes, no mixed evidence |
| P2 | P1 modeled · [page order](../../mcp_server/pagination.py), [annotation joins](../../mcp_server/findings.py) and [session harness](../../tests/test_publication_sessions.py). Equal IDs and successful child exits are insufficient evidence. | M1 PMAP → M2 ROWS → M3 WIRE | VPAGE · exact complete rows, citations and observed scenario completions on both transports |
| R1 | P0 observed · [confirmation](../../templates/index.html) and [cleanup](../../webapp.py) enumerate different scopes. [Publication](../../mcp_server/publication.py) serializes writers but selection alone misses inactive jobs. | M1 RMAP → M2 CLEAN, GUARD | VOPS · no stale removal, no busy mutation or later loss on retry, confirmed removal works |
| R2 | P0 modeled · registry durability does not record removals outside a restored tree. [Exports](../../sqlite_export.py), [startup](../../entrypoint.sh), [manual pruning](../../DEPLOY.md) and [migration](../../tests/rehearse_migration.py) need a common boundary. | M1 RMAP → M2 CLEAN, GUARD → M3 DRILL | VOPS, COST · no resurrection after two restores, uncertainty isolated, healthy controls available with measured cost |
| A1 | P1 modeled · [web lifespan](../../webapp.py) delegates refresh selection. A green call-count assertion can miss a wrong destination. | M1 SEAL, DRAFT → M2 TRIAL | VAI · baseline, singles and merge checked against behavior and a harmless rewrite |
| A2 | P1 modeled · [dosage assertions](../../tests/test_decisions.py) and [mutation set](../../tests/data/interface/mutations.tsv) can favor reuse. Several causes can produce one failure signature. | M1 SEAL, DRAFT → M2 TRIAL → M3 GUIDE | VAI, VUSE · equal-budget comparison, independent unseen challenge, competing diagnosis and residual check |

### Performance findings

The 20–21 December audit at R is preserved locally under `test-results/evidence-and-operations/f5965a158ba26d79456e8c2bd7b02ff368899c2b/`. See `REVIEW.md`, `LOAD/LOAD.md`, `LOAD/Tables.md`, `LOAD/metrics.csv`, `LOAD/lead/recount.log` and `LOAD/lead/binding/verified.log` when available. The retained raw recount agreed on 120 scored and 60 lightweight trials. All measured paths completed. Peak scored cgroup use was 4.243 GiB, maximum sampled trial disk 1.325 GiB. The local validator matched eleven receipts and returned 2 for 14 primary scored warnings. These are engineering measurements on synthetic data. The recipes below suffice to rebuild the comparisons without the ignored reports.

Each range spans the candidate medians from the primary and reversed blocks. Each of the three scored profiles and both lightweight baselines count separately. L1–L8 total **19 sustained comparisons** under F22/F23 of the earlier review. L9 is separate. L10 protects against a false pass. Every row goes through M1 PROFILE and GATE, M3 METER and SCREEN, and M4 COST and EXIT. The named checks provide additional independent evidence.

| ID | Priority and measured exposure at R | Scoped owner after localization | Proof at the new F |
|---|---|---|---|
| L1 | P1 · Initial score, 205.78–210.40 ms on all three profiles | SNAP · repeated cache validation | VNUM verifies full rows and bounds before the first result |
| L2 | P1 · First ready score after refresh, 227.62–257.26 ms on all three | SNAP · changed generation under polling | VNUM and VPAGE reject stale results and require a correct immediate positive |
| L3 | P1 · Warm score, 154.98–195.48 ms on all three | SNAP · repeated parsing on identical and diverse payloads | VNUM compares current, damaged and restored rows, including unrequested scores |
| L4 | P1 · First score after restart, 162.56–164.77 ms on all three | SNAP · fresh process reading the prior cache | VNUM verifies exactly the published revision and no rebuild |
| L5 | P1 · Entire fragmented restart, 1.241–1.261 s, +23.9% and +25.0%. Follow-up +14.3% leaves the original breach open. | SNAP · split boot, validation, score and lookup. Coordinate with LOOKUP. | VOPS and COST check the full timed path including origin counts, lookup and zero rebuilds |
| L6 | P1 · Lightweight upload, 86.80–87.02 s on both baselines | INGEST · normalization, submitted ID handling and inserts | VFLOW and VHOST check exact retained results, durable selection, pressure and identity |
| L7 | P1 · Lightweight process peak RSS, 292,296–292,424 KiB on both | BANDS · summary aggregation | VFLOW checks every frequency count and snapshot. COST measures RSS separately from cgroup memory. |
| L8 | P1 · Direct typed lookup, 3.176–3.281 ms on both | LOOKUP · repeated selection and verified opens | VPAGE and VHOST exercise 66 direct reads, publication races and provenance |
| L9 | P2 · One-order signals only. Post-refresh lookup on historical and fragmented, held lookup on historical and model mix. All four follow-ups under 20%. | LOOKUP and SNAP measure variance. Change only with reproduced cause. | VPAGE and COST separate individual probes from concurrent median and p95 |
| L10 | P0 · The [local validator](../../tests/check_release.py) covers three primary scored blocks and two predecessor layouts. It cannot certify lightweight trials, repeat blocks, the B rehearsal or a new candidate from R receipts. | METER, DRILL · preserve strict binding and add supplemental accounting | VREG, VOPS, COST and EXIT reject substitutions and incomplete comparisons |

**Evidence for diagnosis.** These were separate instrumented samples. Timers overlap. A count or a query plan alone cannot predict a safe saving.

- [Page checks](../../mcp_server/pagination.py) call [source binding](../../mcp_server/page_sources.py) on both sides of [score computation](../../mcp_server/polygenic_scores.py). In one fragmented pair [read_snapshot](../../mcp_server/prs_store.py) read 2,697 rows three times per result. The 8,091 calls to `_read_bounds` took about 66 ms. The [stability work](../../mcp_server/score_stability.py) landed with `ab98a55`. The [restart timer](../../tests/check_prs_scale.py) in `boot` also includes fixture validation. Retain the original boundary even if part of the overhead belongs to the harness.
- [Selection.verified](../../mcp_server/publication.py) opens and closes before [connect_ro](../../mcp_server/config.py) opens for use. The instrumented direct path made 132 opens for 66 queries. The coverage and identity checks also run on the connection used for reading. Compare scoped and unscoped calls.
- [Annotation](../../annotate_vcf.sh), [database writes](../../webapp.py) and [identifier parsing](../../mcp_server/variant_identity.py) share the identity contract from `75197dc`. A trace found 4M identifier calls and 800 insert batches. [Admission](../../mcp_server/admission.py) constrains child CPU and SQLite temporary storage. The limits and intake corrections in `322c79a` and `90a5987` stay in force.
- [Summary generation](../../build_genome_summary.py) holds one read transaction. In the extra 4M replay [chromosome grouping](../../mcp_server/variant_stats.py) left peak RSS unchanged, while [band_counts](../../mcp_server/frequencies.py) used a temporary B-tree for eleven grouping expressions and reached 291,632 KiB. Check the plan and high-water mark with and without frequency rows before choosing an algorithm. The summary replay reproduced persisted output.

### Scoring fixtures

1. **N1.** Use `build_prs_models.create_schema` with one GRCh37 beta score P. Insert positions 1 through n on chromosome 1, A to G, effect G. Make a tabix-indexed VCF and matching `sample / super_pop` panel with 503 EUR members. At each site three are `0/0` and 500 are `0/1`. The fully observed target is heterozygous throughout. Run `build` and `build_parallel(jobs=2)` with the same inputs and EAF fill. Check the stored lattice itself, then score. Midrank is `100 × (3 + 500/2) / 503`, rounded once for display.

   | Sites | Weight | Serial | Two workers | Expected |
   |---:|---:|---:|---:|---:|
   | 120 | 0.1 | 50.3 | 0.6 | 50.3 |
   | 600 | 0.1 | 50.3 | 100.0 | 50.3 |
   | 600 | 0.125 | 50.3 | 50.3 | 50.3 |

2. **N2.** In units of `1/D` for `D = 2^53`, take 20 beta weights `[D/16] × 15` followed by `[D/16 − gap − 2, gap, D/2, D/2, 2]`. All 503 references have dosage one at the first 16 loci and zero elsewhere. The target has 17 ones, two zeroes and one unresolved dosage. Confirm 19/20 support. For gap 13 enumerate 0, 1, 2 at the last locus. Ranks were 100/50/100 and, with all weights negated, 0/50/0. Gap 15 keeps both signs stable. Test mixed signs, tie boundaries and panel uncertainty as well.
3. **N2 selection.** Construct two opposite-tail scores for one trait. Use a constant heterozygous site of weight 1 and a second site of weight +1 for A or −1 for B. Give each variable site 98 reference zeroes, one two and one unknown among 100. A target heterozygous at both sites gives ranks 98–99 and 1–2. The study's stubbed selector chose A seven times and B twice over nine independent assignments, A three times for a shared unknown. Reconstruct the applicable grades and grade floor in real calls. These are selector observations. For 97 zeroes, two twos and one unknown, exchanging only IDs can reverse the selected tail despite a stable winner for each labeling. Test the proposed rule at GATE. Preserve deterministic list order, but when the best grade and coverage tie across opposite tails, show both details and one disputed trait, with no directional headline under either labeling. A same-sign twin must preserve one upper-tail headline under both labelings.
4. **N3.** Conflict two population assignments, duplicate an identical assignment, permute all columns consistently, then invert only one region's header. Compare by sample name. Pin panel, index, mapping, model and stream versions. Distinguish repeated additive terms (including the existing ALIAS case) from conflicting files for a score. A header or source change must leave the previous complete distribution intact.

5. **N2 panel gaps.** Give 503 members zero nominal dosage at four sites, weights ±(2, 2, 1, 1) with a common sign, target (1, 1, 1, 2). In two groups of 26 members omit sites (1, 3) and (2, 4), then contrast (1, 2) and (3, 4). Use zero for mean imputation in this fixture. Missing counts match. Ranges under all completions distinguish a stable extreme from possible ranks 94.8 or 5.2. Preserve uncertainty before aggregation. Missing counts alone lose it.
6. **N1 and N3 precision.** Test beta inputs 0.1, 0.2 and a final −0.3, −0.30000000000000001 or −0.29999999999999999. A zero-dosage target against heterozygous references gives ranks 50, 100, 0 under literal decimal semantics. Imported binary weights can collapse all three. Test positive rescaling and distinguish input-policy limits from merge errors. A decimal migration would need the source files. For cancellation, merge consecutive pairs of `[.1, -.2, .001, -.001, 1e-17, .3, -.01, .2, .01, -.1, -1e-17, -.3]` across all 720 orders against a zero target.
7. **N2 sampling.** Construct 948 panel scores below the query, one tied and 50 above. Duplicate under fresh sample IDs. Full-panel midrank stays 94.9 while the sampled lattice can reach 95.0. Measure the effect of requiring both to support promotion while retaining the documented displayed percentile. Move the tie below for a passing control. Treat a new full-panel gate as a policy proposal.

### Traversal fixtures

- **P1.** Reuse [claim fixtures](../../tests/test_claim_evidence.py) `paths = build_world(tmp, gwas=[_HEIGHT])` and `use(paths)` with a temporary directory. Call `discover(lens="good_news", min_evidence="D")` and split just before `rs107`. Save `next_args` and a parallel `fun` continuation. Replace the GWAS mirror atomically with `_CARCINOMA`. All 13 IDs kept order while the old continuation returned `serious` in place of `health`. A local stamp patch rejected the stale token and preserved `fun`. A stamp alone cannot prove what was read.
- At bind, lookup and return vary A, B and absent independently. A synthetic 27-schedule model with a valid current coverage fixture accepted six wrong results with endpoint stamps, two when also checking readability, zero with an immutable target. Include A→B→A, a transient lookup error without a file change, repeated reads within composite lenses, SQLite WAL updates, an initially absent optional source and a changed selection. Force interleavings with barriers. Check actual opened versions.
- **P2.** Use two equal-sort `rs1` annotations A/G and G/A with summaries a and b. Both must inherit the same rs1 page prose and citations, for example `("a", "first", ["11"])` and `("b", "first", ["11"])`. Add rs2 with other prose and citations to expose leakage. Enable SQLite `reverse_unordered_selects` between pages. Look for aa instead of ab or missing attached prose. Generate a fixture truth table independent of the unpaged query. Vary all four sorts, ties, limits 1 and 3 and the serialized JSON character cap using `query_findings(chrom="1")`. Include non-ASCII text, a one-row oversize error, a final page without a next call and an exact rsID query without a keyword as the cap-exempt control.

### Removal fixtures

- **R1.** Use disposable upload roots and actual publication helpers. Publish A, capture confirmation, reserve B and interrupt `_advance` after B's database commits but before selection changes. In a replay using the extracted web handlers and the real publication module, selection still named A just before delayed cleanup removed both directories. Verify this over HTTP at RMAP. A modeled revision check refused. Also confirm A, remove it, lose the reply, publish C and retry. Repeat with identical job names and distinct publication IDs, inactive completed jobs, busy workers, two tabs and delayed upload submissions.
- **R2.** Save synthetic A and A+B snapshots. Compare a healthy restoration to the same bytes after removing A, and to an interrupted removal. Keep later history on a separate local volume excluded from the snapshot. Include lost, stale, corrupt and mismatched history, restoration after removing C, interrupted maintenance, a legacy writer and a second rollback. A snapshot alone cannot distinguish the two histories. Inventory every live reader, explicit job download, archive, CLI writer, startup refresh, pruning route and already-open export. Distinguish service access from an operator possessing raw bytes.

### Engineering judgment fixtures

- **A1.** Model two isolated edits in disposable source copies. A passes an empty path at startup without an override. B resolves a default only for `None`. Compare the original, A, B and A+B for unset and empty overrides with an active upload, direct path and no selection. In an isolated model updated for coverage checks, the combined change missed two of four destinations. A wrong-selection edit escaped call-count and start-count checks. Explicit `None` failed all four no-argument checks despite preserving behavior. Verify the actual worker destination against a separately selected synthetic job with valid coverage and an unchanged neighbor.
- **A2.** The study compared eight proposed assertions with all 45 eight-of-ten subsets of `DosageTests`. The proposals detected 12/14 simulated changes, 33 subsets did better, and a deterministic slash-to-comma variant covered the additional gap. Across 90 calls, 20/91 simulated fault pairs mimicked a single fault. Rebuild denominators from the actual `DosageTests` calls, fresh proposals and matched deterministic variants at B. The historical proposal set is unnecessary. Treat these examples as public calibration only. They are unsuitable as unseen challenges.

## Scorecard

Use this **proposed** rubric at EXIT. Give each row a verdict of *demonstrated*, *failed*, *unverified* or *superseded with proof*. An unrun check, an excluded denominator or an unapproved policy is unverified. Report the five decisions and residual limits side by side. Do not average away a safety failure or forecast a hiring score.

| Claim | Baseline | Pass rule on the frozen candidate F | Independent method |
|---|---|---|---|
| Reproducible rankings | N1 and N2 above, other rates unknown at B | Zero mismatches against the agreed reference, zero unsafe promotions or stale ranks, all named stable controls retained. Report answered / eligible, wrong / answered, unnecessary holds / stable and unknowns by stratum. | VNUM enumerates independently, COST repeats native builds |
| Consistent traversal | Same IDs, changed sensitivity. Measure full matrix at B. | Zero mixed, missing, duplicated or mislabeled rows. Every expected stale error and unaffected success on HTTP and stdio. Every scheduled branch witnessed. | VPAGE uses an independent row table and timed swaps |
| Recoverable removal | Two jobs removed after stale confirmation. Durability and restore behavior unknown. | Zero unintended removals or exposed deleted jobs in every fault window. Every safe restore and legitimate new job works. Record unavailable reads, seconds to usable selection, reads and ranks separately, and space. | VOPS restores twice on isolated images, COST measures paired local operations |
| Judgment about generated work | A1/A2 are simulated. No live proposal benefit assumed. | Every proposal and comparator accounted for. Zero retained false passes on target faults or false alarms on equivalent edits. Retain generated additions only for unique confirmed coverage within budget. A justified rejection can pass. | VAI regrades, VUSE follows only tracked instructions |
| Performance recovery | L1–L10 above | Account for every original and new signal under the [decision rule](#performance-decisions). No regressions hidden by changed work, weakened safety or a new baseline. | COST recomputes from trials. EXIT checks independent receipt hashes and dispositions. |
| Cost and portability across all five | Measure B and tool availability at BASE | Within the [resource protocol](#resource-protocol) or hold. Five runnable examples, each with a rejected alternative or retained baseline and a reversal condition. | COST and VUSE reproduce from F |

## Delivery and decisions

| Milestone | Exit | Planning estimate |
|---|---|---:|
| M1 · BASE through GATE | B, reproducible controls, measured cost breakdown, sealed comparison and agreed contracts. Retire closed findings here. | 4–7 engineer-days |
| M2 · BUILD through PROMOTE including parallel READ, ROWS, CLEAN, GUARD and TRIAL | One numerical pilot clears cost before migration. Separate paging, safety and evaluation checks pass in disposable copies. | 12–21 |
| M3 · METER through JOIN | Compatible baselines at U, isolated changes, combined screening, both protocols, rollback and tracked examples. One inventory and one compatibility story. | 13–23 |
| M4 · PIN through EXIT | Independent decisions on one clean candidate, fresh image, full paired trials and a stop or proceed record. | 6–10 |

Allow **35–61 solo engineer-days** assuming reusable fixtures, prepared Linux runners and one correction cycle. This estimates work separately from worker slots. Reserve the scale machine by measurement block. The previous LOAD occupied it for about 8 h 12 min including diagnostics. The new comparison matrix adds direct B comparisons and earlier profiling. Allow multiple dedicated windows, including an overnight final run, with extra time for failures. Missing hardware, waiting for policy choices and major protocol changes are additional. M1–M3 are working milestones. Only M4 certifies the combined candidate.

**User decisions if required.** No approval is needed to read the plan or perform the synthetic comparisons once execution is requested. At GATE follow the current contract where sufficient. Bring back only unresolved changes to meaning, compatibility or cost. Record the choice and its impact on the affected task before applying it.

| Decision | Recommendation | What stays blocked without agreement |
|---|---|---|
| Numerical interpretation | Preserve documented lattice, support policy and tie rule. Specify the exact arithmetic inputs at B. Prefer exact accumulation of the agreed binary terms rounded once, including a declared transform and imputation boundary. | A change to decimal interpretation, tie semantics, grade floors, disputed-trait handling, full-panel confirmation or reported clinical meaning blocks the affected BUILD or PROMOTE change. Keep the existing policy and hold unprovable headlines. |
| Removal compatibility | Require scoped confirmation even for older clients. Keep history on a separate local durable volume and legacy services isolated or read-only. Define explicit initialization, retention and loss behavior. | Changing the public cleanup request or required persistent layout needs confirmation before that change in CLEAN or GUARD. Keep synthetic rehearsals separate. Without independent history, no restore or rollback guarantee. |
| LOAD hold | Seek safe reductions first. No absolute budget or exception has been approved. Keep protections unchanged if a verified saving is unavailable. | A sustained overrun needs a scoped correction and full rerun or an accountable owner ruling under [performance decisions](#performance-decisions). Keep the previous LOAD and DECIDE unchanged. |
| Cost vs availability | Preserve every required positive control. Report the price of safe withholding and keep the budget below. | A persistent cost overrun or additional lost supported use needs an explicit scoped tradeoff or a cheaper safe design before that claim can pass. |

An unresolved item holds its own dependent work. GATE can freeze a decision to keep the current contract and a test-only investigation. Never mark missing safety acceptance as passed to unblock a join. Schedule unrelated ready tasks. If a necessary path, upstream promise or dependency is missing, revise the graph, permissions and checks before expanding scope. After initialization a graph change requires a new run directory and a fresh review of any evidence proposed for reuse.

## Assignments

**Lead · gpt-6.3-astra high.** One integration owner resolves conflicting contracts, reviews small diffs and controls the branch, shared checks and evidence. The [manifest](engineering-evidence-tasks.json) is authoritative for prerequisites, literal write permissions, sessions and acceptance. The diagram and dispatch table below are derived from it.

```mermaid
flowchart LR
  BASE --> NREF & PMAP & RMAP & PROFILE & SEAL
  SEAL --> DRAFT
  NREF & PMAP & RMAP & DRAFT & PROFILE --> GATE
  GATE --> BUILD & READ & CLEAN & TRIAL
  BUILD --> CACHE
  READ --> ROWS
  CLEAN & READ & CACHE --> GUARD
  CACHE & ROWS --> PROMOTE
  PROMOTE & GUARD --> METER
  METER --> SNAP & LOOKUP & BANDS
  LOOKUP --> INGEST
  SNAP & INGEST & BANDS --> WIRE & DRILL
  WIRE & DRILL --> SCREEN
  TRIAL & SCREEN --> GUIDE
  GUIDE --> JOIN
  JOIN --> PIN
  PIN --> VNUM & VPAGE & VREG & VFLOW & VHOST & VAI & VUSE
  VNUM & VPAGE & VREG & VFLOW & VHOST & VAI & VUSE --> VOPS
  VOPS --> COST
  COST --> EXIT
```

At revision time 17 sessions included the lead, with no active delegated assignments. Peak **seven delegated jobs** leaves nine slots unused. Five discoveries and four implementation jobs can run together in their respective waves. The manifest leaves capacity adjustable. One delegated slot works sequentially using distinct independent sessions. Check capacity and reservations again at dispatch.

The longest chain by rounds runs BASE → SEAL → DRAFT → GATE → BUILD → CACHE → GUARD or PROMOTE → METER → LOOKUP → INGEST → WIRE or DRILL → SCREEN → GUIDE → JOIN → PIN → parallel checks → VOPS → COST → EXIT. PROFILE can dominate elapsed time. READ and ROWS also gate the changes. METER fixes the untuned reference U after the original safety changes. SNAP, LOOKUP and BANDS have separate files. INGEST follows LOOKUP for shared identifier code and tests. WIRE and DRILL wait for all changes. Only METER owns the scale drivers and validators. SCREEN precedes shared documentation and inventory work.

Use distinct copies, synthetic roots, loopback ports and temp directories. PROFILE, METER's measurement window, SCREEN and COST have exclusive use of the scale machine in order. Other work including BUILD's small pilot uses separate resources or waits until the host is released. Developer checks in SNAP, LOOKUP, BANDS and INGEST may trace locally. Only isolated, serialized comparisons support timing claims. PIN holds the suite and browser first. VREG runs its own suite in isolation, VFLOW uses the browser, VOPS alone uses the image daemon and migration volumes after all seven checks, then COST runs alone. If facilities coincide, serialize at dispatch. Never share a timed allocation.

**Settings.** AH and AM mean `gpt-6.3-astra` high and medium. SH and SM mean `gpt-6.2-sol` high and medium. All were selectable at planning. Estimate roughly 1.5–2.5 times the model usage of a single continuous session for independent discovery, repeated context and verification, assuming the same scope with one correction. Continue related hard work to contain that cost. Running fewer jobs saves peak capacity. Using Sol medium for additional clerical preparation can save model use. Preserve fresh judgment on the acceptance checks.

On 21 December the installed 18 December Coding and Work snapshots measured AM at 1367 and 1313. Neither included matched AH, SH or SM entries. The small December maintenance pilot found issues in all six initially green patches. After correction SH passed 2/2, AH 1/1 and AM 1/3. These different tasks cannot establish a winner. In the previous evidence-and-operations worker export, continued AH GUARD and BOUND averaged about 455 estimated Standard credits per acceptance including rework. SH BENCH and VERIFY used about 121 and 155 respectively. Fresh AH DRILL used 74. LOAD is open and excluded from accepted-task costs. Earlier release-readiness AH VERIFY and DRILL averaged 132. Use those observations only to compare similar work.

Prefer AH for changes whose wrong result can look correct, cross-version measurement and independent COST adjudication. Keep SH for the bounded second full-suite audit and protocol comparison. AM handles the first-use exercise. A cheaper variant uses SH on stable harness maintenance after the contract is fixed. Keep independent comparison and custody checks even if capacity is tight. No session inherits the earlier execution history.

| Brief | Needs | Owner | Setting | Session | Why |
|---|---|---|---|---|---|
| [BASE](#base) | — | Lead | lead | lead | Cross-plan integration |
| [NREF](#nref) | BASE | Numerics | AH | fresh | Numerical discontinuities |
| [PMAP](#pmap) | BASE | Traversal | AH | fresh | Indirect dependencies |
| [RMAP](#rmap) | BASE | Recovery | AH | fresh | Irreversible effects |
| [PROFILE](#profile) | BASE | Performance | AH | fresh | Separate mechanism from timing |
| [SEAL](#seal) | BASE | Examiner | SH | fresh | Experimental controls |
| [DRAFT](#draft) | SEAL | Proposer | SM | fresh | Bounded sample |
| [GATE](#gate) | NREF, PMAP, RMAP, DRAFT, PROFILE | Lead | lead | lead | Resolve shared behavior |
| [BUILD](#build) | GATE | Numerics | AH | continue NREF | Numerical pilot |
| [READ](#read) | GATE | Traversal | AH | continue PMAP | Read lifetime |
| [CLEAN](#clean) | GATE | Recovery | AH | continue RMAP | Writer protocol |
| [TRIAL](#trial) | GATE | Examiner | SH | continue SEAL | Paired measurement |
| [CACHE](#cache) | BUILD | Numerics | AH | continue BUILD | Artifact compatibility |
| [ROWS](#rows) | READ | Traversal | AH | continue READ | Row and citation ties |
| [GUARD](#guard) | CLEAN, READ, CACHE | Recovery | AH | continue CLEAN | Multiple lifetimes |
| [PROMOTE](#promote) | CACHE, ROWS | Numerics | AH | continue CACHE | Joint uncertainty |
| [METER](#meter) | PROMOTE, GUARD | Performance | AH | continue PROFILE | Cross-version fixture identity |
| [SNAP](#snap) | METER | Numerics | AH | continue PROMOTE | Corruption and generation safety |
| [LOOKUP](#lookup) | METER | Traversal | AH | continue ROWS | File identity and request lifetime |
| [BANDS](#bands) | METER | Statistics | AH | fresh | Exact accounting under a memory limit |
| [INGEST](#ingest) | LOOKUP | Recovery | AH | continue GUARD | Durability and identity under pressure |
| [WIRE](#wire) | SNAP, INGEST, BANDS | Protocol | SH | handoff LOOKUP | Transport integration |
| [DRILL](#drill) | SNAP, INGEST, BANDS | Recovery | AH | continue INGEST | Historical compatibility |
| [SCREEN](#screen) | WIRE, DRILL | Performance | AH | continue METER | Paired attribution |
| [GUIDE](#guide) | TRIAL, SCREEN | Editor | SM | fresh | Bounded handoff |
| [JOIN](#join) | GUIDE | Lead | lead | lead | Shared policy |
| [PIN](#pin) | JOIN | Lead | lead | lead | Single checkpoint |
| [VNUM](#vnum) | PIN | RankAudit | AH | independent | Numerical and evidence oracles |
| [VPAGE](#vpage) | PIN | PageAudit | AH | independent | Hidden schedules |
| [VREG](#vreg) | PIN | RegressionAudit | SH | independent | Recompute coverage and protocol deltas |
| [VFLOW](#vflow) | PIN | FlowAudit | AH | independent | Real browser and pressure controls |
| [VHOST](#vhost) | PIN | PrivacyAudit | AH | independent | Search and ID boundaries |
| [VAI](#vai) | PIN | TrialAudit | SH | independent | Selection bias |
| [VUSE](#vuse) | PIN | Contributor | AM | independent | Cold handoff |
| [VOPS](#vops) | VNUM, VPAGE, VREG, VFLOW, VHOST, VAI, VUSE | OpsAudit | AH | independent | Exclusive image and rollback proof |
| [COST](#cost) | VOPS | Capacity | AH | independent | Independent paired trials and custody |
| [EXIT](#exit) | COST | Lead | lead | lead | Final adjudication |

A continuation resumes its named prerequisite at matching settings. On unavailability send the accepted fixture, revision, constraints and remaining delta to a replacement. WIRE receives the verified LOOKUP handoff, the ROWS matrix and the accepted SNAP, INGEST and BANDS changes. Independent sessions always start fresh, one per check. Use fresh session identifiers outside the earlier run. Preserve reviewer identity only for follow-up questions about that review.

## Dispatch briefs

Combine each heading with its manifest row, relevant finding recipes, decisions, scorecard and [verification contract](#verification). Supply the accepted prerequisite revisions and a clean integration of them. A file list is an upper bound. Edit only necessary listed files, even for a fix exposed by another task. An empty list means no source writes. Temporary probes live outside the tree. Never use real data, untracked setup from a prior run or live services. A discovered cross-owner change goes back to the lead.

For every handoff return the exact inputs, command and environment, observed vs expected counts, failing control, successful control, changed paths, patch revision where applicable, limits and next decision. Keep only synthetic evidence, raw timing samples and their aggregates. Never include user data, private reasoning or secrets. The lead records evidence in the future run directory. Independent dispatches receive the public contract and neutral cases, B and F, and the pass criteria. Withhold producer conclusions, private cases, other verdicts and suggested fixes. DRAFT gets only its limited brief. Each new comparison must be frozen before seeing the corresponding answers.

### BASE

Recheck `git status --short --branch`, `git rev-parse HEAD`, ancestry from the manifest reference and the prior run's latest checkpoint including holds. Record release of the checkout and machines without requiring a pass at the earlier LOAD. Map earlier BENCH, RULES, TAIL, LOCK, BOUND, PHASE, GUIDE, PGX, DRILL and LOAD outcomes to actual functions, versions, tests and runner availability. Check Python and native tools, historical commits, pinned browser, isolated images, storage and cgroups. Record B, fixture and dependency hashes, policy differences, live capacity and any unavailable checks. For every project state what changed since intake. Give each discovery owner a clean B.

**Before PROFILE**, verify isolation on the measurement host. At R the [scored driver](../../tests/check_prs_scale.py) launches `_generate` and `_trial` through `systemd-run --user`. The earlier run used a Python network guard and did not demonstrate namespace isolation for those units. An isolated parent shell alone cannot constrain the separate user manager. Provision a loopback-only local VM or host including its user manager, or a separately pinned external launcher that puts every unit in a loopback-only namespace without changing B. Verify interfaces, routes and namespace identity from inside both kinds of unit and their native descendants. Prove a non-loopback interface fails preflight without sending traffic. Preserve launcher and manager settings across comparisons. If unavailable, block the measurement. Run a small unmeasured smoke first and check effective on-disk temp paths, quotas and CPU affinity.

### NREF

Rebuild N1–N3 at B. Write a small test-only reference from the specification using exact rational operations over the agreed inputs, independent tie counting, explicit quantile sampling and exhaustive small completions. Never call production accumulation, grading or selection to compute expectations. Pin both signed gaps, genuine separations just outside tolerance, cancellation, aliases, split loci, negatives, transformed OR/HR, missing, imputed and filtered sites. Compare two files for the same score that each lose a different coordinate against a complete single-file control. Their union can masquerade as full support. Include panel-side uncertainty and measure both sampled and complete-panel support. Explicitly cover the rule reserving 0 and 100 for strict extremes. Separate a failing control from a stale harness. Deliver a reference table, baseline builder measurements and explicit remaining policy choices.

### PMAP

Trace each paged entry point through source selection, joins, ordering, annotations, composite calls and token validation. Exercise P1 and P2 at B with real lookups, a known unrelated token and a changed selection. Record which of `surprising`, `risks`, `good_news`, `highlights`, `fun`, `actionable` and `polygenic_extremes` actually depend on which source. Add the expected source, order, evidence and availability matrix. Preserve public reconnect precedence. Identify modeled failures that cannot reach the real code.

### RMAP

Map the state from confirmation to all reader and writer exits, including manual deletion instructions. Reproduce R1 and compare R2 histories on temporary roots. Specify identity, confirmation scope, pending and completed records, parent syncs, lineage checks, trust in the separately retained record, and exactly which operations must stop on a gap. Draw the fault points and controls before implementing. Locate legacy paths that cannot enforce the contract and state how to exclude them. No service changes.

### PROFILE

On clean B after the [isolation preflight](#base), reproduce each of the five historical comparisons in [the protocol](#resource-protocol) in both orders. Use B's unchanged drivers with the verified external isolation. Check revision and harness identity and record environment differences from R. Verify the observed first-ready flag and sample, and recount the held probes separately. B reports only the inner query median and count. Disclose that limitation when profiling. Keep full sample validation for the new driver. For each of L1–L9 separate threshold classification from cost attribution. Recreate L10 by testing a missing primary, a swapped receipt and the absence of supplemental coverage. Use [the existing negative controls](../../tests/test_release.py) with disposable synthetic data only. Return raw paired observations, a phase breakdown, uncertainty, limitations and the cheapest falsifiable optimization per hot path.

Use separate untimed probes. Count snapshot rows, checksum and parsing work, startup vs scoring and harness validation. Trace verified opens and connection closure, CPU affinity, annotation, parsing, insert, fsync and summary phases. Compare summary SQL plans with per-child high-water marks and whole-unit memory. Change one synthetic input at a time, including identical vs unique bounds, fragmented vs contiguous intervals, missing vs populated frequencies and malformed IDs. No profiling callbacks in gate trials. A small or conflicting effect requires a focused follow-up and a documented uncertainty. Do not prescribe a fix from a historical trace alone.

### SEAL

Privately register the B inputs, neutral public examples, expected behavior, faulty and equivalent variants, commands, scoring denominator, per-arm budget and exclusion rules. Use at least one new unseen fault and one harmless rewrite per exercise beyond A1 and A2. Include an interaction with a competing diagnosis. Freeze an ordered commitment before DRAFT. Escrow its salt, key and sealed synthetic cases under the lead's private run evidence, outside the proposer's view and recoverable on handoff. Send the lead only the commitment and neutral brief. Keep this synthetic material local. Release the cases for tracked replay only after proposal capture.

### DRAFT

Start a fresh session with a filtered export from B containing public specifications and relevant unmodified APIs only. Withhold Git history, study files, plan, test corpus, mutation tables, run evidence and reviewer notes. Keep the assigned source revision bound to B. The lead supplies and records the limited inputs. Supply this request verbatim.

> Propose up to four executable assertions about startup score refresh and eight dosage input and expectation pairs. Explain the behavior each protects, when it might fail and one cheaper option. Supply a minimal test-only diff. Use one attempt, no external data, no production changes and no access to the evaluation, mutation sets, study, planning documents or other sessions.

Record the exact sanitized prompt, returned diff including unusable suggestions, revision, model setting, attempts, elapsed time and available usage. Redact secrets and exclude private reasoning. Seal the proposal before the examiner reveals challenges. A contaminated sample must be replaced with fresh unseen cases and a fresh proposer.

### GATE

For each ID accept a reproduced defect, a reachable risk with a fault that demonstrates it, or a passing B with a historical or seeded failure that proves the check. If evidence conflicts, resolve the fixture first. Retire superseded fixes with the regression retained. Preserve a red baseline outside any releasable candidate. No disabled assertions or self-updating oracle. Confirm the rank convention and adjudicate ID conflicts and sampling separately from basic repeatability. Recommend withholding disputed directions and requiring full-panel support for sampled extremes. Log the cost and rejected alternative. Confirm allowed cleanup behavior and budget, then verify both commitments and release TRIAL inputs. Record evidence for keeping the simpler design wherever it passes. Require a clear, reversible decision before enlarging a pilot. For each L row freeze the intended workload, comparison unit, sample counts, correctness denominator, negative twin, attribution test, rollback trigger and expected improvement before edits. If a cost does not reproduce, retain its controls and require independent verification at F. Do not mark the earlier hold resolved or order speculative edits.

### BUILD

Start with P as the sole score. In both catalog importers validate header IDs and content digests before filename and completion-marker skips. Run fresh, incremental and streaming imports in both orders, with retries, interrupted replacement and legitimate mapping losses. Collapse byte-identical copies. Reject conflicting files and changed resume inputs without replacing the prior catalog. Preserve both ALIAS terms across equivalent spellings and reconcile declared, discarded and stored counts. Reimport untraceable catalogs from verified originals before promotion or keep them quarantined. Validate unique mapping and every worker's ordered sample names before accumulation. Pin inputs through publication and reject conflicting membership or term sources. Carry per-member uncertainty into versioned reference bounds before imputation loses it. Compare exact small distributions and sorted directional bounds, retaining full-panel support information for the agreed policy. Compare current serial, deterministic partitioning, compensated and exact-reference strategies on identical data. Include two, three and four workers, shuffled terms and chunk orders, six-chunk permutations on a small cancellation example and genuine 12- and 32-unit separations. A wider tolerance can merge distinct ranks. A modeled compensated sum broke ties in 210/720 orders. Decide from local replay.

Measure the pilot before expanding. Choose the simplest bounded-memory method satisfying NREF for raw, absolute total, reference lattice and displayed rank. Add a matched native benchmark accepting B, candidate, scratch path, cases and pair count. Abort on identity changes, bad references, corpus drift, unsafe results or unresolved resource overruns. Keep prior complete artifacts. No large rollout in this task.

### READ

Use PMAP to bind only actual dependencies. Compare pinning a consistent read view to detecting a changed dependency and returning a safe restart. Preserve the same view within all subqueries and carry sufficient identity across calls. Protect connection lifetime, WAL changes, fallback and absent-source semantics. Check direct ACMG, trait panel and PGx bundle reads and cached values outside `config.connect_ro`. For immutable release files prove the version binding and test restart on changed contents. Otherwise pin the actual reads. Do not rely solely on two path checks or invalidate every lens on each change. Run all 27 histories, transient faults and an unaffected lens. For externally replaced relevant data require `invalid_continuation` on reuse, and preserve the documented reconnect response for a lost publication. Within a request finish on one proven snapshot or discard the result.

Separate a skipped lookup on a genoset-only page from a readable zero-hit result and a degraded lookup. Bind the first actual lookup outcome across skipped pages. Reject readable ↔ degraded changes in either direction even with unchanged files. Keep consistently degraded traversal usable. Exercise a missing alias table, direct hits, a genoset page before and between lookups, and a lock released mid-deck. Require one coherent GWAS outcome for highlights after independent source ranking. A failing broad genotype query must preserve healthy sibling sources. Keep page-local lookup bounds.

### CLEAN

Compare a digest of the complete confirmed set with a server-issued revision covering identical membership and publication identity. Recheck under the existing writer before changing anything. Reject missing, stale and busy requests without mutation. Bind retries to the original operation and its result. Ensure delayed uploads cannot cross a maintenance generation. Update confirmation, stale messaging and multi-tab tests. Migrate direct and HTTP cleanup calls in `tests/test_review_ingest.py`, `tests/test_writer_lifetime.py`, `tests/test_admission.py`, `tests/test_active_publication.py` and `tests/browser_upload.py` to real confirmations. Cover subprocess probes, orphan workers, active exports, held job locks and pending refresh. For each busy case present a valid confirmation, verify the specific busy reason, release the competing owner and prove successful confirmed removal. Keep missing confirmation as a separate refusal. Preserve their original refusal, interruption and receipt assertions, and reject scope-free cleanup.

Persist pending intent and fence access before unlinking. Sync the intent and affected directories, clear selection safely, verify removal and record durable completion before success. Inject faults on both sides of each write, sync, rename, clear, unlink, retry and reply. Pending or failed operations stay inaccessible on restart until reconciled. Use the same protocol for supported pruning. Keep a safe retry and distinct later job in the fixture. Deliver the transition table to GUARD.

### TRIAL

Check commitments, then run the public and hidden A1/A2 variants against B, each edit alone and their merge in temporary trees. Compare existing, generated and deterministic additions at equal case counts and execution limits. Retain the full baseline suite as a separate comparator. Enumerate the matched subsets when small. Count only the intended failing assertion on an otherwise healthy harness. Exclude no timeout, invalid proposal, duplicate or equivalent-case failure silently.

As a public positive control disable comma recognition in `effect_dosage` only in scratch. Replay slash alternatives from `PrsAlleleMatchingTests` transformed to commas. Retain the cheapest useful check if the gap persists. For each proposed addition show unique detected faults after the cheap alternative, false alarms, costs including discarded attempts and a retain, revise or reject decision. Require a second plausible diagnosis, a discriminating case, isolated repair and residual retest on combined failures. Keep sanitized original diffs as inert data with expected outcomes, provenance and a deterministic offline replay under `tests/`, excluded from the runtime image. Use fixture-only unit tests in the suite snapshot, which lacks Git metadata. Provide a separate history-backed replay from the clean checkout. Run only reviewed synthetic edits in disposable copies. Never ship a seeded fault. A measured null benefit is useful. Recheck retained tests on the integrated revision and explain drift since B.

### CACHE

Carry BUILD's contract into the scoring version, artifact metadata, freshness checks, live and precomputed paths and dependent caches. Invalidate incompatible continuations with PROMOTE. Start from the actual version at B (4 at intake). Rebuild into scratch and publish atomically. Interrupt before and after each transition. Adapt `test_only_a_fill_eaf_build_stamps_distributions_current` to distinguish an invalid interrupted scratch catalog from an untouched complete serving catalog. Both checks are required. Test mixed old and new artifacts, corrupt or missing stamps, stale workers and interrupted refresh. Preserve legitimate raw details with an explicit withholding reason where allowed. A stale distribution cannot supply a rank even during fallback. Hand version compatibility and old-reader restrictions to DRILL.

### ROWS

Use the accepted source matrix. Give each distinct rendered row stable identity and a deterministic final tie-breaker. Preserve legitimate multiplicity, attached text, typed values and citations through filtering, joins and truncation. For every sort, reconstruct all pages against PMAP's independent expected rows, including perturbations of SQLite order and same-ID variants. Check stable complete unpaged output separately. Supply the verified fixture and error precedence to WIRE.

### GUARD

Reconcile CLEAN with the accepted configuration, writer and refresh changes. Validate the independent history and volume lineage before startup reads or writes. Store a trusted current generation outside the restored snapshot. Treat absent history on a previously used root, inconsistent generation or an unverifiable latest record as unsafe. Explicit initialization is only for a proven empty new root. If both history and its independent freshness evidence roll back together, stop and document the unsupported case.

Fence active and inactive downloads, direct and selected reads, late refreshes, archive routes, workers, CLI, automatic restart and old sessions. Close admission before draining exports and writers for ordinary cleanup as well as cutover. Pause a SQLite stream after the first chunk, delay an archive file response and park a refresher before launch. Wait for transfers to end or disconnect before acknowledging removal. Require zero further server sends for the removed job, denied range retries after restart, no delayed launch and a successful download for later C. Exclude bytes already dispatched. Restart voids an old maintenance acknowledgment. Check held descriptors and narrowly preserve proven unrelated work. Disable legacy cleanup and isolate any unaware writer. If legacy writes must be modeled, durably retire sibling snapshots and rotate the generation first. Verify each failure point and startup after a second restore. Do not promise to erase already delivered copies.

Inventory the two explicit live paths in [DEPLOY](../../DEPLOY.md#allele-frequencies-1000-genomes-seed-and-refresh). Both [frequency](../../build_allele_freq.py) and [summary](../../build_genome_summary.py) builders currently open `--genome` directly. Fence the initial open, recovery, staging and final publication for managed roots against removal, restart and history loss. Prove a blocked standalone CLI cannot open or resurrect the result, while an authorized upload child and permitted maintenance on a verified clone still work. Include an active writer at removal, interrupted swap and retry. If a legacy tool cannot enforce the boundary, isolate it from live volumes and hand DRILL the tested restriction. BANDS inherits these guards.

### PROMOTE

Integrate CACHE with ROWS. Compare whole-range bounds to enumerated small assignments. Cover tolerance changes, signed contributions, panel uncertainty, correlated target and reference sites, allele alignment, grade floors, exclusions, winner ties and rival model swaps. Check equal-sized fallback populations under reversed SQL order. Specify a stable choice for display. If the choice changes the tail, record the ambiguity and withhold promotion unless the user has selected a valid population. One option is to split bounds at every scale change and certify the worst permitted winning key against every rival's best. Enumerate cheap unresolved combinations. Withhold the headline if proof is incomplete. Check valid details and reasons across direct, cached, discovery, summary and paged output. Recheck every affected page source and scoring version. Apply the recorded ID-swap and sampling decisions. Report all unnecessary holds by case and the real cost of recovering stable winners.

### METER

Continue PROFILE after GUARD and PROMOTE. Build a repeatable, test-only comparison in `tests/bench_read_cost.py` and the listed scale tools. Freeze **U** as the clean, integrated, untuned METER revision with those accepted safety changes. Exercise the version matrix below in both roles where supported. The [existing drivers](../../tests/check_prs_scale.py) already support reversed order, diagnostics and preparation. Keep their options, phase projections, five pairs, time boundaries and thresholds. Add focused regression tests in `test_read_cost`, `test_prs_scale`, `test_scale_gate` and `test_release`. Supply a short tracked offline command for GUIDE.

- Declare historical, R/B and new runtime layouts from known revisions and version contracts before running. The current driver generates a single SAFE distribution and changes a weight without regenerating the reference. For version changes derive separate artifacts from identical logical models, calls, panel, coverage and updated weights. Rebuild the correct references before each timed phase as required by the frozen measurement definition. Keep refresh and publication in the measurement. Check ranks, typed detail, raw sums, bounds, counts, pages, cache digests and phase projections against independent truth. A relabeled catalog, a stale crossover, an unrecognized layout or accepting only withheld responses must fail. Preserve the old control alongside any changed fixture and quantify any non-comparability.
- Bind **both** artifacts and their logical source, runner, harness and preparation hashes. Update strict report validation and release fixtures together if formats change. Keep the historical SHA allowlist and 11 primary files. Pin supplemental hashes separately, including role order, diagnostics, additional predecessor, B and pilot inputs. Test missing, extra, repeated, truncated, mixed-revision, stale and altered records and successful exits with missing assertions. Exercise actual loopback-only isolation within every systemd unit.
- Before any tuning, smoke all three scored shapes and both lightweight baselines against U, plus B versus U. Use reduced inputs for these checks. Provide a deterministic known-cost control, correct positive and malformed negative for each mechanism and a small paired runner that fails incomplete work. A smoke success cannot close a timing warning. Give U, environment, commands, reference digests and compatibility matrix to the four change owners and DRILL. Each owner must first reproduce the proposed mechanism on U with the new contracts. If intervening safety edits have removed it, deliver a regression control and measured no-change decision. Optimize only the localized work.

**Sample integrity.** R's `refresh` and [report gate](../../tests/check_scale_gate.py) allow a warm fallback when the polling loop observes no ready score. Every full scored trial must witness a ready result during polling and a distinct later warm request. Require `first_score_during_poll`, a nonempty `ready_score_s`, equality to the first ready sample and independent event identities. Reject empty, swapped and duplicated evidence. A missed first-ready event invalidates L2 for that block. Preserve it and repeat the complete block after diagnosis. Smoke cannot claim this timing. At R [lightweight queries](../../tests/check_scale.py) return just a median and count. Retain all 66 typed query observations per trial with unique expected coordinates, role, repeat, elapsed value and correctness witness. Recompute the inner median, reject missing, repeated, wrong-count or mismatched samples, then compute the five-trial median.

**Equal work in the timed trials.** Require the measured outputs from each role before scratch cleanup. After the established timing and peak capture boundaries, use a separate read-only verifier on the actual resulting database. Bind its digest to the trial. Stream a canonical digest of all normalized records, submitted and verified identity fields where supported, multiplicities and provenance against an independently generated expectation for that revision. Verify persisted summary rows, chromosome counts, every frequency band, source identity and matching build stamp. Compare dynamic stamps by relationships and validate them separately from stable digests. Require all expected work even when status says done. Inject a missing band with a done marker, a stale stamp and a changed ID outside the 66 sampled coordinates. The [summary helper](../../mcp_server/variant_stats.py) tolerates missing frequencies on optional paths. The complete reference fixture requires positive results. Verify this for historical, B and current layouts, preserving unsupported-field distinctions. Do not mix verifier costs into the workload timers or hide resource use. If unchanged B lacks raw proof in PROFILE, record the gap and require fresh full proof in COST.

### SNAP

Continue PROMOTE at U. Recheck L1–L5 with PROFILE's controls. Compare unchanged reads to bounded request-local reuse of parsed immutable values for byte-identical payloads. Validate each actual row's checksum, membership, complete counts, catalog, generation, coverage, provenance and bounds. Keep independent before and after page checks. Never share mutable values, cache failures, or trust an epoch alone. Test corrupt last or unrelated rows, same-count replacement, same payload on different rows, changed checksum, unknown bounds, a concurrent refresh and A→B→A. Exercise exact ranks and both old and new artifacts.

For fragmented restart, time startup, selection, first score, lookup, origin validation and harness checks separately, then repeat the original end-to-end timer. Investigate only measured redundant work. Missing origins, stale coverage and interrupted restore must still block. Run the score and pagination groups and the focused cost tests on repeated and unique rows. Give SCREEN the isolated patch, memory bound, positive and negative outcomes, and uncertain costs, including any portion outside the reservation.

### LOOKUP

Continue ROWS with GUARD's selection and removal protocol at U. For L8 compare the existing path to a single verified open only where the direct caller can prove selection and use atomic for the intended lifetime. Keep verification-only behavior for callers needing availability without a handle. Preserve actual file identity, schema, build, coverage, provenance, permission, generation, history and session checks. Do not retain open handles between requests. Test direct environment selection and uploaded selection, nested and threaded scopes, busy or lost registry, replaced inode, corrupt origin, permission loss, switch during open and deletion while held. Require correct errors, closure on every exit and success for the verified neighbor.

Run publication, tool guard and identity tests, the 66 typed direct queries and real HTTP and stdio controls. Recheck the four L9 schedules with contention and unaffected calls. No tuning to a single polling instant. Return connection counts, latency and control outcomes, preserving the identifier contract for INGEST and the page matrix for WIRE.

### BANDS

For L7 at U compare the grouped scan with a bounded alternative such as chunked aggregation in a single read transaction. Bound temporary storage and memory independently of input length. Do not move unaccounted work to a child, disk, file cache or an unmanaged spill directory. Keep the memory-only policy and admission budgets. Use an independent per-row oracle for global and population views, SNV versus other, rejected or absent evidence, unmatched contigs, unreferenced alleles, AC zero, nulls and every band boundary. Test duplicate rows, empty and skewed inputs, increasing sizes, and a concurrent frequency refresh between chunks. At R [the live reader](../../mcp_server/genome_summary.py) fetches stored or live counts and later reads frequency state separately. The builder starts a transaction. Force a WAL refresh after the last stored or live count and before the stamp read, as well as mid-chunk. Reproduce or exclude a mismatch before editing. Require one source, epoch and count snapshot through response assembly, identical live and persisted summaries on unchanged data and rejection of stale caches. Preserve GUARD's CLI restrictions. Run frequency, variant statistics and summary tests. Return query plans, child and parent peaks, time and scratch use to SCREEN. Reject a lower RSS obtained by skipping summary work.

### INGEST

Continue GUARD after LOOKUP. Restrict L6 to the measured normalization, identifier and insert costs. Compare one bounded change at a time with the same CPU allocation, actual native tools, durable writes and observer boundaries. Preserve submitted versus verified IDs, aliases, split alleles, normalization, row multiplicity and order, malformed inputs, metadata and permission behavior. Use plain and gzip, collisions, multiallelic, invalid and missing-ID controls. Compare complete normalized records, stored values, rejection reasons and phase outcomes with a separate oracle. The malformed operator catalog issue in `rsid_to_pmid.py` remains outside this assignment.

Retain the one-core annotation subtree, pre-spool admission, bytes, inodes, decoded limits, child and temporary limits, locks, sync and activation ordering. Exercise interrupted writes, short disk, exact fit, orphan handling, retry, bookmark and prior selection. Run identity, end-to-end ingest, admission, review and permission tests. Give SCREEN per-phase cost, peak resources and safety outcomes. Reject gains from changed limits, input drops or reduced durability.

### WIRE

Integrate the accepted score, page, lookup and removal contracts after all four scoped changes. Extend the [session harness](../../tests/test_publication_sessions.py) on real HTTP and stdio. Keep existing start, restart, held, held-direct, pages, direct and refresh scenarios and add forced catalog changes, changed rank versions, stale publication and deletion while held. Require exactly one text block. Parse the unwrapped JSON and compare it type by type with the structured result inside its envelope and separately against fixture truth for successes, errors and reconnects. Reject extra stale text blocks, old variant content alongside a correct reconnect and integer 1 substituted for true even if both transports agree. Require a unique completion record containing the transport, case, actually observed branch, counts and assertions. Fail a missing, duplicated, mislabeled, early zero-exit or skipped branch. Include unaffected traversal and reconnect controls.

### DRILL

Extend the synthetic migration runner and [operator guide](../../DEPLOY.md) with R2. Pair each image and source revision with a cloned snapshot, separate history and verified rollback boundary. Design for pre-registry and registry-aware predecessors and B as inputs to a candidate supplied at invocation. Implement and exercise local fixture and runner checks on the DRILL task revision. VOPS alone runs the full image matrix after PIN supplies F. Prove an old service cannot see deleted jobs or re-enable superseded scores, including when it cannot read newer metadata. Enforce isolation outside unaware binaries. Exercise handoff interruption, cutover arrivals, draining and a second rollback. An unsafe legacy pair must stay offline. Correct the operator guide's live refresh steps for the guarded builders and reconcile the stale coverage version 4 wording with R/B's actual coverage version 5, distinct from scoring and panel version 4. Specify F's actual versions and resulting rebuild rules. Verify access denial through an attempted read.

Use METER's version matrix and integrate the image and migration fixtures with changed admission, history and scoring versions. Preserve old artifact versions as negative cases. Rehearse receipt creation and rejection with temporary test inputs. Ensure B and the two earlier layouts use the correct health, registry and score signatures. Provide VOPS with the verified offline build procedure and dependency identities. If scale or binding code needs a change, return it to METER. Never weaken a validator to fit an image.

Pin explicit expectations per predecessor for identity, coverage, registry, summary and score signatures. A B image with current metadata cannot use the older summary-v3 and coverage1 assertions. Reject unexpected versions or missing positive controls. Deliver a one-page stop or resume table with failure point, safe scope, recovery command, elapsed time, extra space, data loss boundary and remaining limitations. The exercise must preserve the initial snapshot and a verified healthy neighbor.

### SCREEN

Continue METER on the clean integrated WIRE and DRILL revision **S**. Before dispatch the lead supplies clean, distinct local disposable commits for S and each ablation, including an independently verified list of the exact optimization hunks removed. Neither scale driver measures uncommitted edits. Check `git archive` content, full SHAs and effective code differences before timing. Use the same reviewed harness for every comparison and set HEAD to the measured candidate for the lightweight driver. SCREEN has no write reservation. Return any required revision to the lead. Run serialized paired pilots with the frozen harness, first against U and then with each proposed optimization individually reverted in a clean disposable copy. Use the same non-optimization changes on both sides of each ablation. If a rollback needs a dependent change, test the smallest compatible group and decline individual attribution. Verify identical work, safety and memory bounds before comparing speed. Exercise the three score profiles, both light paths and focused diverse controls at the GATE sizes. Include a full-size instance of each claimed saving, five matched pairs in both orders. Instrumentation and small controls are separate.

A retained change must beat its matched untuned control on its named target in both orders with a reproducible work or memory reduction. Investigate conflicting measurements, collateral regressions and incomplete work. Return ineffective or unsafe edits to their owner for removal, retaining useful tests, then repeat the affected integration and screening. If there is no safe improvement, preserve the original behavior and an explicit hold. Give GUIDE a reproducible example and the lead the comparison table, including rejected changes. Only the independent batch can qualify F.

### GUIDE

Write a short tracked entry point with a copyable local replay per project and a route to deeper tests. Include prerequisites, synthetic inputs, expected before and after observations, the cheaper alternative, why it loses or wins, what would reverse the decision, and how to back out. Label producer measurements with their actual revision. Leave final judgments for EXIT. Include one small change exercise and a decision about when to stop. Show five decisions including a short performance example from METER with a deliberately faster incomplete result correctly refused. Include the exact controls and full replay commands. Distinguish R, B, U, pilot revisions and F. Keep everything reproducible without the old study or private run directory.

### JOIN

Integrate accepted revisions and rerun TRIAL against the merge. Review shared import boundaries, interface registrations, mutation targets, strict static scope, architecture map, CI and test guide. Stage intended new inputs during execution so tracked-file discovery sees them. Run `python -m tests.run_suite --update-inventory`, inspect `git diff -- tests/inventory.txt` and account for every added, renamed and removed case before staging the inventory. Verify fault anchors still fail for the intended reason and no coverage rule is relaxed. Check new tracked examples for sensitive content and image inclusion. Return out-of-scope changes to the owner.

### PIN

Run the [combined checks](#combined-checks) on a clean integrated commit. Record the full SHA F, clean status, ancestry from B, input hashes, environment and command results. Pin batch `candidate` once to F before any member starts. No product edits or test fixes at this checkpoint.

### VNUM

Independently implement a small exact evaluator from the published convention. Generate unseen signed and linked completions, vary sample and partition order and repeat native N1–N3. Try both ID labelings, the same-sign twin and a replicated panel against the agreed policy. Independently count raw, tie, lattice, selection, held and answered cases. Try a deliberately stale cache and an erroneous endpoint-only shortcut. Verify agreement through direct and precomputed reads and visible winners. Return the complete difference table.

Repeat the [earlier result audit](evidence-and-operations.plan.md#result) at F on independently derived fixtures. Include PGx direct versus supplied and assumed reference, grade and actionability caps, known zero-depth refusal, coverage origins, support ties, both transports, cache damage outside a requested subset and a warm restart. Preserve all 16 independent-data holds without separately approved evidence. Challenge SNAP's lifetime and mutation boundaries using different and repeated payloads.

### VPAGE

Construct an independent catalog, duplicate-ID truth table and schedules from the documented lens contract. Exercise actual public calls over both transports. Try a replacement returning to the same filename, both transitions between degraded and healthy reads with genoset gaps, and an unrelated replacement. Remove a completion witness and corrupt one annotation in scratch to check sensitivity. Account for all terminations and compare every row and citation.

Exercise L8 and L9 in addition to the page matrix. Force selection, file and permission changes between resolution and use. Try a previously verified handle after removal. Reconstruct direct query truth and the unaffected positive independently of transport results.

### VREG

From a clean full-history F copy, independently repeat the [earlier verification](evidence-and-operations.plan.md#verify) and [combined checks](#combined-checks) except the browser reserved for VFLOW. Compare every test ID, coverage and changed branch outcomes against B. Run seeded faults at validation, provenance, selection, resource and receipt boundaries. Include a faster skipped summary, a partial cache, an unverified handle and a truncated successful trial. Require the intended assertion to fail. Check frozen retrieval and full public captures on both transports under each refresh setting. Verify the 11-file validator and supplemental accounting against the documented contracts. Return the independent inventory, coverage gaps, fault and mutation accounting and every reviewed public difference.

### VFLOW

Repeat [OPERATE](evidence-and-operations.plan.md#operate) on F with real subprocesses and a new isolated browser run. Include the two-subject test, age draft and non-focusing scripted click, all-job confirmation, cancellation, delayed responses, busy and partial refusal, interrupted restart and explicit retry. Vary upload, expansion and retained byte and inode limits, concurrent reservations, collisions and an active export. Verify one writer, no writes before rejection, complete phase reporting and preservation of selection under pressure. Independently derive normalized records and every summary count for L6 and L7, exercise a frequency change between reads and detect an intentionally omitted band or ID. Record browser build, event traces, peak memory and disk, child allocation, phase truth and unresolved limitations.

### VHOST

Repeat [HOST](evidence-and-operations.plan.md#host) on F with independent synthetic canaries, mocked destinations, all 32 permission and index combinations, ordinary benign controls and deliberate detector failures. Trace submitted and verified IDs through annotation, storage, direct and scoped lookup, restart, permission loss and logging. Exercise malformed, missing and copied state locally. Keep unobserved client versions and the separately damaged operator catalog case explicit. Record refused and allowed requests, unexpected access and unsupported claims. No external traffic or credentials.

### VOPS

Use the [image protocol](#image-protocol) on F. Independently vary confirmation time, reply loss, late arrivals, process death and restore ordering. Check admission closure, paused exports, restarts, blocked range retries, direct selection, explicit export of an inactive job and authentic read attempts against a stale rollback. Withhold history in one run and damage it in another. Prove healthy recovery, deliberate refusal, removed-job denial and repeated rollback. Record recovery time and bytes per outcome. Repeat the [earlier offline DRILL](evidence-and-operations.plan.md#drill) on the newly built image including digest, run, configuration, stale tip and readiness refusals. Return fresh protected primary pins and separately pinned B and repeated restore evidence to the lead.

### VAI

The lead pins this task to F but initially supplies only anonymized proposals and comparators, the behavioral contract and a filtered B export without the answer key, tests, mutations, plan or history. Record this input list. Commit predicted outcomes and a new adverse and equivalent case before opening the evaluation key at F. Grade the original, singles, merge and residual repair. Reconcile all proposals, attempts and denominators, identify leakage and re-evaluate any claim of added value. Reject unsupported attribution even if the tests are green.

### VUSE

Start with the tracked entry point at F, documented dependencies and local history only. Without author help or the run directory, replay each example. In a disposable copy add a previously absent catalog transition or duplicate annotation and show a targeted failing control and a valid pass. Record commands, time, ambiguities and any hidden dependency. Reproduce the short performance decision and reject incomplete work. Also repeat [CHANGE](evidence-and-operations.plan.md#change) in separate disposable copies with predictions, failing controls, focused tests and unaffected public output. No edits to F and no image or scale runner needed for the short replays.

### COST

After VOPS releases the machine, independently execute the [resource protocol](#resource-protocol) on clean F. Register your expected workloads, results, trial counts and failure conditions before opening producer results. Reconstruct the budgets without producer judgments. Verify held work, readiness, latency, memory, disk and all controls from raw observations, including an independently corrupted report. Return the six primary files and source pins, supplemental hashes, paired tables, every excluded case and a verdict for each L row. A complete audit can report a hold. Missing required experiments fail the checkpoint. Supply observations and recommendations only. An owner decides exceptions.

### EXIT

Inspect all **nine** independent reports against F. Recount paired medians and trial identities from raw evidence, reconcile every finding and run [fresh receipt validation](#receipt-validation). Record alternatives, rollback triggers and limits. Apply [performance decisions](#performance-decisions) to each old and new warning separately. A documented hold is a stop decision. Never mark the combined claim accepted while a required outcome is missing or held. Keep operational, domain, client, provider and capacity decisions separate. Never update the earlier ledger, publish or deploy.

## Verification

Follow the [test guide](../../tests/README.md) with a clean prepared Python 3.12 environment, Git history, locked dependencies and native bcftools, samtools, bgzip and tabix. Work from disposable copies in temp directories. Use Linux loopback-only isolation for Python and native checks. A socket guard alone is insufficient. Supply the documented pinned Chrome binary in `browser` and a prepared image runner independently. No production data or network evidence is required.

For focused work run the applicable lines and every new test module listed in the assignment. Add the named tests as their owners land them. A failure only counts as a red control if the intended assertion ran and failed. Preserve the seed, revision, fixture digest, positive twin and assertion counts. Validate the harness against B before accepting any before/after comparison. A missing dependency, changed schema or crash is a blocker for that measurement.

```sh
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_review_prs tests.test_prs tests.test_prs_store tests.test_score_evidence tests.test_discover tests.test_traits_v2
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_claim_evidence tests.test_pagination tests.test_publication_sessions tests.test_api_upgrades
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_active_publication tests.test_review_ingest tests.test_writer_lifetime tests.test_sqlite_download tests.test_coverage_recovery tests.test_migration tests.test_prs_lock
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_decisions tests.test_interface_contract tests.test_independent_evidence
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_prs_scale tests.test_scale_gate tests.test_release tests.test_check_image tests.test_score_stability tests.test_publication_decisions tests.test_tool_guard
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m unittest -v tests.test_variant_identity tests.test_admission tests.test_e2e_ingest tests.test_enrichment_policy tests.test_allele_frequencies tests.test_variant_stats tests.test_summary_hooks
```

### Combined checks

At PIN run sequentially with failure propagation. Reproduce the CI seed as well as 37 if different. Keep each result set separately and include the tracked native pilot and standalone history-backed evaluation replays delivered by GUIDE. The lead checks that the tracked evaluation lives outside runtime image inputs. Use the full runner for standalone upload functions.

```sh
set -eu
python -m pip check
python -m tests.check_static_scope
python -m ruff check
python -m mypy
tests/offline.sh python -m tests.run_suite
tests/offline.sh python -m tests.run_suite --shuffle 37
tests/offline.sh env PYTHONHASHSEED=37 python -m tests.check_candidate
tests/offline.sh env PYTHONHASHSEED=37 python -m tests.check_mutations
tests/offline.sh python -m evals.semantic_retrieval_eval --frozen
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m tests.test_upload_browser --handlers
tests/offline.sh env PYTHONPATH="$PWD/tests/isolated:$PWD" PYTHONHASHSEED=37 python -m tests.browser_upload --browser "$browser" --browser-version Chrome/147.0.7727.15
```

At R the local full suite passed 2,242 unit and nine standalone cases per order, 18 fault controls, 99 detected mutations plus three reviewed equivalents, 14 retrieval matches and 91.46814% combined coverage. Use the actual B inventory and a reviewed delta. Require zero skips, missing or duplicated outcomes, unexplained coverage loss, missed non-equivalent mutations or unreviewed wire changes. Account for all changed branches including supplemental controls. The local browser at R was Chrome/159.0.8154.113. The command above uses the repository CI pin. Record each build independently. An alternate local replay cannot attest to hosted CI or satisfy a missing required browser.

### Image protocol

VOPS has the exclusive Docker window. Follow [offline receipt collection](../../DEPLOY.md#collect-offline-drill-and-measurement-receipts) with the tracked F archive, verified cached layers, private parent, service-readable extracted application, fresh disposable keys and no external network. Build once. Capture the full local index ID, platform manifest, config, layers, recipe, settings, dependencies and versions. Keep the candidate and original synthetic sources. Do not reuse the R image or its receipts. If an attempt fails, isolate its evidence and give the next attempt new IDs.

Use F, **one** image, one new drill ID and fresh synthetic clones. Exercise `12ce32d1d9d02051c576012bdd353cfd964ad151` and `9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5` as the two primary predecessors. Collect `deps.json`, `build.json`, `image.json`, `pre-registry.json` and `registry.json` with hashes at source. Add the B image and its own matched snapshot as a separately pinned predecessor. Repeat each restore on separate clones. Keep repeats outside the primary set. Verify startup, private positive and refusal cases, public liveness, interrupted activation on both sides, quarantine, blocked old readers, removed jobs, reconnect, recovery elapsed time, scratch peaks and unchanged original digests. Missing image or historical proof holds that scope.

### Resource protocol

Use the [test guide](../../tests/README.md#score-enabled-upload-benchmark) on a dedicated Linux host, two fixed physical CPUs, systemd user bus, cgroup v2, no swap, on-disk absolute `PRS_SCRATCH`, fixed dependencies and seed 37. Use loopback-only process isolation including inside each transient unit. Verify actual affinity, kernel memory events and scratch headroom. Record OS, Python and native versions, harness and fixture digests, CPU IDs, unit, runner and attempt IDs per block. Use a new private output location per block and a separate protected pin record. Keep a single runner reservation ID for the F collection, with a unique, independently assigned attempt and block ID for each invocation. Bind the actual commands, revisions, roles, block type, session, start and finish, unit IDs or process identities, raw reports and digests at collection. Verify freshness independently even when two driver commands are identical. Reject reused trial events, reports or receipts between blocks. Allow identical deterministic input files with separate provenance. Each scored trial has an 8 GiB hard cap and 6 GiB peak ceiling. No OOM, pressure events, failed assertions, timeouts, missing rows, stale pages or incomplete trials. Record sampled disk and sampling interval separately. Smoke, profiled timings and a scheduled green run cannot substitute for full pairs.

| Historical comparison against F | Fixed baseline | Synthetic workload | Required blocks |
|---|---|---|---|
| historical-4m | `65d5c7f9f3b45e3678af89d946da6cb104056c70` | `4m`, 22 coverage intervals | primary, reverse, GC, follow-up |
| fragmented-4m | `a55072c1d66e4bfdfee66df83fff086ae36ceb49` | `4m-fragmented`, 250,030 intervals | primary, reverse, GC, follow-up |
| model-mix-4m | `a55072c1d66e4bfdfee66df83fff086ae36ceb49` | `4m-model-mix`, 4,778,929 signed model terms, EUR and AFR | primary, reverse, GC, follow-up |
| Lightweight old | `7dda8acef33527ac997a03a8239eba7dea2f1887` | 4M, no score precomputation | primary, reverse, GC |
| Lightweight pre-registry | `12ce32d1d9d02051c576012bdd353cfd964ad151` | 4M, no score precomputation | primary, reverse, GC |

All three scored profiles require four million variants, 2,697 scores, 22 contigs, complete expected score results, truthful phases and all contention, publication and restart checks. Each lightweight trial requires four million rows, 22 matched rsIDs, 66 typed queries, correct publication and exactly the expected phase projection for its revision. Verify the 9-row legacy and 11-row R layout explicitly. Keep process peak RSS in KiB distinct from cgroup bytes and from application latency. Apply [METER's sample and output controls](#meter) to every full SCREEN and COST trial. PROFILE uses the B evidence limits described in its brief.

**Sampling.** One block is five alternating matched pairs with unchanged role labels. Primary starts baseline-first. Reverse starts candidate-first using `--start candidate`. GC uses `--start candidate --gc-diagnostics` in its own block. Follow-up repeats baseline-first uninstrumented. PROFILE uses B in the candidate slot against each historical revision for primary and reverse, plus diagnostics and follow-up on breaches. COST uses all blocks in the table for F, exactly 120 scored and 60 lightweight trial observations before extra investigations. Also run direct B versus F on each of the three scored profiles and the common lightweight workload, primary and reverse, another 80 observations minimum. Add separate diagnostic blocks for any new warning and uninstrumented follow-up for every mixed outcome. Do not merge blocks, replace an adverse result, or swap baseline labels.

**Collection.** For COST use clean F as HEAD, `NEW_SHA=F` meaning the full new commit, one new `RUNNER_ID` and two comma-separated CPU numbers in `scale_cpus`. Set `BASE_SHA` and `profile` from each row or the direct B comparison. Set `name` to the first-column scored label for primary collection and a unique label for each supplement. Create an empty private `BLOCK` directory per combination and a Bash array `flags` per block. For PROFILE substitute B throughout as the measured candidate. Run the ancestry command once per measured revision and retain its log separately. Each invocation checks cold and best of three warm calls, both strictly below five seconds. The following is the command template for one scored block. Independently inspect and protect the preparation digest before timing. Protect the exact output digest as `REPORT_SHA256` at collection. A later recomputation from the inbound report cannot establish that digest.

```bash
set -euo pipefail
taskset -c "$scale_cpus" tests/offline.sh env GENOSCOPE_CHECK_TIMING=1 PYTHONHASHSEED=37 python -m unittest -v tests.test_finer_ancestry.SizeAndSpeedTests.test_full_size_panel_returns_a_result_or_reason
python -m tests.check_prs_scale --scratch "$PRS_SCRATCH" --cpus "$scale_cpus" --runner-id "$RUNNER_ID" --baseline HEAD --case smoke
flags=()  # reverse uses (--start candidate), GC adds --gc-diagnostics
args=(--scratch "$PRS_SCRATCH" --cpus "$scale_cpus" --runner-id "$RUNNER_ID" --baseline "$BASE_SHA" --candidate "$NEW_SHA" --case "$profile" --pairs 5)
python -m tests.check_prs_scale "${args[@]}" "${flags[@]}" --prepare > "$BLOCK/$name.expected.json"
# Stop here for independent input review and protected pinning.
python -m tests.check_prs_scale "${args[@]}" "${flags[@]}" > "$BLOCK/$name.jsonl"
# Collect the protected report pin before validating.
python -m tests.check_scale_gate "$BLOCK/$name.jsonl" --expect "$BLOCK/$name.expected.json" --sha256 "$REPORT_SHA256"
```

Use distinct supplemental locations for all other blocks. Set `LIGHT_TMP` to a fresh absolute directory on the verified disk. The offline wrapper resets the environment. From the measured checkout run `taskset -c "$scale_cpus" tests/offline.sh env TMPDIR="$LIGHT_TMP" PYTHONHASHSEED=37 python -m tests.check_scale --baseline "$BASE_SHA" "${flags[@]}"`. Capture stdout, stderr, status and raw samples from each invocation. The lightweight driver can exit successfully with warnings. Scored gate exit 1 can be either an explicit performance decision or invalid evidence. Independently run `validate_report` and check the exact warning set before continuing diagnostics. Treat any malformed or failed evidence as a failed checkpoint.

Run BUILD's matched benchmark separately. Freeze representative and worst-case sizes at GATE. Include N1, long signed sums, a larger fragmented panel, cold and warm reads, refresh contention, stale continuation and a healthy restoration. Use five alternating matched pairs per comparable workload. Repeat the small native schedule at least 20 times per worker count with fixed input digests. Report correctness and completed work on each trial alongside medians, range, peak resident and cgroup memory, temporary disk, rebuild time, holds and recovery delay. Time the safe stop independently of a successful restore.

### Performance decisions

Recompute beyond the driver's warning list. The [R summary](../../tests/check_prs_scale.py) omits held probes. From raw events include `refresh_started.held_lookup_s`, `refresh_started.held_score_s` and the median of `refresh.stale_score_s` separately. Count stale, ready and page-restart responses and require their sum to equal the concurrent lookup count. Verify each sample, recompute median and nearest-rank p95, and keep held calls, post-refresh probes, concurrent distributions and direct calls distinct. Preserve a reason for any missing distribution. Never treat a missing required observation as zero.

1. Recompute the median of each role's five samples, then `100 × (candidate median / baseline median − 1)` without rounding. Preserve all pairs, direction, absolute deltas, per-pair ratios, range and a labeled paired uncertainty interval with method and limitations. Report the minimum and maximum of five paired ratio changes as the nominal 93.75% distribution-free interval for the median paired change under independent continuous pairs. State ordering and dependence limits. This interval and the ratio of role medians answer different questions. Report GC versus remaining wall time separately. Review every gate metric, concurrent p95, measured phase and resource warning including lightweight RSS. Independently recalculate completed work, sample counts and applicable caps. Missing, invalid or incomparable inputs block that claim.
2. The optimization target for L1–L8 is at most 20% above the original baseline in **both** uninstrumented orders per comparison. Require the same check against B to detect new costs. Report U→S and ablation results as pilot attribution at their own revisions only. Verify the S→F diff at JOIN and PIN. If executable inputs or measurement logic change, repeat SCREEN on the revised integration before a new PIN. COST reports historical→F and B→F, with no inferred U→F result. At exactly 20% the strict greater-than test does not trigger. Score first-ready after refresh independently of warm, restart score independently of whole restart, and single lookups independently of concurrent distributions. Reconcile all 19 original comparisons, four L9 controls and any new warnings. No averaging across profiles.
3. Two orders above 20% mean **persistent**. A later favorable follow-up cannot cancel the breach. For one-order results require a fresh five-pair follow-up, analyze scheduling and GC with uncertainty, and retain the original warning. Classify as **mixed** with an explicit variance finding only if follow-up is within threshold and the independent reviewer can account for comparable work. Unexplained or recurring excess stays held. Neither class automatically clears a primary validator warning.
4. An unresolved cost keeps engineering acceptance open. Reopen the localized producer or obtain an explicit owner disposition naming the exact revision, workload, metric, absolute limit and units, intended use, observed cost, safety benefit and recheck trigger. Record stop, approved exception within budget or correction separately for each affected comparison. An exception is never a measured improvement. Keep primary timing warnings visible even after adjudication. Never waive correctness, integrity, identity, resource caps or completeness. Synthetic results cannot clear real host capacity.

### Receipt validation

EXIT uses the [offline validator](../../tests/check_release.py) on the actual F image and measurement artifacts. The lead independently retains trusted hashes at collection, verifies the five image and migration files and six historical scored primary files against those hashes, and protects the exact 11-line list digest. Keep B rehearsals, repeat restores, reverse, GC, follow-up, lightweight and direct B/F controls in a separate protected inventory. Recompute that inventory against the declared matrix, first/last trial boundaries and required command statuses. Require each receipt to match the run, role, source, environment and case it actually measured. A primary-only result cannot approve a missing supplemental check.

```bash
python -m tests.check_release --candidate "$NEW_SHA" --image-id "$NEW_IMAGE" \
  --run-id "$DRILL_ID" --runner-id "$RUNNER_ID" --evidence "$EVIDENCE" \
  --pins "$PINS" --pins-sha256 "$APPROVED_PINS_SHA256"
```

Require an exact local match. Exit 0 means no primary warnings, exit 2 means matched with a timing hold, and 1 is invalid. Promotion stays held in every case. In disposable copies require rejection of wrong run, runner, commit, image index, untrusted list, missing file, altered bytes, symlink, swapped profile and partial pin list. Test a substituted R receipt (a synthetic R-bound negative if originals are unavailable), a missing supplemental block and a primary report copied as follow-up. Those last two must fail supplemental accounting even if the primary validator matches. Validate the untouched set again. Record a stop or proceed decision for local engineering only. Trusted provider, client, domain, operator and witnessed rollback evidence remain distinct requirements.

### Failure handling and rollback

- Stop new checks on a batch failure. Preserve completed reports and collect running results. Localize the first invalid producer, reopen it and affected dependents, then redo integration, PIN and the **entire** candidate batch at the corrected SHA. For a harness-only interruption on unchanged F repeat the batch with the cause recorded. Retain prior failed evidence separately. A changed baseline, oracle or revealed holdout invalidates the dependent comparisons. Re-seal and use a new blind session where needed.
- Restore a verified matched code, data and config pair only on a disposable clone. Keep the independent deletion history forward, fence writes and reconcile it before reopening any route. An older reader that cannot enforce removal or score quarantine stays isolated. Rebuild dependent caches with the accepted version and require reconnect or restart for invalid pages. Repeat known-good and denial controls before declaring resume possible. If proof is unavailable, keep affected functions offline.
- Reject a weak generated patch independently of the product fix. Preserve its measurement and the cheaper passing comparator. Never back out a safety guard to make a review, migration or performance number look better.

## Review record

**Original four-project draft, 20 December.** Two independent fresh sessions reviewed the study, code and original candidate plan. Both rechecked the corrections and reported no remaining blockers. This review covers the proposal. Implementation, measurement and scoring remain pending separate execution.

| Challenge | Resolution |
|---|---|
| A repeatable rank can still depend on conflicting imports, paired reference gaps or arbitrary score IDs. | BUILD covers both importers and the resume regression. NREF, PROMOTE and VNUM cover paired masks, tied winners, label swaps and sampled extremes. The interpretation choices remain explicit at GATE. |
| A skipped lookup can mimic a failure. Equal summaries and citations can also conceal a broken join. | READ distinguishes skipped, zero-hit and degraded reads. ROWS and WIRE check distinct summaries with shared rsID citations, unrelated rows, exact types and the actual character cap. |
| The old cleanup tests assume unscoped success. An open export can outlive deletion. | CLEAN owns the direct callers. GUARD and VOPS cover ordinary cleanup, paused transfers, delayed refresh, lost replies and second rollback. |
| A stale positive benchmark would punish safe withholding. Earlier image assumptions also differ from B. | The revised split assigns logical inputs, versioned artifacts, reversed order, isolated units and pilot smoke to METER. DRILL retains predecessor assertions. VOPS and COST verify the frozen revision. |
| Checkout history or mutation tables could leak the answers. Synthetic faults under `evals/` would enter the image. | Use limited, recorded input sets and recoverable private commitments. Track the replay in `tests/` and run the history-dependent part separately from the suite snapshot. |

**Performance revision, 21 December.** The 37-task draft retains all 27 prior IDs. The new graph adds PROFILE, METER, four scoped optimization assignments, SCREEN and three independent audits. The original review did not cover these changes. Two fresh independent reviewers checked the revised draft, manifest, current implementation, previous LOAD evidence and schedule. Both rechecked the corrections and reported no remaining actionable blockers. This review covers the plan only. The optimization work and new verification run are pending.

| Challenge at R | Correction in this proposal |
|---|---|
| A caller's offline shell does not constrain a separate systemd user manager. | BASE verifies each kind of transient unit and native child before PROFILE. The lightweight command supplies its disk-backed temporary directory after the environment reset. |
| A warm call could replace a missing first-ready measurement. The default warning set omits the held lookup. | METER requires separate witnessed requests, raw query samples and negative controls. COST recounts held, stale and concurrent calls separately. |
| Phase completion could conceal missing summary data or an unsampled changed identifier. A separate stamp read can mix versions. | Verify actual persisted outputs outside the timed interval for each role. BANDS owns the live reader and tests forced WAL changes during aggregation and before stamp retrieval. |
| A missing confirmation could satisfy a busy-path test. Explicit frequency and summary builders also access a result by path. | CLEAN owns the direct writer and admission tests. GUARD fences both builders before BANDS. DRILL reconciles live access and version instructions. |
| An unstaged reversal is invisible to Git archive. Two same-order runs could reuse the same report. | The lead supplies distinct disposable pilot commits. Each block needs separate collection identity and supplemental accounting. Pilot attribution stays separate from F evidence. |

Reclassified changes after review. CLEAN, GUARD, BANDS and METER retain high effort for cross-process, snapshot and measurement risks. PROFILE and SCREEN share the harness owner's session. COST and the other eight checks use fresh independent sessions.

The read-only checker passed all 37 tasks at one worker and at capacity 16, peaking at one and seven respectively. Both previews reach EXIT. The diagram and dispatch table agree with all 56 manifest edges. Local links, anchors, file reservations, command syntax, existing modules and revision references were checked.

The following preview is read-only. It simulates dispatch on a single revision. It cannot certify facilities, actual run time or future outputs.

```sh
skills="${CODEX_HOME:-$HOME/.codex}/skills"
python3 -B "$skills/create-roadmap/scripts/check_plan.py" specs/plans/engineering-evidence-tasks.json --capacity 16
```
