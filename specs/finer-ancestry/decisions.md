# Decisions: finer ancestry (binding; settled by the orchestrator, owner may veto)

The owner asked for this batch to run without check-ins. Reviewers should raise only
escalations that change what the owner gets; the orchestrator settles them here.

- **D1 (J1, J2). Ship, at the 13-group partition `refined13`**, with the per-group
  accuracy floor of 93% the study measured. Not the 26 populations (84.9% overall, ASW
  34.4%, GBR 45.1%) and not a finer split of the American group, whose internal
  differences are admixture proportions rather than distinct references.
- **D2 (J6). The honest wording is a condition of shipping, in user-visible text.**
  Every call that reports a group states, in plain sentences and not only in `caveats`:
  (a) the result is genetic similarity to a reference set, phrased as "closest to the
  1000 Genomes reference samples from X", never "you are X" and never a nationality or an
  ethnicity; (b) which large parts of the world the reference set has no samples from
  (naming the Middle East, Central Asia, Oceania, North and East Africa, eastern Europe
  and Scandinavia outside Finland), and that someone whose ancestry lies there will be
  reported as the nearest group that does exist, with a confident-looking score: the
  study measured a held-out Japanese genome called Han Chinese 101 times out of 104,
  never flagged; (c) that the measured accuracy figure applies to people the reference
  does represent. A test asserts all three are present in every reporting response.
- **D3 (J3). 20,000 markers** (3.92 MB, 0.81 s measured).
- **D4 (J4). Tempering is always applied, never optional**, and the raw posterior is not
  shown anywhere: untempered, the panel claims 0.996 and delivers 0.849. Below the
  measured abstention threshold (0.60 tempered group posterior) the section reports that
  it cannot place the person, with the reason, rather than a group.
- **D5 (J5, J7). The between/outside-reference rule ships** at the 5% false-alarm
  threshold with the top-six mixture search. The American group is reported as one group
  with its extra mandatory sentence; it is never suppressed and never split.
- **D6 (J8). The top three populations are shown with their scores**, but every accuracy
  statement quotes the group figure only; no per-population accuracy is ever stated.
- **D7 (J9). The shipped panel is built genome-wide**, not from the study's five
  chromosomes (13.1% of the accessible autosome, with accuracy still rising as the pool
  deepens). Until a genome-wide panel exists the section reports `available: false`. The
  build is a deploy step like the other catalogs; the orchestrator does not run it in
  this batch (14.4 GiB download, 4-6 hours, about 20 GB free needed) and asks the owner
  where it may run. The implementer therefore ships the builder and the query side, with
  tests built on a small hermetic panel, and must not hand-write accuracy numbers: the
  numbers in prose and in provenance come from `results.json`, and the builder records
  what it actually built.
- **D8 (J10). `data/finer_ancestry.db` built by `build_finer_ancestry.py`.**
- **D9 (J11). `infer_ancestry` is re-pointed only if its schema and its callers do not
  change.** Its present AMR frequencies come from one HapMap cohort and its SAS from GIH
  alone, so the new panel is better (99.1% on five groups), but a schema change here
  would ripple through `query_findings`, `discover`, `polygenic_scores` and
  `genome_summary` in the same batch. If it cannot be done cleanly, leave it and record
  it as the named follow-up.
- **D10. Long-range-LD regions are excluded by the builder** using the region list from
  Price et al. 2008 (AJHG, PMID 18606306) read from the paper itself, not from a
  secondary wiki copy; if the implementer cannot obtain the primary table, it ships
  without the exclusion and says so in provenance and in the spec, with the measured
  effect of not excluding them.
- **D11. The study's own caveats ship as the section's caveats**: the five-chromosome
  pool (until D7's rebuild), the partly circular derivation of the grouping, the
  confidence intervals that ignore fold-assignment variance, and the absent relatedness
  check.
- **D12. Corrections from the research's own consistency pass are binding** over the
  first hand-back: scoring 20,000 markers costs 0.17 s (not 0.47 s) and 0.81 s
  end-to-end, almost all of it parsing the 3.9 MB file, which is the measured argument
  for the SQLite form of D8; backcross detection by the between/outside rule is 54-97%,
  not 81-97% (two Europe x South-Asia backcrosses at 57.6% and 54.4%), so the wording
  must not promise that admixture is reliably flagged; the weakest group is Northern
  South Asia (93.0%), with the American group second (93.4%); the genome-wide gain of
  D7's rebuild is certain in direction but its size is not estimated.
- **D13. The partition may become 14 groups if, and only if, the measurement supports
  it.** `refined13` plus a CDX/KHV split was 97.4% when called per population and
  mapped, with every group above the floor, but it has not been measured under the
  group-posterior rule the tool actually uses, where both become singletons (the one
  singleton measured, BEB, lost 8.2 points). The measurement is running; `refined13`
  stands unless it comes back at or above the 93% per-group floor under the shipped
  rule, and the spec must read the final partition and its table out of `results.json`
  rather than hard-coding either variant.
- **D14 (spec open question 1). The build location is the owner's to name; the stream
  does not wait for it.** The pattern is a one-off build on a machine the owner names,
  seeded onto the Fly volume like `clinvar.db`, because 1000 Genomes phase 3 (release
  20130502) is frozen and a scheduled 14.4 GiB rebuild buys nothing. Until that build has
  run the section ships `available: false` with its reason, as D7 already says, so the
  implementation is not blocked by the answer. The question is with the owner.
- **D15 (spec open question 3). The archaic section's bound gives, not the global cap.**
  The finer-ancestry section's mandatory wording (D2) is not negotiable and a change to
  `max_response_chars` would touch every tool, so `ARCHAIC_SECTION_MAX_CHARS` (lineage
  D12) comes down by enough that `lineage()`'s worst case with all four sections present
  stays under the 50,000 default, with a test that asserts exactly that and fails if any
  section's bound grows. The archaic section already sheds list items with a note, so the
  cost falls on a rare worst case rather than on ordinary calls. This stream owns that
  constant change; it merges after the lineage stream.
- **D16 (spec open question 2). The 0.80 usable-marker floor ships as provisional**, with
  its caveat saying plainly that it rests on a random-dropout curve and that clustered
  dropout was never measured. The clustered-dropout experiment is added to the study and
  run as part of D7's genome-wide build, which re-measures everything anyway; the floor is
  then set from that measurement. A stricter guess (0.90) is not better evidence, and
  withholding the feature over a threshold that only matters for poorly covered genomes
  would be out of proportion.
- **D17 (spec open question 4). The no-exclusion fallback ships with the long-range-LD
  effect recorded as `unmeasured`**, in provenance, in the caveats and in
  `FINER_ANCESTRY_DATA.md`. The measurement is only possible when the Price et al. region
  table can be obtained, which is exactly the case where the fallback does not apply.
- **D18 (spec open question 5). Both partitions are measured in the genome-wide build**
  (`refined13` and the 14-group CDX/KHV variant), and the shipped partition is whichever
  clears the 93% per-group floor with more groups, decided mechanically by the builder
  from its own measurements and recorded in provenance. One to two extra hours on a four
  to six hour build is cheap, and D13 already says the measurement decides rather than
  anyone's preference.
- **D19. The between/outside-reference flag withholds the group, except for the Americas
  group.** Withholding everywhere would leave 65.6% of ASW-like and 39.8% of
  Americas-group genomes with no answer at all, which D5 and J7 rejected; reporting a
  group regardless would reproduce the measured harm (a simulated European x West-African
  F1 called ASW 99 times out of 99). So: when the flag fires, the group, its confidence
  and the top-three list are withheld and the response says why, in the wording of the
  research's refusal text; when the withheld group would be the Americas group, it is
  reported instead with its mandatory admixture sentence and the flag beside it. The
  nearest mixture is shown in both cases, because it is the honest answer to "then what
  am I closest to".
- **D20 (spec round 2). `FINER_ANCESTRY_DATA.md` ships with no accuracy table until the
  genome-wide build exists**, and says plainly that no data file ships yet. The only
  measured numbers today describe a five-chromosome panel that will never be the shipped
  one, and printing them in the document that readers will cite is exactly the
  mis-citation D7 exists to prevent. The feasibility figures stay where they belong, in
  `specs/finer-ancestry/research.md`, labelled as the study.
- **D21 (spec round 2). The usable-marker floor is set by a rule fixed before the data
  exists**: the lowest usable fraction at which clustered-dropout top-1 accuracy among
  placed genomes stays within one percentage point of the no-dropout figure, taken from
  the worse of the two dropout schemes. Fixing the rule now rather than choosing a
  threshold after seeing the curve is the whole point; the cost is that some poorly
  covered genomes are told the panel cannot place them, which is the honest outcome.
- **D22 (spec round 2). The 93% per-group floor is applied to two different figures for
  the two candidates, deliberately.** `refined13` is judged on accuracy among genomes
  that get an answer (`top1_placed`), which is the figure quoted to users, because an
  unrounded check on the unfiltered figure would fail it on a rounding artefact: the
  study's own northern South Asian group is 0.92982 there. The 14-group upgrade must
  clear 93.0% on **both** that figure and the unfiltered group-posterior figure, at the
  0.1% rounding the study used, because D13's stated worry was precisely the singleton
  loss under the unfiltered rule (BEB lost 8.2 points). An upgrade must beat the bar that
  raised the doubt, not a friendlier one. Each group's placed fraction is reported beside
  its accuracy for both candidates, so a group that clears the floor only because much of
  it was withheld is visible rather than hidden.
- **D23. The partition is frozen at 13 groups; D13 is closed by measurement.** Under the
  shipped group-posterior rule the CDX/KHV split costs 0.3 points overall and puts KHV at
  92.9%, turning one group at 97.9% into two at 94.6% and 92.9%; it also worsens
  calibration (group ECE 0.059 against 0.047) and costs 1.5 points of coverage at the
  shipped abstention threshold, for no gain in any other group. The singleton penalty is
  now measured twice (BEB -8.2 points, KHV -5.0) and is a property of the posterior sum,
  not a quirk. No further partition work.
- **D24. The 93% floor is a publication requirement, not a kill switch.** On the
  re-extracted pool the weakest group of `refined13` measures 92.6% (89.0-95.1) rather
  than 93.0%, so the floor sits inside measurement noise for that group and a mechanical
  unrounded gate would refuse to ship the partition the evidence supports. Therefore:
  `refined13` ships, and every group's accuracy, its confidence interval and its placed
  fraction are published in the response caveats and in `FINER_ANCESTRY_DATA.md`,
  genome-wide figures replacing the study's as soon as D7's build has run. A candidate
  with **more** groups is adopted only if every one of its groups clears 93.0% on both
  figures of D22 — the bar that raised the doubt. And there is a hard floor after all,
  set where the claim would stop being worth making rather than at the edge of noise: if
  any group of the shipped partition measures below 90% top-1, the section ships
  `available: false` with that number as the reason. The accuracy sentence shown to a
  user quotes the measured figure for the group they were placed in, never the overall
  97.4%, so a person in the weakest group is not told the strongest group's number.
- **D25. The research's own provenance note travels with the figures.** The follow-up
  arms were measured on a re-extracted marker pool that differs slightly from the main
  run (the original strict-mask file could not be retrieved), so those two arms are
  internally comparable but sit about 0.2 points off the rest of the study. Any figure
  quoted from them says so, and D7's genome-wide build re-measures everything on one
  pool, after which the study's numbers are superseded rather than reconciled.
- **D26. D21's floor is chosen from the measured grid, not from a continuous curve.** The
  clustered-dropout experiment measures a fixed set of usable fractions, which the spec
  states explicitly (for example 1.00, 0.95, 0.90, 0.85, 0.80, 0.75, 0.70); the shipped
  floor is the lowest of those measured points at which top-1 accuracy among placed
  genomes, under the worse of the two dropout schemes, stays within one percentage point
  of the no-dropout figure. No interpolation. If no measured point satisfies the
  tolerance, the floor stays at its provisional 0.80 and the caveat says the experiment
  did not support a value. Both dropout schemes are reported, under the shipped calling
  rule, and the existing random-dropout block is kept as it is rather than redefined.
- **D27. D23 removes the two-candidate machinery from the shipped code, not just from
  the recommendation.** The partition is frozen, so the builder has one partition, the
  label table has thirteen rows, and there is no `refined14_ea` candidate, no selection
  subcommand and no union-of-two-partitions handling anywhere in the shipped path.
  Re-opening the question later means a new measurement and a new decision, which is
  cheaper than carrying a mechanism nobody uses. D22's two-figure rule survives only as
  the written bar that any future candidate must clear.
- **D28. D15 is corrected: the archaic bound is not lowered.** The measurement behind
  D15 was wrong about where the cost falls. The lineage code enforces
  `ARCHAIC_SECTION_MAX_CHARS` at panel load against worst-case item sizes (shipped sum
  18,364), so lowering it to about 12,500 would have dropped 5 of the 13 archaic items
  from **every** call, not from a rare worst case. Instead the lineage stream changes
  archaic shedding to happen at response time: all 13 items are admitted, and items are
  dropped from the end only when the real response would exceed the budget, with the
  existing note saying so and D22's `response_too_large` error as the backstop. The
  global `max_response_chars` default stays at 50,000 and D24's per-group publication in
  the response stays. This is recorded as lineage D27 and is the lineage stream's work,
  because it is a change to lineage code; this stream only relies on it.
- **D29. The spec stops pinning another stream's in-flight code, and the spec stage ends
  here.** Three review rounds failed for the same structural reason: the spec quoted
  sizes and constants from the lineage worktree while that worktree was being rewritten
  by the lineage stream (`ARCHAIC_SECTION_MAX_CHARS` no longer exists there, and the
  worst-case accounting has moved), so each round corrected facts that changed again
  before the next. No further spec round. The rule from here: this spec names no constant
  and no size from code outside its own stream, and every size fact is re-derived at plan
  time against merged `integration` with the lineage stream already in it. The plan stage
  therefore starts only after the lineage stream merges. The residual review items below
  (D30, D31) and the reviewer's smaller points — the `derive()` removal versus the
  study's leave-one-fold-out block, the `{members}` join format and order, the committed
  path and default for the long-range-LD region file, the cold-call performance
  measurement, and what to record when no real genome with a coverage track is available
  (record it as not measured, never as measured) — are carried into the plan as explicit
  work items rather than settled by another spec round.
- **D30. The "not flagged" case carries its own qualifier.** D12 weakened the admixture
  claim to 54-97% detection, and a response that reports
  `between_or_outside_reference_groups: false` with no qualifier silently promises the
  strong version. A placed, unflagged response must say, in user-visible text, that
  recent mixed ancestry is often but not always detected, with the measured range; a test
  asserts the sentence is present whenever the flag is false.
- **D31. The data document's "no numbers yet" state is checked by an explicit marker, not
  by the absence of digits.** A test that forbids `%` and digits in a region of
  `FINER_ANCESTRY_DATA.md` becomes a false failure the moment the owner runs the
  genome-wide build and commits the generated table, which is the intended end state. The
  file instead carries a machine-checkable provenance line saying whether an accuracy
  table is present and which build produced it; the test asserts the line and the region
  agree, in either state.
- **D32 (plan open question 1). The D30 qualifier quotes the shipped rule's own measured
  range, and says what the range covers.** Take option A2: add the study edit that
  recomputes the admixture simulation with the top-six search the tool actually uses, so
  the number is the shipped rule's own and the hedge "at most" can be dropped. Quoting a
  figure from a different, more generous search and then weakening it with "at most" is a
  worse kind of honesty than measuring the thing that ships.
  The sentence must also carry its scope, because the restriction behind 54-97% is
  load-bearing: that range is for recent mixing between continents, and mixing within a
  continent is detected far less often (the study's all-cell span reaches down to about
  1%). A user told only "often but not always detected" would reasonably assume the
  within-continent case is covered too. So the sentence states the measured
  cross-continental range **and** says plainly that mixing within a continent frequently
  goes undetected. A test asserts both halves are present whenever the flag is false.
- **D33 (plan open question 2). The spec is amended in the implementing commit**, marked
  as the D30/D32 amendment. D29 closed the spec *review loop*; it did not freeze the
  document against decisions made after it. A spec that contradicts the tests that ship
  is worse than a spec with a dated amendment in it.
- **D34 (plan open question, size assertion). The double-counted future-section term goes
  away, with the measurement printed.** The lineage worst-case assertion reserves room
  for a future section; that future section is this one, and once it is inside the base
  measurement the extra reservation counts the same 8,000 characters twice. Replace the
  assertion with base (finer section included) plus the largest sheddable archaic item
  against the budget, and update the lineage test with a comment saying the reserved
  section arrived. This is a correction, not a relaxation: the implementer prints the
  real measured sizes in the plan report, and if the corrected assertion still fails, it
  stops and reports rather than touching `max_response_chars`, which stays at 50,000
  (D28).
- **D35. Two more plan rounds at most.** This spec has had seven review rounds and the
  plan three. The remaining items are detail, and the implementer is instructed to treat
  unresolved plan nits as work items with the decisions above as the tie-breaker. If the
  plan is not approved after two further rounds, it ships as it stands and the residue
  goes to the implementer in writing.
- **D36 (plan round 2). The within-continent warning states its measured numbers, and no
  build refuses over it.** The proposed guard has the logic backwards: a build-time
  refusal belongs on a claim that would *overstate* what the tool can do, not on a caveat
  that understates it. If within-continent detection turns out better than the warning
  implies, the right answer is a more accurate warning, never a refused build; and one
  borderline pair (Finland x Tuscany at 52.5%) is not a reason to withhold the whole
  feature. So the qualitative word goes: instead of "frequently goes undetected", the
  sentence quotes the measured same-continent figures from the shipped data (the median
  and the range across the simulated same-continent cells, rendered from the database
  exactly as the cross-continental range is), together with that cross-continental range.
  Both numbers come from the build, neither is typed by hand, and the sentence stays true
  whichever way the genome-wide measurement moves. The builder logs the per-cell figures
  and `FINER_ANCESTRY_DATA.md` shows them.

## Owner decisions, post-merge

- **D37 (owner). The section always ships, quoting its measured accuracy. The runtime
  floor is removed.** D24's hard 90% cutoff is withdrawn by the owner: a placed person is
  told where they were placed and how accurate that placement is for *their* group, and
  they judge it. The reader must not withhold the section on accuracy grounds at all.
  What stays: the accuracy sentence quotes the measured figure, the confidence interval
  and the placed fraction **for the group the person was placed in**, never the overall
  97.4% (D24's other half, which the owner did not change); the D30/D32 qualifier about
  mixed ancestry being often but not always detected; and the build-time 93.0% bar for
  *adopting a finer partition*, which is a question about which partition to ship and not
  about hiding a result from the person it describes. The 3-chromosome trial build, whose
  weakest group measured 87.5% and was withheld, must now ship that number instead.

- **Superseded in part 2026-12-14 by owner decision (`specs/original-feel` O10).** Every
  disclaimer, referral and hedge this spec required in tool output is removed; the
  descriptions of data quality stay. `specs/original-feel/decisions.md` O10 lists what
  changed here.
