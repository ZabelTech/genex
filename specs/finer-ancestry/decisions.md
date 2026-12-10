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
