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
