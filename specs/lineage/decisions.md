# Decisions: lineage (binding)

Taken by the orchestrator on the research's judgement calls (research.md §9).

- **D1 (J1, J2). mtDNA tree: PhyloTree Build 17 (17.3) as repackaged by HaploGrep**
  (`tree.xml`, `weights.txt`, `rules.csv`), bundled under HaploGrep's MIT notice
  with a citation of van Oven & Kayser; `LINEAGE_DATA.md` states plainly that
  PhyloTree itself publishes no licence statement.
- **D2. mtDNA profile:** only homozygous-alternate calls enter the profile;
  heterozygous calls are reported as uncertain and excluded; the research's
  hotspot list is ignored for scoring. Confidence bands are named constants
  derived from the score and the gap to the runner-up.
- **D3 (J3). Y markers: YFull tree structure (CC BY 4.0) joined at development time
  with YBrowse positions, and shipped only where an independent open source
  agrees.** A marker enters the bundle only if its GRCh37 position, ancestral and
  derived allele are confirmed by the 1000 Genomes Y-chromosome call set of Poznik
  et al. 2016 (open data) or, failing that, by the GRCh37 reference base matching
  one of the two alleles and a second public source. ISOGG, yhaplo and the YBrowse
  hg19 VCF are not used. `LINEAGE_DATA.md` records the YBrowse licence situation
  as the research found it (CC BY-SA notice in the file header; a third-party
  claim of retained rights) so the owner can swap the source; the build script
  keeps the source choice in one place.
- **D4 (J4). Y depth is capped** at tree nodes that keep at least three positioned,
  in-mask, confirmed markers; the result is worded "or one of its sub-branches".
- **D5 (J5). A missing chrY row inside the callable mask counts as the reference
  allele on a WGS-like genome** (`_looks_like_wgs`), labelled as an assumption in
  the section's caveats; with a coverage track, the track decides. Outside the mask
  nothing is inferred.
- **D6 (J6, J8). Archaic panel: only independently verified items ship**; the
  orchestrator delivers `mcp_server/archaic_panel.json` from
  `specs/lineage/archaic.verified.json` (verdicts keep / keep_corrected only). No
  count and no percentage of archaic ancestry.
- **D7 (J7). Finer ancestry is not built here.** Small marker panels separate
  continents, not regions; a nearest-reference-population estimate is attempted in
  a later stream and ships only if a held-out accuracy study supports the
  resolution it claims. The section's reason text says this in one sentence.
- **D8. The Y section never contradicts the person.** "No Y chromosome detected"
  is reported as a property of the data, with the sex check's numbers, and no
  statement about the person's sex or gender.
- **D9. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D10. The Y bundle size cap is 4,000,000 bytes, not 1,500,000.** The first real
  build needed about 3.4 MB for the 1,468 reportable nodes that pass every evidence
  filter; pruning to 1.5 MB left 212 nodes, removed R1a, O, G, H, T and D entirely and
  stopped an R1b genome at R-M269. File size is not a product constraint here (the
  file is read once per process); evidence is. Size pruning stays in the build as a
  guard, but must not trigger on the pinned sources. (Orchestrator, after the
  implementer's hand-back.)
- **D11. The archaic panel content is written by the orchestrator's content agent**
  from `archaic.verified.json` into the implemented schema: one item per kept
  haplotype, primary tag first in `snps`, sentence and caveats shortened from the
  verified text without adding facts, everything else in `curator_note`.
- **D12. All 13 verified archaic items are shown.** The archaic section budget is
  raised and its accounting made exact (a code-added caveat is charged only to items
  that can receive it); the room comes from the paternal path, whose per-step text
  limit drops from 300 to 200 characters. The whole response still fits the default
  response cap in the worst case, proven by the worst-case test.
- **D13. The "not informative here" caveat must be true for rare alleles.** Its text
  no longer says the allele is "also common" in the population; it says that the link
  to archaic ancestry and the described associations were established in other
  populations, so the item says little for this one.
- **D14. `tlr_cluster` is labelled `archaic_unspecified`**, not Neanderthal: the tag
  allele is absent in one Neanderthal genome and heterozygous in the other.

## Review round 2 (settled by the orchestrator after the independent diff review)

- **D15. The paternal result and confidence rules become proportional.** An absolute
  ceiling of zero ancestral markers rejects exactly the best-supported nodes: the review
  measured a true E-M2 genome reporting `available: false` at a 2% error rate while E-M2
  itself had about 160 derived markers against 4 ancestral, and 205 of 211 available
  results came back `low`. A node whose evidence is 160-to-4 is better supported than a
  three-marker node with 3-to-0, and the output must say so. Use a proportion for both
  the result rule and the confidence band (the review's `a <= max(0, (d + a) // 20)` is
  an acceptable starting point); state the chosen fractions in the spec with the measured
  exact/ancestor/unavailable rates at 0.5% and 2% error before and after, from a rerun of
  the review's own sweep. The "nothing was supported" reason is rewritten so it cannot
  claim an absence that the counts contradict.
- **D16. A called tag outranks an assumed one in the archaic section.** Reporting "You do
  not carry the Neanderthal-origin allele (inferred from no variant being recorded at this
  site)" while a tag SNP in near-perfect linkage carries an observed `1/1` call is the
  worst kind of error this tool can make: a confident denial of an observed fact. An
  observed or coverage-confirmed tag decides; when the deciding tag would be an assumed
  reference and another tag is called and disagrees, the item reports
  `determined: false` with the disagreement, never a carrier status.
- **D17. The coverage-track path is read in bulk.** 23 s per call with a 20,000-interval
  track (against 0.24 s without), and still running after four minutes at 200,000, is a
  failure against the stream's own budget, not a slow path: read the chrY intervals
  overlapping the mask once and resolve the 24,648 markers in memory. Measure the result
  with a track of 20,000 and of 200,000 intervals and put both numbers in the spec.
- **D18. A placement with no observed derived marker on the walked path is not a
  haplogroup.** The in-mask hom-alt floor is not a sufficient guard: the review produced
  `available: true` and "R-L151 or one of its sub-branches" from a genome with no marker
  observed at all, which is the reference's own lineage being read back. Require at least
  one observed derived call on the path; otherwise unavailable, with the floor's wording.
- **D19. The shipped data files get content tests.** Swapping `anc`/`der` on every Y
  marker, shifting every Y position by one, and flipping the reference-is-archaic item all
  left 102 tests green; a bundle nobody tests is a bundle that can silently rot. One test
  compares every archaic item with `archaic.verified.json` field by field (site, alleles,
  archaic allele, frequency, pmids, and the source as D14 sets it), and one places a
  synthetic path genome on the shipped Y bundle against literal anchors (M269 22739367
  T>C, M253 15022707 C>T, with their reference bases).
- **D20. The maternal section applies the same honesty rule as the other two.** On an
  upload that does not look whole-genome-like and has no coverage track, unlisted chrM
  positions may still be read as reference (there is no alternative), but confidence is
  capped at `low` and a caveat says so. `H2a2` at score 1.0 and `high` from three rows is
  not a result anyone should act on.
- **D21. The builder honours the source's own compatibility flag.** Poznik's column 5
  marks a row incompatible with the published tree (`x`) and the README says root-split
  SNPs are assigned regardless of polarity; the reader ignored both, so 295 shipped
  markers rest on an `x` row (140 only on `x` rows) and 42 markers have a global ancestral
  allele of `.`, meaning the derived allele is not confirmed by Poznik as
  `LINEAGE_DATA.md` claims. Require column 5 `.` and `ancestral[pos] == anc`, rebuild, and
  let the marker floor decide what stays reportable: the 13 nodes that fall below three
  markers were never supported by three usable markers. Report the new node and marker
  counts, and correct the notice either way.
- **D22. Over-budget output is never reported as fitting.** With a smaller configured
  budget the tool returned 11,295 characters, dropped all 13 archaic items, and said
  `truncated: true` with a truncation reason that described only the items. If the
  response is still over budget after the shrink loop, return the `response_too_large`
  structured error. The default budget is fine (32,415 characters measured on a stress
  genome) and must stay that way.
- **D23. The five tests that cannot fail are replaced** (the finer-ancestry reason
  compared with itself, the conflict band, the `genome_summary` entry in `next`, and the
  stale `max_path_steps * 300` bound), and the no-aggregate and forbidden-word scans run
  over the shipped panel and over the two refusal reasons, not only over fixtures.
- **D24. A deletion that spans a marker base makes the marker a no-call**, not an assumed
  reference. Real incidence is low and the fix is cheap; reporting `high` confidence for
  "I or one of its sub-branches" when every defining call was deleted is not acceptable
  at any incidence.
- **D25. The `tlr_cluster` title follows D14**: "Archaic-like immune-sensor genes
  (TLR6-TLR1-TLR10)". The verified file keeps the original title; the divergence is
  recorded as a curator note beside the one already there, so the next rebuild does not
  silently restore it.
- **D26. When the walked path ends because a node has no usable markers, the response
  names that.** Telling an M-haplogroup genome "K or one of its sub-branches" is true but
  unhelpful; the caveat should say that the branch below K has no markers in this bundle,
  which is a statement about the data and not about the person.
- **D27. Archaic shedding moves from load-time admission to response-time shedding.**
  Today `ARCHAIC_SECTION_MAX_CHARS` is enforced when the panel loads, against each item's
  worst-case size, so the bound decides what exists rather than what fits: with the
  shipped worst-case sum of 18,364 characters, any future section added to `lineage()`
  that forced the bound down would silently delete archaic items from every response. The
  finer-ancestry stream needs about 8,000 characters for its section and would have done
  exactly that to 5 of the 13 items. So: admit all panel items at load, and drop items
  from the end of the archaic list only when the assembled response would exceed the
  budget, keeping the existing truncation note, with D22's `response_too_large` error as
  the backstop when shedding is not enough. A test asserts that an ordinary call on the
  shipped panel returns all 13 items, and that the worst case still fits the 50,000
  default with room for a future 8,000-character section.
- **D28. The whole-genome-likeness test must not scan the whole genome.** Measured on the
  real 486 MB genome on the deployment: `lineage()` takes 17.4 s warm, of which 14.6 s is
  a single call to `tools._variant_stats` from `_y_check`, used only to decide whether the
  upload looks like whole-genome data. The marker work it guards costs 0.09 s, and the
  24,625 marker lookups together are about 0.2 s. `_variant_stats` is the same full-table
  aggregate that made `genome_summary` take 45 s before precomputation, so every section
  that needs the WGS-likeness flag is paying for a full scan of 85 million rows.
  Use the precomputed statistics when they exist (as `genome_summary` does), and
  otherwise a bounded probe that answers the question without aggregating the table --
  the flag only needs to distinguish a whole-genome upload from a genotyping array, which
  a cheap count or a sampled estimate settles. Compute it once per call and share it
  between the sections rather than per section. Target: `lineage()` well under 2 s on a
  genome with no precomputed statistics; report the measured warm and cold times.
- **D29. A number that switched from exact to estimated says so.** The X-heterozygosity
  ratio is now sampled rather than exact on a large genome with nothing precomputed, and
  it is in the response. A figure that silently changes meaning depending on whether a
  backfill has run is the kind of quiet drift this whole round exists to remove, even for
  a heuristic hint no decision reads. Mark it in the output -- one field or a suffix on
  the existing one -- stating whether it is exact or sampled, and say in the spec that
  the gate itself (`y_calls`) stays exact either way.
- **D30. The staleness check on the precomputed path is bounded too.** Validating stored
  statistics with `count(*) FROM variants` means the fast path carries a full-table count:
  about 0.25 s warm extrapolated to 85 million rows, 1.89 s cold at 10 million, and the
  deployment has no stored statistics today, so the deploy backfill would *introduce*
  this cost rather than remove it. Answer the same question without the scan -- whether
  the table still has the size the statistics were computed from -- for instance by
  counting only past the stored total (`SELECT count(*) FROM (SELECT 1 FROM variants
  LIMIT <stored> + 1)`), which distinguishes "unchanged" from "changed" at bounded cost.
  Keep the contract: stale statistics must still be detected and ignored. Extend the SQL
  guard test to a fixture that *does* carry stored statistics, so this path is traced too;
  today it is not, which is why the regression could hide there.
- **D31. The D30 narrowing is accepted.** A stored row count equal to `max(rowid)` is
  taken as unchanged without counting, so statistics stored before a deletion that left
  the greatest rowid in place would still be accepted. That state is undetectable by any
  bounded check, and the implementer established that it cannot arise here: only
  `webapp.py` inserts variant rows, in sequential batches with `meta.total_variants`
  written in the same transaction, and no production code deletes a variant row. The
  full count it replaces could not see an in-place update either, so the contract was
  never airtight. Everything that can actually happen is still caught -- a row added, a
  row deleted including the greatest rowid, a count wrong either way, a null count, a
  `stats_version` bump, and a `meta.total_variants` that disagrees. The named test
  `test_the_one_stale_state_the_bounded_check_cannot_see` keeps it readable rather than
  rediscoverable, and the one-line revert is recorded if a future writer ever deletes
  rows.
