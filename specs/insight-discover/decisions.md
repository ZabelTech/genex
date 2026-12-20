# Decisions: insight-discover

Every decision here is binding for all later agents.

## 2026-12-20 — PGx provenance and continuations

Apply [claim-evidence D23(b)](../claim-evidence/decisions.md) in the shared
PGx source before ranking either deck. A qualifying result supported entirely
by inferred sites has grade B, no action and an explicit inference label.
Do not promote undetermined or inconsistent evidence. Bind highlights and
actionable pages to PGx policy version 1 alongside the bundle and coverage
generation. Reject earlier continuations even when order and IDs match and
there is no PRS revision. Restart from the first page. Unrelated pages
retain their existing bindings. Domain approval remains open.

## 2026-12-20 — exact support for tied grades

Two eligible scores with the same grade can both display coverage 0.9907.
The score with 107 of 108 supported sites beats the one with 106 of 107
because 107 × 107 exceeds 106 × 108 by one. This remains true when the
winner is central and its sibling is extreme. Both raw ranks remain
inspectable. Select the lower ID only when the exact fractions agree.
Discard PRS policy version 1 pages and restart with version 2.

## 2026-12-20 — provisional PRS selection rule

[Evidence policy §2](../plans/evidence-policy.md#2-prs-rank-and-promotion)
governs raw ranks, stable classes and exclusion before grading or collapse.
A synthetic score with 19 of 20 sites supported has raw sum 43 and rank 100.
Its unresolved weight permits sum 31 and rank 50. Exclude that score on
this panel and allow a stable sibling to represent the trait. Preserve
the original rank, a reason and the outside-range warning for inspection.

Use eligible collapsed traits as the base-rate denominator before applying
the grade filter. The historical calibration below predates this rule.
Approval of the cutoffs, fixed supplied reference dosages, interpretation
and broader performance claims remains with product and domain owners.

## 2026-12-10 — spec round

- **Q:** Should this feature's spec and plan cover the MCP SDK bump?
  **Decision:** No. The bump (`mcp>=1.30,<2`) is already committed on this `integration`
  branch as its own commit (`68d0fd7`). Both changes ship together later as one pull
  request, but this spec does not touch `requirements.txt`.

- **Q:** What does the v1 evidence grade mean, given no claim-level data (ClinVar stars,
  CPIC levels, replication) is in the server?
  **Decision:** Ship the publication-type proxy (A-D) with an honest `basis` string; keep
  the field shape stable so claim-level data can replace the derivation later.

- **Q:** What should the default `min_evidence` be?
  **Decision:** `B`. The user asked for this to be calibrated on their real genome; it was
  (see "Calibration" below) and `B` never returns an empty default for any lens.

- **Q:** Should `discover` infer ancestry itself when `population` is omitted?
  **Decision:** Yes. Infer by default and report it via `population_source='inferred'` and
  a note with the confidence.

- **Q:** For a genome whose population has no PRS reference panel, every score is a
  reference-population mismatch. What should default `polygenic_extremes` do?
  **Decision:** Keep as specified: mismatch grades C, the default call returns nothing plus
  a note naming the reason and pointing at `min_evidence='C'`.

- **Q:** Is a PRS whose only caveat is `palindromic` graded B or C?
  **Decision:** B. The caveat stays visible on the insight but does not lower the grade.

- **Q:** How should `polygenic_extremes` treat scores at percentile 0 or 100 (outside the
  whole reference panel)? They lead the ranking but are also the likeliest scoring
  artifacts.
  **Decision:** Flag them, keep the ranking. Add a caveat `outside_reference_range` to a
  PRS insight whose percentile is <= 0 or >= 100, and make its `why` text say that a value
  beyond every reference individual can also indicate a scoring artifact. No change to the
  ordering, the grade, or `base_rate`. Add a test for both ends.

## Calibration (2026-12-10, read-only, on the `genoscope-rz` deployment's genome)

Measured with the deployed code's own internals (`_infer_ancestry`, `_query_findings`,
`_polygenic_scores`) and the spec's grade rules. These numbers describe one genome; use
them as a sanity check, not as constants.

- Ancestry: EUR, confidence 1.0 (10,855 markers).
- Carried SNPedia genotype findings: 1,445; with magnitude >= 1: 431. **No genoset fired**
  for this genome, so genoset paths must be exercised by fixtures, not assumed from data.
- Citation coverage: 9,971 distinct cited PMIDs, 9,921 (99.5%) present in the per-genome
  corpus. Grade D comes from pages that cite nothing (29 of 431), not from corpus gaps.
- Grades, magnitude >= 1: A 188, B 96, C 118, D 29. So A is common (44%): a much-studied
  SNP page that cites one meta-analysis earns it. The spec's wording about the proxy's
  limit is therefore load-bearing; keep it in the tool description and in `basis`.
- Candidates per lens (and how many pass each minimum grade; in brackets after clumping):
  - `surprising` (freq < 0.05, magnitude >= 1): 14 candidates; A 7, B 13, C 14, D 14.
    Only 370 of 431 findings have a population frequency at all. At freq < 0.10 there
    would be 28 candidates (B: 22).
  - `good_news`: 93 candidates; A 43 [39], B 62 [54], C 88 [78], D 93 [82].
  - `risks`: 267 candidates; A 124 [104], B 184 [154], C 250 [210], D 267 [224].
- Polygenic scores: 2,051 scores with coverage >= 0.9, all with a EUR percentile; 65
  `homref_sensitive` dropped; 1,986 scores collapse to 404 traits. In the 5% tails: 44
  traits, against 40.4 expected by chance. So being in a tail is, in aggregate, exactly
  what chance predicts; `base_rate` is essential, not decoration.
  - Caveats: `palindromic` alone on 1,015 scores, none on 821, `low_coverage` (with or
    without `palindromic`) on 150.
  - Tail traits by grade with `palindromic` = B: 40 B, 4 C. (With `palindromic` = C it
    would be 31 B, 14 C.)
  - 6 of 404 traits sit at percentile 0 or 100 (about 2 expected for a ~500-person panel).
