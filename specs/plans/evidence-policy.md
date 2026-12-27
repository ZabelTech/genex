# Evidence and promotion policy v1

**Engineering proposal · 20 December 2026.** This is the implementation contract for [RULES, TAIL, PGX and CASES](evidence-and-operations.plan.md#rules), starting at EXIT `36875fb2d0d59f0f250d34695a31302723fee1f2`. Predictions below are software controls. Product and qualified domain owners retain approval of regional evidence, thresholds, labels, interpretation and wider promotion. No accuracy, calibration, clinical or release claim follows from these examples.

## 1. What was observed

Validate the selected genome and its complete coverage evidence before using a row, cache or download. A valid genotype row records a site call. An interval records status and possibly a **regional mean**, even when its length is one. A panel reference base and the absence of a variant row are separate facts. Keep source, call and quality separate.

| Input at a defining site | PGx site and gene bucket | PRS dosage and support |
|---|---|---|
| Compatible resolved diploid row, including explicit 0/0 | `measured`, direct. Retain row quality | Resolved effect copies, `observed` |
| Retained unresolved genotype, conflict, unsuitable allele, REF mismatch or selected placeholder | Undetermined with reason. No interval rescue | If unresolved under the score's matching rules, fallback |
| Exclusion mask without retained call | `no_call`, filtered, undetermined | Fallback, `filtered` |
| Called deletion from upstream that covers the site, no retained call | `unexpected_allele`, undetermined, at any depth | Fallback |
| Supplied explicit `callable`, depth omitted, blank, dot or positive, including 1 | `supplied_reference`, explicit | Compatible reference copies, `supplied_reference` |
| Supplied numeric depth reaches configured callable threshold (default 10) | `supplied_reference`, depth-derived | Same |
| Valid old supplied callable interval of ambiguous origin | `supplied_reference`, origin unknown | Same |
| Track gap, low or absent coverage, including numeric zero | `not_covered`, undetermined | Fallback, `no_coverage` |
| Estimated callable depth | WGS-like genome alone allows `assumed_reference`, mark estimated. Otherwise unread | Compatible assumed reference or fallback, mark `estimated` |
| No track | WGS-like genome allows `assumed_reference`, otherwise unread | Compatible assumed reference or fallback, even without WGS |
| Explicit callable with zero, unsafe source, damaged witness or unverifiable evidence | Reject import or isolate existing result | No lookup, score, summary inference, refresh from suspect evidence or new download |

Apply the absence rows only after the respective direct-call resolver. Preserve split and competing-call safeguards including PGx D21. A discarded or missing call masked at ingestion stays excluded. For direct databases, PRS skips failed filters, keeps independent retained calls and flags legacy missing FILTER as `unknown_filter`. PGx can resolve a retained failed-filter genotype as a low-quality observation. Distinguish it from a discarded row. Preserve low DP, low GQ, repeat, conflict and quality-selection caveats and caps. Missing quality metadata cannot prove a PASS or break a tie. Missing required schema or unreadable inputs fail explicitly. Keep unsupported sites out of the measured count even when their position has a row.

Keep `query_variant` raw rows or, for a unique empty placement, existing interval status and nullable `region_mean_dp`. Supplied callable maps to `homozygous_reference`, estimated callable to `estimated_coverage`, masks to `filtered`, explicit low/zero depth to `no_coverage` and a called deletion from upstream to `deleted`. For an empty placement outside every interval, preserve the not-found error. Never manufacture a variant row. Keep existing trait/model reference plausibility and track rules, resource and selection guards. The trait flag for coverage confirmation likewise describes inference.

**Ingestion handoff.** PGX must preserve explicit versus derived status through interval splitting and replacement on new tracks. A positive mean with callable status can come from either form. Store an origin discriminator in the guarded generation, preserve estimated source and point masks, validate its consistency and handle the old five-column layout. A missing historical discriminator means unknown where ambiguous. Never infer explicit authority from positive depth alone. Import atomically, change the track revision and invalidate dependent caches. Failed validation or replacement preserves previous selection, track, masks and scores.

## 2. PRS rank and promotion

A raw sum, a supported percentile and permission to select a trait are three different outputs.

1. Preserve scoring order and units. Use beta and already logged weights directly. Use natural log once for bare OR and HR. Multiply by effect copies. If a compatible reference dosage cannot be resolved, use the same fallback as an unresolved row. Fallback uses twice the catalog frequency, else twice panel EAF (`imputed`), else zero (`unusable`). Known zero frequency remains imputation. Keep existing unusable skips for invalid ratios. Never promote when units, finite weights or bounds are unknown.
2. Keep the five-way mapped partition from `scoring.py`. Only observed plus supplied reference count toward `variants_used`. Detail counts overlap their parent. Validate counts and require a positive integer published denominator at least as large as mapped. Compare integer support to `MIN_SUPPORTED_PERCENT` (90 at EXIT) before rounding. The default `min_coverage=0` allows inspection. Caller filters cannot lower rank eligibility. Keep null ranks, reason and caveats for invalid denominator/counts, zero or insufficient support, missing or stale distributions. Keep the specific all-filtered, all-estimated, all-uncovered and all-unresolved-split reasons when applicable. A corrupt cache fails as a unit.
3. For each requested comparison use the selected current finite sorted nonempty lattice, retaining duplicates. Preserve existing population selection, largest-panel fallback, mismatch and missing-ancestry notices. Recompute the decision per panel. For sum `x` and sum of absolute contributions `a`, set `t = 8 * ulp(max(abs(x), a))`. Count `L` values strictly below `x - t` and `U` values at or below `x + t`. Return 0 if U is zero, 100 if L is panel length N. Otherwise round `50 * (L + U) / N` to one decimal as in `prs_percentile` and clamp to [0.1, 99.9]. Use full sums before display rounding. Classes are lower (≤5), upper (≥95) and central (everything else).
4. **Compare only if the class is invariant.** Freeze resolved observed and supplied reference dosages under the provisional support rule. This last choice requires domain review. Vary each mapped assumed, imputed or unusable dosage independently over 0, 1, 2, including estimated, missing, filtered and unresolved splits. Replace its raw contribution. Its range in scoring units is `[min(0, 2w), max(0, 2w)]`. With more than five such terms their sum varies over its [likely range](../implemented/prs-scoring.spec.md#design) instead, since the range of all completions grows with model size and would refuse every large model. A row that the panel lacks counts for neither side and is unread for both. Recompute the absolute scale too. If mapped is below published, lost weights have no known bound, even with 100% mapped support. Missing, invalid or unproved bounds block selection. Otherwise the raw class must match **every** completion, or the whole likely range. Apply the existing `homref_sensitive` exclusion as well. A stable central result contributes to comparison without becoming a tail.
5. For small models independently enumerate the Cartesian product in model order using binary64 sums. Calculate ranks by linear counting from the definition above without calling production scoring, ranking, selection or cache helpers. Check both class and eligibility exactly. A scalable proof can enclose sums and tie boundaries conservatively, accounting for rounding, cancellation and **changes in the tolerance**. Resolve inconclusive small cases exactly. A large case without proof stays excluded with a reason. Endpoint ranks alone are insufficient.

### Predicted synthetic controls

Unless varied, use 19 observed A/G heterozygotes at unit G weight, last term A vs G with beta 12, REF A, frequency 0.5. No track. Let P = [12,22,31,34,41] and Q = [1,4,8,11,18]. Triples list dosage 0, 1, 2 in order. Grades assume no additional cap. Mirror by negating weights and reversing the negated lattice.

| Control | Raw / support | Ranks and decision |
|---|---|---|
| Missing final row on P | 43 / 19 of 20, assumed two | Sums 19,31,43 give 20,50,100. Keep raw rank 100 and range warning. Exclude the former grade B headline |
| Same model on Q | 43 / 19 of 20 | 100,100,100. Stable upper B. Selecting P again must exclude |
| Negative mirror | −43 / 19 of 20 | P mirror gives 80,50,0 excluded. Q mirror gives 0,0,0 stable lower B |
| Supplied callable last site, no row on P | 43 / 20 of 20 | Fixed 100, stable upper B with supplied inference disclosed |
| Observed last heterozygote, with or without track | 31 / 20 of 20 | Fixed 50, central. Observed 0/0 instead gives fixed 100, upper B |
| Missing REF, filtered, uncovered or unresolved split on P | 31 / 19 of 20, imputed one | 20,50,100. Central raw rank, unstable. Repeat each on Q for fixed upper membership across all three completions. With neither frequency the panel lacks the row as well, so raw 19 is unstable on P and Q |
| Estimated callable final term on P or Q | 43 / 19 of 20 | Same completions as assumed. Exclude on P, stable on Q with estimated cap C |
| OR or HR weights 2 and 4096, multiply panels by ln 2 | 43 ln 2 / 19 of 20 | Same ranks as beta. Reciprocal weights with mirrored scaled panels give negative case. Prelogged equivalents agree |
| Nonpositive bare ratio, unknown weight or published 20 with only first 19 mapped | No defensible bounds | Exclude even if raw rank exists. For the unmapped example on Q, raw 19, rank 100, 19/19 mapped supported |
| Last weight 1, lattice nine zeros then 19 | 21 / 19 of 20 | 95,100,100 stable upper. Mirror 5,0,0 stable lower. Replace a zero by another 19 to get 90 or mirrored 10 at dosage zero, both unstable |
| 18 observed units and two unknown weights +⅛ and −⅛, nine zeros then 17.75 | 18 / 18 of 20 with both assumed dosages zero | All nine sums in [17.75,18.25], minimum rank 95, others 100. Stable C. Duplicate the 17.75 in place of one zero for minimum 90, unstable. Mirrors give 5 and 10 |
| 89, 90, 91 observed unit terms of 100, remaining mapped weights zero on P | 89,90,91 | Withheld, stable 100 C, stable 100 C. If instead only 98 mapped as in `test_score_evidence` with [89,90,91,92], ranks null,37.5,62.5 and no selections |
| Roadmap BED recipe, position 1 numeric zero | 17 / 8 of 10 | No rank. Explicit callable zero rejects replacement. Status alone or callable 30 gives 18.5 / 9 of 10, rank 80. Position 11 completions give 70,90,100 so exclude from comparison |

**Signed tie control.** Set D = 2⁵³. Use 15 weights D/16 followed by D/16 − g − 2, g, D/2, D/2 and 2, all divided by D. Use 503 identical references with one copy on the first 16 terms and zero elsewhere. Target has 17 ones, two zeros and a final unresolved term (assume two for raw). All sums are exactly representable. In units of 1/D the reference is D − g − 2, the three targets are D − 2, D, D + 2 and the tolerances are 8,16,16. At g = 13 the distances 13,15,17 give ranks 100,50,100. Negating all weights gives 0,50,0. Exclude both. At g = 15 distances 15,17,19 give three 100s or three zeros. Retain both. Use 19/20 support and avoid unrelated reference-fraction flags.

### Public selection contract

Implement one decision beside scoring and apply it in the shared score reader. Keep `trait_rules` as the single grade and collapse rule and share the tail cutoff with discovery. Preserve low coverage below 95%, palindromic, unknown FILTER, missing evaluation, estimated, platform and ancestry caveats and caps. At ranks ≤1 or ≥99 retain the effect-equals-REF flags at 30% without supplied coverage and 95% regardless of coverage. The former excludes, the latter caps at C. An unclassified caveat fails closed. Keep 0/100 outside-range warnings and artifact wording, including a direct inspection warning when no insight survives.

| Path | Expected behavior |
|---|---|
| `polygenic_scores`, including by ID, filtered and ordered pages | Keep uncollapsed raw factors, evidence, coverage, valid rank and panel. Distinguish rank withholding from selection exclusion with explicit status/reason and human-readable notes. No B-level endorsement on a blocked result. Preserve raw sort and full counts |
| `best_per_trait=True` and discovery | Exclude ineligible factors **before** grading, grouping, picking winners or slicing. No winner for an empty group. For survivors retain trait key, grade then descending coverage then ID. Count other eligible members only. Disclose excluded scores separately and direct users to uncollapsed inspection |
| `discover(polygenic_extremes)` | Count surviving collapsed traits before grade filter. Count tails among them and expect 0.10 × trait count at current cutoffs. Apply minimum grade, then order, total and page. Only grade rejections count as below-evidence. Distinguish no comparison, no tail, missing sources and suppressed results |
| `highlights`, `actionable` | Reuse the filtered PRS list in highlights and retain exclusion notes. Attach the same base rate only if a PRS survives on the page. No PRS in actionable |
| `genome_summary` | Retain counts of raw percentiles evaluated and withheld. Separately explain ranked exclusions under the summary's default panel. Unavailable cache is unavailable. No claim that all evaluated scores qualify |

**Competition test.** Assign the unstable P score ID A and the stable Q score ID B under one trait with equal coverage, grade inputs and ID tie-break favoring A. Add a distinct observed rank-50 trait and one stable lower C from the mixed-sign control. Raw ranks evaluated 4, withheld 0, ranked exclusions 1. B wins with zero other eligible scores. Three traits evaluated, two in tails, expected 0.3. At minimum D the B and C extremes appear once across two one-item pages. At minimum B only B remains, one below evidence, same base rate.

## 3. PGx counts, caps and discovery

Use a single site classification for full gene detail, compact panel, single-site output and the gene totals. Preserve `sites_total = sites_measured + sites_supplied_reference + sites_assumed + sites_undetermined`. Only determined direct rows count as measured. Explicit, derived and ambiguous supplied counts partition supplied reference. Estimated assumptions are a subset of assumed. Not covered is a subset of undetermined. Keep reason and source even when no genotype can be assigned. Compact omission of quiet sites must leave exact totals, caveats and a drill-down. Never attribute genotype quality to an interval.

| Synthetic TPMT control, 45 sites | Measured / supplied / assumed / undetermined | Expected output |
|---|---|---|
| No rows, non-WGS, no track or all depth zero | 0 / 0 / 0 / 45 | No phenotype, `not_determined`, no guidance or card |
| No rows, all supplied callable via status only, explicit positive or numeric 30 | 0 / 45 / 0 / 0 | All 45 marked in the corresponding origin bucket, at most moderate. Keep reference matching conditional on supplied evidence |
| No rows, historical valid supplied 30 | 0 / 45 / 0 / 0 | Ambiguous origin, same cap. Explicit zero instead fails as in §1 |
| All direct high-quality reference rows plus track | 45 / 0 / 0 / 0 | Direct calls prevail. Existing unique high-confidence positive remains possible |
| One such direct row plus supplied coverage | 1 / 44 / 0 / 0 | Explain mixed evidence. Preserve existing confidence gates. A low-quality sole row caps at moderate |
| WGS-like with no rows at these sites, estimated callable or no track | 0 / 0 / 45 / 0 | Distinguish 45 estimated assumptions from zero estimated. At most moderate. Estimated-only non-WGS remains unread |
| One direct row on sparse non-WGS input, no track | 1 / 0 / 0 / 44 | Unread sites stay unknown. Withhold an otherwise normal diplotype result. Retain the rs1142345 heterozygote truncation control |

**Phenotype contract.** Retain [D17–D21](../pharmacogenomics/decisions.md) and executable controls. Evaluate all consistent pairs before any display cap. Mark a unique top match as conventional. Report a shared known phenotype even with multiple agreeing candidates. Otherwise only a unique best with known phenotype can supply the reported value. Keep the range, alternative groups including unknowns, ambiguity and conditional drug applicability. Never use frequency to choose. Show at most 20 diplotypes globally and 20 names per candidate group with true totals and omission disclosure. Correct the module preamble, registered MCP text and related specs accordingly.

- The CYP2C19 double heterozygote at rs4244285 and rs12769205 selects `*1/*2` (38 versus 4) at moderate confidence. List guidance for the reported phenotype and identify alternatives. Adding heterozygous rs17882687 gives 5 versus 5, null phenotype, low confidence and conditional alternatives only. The agreeing SLCO1B1 two-pair fixture stays moderate.
- Unknown top phenotype cannot borrow from a lower match. Unread defining sites still withhold a normal diplotype result and its guidance. No determined site or no match gives no diplotype conclusion. Preserve separate SLCO1B1 fallback, single-variant, DPYD activity, phase and critical-unread rules. Preserve refusal of unsupported genes and structured bundle failures.
- High confidence still requires adequate direct evidence and existing gene-specific checks. Never increase confidence by relabeling evidence. Display provenance with the result and with inferred drug context. Keep applicability by drug, level, phenotype and activity key. No new phenotype or treatment decision is prescribed here.

**D23(b) applies whenever no direct genotype supports the result.** Centralize the check before either deck. Preserve D23(a)/D35 modal comparator, multiple-phenotype suppression, applicable pair requirements, per-drug levels and D25 gap notes in [claim evidence](../claim-evidence/decisions.md). Unknown comparator, typical result, unresolved alternatives, indeterminate or absent phenotype and fallback alone yield no card.

| Otherwise qualifying synthetic non-typical phenotype with applicable level A pair | Highlights, minimum D, room on page | Actionable |
|---|---|---|
| Seven supplied alone, seven assumed alone, or a mixture with zero direct rows | Explicitly label inference in the card, grade B, actionability `none`, confidence at most moderate. Withhold at minimum A | Absent |
| One clean measured and six inferred, or all direct | Preserve grade A and `prescribing` classification, show any inference and confidence separately | Eligible |
| Missing, inconsistent or zero total evidence | No supported card | Absent |

Use an explicit gene stub with consistent nonzero totals for positive tests. Zero measured is sufficient for the inference guard. Do not depend on a positive assumed count. Grade describes the guidance. Continue to cap B-only guidance at B and keep source caveats through filtering and response truncation. No row-free result can gain A or an action by adding a bucket.

## 4. Compatibility and verification handoff

| State or boundary | Required behavior |
|---|---|
| EXIT scoring 4, genome coverage/cache epoch 4, summary stats 4 | TAIL advances the genome cache epoch to 5 for stability inputs. Update inventory target and old/new migration assertions. Keep scoring and summary stats at 4 while panel arithmetic and stored variant summaries are unchanged. Reuse verified v4 distributions only on that basis |
| Refresh, restart or SQLite backup | Bind stability evidence to complete per-score rows, catalog, revision, track witness and source. Reject old, partial, malformed or mixed snapshots even on narrow queries or export. Rebuild atomically under LOCK from verified inputs. Stale panels still withhold ranks after a genome refresh |
| PGX origin change | Use a compatible validated track layout and fresh revision for new imports. No implied change to PRS arithmetic or stored summary stats. Demonstrate legacy reads, same-input rebuild and old/new download behavior. Corrupt evidence stays isolated |
| Continuations, including identical IDs and order | Bind a PRS policy revision to score, extremes and highlights pages. Bind a PGx revision to highlights and actionable even without PRS. Preserve selection, source and ordering checks. Reject pre-policy cursors, restart paging, reconnect on publication change. Keep unrelated cursors valid |
| HTTP and stdio, schemas and older clients | Preserve existing fields, nullability and error contracts while adding explicit source counts and exclusion reasons. The narrower measured count and changed selections are semantic changes. Surface warnings in existing text too. Update strict decoders, refresh tool/schema descriptions and discard old results before interpretation. Missing new evidence is unknown. A client unable to enforce this policy must withhold promotion |
| Recovery | Test interruptions and rollback on isolated copies. Restore only a verified compatible image/data pair enforcing the safeguards or stay isolated. Prior exports and unverifiable originals require operator inventory. No silent relabeling, in-place repair of suspect evidence or automatic reactivation |

**Acceptance.** TAIL compares direct arithmetic, fresh and stale caches, rebuild, summary, grading, pagination and both transports against §2. PGX verifies §1 and §3 through panel/detail, both decks, legacy storage and cursors. GUIDE synchronizes descriptions including `RiskFactor`, warnings and prompt guidance. Change one shared support threshold and one PGx provenance rule independently to expose duplicate decisions. Each reviewer must derive expected results before inspecting outputs.

**CASES and claim holds.** Keep the 24-record to 25-row normalization control scoped to its one interval. Separate normalization, catalog identity, interpretation and promotion. Before inspecting independent labels lock lineage, licensing, redistribution and evaluation rights, hashes, adjudication, tolerances, denominators, minimum counts and subgroup floors. Require separately sourced catalog and truth. Reject reused ancestry, missing provenance, altered hashes, empty strata and known mismatches. Include discordant annotations, sparse assays, multiple assay types and populations, high-weight and signed controls, disagreements and abstentions by reason. Report abstentions against all eligible cases and correctness among answered cases separately. Synthetic checks demonstrate software behavior only. Without approved material and adequate counts hold accuracy, sensitivity, abstention performance and generalization for each unmeasured stratum with the evidence custodian.
