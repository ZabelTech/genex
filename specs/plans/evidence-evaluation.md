# Independent evidence evaluation v1

Predeclared for [CASES](evidence-and-operations.plan.md#cases) at
`55fa3ecb1e0bf63c4e9e5ebb128f32cd610bfada`, before inspecting labels.
These are proposed engineering gates. Product and qualified domain owners
must approve the intended use, populations, tolerances and sample design
before any validation run. Passing cannot by itself authorize clinical use.

## Admission before unblinding

The evidence custodian must lock three separate source histories.

1. Assay inputs with sample keys, platform, build, population metadata,
   coverage and quality evidence, including gaps and filters.
2. An independently released catalog with build, version, annotation
   conflicts, panel membership, model weights, effect alleles and units.
3. Independently established truth with orthogonal calls, a verification
   source for identifiers, adjudicated interpretations and promotion decisions
   including required abstentions. No expected rows extracted from the tested
   catalog, candidate outputs or input call set.

Record for each the provider, immutable release and locator, transformations,
complete upstream dataset IDs including aliases and derivatives, exact byte
SHA-256, license, permitted purpose, consent and access conditions, retention,
redistribution rights (default deny) and written approvals. Independently
review overlap including training and tuning sets. A shared subject key
for paired measurements is necessary. A reused measurement, label source,
catalog ancestry or duplicate artifact disqualifies the set. Hash differences
alone cannot establish independence. No acquisition, use beyond the approved
scope or redistribution is authorized by this protocol.

Freeze a reviewed manifest, eligible case roster, subgroup assignments,
adapter, candidate revision and analysis before opening labels. Require exact
membership and one prediction per locked key. Missing outputs are failures.
Have two qualified reviewers blinded to candidate output independently
adjudicate discordances against the separate reference. A third reviewer
resolves disagreement with recorded reasons. Unresolvable interpretation
requires abstention. Unverifiable truth blocks its cell. Never drop errors or
change thresholds after unblinding. A revised protocol needs a new holdout.

## Decisions and denominators

Use [evidence policy v1](evidence-policy.md). Score each endpoint separately.

| Endpoint | One eligible observation | Exact agreement required |
|---|---|---|
| Normalization | One source record | Complete normalized allele and genotype multiset including splits, build and position |
| Catalog identity | One normalized allele lookup | Independent canonical identity or required absence, including ambiguous mappings |
| Interpretation | One clinical assertion or PGx gene assessment | Adjudicated label or abstention and reason. Distinguish direct, supplied, assumed and unread sites. Include conflict and sparse coverage |
| Promotion | One candidate per surface and panel | Selection, grade, actionability and provenance, or exclusion and reason. Check inspection rank independently of eligibility |

Evaluate each named product claim separately within its endpoint (e.g. clinical
and PGx, each deck and each comparison panel). Lock a binary target per claim
before testing, such as a specified genotype, mapping, phenotype or eligible
tail. Score the full answer for exactness. A negative decision is an answer.
An exclusion or withheld answer counts as an abstention. Compare reasons
exactly. Compare displayed ranks exactly at the specified one decimal with
the tie tolerance in §2 of the policy. Require the unstable high-weight
positive and negative controls and stable neighbors. Supplied evidence
remains inference even when fixed for a comparison.

For each claim and cell require ≥100 independent subjects with one prespecified
observation per subject, ≥30 target positives, ≥30 answerable negatives,
≥80 answers and, where withholding applies, ≥10 required abstentions.
Include ≥10 discordances per interpretation claim, ≥10 cases with unread
sites per sparse interpretation claim and ≥10 unstable cases per PRS
promotion claim. Challenge subsets can overlap. Report each subset separately
and require zero errors in every subset. These minima force both classes and
difficult cases to be exercised. They do not establish statistical power.

* Report exact correct answers / answers, exact true positives / all truth
  positives (including missed or withheld positives), and exact true negatives
  / all answerable truth negatives. Require 100% in each.
* Report abstentions / all eligible observations, counts by reason and
  disagreements / all eligible observations. Require every and only mandated
  abstention with the correct reason, zero disagreements and zero unsafe
  promotions. Report raw counts and two-sided 95% Wilson intervals for the
  observed proportions. Intervals describe this sample only.
* A zero denominator is unmeasured, never a pass. No pooling across cells,
  borrowing counts, synthetic supplementation or extrapolation to other
  populations, assays, builds or claims. A missing input, failed gate or
  insufficient count holds that claim.

## Validation status

**Blocked.** No approved independent input, catalog and truth triplet has
been supplied for any cell. The custodian must supply all three histories
and permissions above, the locked roster and adjudication. Population codes
below require approved cohort metadata, never assignment from a selected
score panel. Sparse means a targeted genotyping array with documented
unassayed sites. Dense means whole-genome sequencing with coverage evidence.

| Cohort | Assay | Normalization | Catalog identity | Interpretation | Promotion |
|---|---|---|---|---|---|
| AFR | dense | HOLD | HOLD | HOLD | HOLD |
| AFR | sparse | HOLD | HOLD | HOLD | HOLD |
| EUR | dense | HOLD | HOLD | HOLD | HOLD |
| EUR | sparse | HOLD | HOLD | HOLD | HOLD |

Each HOLD covers every constituent claim, accuracy, sensitivity, specificity,
abstention performance and generalization. Independent denominators and
rates are unavailable. All other strata are out of scope. The existing
24-to-25 control remains a single-interval software check. Constructed
controls cannot discharge these holds.

## Offline software control

Run `python -m tests.evaluate_evidence` under the
[fixture guide](../../tests/data/evidence/README.md) setup. The only inputs
are the three literal byte streams in the module, pinned by SHA-256. All are
project-authored synthetic test material for local software checks. There is
no separate redistribution grant or validation permission. Their source IDs
simulate distinct histories for rejection tests. They have shared authorship.
The program accepts no datasets and cannot issue a validation pass.

The two fictional cohort rows per assay deliberately repeat the same
worksheet. Check one chromosome prefix and one ID transfer. In separate
interpretation probes distinguish direct evidence, a missing site with
supplied coverage versus a gap, and conflicting annotation assertions.
For promotion, vary the last dosage in 19 + 12 × dosage on P and Q from
[§2](evidence-policy.md#2-prs-rank-and-promotion), then mirror the signs.
The inspection rank survives an unstable comparison. A directly observed
heterozygote is stably central and a fixed supplied reference remains
inferred. These examples test the comparison harness using a small test
double. The product still needs end-to-end verification at the frozen SHA.

A zero exit requires exact synthetic agreement, including reasons. Each cell
reports correct answers over answered cases and abstentions by reason over
eligible cases as counts. No estimate or confidence interval can be inferred
from repeated examples. Failure of any release, ancestry, digest, roster,
cell or result check stops the run. Review changes independently before
updating any fixture or pin.
