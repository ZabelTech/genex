# Five engineering decisions and their offline checks

The follow-on uses `381e361` as its implementation baseline. The earlier
release candidate was `f5965a1`. The transient SQLite read repair and its
four-million-variant functional check belong to `cdfed35`. No timing on
either revision qualifies subsequent scoring or pagination changes.

Run the examples from the checkout root using the Python 3.12 environment
and native programs in [the test guide](../tests/README.md). Each example
uses synthetic data. On Linux, prefix the commands with `tests/offline.sh`
for loopback-only execution.

## 1. Reproduce a score and decide whether to show a direction

```sh
python -m unittest -v tests.test_rank_contract tests.test_api_upgrades.BestPerTraitTests
```

In the repeated-panel fixture a displayed 95.0 corresponds to a full-panel
94.9. The detail keeps its displayed percentile. The extreme headline
requires both ranks to support the tail. Two equally supported scores on
opposite tails retain their details and withhold the trait direction. The
same-tail control keeps five distinct trait winners. Renaming a score must
preserve these decisions. Model digests, ordered panel membership, per-member
bounds and scoring version 5 bind the result to its inputs. For a small fully
observed panel the builder records an explicit completion flag. A bare array
can supply a displayed percentile, but its length cannot establish an
extreme direction. Changing a model requires rebuilding its panel.

The numerical pilot compares exact binary products with a rational reference
using one synthetic model. Integer accumulators add memory and processing
per member. Production's binary64 partial sums can still misrank long ties.
Choosing or shipping a replacement needs matched cost and correctness
results. Keep the prior complete catalog and its compatible reader together
for rollback. [Scoring contract](../specs/implemented/prs-scoring.spec.md)

The pilot controller can be checked without measuring either implementation.
For a future reserved measurement window its CLI accepts `--baseline`,
`--candidate`, `--scratch`, `--cases`, `--pairs` and `--workers`. The
`dyadic600` case has an exactly representable weight. The decimal and signed
cases challenge numerical agreement. A mismatched raw score, absolute sum,
lattice or rank invalidates the block.

```sh
python -m unittest -v tests.test_rank_contract.RankPilotRunnerTests
```

## 2. Finish a query when evidence changes

```sh
python -m unittest -v tests.test_page_contract tests.test_publication_sessions.SessionTransportTests
```

The GWAS fixture changes the sensitivity of a finding while preserving its
ID and ordering. Comparing IDs alone missed it. Replaying a continuation
that used that mirror now asks for a restart. The independent fun query
returns the same rows and evidence. The 27 scheduled source changes allow
either a coherent page or a restart. Tied annotations keep their multiplicity
and citations. A genotype-specific keyword selects the matching carried
annotation. Shared page prose selects all carried siblings of that rsID.
The transport controls check JSON types, order and the full
displayed and structured payload. To challenge the contract, change the
GWAS trait under the same ID in a disposable copy and repeat the two lens
checks. A mixed page or an invalidated unrelated query blocks promotion.

## 3. Retry removal and rehearse a restore

```sh
python -m unittest -v tests.test_removal_contract tests.test_migration
```

A busy upload refuses cleanup and retains the files and active selection.
Once the synthetic worker finishes, cleanup removes both jobs and an
immediate empty retry removes zero. Nine separate model tests cover changed
membership, lost replies and deletion history across repeated restores.
Withdrawing an upload and retaining it can leave an identical old backup.
The backup alone cannot distinguish the two histories.

The operator retained the public cleanup API and storage layout. Exact
confirmation and a separately durable deletion history are outside this
implementation. The simple retry has no intervening arrival. The state model
cannot establish that a delayed retry is safe on the running service.
Restore drills require the approved dependency kit, immutable candidate
image and three predecessor images. Keep unverifiable restored data offline.
[Offline rehearsal and rollback](../DEPLOY.md#collect-offline-drill-and-measurement-receipts)

## 4. Decide which proposed tests to keep

```sh
PYTHONPATH="$PWD/tests/isolated:$PWD" python -m unittest -v tests.test_engineering_changes tests.test_refresh_destination
```

The startup proposal missed a refresh sent to a valid neighboring upload.
The retained test checks the actual destination and the unchanged neighbor.
For dosage, an additional comma assertion and the existing tests account for
all the proposal's detections. Preserve the submitted patch and the failed
controls as evidence. Run the separate baseline replay before attributing a
detection to any proposal. [Replay commands, denominators and limitations](engineering-changes.md)

## 5. Verify the work before comparing its cost

```sh
python -m unittest -v tests.test_scale_gate.ScaleGateTests tests.test_allele_frequencies.GenomeSummaryTests
```

The lightweight fixture contains 66 requests. Its durations have median
33.5 in the fixture's units. Removing a slow request makes the sample look
faster and the checker rejects it. A full-size run must also witness a
first-ready request distinct from the warm request. A concurrent frequency
update exercises a separate rule: counts and their source must come from the
same SQLite snapshot. A transaction enforces that rule without introducing a
new aggregation algorithm.

The matched drivers now build references with each revision's own importer,
preserve the typed result of every request and independently verify the
complete synthetic genome and summary. The release checker also validates
supplemental records for additional comparisons and repeated restores.
Exercise the report and database checks with small fixtures:

```sh
python -m unittest -v tests.test_read_cost tests.test_prs_scale tests.test_release
```

The original PROFILE includes 100 completed trials on their original
revisions. Its incomplete fragmented block exposed the read error. The
repair passed 368 concurrent lookup cycles on the four-million-variant
fixture and recovered the stored scores after restart. The existing series
on the repair revision can produce diagnostic data. Blocks sharing the host
with functional verification cannot establish exclusive-host performance.
Matched comparisons on the untuned and final builds, the 19 prior regressions
and the release decision remain open. Accept a change to the hot paths only
after a matched improvement with all expected work and results accounted for.
[Performance protocol](../specs/plans/engineering-evidence.plan.md#resource-protocol)
