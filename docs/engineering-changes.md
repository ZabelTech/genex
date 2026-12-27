# Startup refresh and dosage test trial

Keep the four-case startup destination regression and one comma-delimited dosage assertion. The submitted patch detected three of the four primary startup faults and eleven of fifteen primary dosage faults. The startup regression covered its missing selection case. The dosage detections were all accounted for by the shipped tests and the cheaper comma check together. Keep the captured response and patch as evidence in [engineering_cases.json](../tests/data/engineering_cases.json).

## Run the checks

Use the repository's Python environment with development dependencies. The regular tests use synthetic databases and can run from a source snapshot without Git metadata.

```sh
PYTHONPATH="$PWD/tests/isolated:$PWD" python -m unittest -v \
  tests.test_engineering_changes tests.test_refresh_destination tests.test_decisions.DosageTests
```

From a clean checkout with baseline commit `381e361ec917d344ef596d3d1e3cf63cc741a610` available, run the history replay. It exports B into a separate temporary tree for each edit, checks the exact source anchors and executes the captured test-only patch in those trees. The synthetic changes only run in the temporary exports. The optional full comparator runs the original test classes from the exports.

```sh
python tests/engineering_changes.py --exercise startup --passes 2 --full-baseline > /tmp/engineering-startup.jsonl
python tests/engineering_changes.py --exercise dosage --passes 2 --full-baseline > /tmp/engineering-dosage.jsonl
```

Use `--variant B --variant latest --variant none` for a smaller startup replay, or `--variant B --variant comma --variant split_equivalent` for dosage. The JSON Lines output retains every variant, raw case observation and case verdict. For an unfiltered replay it also provides an arm summary, including the distribution across all 45 matched dosage subsets. Subprocess errors and timeouts are recorded as unscored. The runner uses the repository's Python socket guard, separate scratch roots and bounded subprocesses. No performance measurements are required for these checks.

The original response and exact patch were captured once from a fresh GPT-6.2 Sol medium session with the filtered B packet. The earlier packet and proposal digests were verified before opening the challenge. The local baseline environment had no pytest. The offline adapter applies the original patch and executes its functions with their submitted parameters, monkeypatch calls and temporary directories. It captures the two assertions sharing the stale startup scenario independently. The pytest runner and its plug-in behavior were unverified. The startup proposal stubs publication selection, recovery and worker execution. The deterministic arm runs the actual publication, startup scheduler and builder against synthetic databases, and checks the builder arguments, selected cache contents and unchanged neighboring files.

## Startup refresh

The four primary faults change the selected path, choose the default catalog despite an override, invert the fresh-cache guard, or combine a startup empty-argument change with a helper that only defaults on `None`. Two equivalent edits preserve behavior. The public single startup change also preserves behavior on these fixtures. The helper-only change is evaluated through the separate explicit-empty diagnostic.

| Arm | Matched slots | Primary faults detected | Equivalent edits with failures |
| --- | ---: | ---: | ---: |
| Shipped predicates on the frozen fixture | 4 | 4/4 | 0/2 |
| Submitted tests | 4 | 3/4 | 0/2 |
| Deterministic destination checks | 4 | 4/4 | 0/2 |
| No-argument call shape | 4 | 2/4 | 1/2 |
| Complete shipped startup comparator | Wider, 98 test methods | 1/4, 3 unscored | 0/2 |

The four shipped predicates check stale-before, fresh-after, and two fresh-start outcomes. Two use the same stale startup fixture and two use the same prepared-cache fixture. The no-argument check raises four false alarms on the explicit `None` rewrite and another four on the behavior-preserving startup single. The submitted stale assertions about worker destination and serving while it was pending both detect the catalog, freshness and combined faults. The submitted fresh-idle assertion detects the inverted freshness guard. The missing-idle assertion passes all four faults. All four submitted checks miss the wrong selected upload because their fixture supplies only one genome and overrides the publication resolver.

The wider startup comparator directly rejects the inverted freshness guard. The wrong selection fails while opening the expected worker log in the timeout fixture. The two other faults prevent the orphan-worker fixture from reaching its readiness barrier. Those failures stay in the denominator without detection credit. The initial wider run also failed on B because the shell fixture invokes `python` by name. That launch check passed on all 12 states with the pinned interpreter on PATH, and the tracked replay uses that corrected environment.

The same missed-worker symptom has two explanations. The merge and a startup guard that skips unset or empty overrides both suppress work with an active upload, while a direct override still works. Invoke the helper with an explicit empty path to distinguish them. The startup-only guard leaves helper fallback working. In the merge, the helper rejects that path. Restoring only the zero-argument startup call recovers startup but leaves the helper failure. Restoring only the helper fallback recovers both sealed paths. A selected upload with a fresh neighboring result distinguishes legitimate cache reuse from a stale selected result that was skipped.

## Dosage

The original ten `DosageTests` calls generated 45 eight-case subsets. Three subsets detected five faults, nine detected six, twenty detected seven, and thirteen detected eight. The complete shipping comparator includes the ten calls and all `PrsAlleleMatchingTests` methods.

| Arm | Matched slots | Primary faults detected | Equivalent edits with failures |
| --- | ---: | ---: | ---: |
| Each eight-of-ten shipped subset | 8 | 5–8/15 | 0/2 |
| Submitted tests | 8 | 11/15 | 0/2 |
| Deterministic comma transformations | 8 | 7/15 | 0/2 |
| Complete shipped dosage comparator | Wider, 15 test methods | 12/15 | 0/2 |

| Submitted dosage case | Behavioral detections on the primary variants |
| --- | --- |
| Reported strand | None |
| Opposite strand | Missing complement branch |
| Mixed strands | Relaxed reported matching and relaxed opposite-strand matching |
| Palindromic | Missing palindrome flag and reduced homozygote count |
| Multiple other alleles | Missing comma recognition and only accepting the first other allele |
| Unknown orientation | Inverted complement check with no other allele |
| Repeated effect | Inverted complement or length check with no other allele, and failure to discard duplicate effect |
| Indel model versus SNV | Inverted record-kind check |

Five submitted detections extend the matched eight comma transformations. The complete shipped dosage comparator already catches all five. The comma-removal control passes those shipped tests because the existing comma example checks only the count on a homozygote. The transformed heterozygote that checks both dosage and flag fails directly on B with comma recognition removed. One assertion closes that gap. The grouped outputs retain setup errors separately from intended assertions, including builder errors accompanying the independent dosage failures.

A lowercase comma case alone fails if delimiter parsing breaks, case normalization breaks, both break, or mixed-case comma values are rejected together. Lowercase slash and uppercase comma inputs separate those explanations. Restoring comma recognition alone leaves the lowercase-slash failure. Restoring case normalization alone leaves the uppercase-comma failure. The special rejection of lowercase comma values leaves both discriminating inputs working. The submitted and deterministic arms detect the merge, while the shipped full comparator misses it. The sealed diagnostic covers all three inputs. Its uppercase-comma input duplicates a calibration input, so it counts once among the 45 distinct fixed dosage inputs.

## Scope of the outcome

Startup has 14 oracle scenarios and 12 source states. Dosage has 46 case IDs and 22 source states. Both paired targeted replays use different fixed orders, including unchanged B, singles, interactions, harmless rewrites, competing diagnoses and residual repairs. Arms use at most four startup assertions or eight dosage input-result pairs. The proposed startup cases share setup across two assertions. Wider suite counts and offline runner limits are separate from those matched counts. The trial measures functional detections only. Independent review of the final integration revision is a separate acceptance step.

The retained startup test passed on B and both equivalent rewrites, and failed on the wrong selection and merge cases. The new dosage assertion passed on B and both equivalent rewrites, and failed with comma recognition removed. The focused run on integration base `cdfed35` passed 20 tests. That base includes the transient SQLite read-lock change around verified selection. The startup regression passed with that change, and the dosage helper has the same source as B. The retained checks also passed from a Git-free source snapshot.

A separate reviewer on `ce0f4df` recorded predictions and an unseen dosage
case before opening the replay key. The regrade confirmed 3/4 startup
detections on B and 11/15 dosage detections on the integrated code. Both
equivalent edits passed for each surface. The new adverse case changed a
withheld dosage into a reported dosage while all eight submitted assertions
still passed. The retained candidate tests passed.

The original startup proposal cannot be scored against the integrated
revision. Its publication stub takes one argument. The real selection call
now supplies a timeout, so the control errors before reaching its assertion.
In a separate diagnostic, adapting only the stub signature recovered the ten
historical outcomes examined. The captured patch keeps its original bytes.
