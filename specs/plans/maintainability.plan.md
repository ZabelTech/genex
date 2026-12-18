# Maintainability plan

**Goal** — a contributor can locate a rule, change it in one place and
run a small test that fails for the right reason. Start at the
[shared rollout](engineering-roadmap.md). The [architecture plan](architecture.plan.md)
owns production module moves. This plan owns contributor checks, test
coupling and the readability of the upload worker.

## M1 Focused verification

At [3ea682c](https://github.com/ZabelTech/genex/commit/3ea682c2bd320eaec36d55407b8de90c100b18fe)
the complete run covers 1,794 cases. A contributor editing one rule should
know which cases to run first. Extend [the runner guide](../../tests/README.md)
with this table. Update the starting points in the commit that moves a rule.
Use a clean checkout with synthetic data for focused runs. Run each group
as `python -m unittest -v` followed by its module names. The counts come
from separate copies of the tracked baseline files.

| Change | Starting points | Focused modules | Passed |
|---|---|---|---:|
| Resolving contradictory observations | `call_quality.py`, clinical and PGx callers | `tests.test_decisions` `tests.test_review_clinical` | 35 |
| Loci and coverage provenance | `loci.py`, `coverage.py`, both coverage builders | `tests.test_locus_decisions` `tests.test_coverage_decisions` | 13 |
| PRS scoring or cache validity | PRS builders, refresh, score reader | `tests.test_review_prs` `tests.test_independent_evidence` | 35 |
| Summary reads or pagination | Summary, response cap, resource handlers | `tests.test_summary_hooks` `tests.test_api_upgrades` | 158 |
| Upload state or startup | `webapp.py`, `config.upload_publication` | `tests.test_review_ingest` `tests.test_publication_decisions` `tests.test_prepare_catalogs` | 52 |
| Public MCP surface | `server.py`, resource and tool registrations | `tests.test_service_auth` `tests.test_steering_text` | 53 |

- [ ] Include a copyable example, such as
  `python -m unittest -v tests.test_decisions tests.test_review_clinical`.
  The bare upload functions still require the separate process launched
  by `python -m tests.run_suite`. The real restart tests need Docker and
  committed files. Keep the existing inventory review and skip checks.
- [ ] For changes to interpretation or availability, record the old failure,
  the input that exposes it and the expected public result in the regression.
  For pure moves, compare before and after results on the same fixtures.

**Pass when** every listed group collects cases and passes from the documented
environment. A new required case must fail the inventory check until its ID
has been reviewed.

## M2 · Introduce lint and type checks incrementally

The repository has no checked-in lint or static typing configuration. None
of the 12 top-level functions in `call_quality.py`, `coverage.py` and
`loci.py` annotate every parameter and return value. These small modules
are a practical first target.

- [ ] Add a development requirements file with pinned Ruff and mypy releases
  for Python 3.12. Move the existing coverage pin there from the
  [setup action](../../.github/actions/setup-tests/action.yml). Keep the
  same version in CI and in the local instructions. Record the initial
  diagnostics. Start with undefined names, use before assignment, duplicate
  definitions and unused imports.
  Keep deliberate registration imports in [server.py](../../mcp_server/server.py)
  and narrow any suppression to its actual line and rule.
- [ ] Check the three modules above first. Annotate inputs, returns and
  callbacks at the boundaries. Test both mapping and SQLite row access where
  the callers use both. Keep missing quality distinct from zero and a
  missing call distinct from a reference call. Use a small structural type
  only where consumers genuinely share an interface.
- [ ] Put the pilot paths and rules in versioned configuration. Require
  typed definitions and check function bodies on those paths. Keep the
  checked list explicit so a missing file cannot silently reduce scope.
  Add one documented command for both checks and invoke that command
  from the required [push and PR job](../../.github/workflows/tests.yml).
  Install tools during setup, run the checks offline. Keep the lint and
  type tools out of the application dependencies.
- [ ] Extend the checked modules to each new shared module as it lands.
  Adopt the upload phase and job record types in M3. Keep unrelated legacy
  diagnostics visible separately. Avoid mass reformatting, module-wide
  type ignores and blanket `Any` annotations.

**Pass when** the selected modules have no diagnostics. In a disposable
copy introduce an undefined identifier and separately return a string for
the winning row index. Verify the expected lint and type diagnostics
respectively and restore both inputs. Confirm SDK registration still works.

## M3 · Make the worker readable without changing publication

[The worker](../../webapp.py) handles validation, annotation subprocesses,
SQLite import, coverage, enrichment and publication in one 197-line body.
The [catalog wiring test](../../tests/test_prepare_catalogs.py) checks call
order by searching source strings. Replace that test before moving calls.

- [ ] Use the synthetic job setup from [the ingest regressions](../../tests/test_review_ingest.py).
  Record actual calls to the step runner and publication point. Assert catalog
  preparation before dependent work, allele frequencies before summary,
  and exactly one publication after all mandatory phases succeed. Reverse
  two calls in a disposable copy to prove the test catches the error.
- [ ] Introduce typed records for submitted, running and terminal jobs.
  Keep the lock and executor in one place. Preserve field omission in
  recovered jobs, the distinction between an unknown job and a failed job,
  and all existing response keys and labels.
- [ ] Split the body into input checks, supervised annotation, SQLite plus
  coverage, and optional enrichment. Leave the final publication decision
  visible in the coordinator. Keep subprocess group termination and pipe
  cleanup together. Keep the pre-publication barrier exercised by Docker.
- [ ] Define worker phase names and display order once. Of 11 possible
  outcomes, `allele_freq` and `genome_summary` have no stepper row.
  Preserve all nine visible rows and the existing status values.
  Test the projection independently against [the image probe](../../tests/image_service.py)
  and the full outcomes in [the scale probe](../../tests/check_scale.py).
  Keep the live `phase` field distinct from its `phases` display rows.
  A recovered job may have no timing rows. Update the six-row descriptions in
  [the UI spec](../userinterface.spec.md) and [the backend spec](../userbackend.spec.md).
- [ ] The scale probe runs one harness against both Git archives. Preserve
  `webapp._get`, `_job_dir`, `_publication` and `_result_db` or adapt the
  harness to both revisions before moving them. Verify the Docker pause still intercepts the live
  publication call. Do not copy production phase definitions into either
  set of expected results.

| Injected condition | Required observation |
|---|---|
| Cancel during upload or fail validation | Existing cleanup and error behavior, no publication |
| Annotation subprocess hangs | Process group and output pipe released, previous genome remains current |
| Supplied coverage fails or estimator fails | No new publication |
| Estimator has neither usable depth nor filtered calls to mask | Allowed skip, keep coverage provenance accurate |
| Optional catalog, PRS, frequency, summary or literature step fails | Record the outcome and retain the existing fallback and publication policy |
| Restart while B is pending | UI may recover B as interrupted, MCP still reads A |

**Pass when** the focused upload groups, both required runners, Docker
scenarios and `python -m tests.check_scale --variants 2200` pass. The
rehearsal needs both the reference commit and candidate in Git history.
Preserve existing `/current`, `/status/{job_id}`, download and cleanup behavior.

## M4 · Reduce dependence on implementation details

- [ ] Start this work during A1 and continue through A4. Update tests in the
  same change as the production move. Keep existing test IDs when practical.
  Point pure calculation tests at the functions they exercise. Keep
  public behavior tests using typed responses and independently specified
  expected values. Test cache invalidation through the builder and public
  reader. Keep direct tests of arithmetic, race barriers and injected faults
  where the internal distinction is the point of the test.
- [ ] Start with the PRS and summary test families. Consolidate only identical
  synthetic setup. Preserve fixtures that deliberately omit a column, use
  a previous format or supply conflicting calls. Keep the independent
  worksheet and corpus separate from helpers that compute the answers.
- [ ] Check patch targets at the consumer, including version constants,
  cached panels and the image pause. Assert every critical patch actually
  fired. For example, [the PRS regressions](../../tests/test_review_prs.py)
  patch the builder's bound scoring function to swap files during scoring.
  If that function becomes a module lookup, retarget the patch and verify
  the swap happened before asserting that the write was rejected. Remove
  obsolete import aliases with their final use.

**Finish when** every new shared operation has a documented owner and a
focused test, no moved private name remains a test dependency through
`tools.py`, and the ordered and shuffled runs agree on the reviewed IDs.
Record the checked module list, diagnostics, test results and any retained
internal hooks with reasons.
