"""Run from the repository root with python -m tests.check_candidate.

Run the controls first, then each fault in a new interpreter. Only the temporary
copy of tracked files is edited. Each fault must trigger its designated result assertion.
"""

import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
import traceback
import unittest
from pathlib import Path


# Path, original code, replacement, test ID, expected assertion. Review both
# source anchors when refactoring. A missing match must invalidate the trial.
FAULTS = [
    ("mcp_server/call_quality.py", "len(winners) == 1", "winners",
     "tests.test_review_clinical.ClinicalRegressionTests.test_clinical_conflicts_resolve_only_with_a_clear_winner",
     'self.assertEqual(out.total_matches, int(expected == "1/1"))'),
    ("mcp_server/call_quality.py", 'max(row["gq"] for row in rows)',
     'max(row["gq"] for row in rows[:2])',
     "tests.test_review_clinical.ClinicalRegressionTests.test_three_conflicting_calls_in_every_order",
     'self.assertEqual(pgx.site.call, "conflicting")'),
    ("mcp_server/call_quality.py", "return [row for row in placeholders if _quality(row) not in qualities]",
     "return []",
     "tests.test_review_clinical.ClinicalRegressionTests.test_placeholder_requires_matching_quality_to_be_a_split_sibling",
     'self.assertEqual("Conflicting calls at 1 catalog site" in notes, expected != "split")'),
    ("mcp_server/frequencies.py", "_band_case(c) for c in cols",
     '_band_case(f"COALESCE({c},0)") for c in cols',
     "tests.test_allele_frequencies.GenomeSummaryTests.test_missing_population_rate_preserves_global_frequency_and_invalidates_v2",
     'self.assertEqual((overall.common, eur.common, eur.very_rare), (1, 0, 0))'),
    ("mcp_server/findings.py", "(string.whitespace, _ld_population(population))",
     '(string.whitespace, "EUR")',
     "tests.test_review_evidence.EvidenceReview.test_missing_ld_map_leaves_findings_ungrouped_with_warning",
     'self.assertEqual(page.total_matches, 3)'),
    ("mcp_server/finding_evidence.py", "if retracted and not include_retracted:",
     "if False:",
     "tests.test_review_evidence.EvidenceReview.test_retractions_remain_visible_with_a_null_tier",
     'self.assertEqual(clean.retracted_excluded, 2)'),
    ("mcp_server/discovery_ranking.py", "min(members, key=lambda c: genotype_key(lens, c))",
     "max(members, key=lambda c: c.magnitude or 0.0)",
     "tests.test_discover.DiscoverGenotypeTests.test_clump_lead_is_the_lenses_best_not_highest_magnitude",
     'self.assertIn("rs201", ids)'),
    ("mcp_server/lineage.py", "if not any(tree.weights.get(t, 0) > 0 for t in E & profile):",
     "if not profile:",
     "tests.test_lineage.MaternalTests.test_unweighted_mutation_alone_cannot_name_the_reference_lineage",
     'self.assertFalse(out.available)'),
    ("mcp_server/findings.py", "if not n_candidates and (rsid or gene or chrom):",
     "if not n_candidates:",
     "tests.test_discover.CarriedGenotypesRegressionTests.test_genosets_qualify_independently_of_single_site_candidates",
     'self.assertEqual([f.id for f in out.findings], ["gs4"])'),
    ("build_prs_precomputed.py", "                    config.require_genome_schema(gn)",
     "                    pass",
     "tests.test_review_prs.PrsRegressionTests.test_fresh_score_cannot_bypass_upload_schema_check",
     'self.assertEqual(result, 1)'),
    ("mcp_server/publication.py", "require_genome_schema(db)\n                require_storage_build(db, direct=self.state == \"direct\")",
     """if not db.execute("SELECT 1 FROM sqlite_master WHERE name='prs_precomputed'").fetchone():"""
     "\n                    require_genome_schema(db)\n                require_storage_build(db, direct=self.state == \"direct\")",
     "tests.test_review_prs.PrsRegressionTests.test_polygenic_scores_rejects_incompatible_genome_with_fresh_cache",
     'self.assertIsInstance(after, ErrorOut)'),
    ("mcp_server/publication.py", "        require_storage_build(db)\n        stamp, pid, bound_job = _identity(db)",
     "        stamp, pid, bound_job = _identity(db)",
     "tests.test_active_publication.ActivePublicationTests.test_bad_build_rejected_before_publication_or_legacy_adoption",
     'self.assertEqual(path.read_bytes(), before)'),
    ('annotate_vcf.sh', '-m -any -c e',
     '-m -any -c w',
     'tests.test_reference_bundle.ReferenceBundleTests.test_pass_reference_mismatch_keeps_prior_publication',
     'self.assertEqual(status["state"], "error")'),
    ('mcp_server/app.py', 'Recommend confirming health or medication decisions with a qualified clinician ',
     'Do not confirm health or medication decisions with a qualified clinician ',
     'tests.test_steering_text.HostGuidanceTests.test_prompts_work_without_initialize',
     'self.assertIn(phrase, _norm(text), where)'),
    ('mcp_server/scoring.py', 'if status == "homozygous_reference":',
     'if status in (None, "homozygous_reference"):',
     'tests.test_decisions.ScoreTests.test_missing_site_is_never_an_observation_even_in_a_variant_only_genome',
     'self.assertEqual(score.counts.used, 0)'),
    ('annotate_vcf.sh', '                $3 = "."',
     '',
     'tests.test_reference_bundle.ReferenceBundleTests.test_wrong_site_submitted_id_cannot_be_a_public_match',
     'self.assertEqual(getattr(result, "error_type", None), "not_found")'),
    ('mcp_server/prs_store.py', ' or tag != revision',
     '',
     'tests.test_prs_store.PrsPrecomputeFreshnessTests.test_completion_and_every_row_are_validated_even_for_a_single_score_query',
     'self.assertFalse(prs_store.precompute_fresh(self.genome, self.catalog))'),
    ('mcp_server/pagination.py', 'sources.catalogs, sources.revision,',
     'sources.catalogs, None,',
     'tests.test_pagination.PageRefreshTests.test_new_revision_invalidates_identical_scores',
     'self.assertEqual(getattr(replay, "error_type", None), "invalid_continuation")'),
]

PUBLICATION = [
    "tests.test_review_ingest.IngestReview.test_summary_cannot_mix_genomes_during_publication",
    "tests.test_review_ingest.IngestReview.test_restart_keeps_an_interrupted_upload_visible_but_never_publishes_it",
    "tests.test_review_ingest.IngestReview.test_publication_is_visible_before_a_wal_checkpoint",
]


class TrialResult(unittest.TextTestResult):
    """Record where assertions failed, including those inside subtests."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.assertions = []

    def _record(self, test, err):
        frames = traceback.extract_tb(err[2])
        self.assertions.append((test.id(), str(err[1]), frames))

    def addFailure(self, test, err):
        self._record(test, err)
        super().addFailure(test, err)

    def addSubTest(self, test, subtest, err):
        if err and issubclass(err[0], test.failureException):
            self._record(subtest, err)
        super().addSubTest(test, subtest, err)


def run_tests(fault=None, assertion=None):
    if fault:
        names = [fault]
    else:
        names = PUBLICATION + [test for _, _, _, test, _ in FAULTS]
        random.Random(os.environ["PYTHONHASHSEED"]).shuffle(names)
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    # Keep expected failures out of the CI error log.
    report = io.StringIO() if fault else sys.stderr
    result = unittest.TextTestRunner(stream=report, verbosity=2, resultclass=TrialResult).run(suite)
    if (result.testsRun != len(names) or result.errors or result.skipped
            or result.expectedFailures or result.unexpectedSuccesses):
        if fault:
            print(report.getvalue(), file=sys.stderr)
        raise SystemExit("Candidate check did not run cleanly")
    if fault:
        if not result.failures:
            raise SystemExit(f"Fault survived: {fault}")
        method = fault.rsplit(".", 1)[-1]
        detected = None
        for case, difference, frames in result.assertions:
            lines = [frame.line for frame in frames if frame.name == method]
            if not lines:  # A fixture failed, possibly alongside the expected failure.
                print(report.getvalue(), file=sys.stderr)
                raise SystemExit(f"Failure outside {fault}")
            if assertion in lines and detected is None:
                detected = f"Caught by {case}: {difference}"
        if detected is None:
            print(report.getvalue(), file=sys.stderr)
            raise SystemExit(f"Wrong failure in {fault}, expected {assertion}")
        print(detected, flush=True)
    elif not result.wasSuccessful():
        raise SystemExit("Clean controls failed")


def check_candidate(root):
    # Include the runner itself even when trying it before its first commit.
    files = subprocess.check_output(["git", "ls-files", "-z"]).decode().split("\0")
    for name in set(files[:-1]) | {"tests/check_candidate.py"}:
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(name, target)

    def run(*args):
        subprocess.run([sys.executable, "-B", "-m", "tests.check_candidate", *args],
                       cwd=root, check=True, timeout=180)

    if not FAULTS:
        raise SystemExit("No candidate faults defined")
    run("controls")
    for name, old, new, test, assertion in FAULTS:
        path = root / name
        original = path.read_text()
        if original.count(old) != 1:
            raise SystemExit(f"Update fault in {name}: {old!r} must match exactly once")
        print(f"{name}: {old.strip()} -> {new.strip()}", flush=True)
        path.write_text(original.replace(old, new))
        run(test, assertion)
        path.write_text(original)
    print(f"Detected all {len(FAULTS)} deliberate faults.")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        os.environ["GENOSCOPE_USAGE_LOG"] = "off"
        seed = os.environ.setdefault("PYTHONHASHSEED", "37")
        print(f"PYTHONHASHSEED={seed}", flush=True)
        with tempfile.TemporaryDirectory() as directory:
            check_candidate(Path(directory))
    elif sys.argv[1:] == ["controls"]:
        run_tests()
    else:
        run_tests(*sys.argv[1:])
