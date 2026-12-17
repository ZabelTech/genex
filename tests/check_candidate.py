"""Run from the repository root with python -m tests.check_candidate.

Run the controls first, then each fault in a new interpreter. Only the temporary
copy of tracked files is edited. Only assertion failures count as detections.
"""

import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


# Each replacement must match exactly once. Update it alongside a refactor.
FAULTS = [
    ("mcp_server/call_quality.py", "len(winners) == 1", "winners",
     "tests.test_review_clinical.ClinicalRegressionTests.test_clinical_conflicts_resolve_only_with_a_clear_winner"),
    ("mcp_server/call_quality.py", 'max(row["gq"] for row in rows)',
     'max(row["gq"] for row in rows[:2])',
     "tests.test_review_clinical.ClinicalRegressionTests.test_three_conflicting_calls_in_every_order"),
    ("mcp_server/call_quality.py", "return [row for row in placeholders if _quality(row) not in qualities]",
     "return []",
     "tests.test_review_clinical.ClinicalRegressionTests.test_placeholder_requires_matching_quality_to_be_a_split_sibling"),
    ("mcp_server/frequencies.py", "_band_case(c) for c in cols",
     '_band_case(f"COALESCE({c},0)") for c in cols',
     "tests.test_allele_frequencies.GenomeSummaryTests.test_missing_population_rate_preserves_global_frequency_and_invalidates_v2"),
    ("mcp_server/tools.py", "(string.whitespace, _ld_population(population))",
     '(string.whitespace, "EUR")',
     "tests.test_review_evidence.EvidenceReview.test_missing_ld_map_leaves_findings_ungrouped_with_warning"),
    ("mcp_server/lineage.py", "if not any(tree.weights.get(t, 0) > 0 for t in E & profile):",
     "if not profile:",
     "tests.test_lineage.MaternalTests.test_unweighted_mutation_alone_cannot_name_the_reference_lineage"),
    ("mcp_server/tools.py", "if not n_candidates and (rsid or gene or chrom):",
     "if not n_candidates:",
     "tests.test_discover.CarriedGenotypesRegressionTests.test_genosets_qualify_independently_of_single_site_candidates"),
    ("build_prs_precomputed.py", "                config.require_genome_schema(gn)",
     "                pass",
     "tests.test_review_prs.PrsRegressionTests.test_fresh_score_cannot_bypass_upload_schema_check"),
    ("mcp_server/config.py", "require_genome_schema(conn)",
     """if not conn.execute("SELECT 1 FROM sqlite_master WHERE name='prs_precomputed'").fetchone():"""
     "\n                require_genome_schema(conn)",
     "tests.test_review_prs.PrsRegressionTests.test_polygenic_scores_rejects_incompatible_genome_with_fresh_cache"),
]

PUBLICATION = [
    "tests.test_review_ingest.IngestReview.test_summary_cannot_mix_genomes_during_publication",
    "tests.test_review_ingest.IngestReview.test_restart_keeps_an_interrupted_upload_visible_but_never_publishes_it",
    "tests.test_review_ingest.IngestReview.test_publication_is_visible_before_a_wal_checkpoint",
]


def run_tests(fault=None):
    if fault:
        names = [fault]
    else:
        names = PUBLICATION + [test for _, _, _, test in FAULTS]
        random.Random(os.environ["PYTHONHASHSEED"]).shuffle(names)
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    # Keep expected failures out of the CI error log. Show the difference
    # for the first failing assertion and the full report on unexpected errors.
    report = io.StringIO() if fault else sys.stderr
    result = unittest.TextTestRunner(stream=report, verbosity=2).run(suite)
    if (result.testsRun != len(names) or result.errors or result.skipped
            or result.expectedFailures or result.unexpectedSuccesses):
        if fault:
            print(report.getvalue(), file=sys.stderr)
        raise SystemExit("Candidate check did not run cleanly")
    if fault:
        if not result.failures:
            raise SystemExit(f"Fault survived: {fault}")
        case, trace = result.failures[0]
        difference = trace.split("AssertionError: ")[-1].splitlines()[0]
        print(f"Caught by {case.id()}: {difference}", flush=True)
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
    for name, old, new, test in FAULTS:
        path = root / name
        original = path.read_text()
        if original.count(old) != 1:
            raise SystemExit(f"Update fault in {name}: {old!r} must match exactly once")
        print(f"{name}: {old.strip()} -> {new.strip()}", flush=True)
        path.write_text(original.replace(old, new))
        run(test)
        path.write_text(original)
    print(f"Detected all {len(FAULTS)} deliberate faults.")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        os.environ["GENOSCOPE_USAGE_LOG"] = "off"
        seed = os.environ.setdefault("PYTHONHASHSEED", "37")
        print(f"PYTHONHASHSEED={seed}", flush=True)
        with tempfile.TemporaryDirectory() as directory:
            check_candidate(Path(directory))
    else:
        run_tests(None if sys.argv[1] == "controls" else sys.argv[1])
