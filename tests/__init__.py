import os

# Usage logging is on by default (usage-logging.spec.md); keep the test suite from
# writing events to the real data/usage.jsonl as a side effect. Applies when tests run
# as a package (`python -m unittest tests.test_x`, pytest); `unittest discover -s tests`
# imports modules top-level and skips this, so CI sets the same env on the test step.
# setdefault so test_usage can still override per-test and a developer can force it on.
os.environ.setdefault("GENOSCOPE_USAGE_LOG", "off")

# Keep a real data/prs_performance.db (PGS Catalog evaluations) from changing PRS caveats and
# grades in unrelated tests; tests that need performance data point this at their own fixture.
os.environ.setdefault("PRS_PERF_DB", "/nonexistent-prs-perf/prs_performance.db")


def stamp_coverage(db, source="provided"):
    """Mark a synthetic track as a completed coverage import."""
    db.execute("CREATE TABLE IF NOT EXISTS callable_regions_meta "
               "(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
    db.execute("INSERT OR REPLACE INTO callable_regions_meta VALUES ('source', ?), "
               "('revision', lower(hex(randomblob(16))))", (source,))
