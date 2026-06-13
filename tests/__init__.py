import os

# Usage logging is on by default (usage-logging.spec.md); keep the test suite from
# writing events to the real data/usage.jsonl as a side effect. Applies when tests run
# as a package (`python -m unittest tests.test_x`, pytest); `unittest discover -s tests`
# imports modules top-level and skips this, so CI sets the same env on the test step.
# setdefault so test_usage can still override per-test and a developer can force it on.
os.environ.setdefault("GENOSCOPE_USAGE_LOG", "off")
