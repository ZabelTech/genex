"""The /health endpoint must expose the git commit SHA the running build was
deployed from. The container ships with no .git (excluded via .dockerignore), so
the SHA is baked in at build time as the GIT_COMMIT_SHA env var and read at
runtime — /health is how an operator confirms WHICH commit is actually live.

Runs under unittest (no pytest):
    python -m unittest tests.test_health
"""
from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import webapp  # noqa: E402
from fastapi.testclient import TestClient  # noqa: E402


class HealthCommitTests(unittest.TestCase):
    def setUp(self):
        self.client = TestClient(webapp.app)
        self._saved = os.environ.get("GIT_COMMIT_SHA")

    def tearDown(self):
        if self._saved is None:
            os.environ.pop("GIT_COMMIT_SHA", None)
        else:
            os.environ["GIT_COMMIT_SHA"] = self._saved

    def test_commit_reflects_env(self):
        """/health reports the deployed build's SHA from GIT_COMMIT_SHA."""
        os.environ["GIT_COMMIT_SHA"] = "deadbeef123"
        body = self.client.get("/health").json()
        self.assertEqual(body.keys(), {"ok", "commit", "dbsnp_ready"})
        self.assertEqual(body["commit"], "deadbeef123")

    def test_commit_defaults_to_unknown(self):
        """With no SHA baked in, the field is present and reads 'unknown' —
        never absent, so a consumer can always rely on it."""
        os.environ.pop("GIT_COMMIT_SHA", None)
        body = self.client.get("/health").json()
        self.assertEqual(body["commit"], "unknown")


if __name__ == "__main__":
    unittest.main()
