"""Acceptance checks for the gate, using a two-case disposable project."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from tests import run_suite


UNIT = """\
import os, subprocess, sys, unittest
from pathlib import Path

class Probe(unittest.TestCase):
    def test_required(self):
        self.assertNotIn("GENOSCOPE_REQUIRE_AUTH", os.environ)
        self.assertNotIn("GENOME_DB", os.environ)
        self.assertNotIn("NCBI_API_KEY", os.environ)
        for path in (".env", "data", "uploads"):
            self.assertFalse(Path(path).exists())
        subprocess.run([sys.executable, "-m", "child"], check=True, timeout=10)
"""

UPLOAD = """\
import os, unittest
import branch

def test_post():
    assert os.environ["GENOSCOPE_REQUIRE_AUTH"] == "0"
    assert branch.answer(True) == 1

def suite():
    return unittest.TestSuite([unittest.FunctionTestCase(test_post)])
"""

CHILD = """\
import branch, socket
assert branch.answer(False) == 2
with socket.socket() as sock:
    sock.bind(("127.0.0.1", 0))
    try:
        sock.bind(("192.0.2.1", 0))
    except PermissionError as error:
        assert "loopback" in str(error)
    else:
        raise AssertionError("child lacks the network guard")
"""


class SuiteTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.env = dict(PATH=os.environ["PATH"], HOME=tmp.name, TMPDIR=tmp.name,
                        GENOME_DB="private", GENOSCOPE_REQUIRE_AUTH="0", NCBI_API_KEY="private")
        for path in (".coveragerc", "tests/run_suite.py", "tests/isolated/sitecustomize.py"):
            (self.root / path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(run_suite.ROOT / path, self.root / path)
        self.upload = self.root / "tests/test_upload.py"
        self.unit = self.root / "tests/test_probe.py"
        self.upload.write_text(UPLOAD)
        self.unit.write_text(UNIT)
        (self.root / "tests/__init__.py").touch()
        (self.root / "branch.py").write_text("def answer(flag):\n    if flag:\n        return 1\n    return 2\n")
        (self.root / "child.py").write_text(CHILD)
        (self.root / run_suite.INVENTORY).write_text(
            "unittest test_probe.Probe.test_required\nupload test_post\n")
        for args in (["init", "-q"], ["add", "."],
                     ["-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                      "commit", "-qm", "Synthetic probes"]):
            subprocess.run(["git", *args], cwd=self.root, env=self.env, check=True, timeout=10)
        for path in (".env", "data", "uploads"):
            (self.root / path).touch()

    def check_run(self, error=None, **env):
        run = subprocess.run([sys.executable, "-m", "tests.run_suite", "--shuffle", "8"],
                             cwd=self.root, env={**self.env, **env}, capture_output=True,
                             text=True, timeout=60)
        log = run.stdout + run.stderr
        if error is None:
            self.assertEqual(run.returncode, 0, log)
        else:
            self.assertNotEqual(run.returncode, 0, log)
            self.assertIn(error, log)

    def test_coverage_combines_upload_and_python_child(self):
        self.check_run()
        report = json.loads((self.root / "test-results/coverage.json").read_text())
        self.assertTrue(report["meta"]["branch_coverage"])
        self.assertEqual(report["files"]["branch.py"]["summary"]["covered_branches"], 2)

    def test_missing_tool(self):
        for tool in run_suite.TOOLS:
            if tool != "bcftools":
                (self.root / tool).symlink_to(shutil.which(tool))
        self.check_run("Missing required tools: bcftools", PATH=str(self.root))

    def test_missing_upload(self):
        self.upload.unlink()
        self.check_run("missing runner or coverage: upload")

    def test_empty_upload(self):
        self.upload.write_text("import unittest\ndef suite(): return unittest.TestSuite()\n")
        self.check_run("Empty upload suite")

    def test_process_exiting_zero_without_results(self):
        self.upload.write_text(UPLOAD.replace("assert branch.answer(True) == 1", "os._exit(0)"))
        self.check_run("missing runner or coverage: upload")

    def test_same_count_different_id(self):
        self.unit.write_text(UNIT.replace("test_required", "test_replacement"))
        self.check_run("unittest inventory mismatch")

    def test_skipped_required_case(self):
        self.unit.write_text(UNIT.replace("self.assertNotIn", "self.skipTest('missing')\n        self.assertNotIn", 1))
        self.check_run("skipped=1")

    def test_optimized_python(self):
        self.check_run("require unoptimized Python", PYTHONOPTIMIZE="1")
