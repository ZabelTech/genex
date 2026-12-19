"""Exercise the default configuration with the pinned checkers."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


CHECK = Path(__file__).with_name("check_static_scope.py").resolve()
PROJECT = CHECK.parents[1] / "pyproject.toml"


class StaticScopeTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        shutil.copyfile(PROJECT, self.root / PROJECT.name)
        self.write("clean.py", "def answer() -> int:\n    return 42\n")
        self.write("mcp_server/__init__.py", "")
        self.write("mcp_oauth/__init__.pyi", "")
        self.write("pyliftover/__init__.pyi", "")

    def write(self, name, contents):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(contents)
        return path

    def check(self, *args, errors=()):
        result = subprocess.run(
            [sys.executable, *args], cwd=self.root, capture_output=True, text=True, timeout=60,
        )
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode, int(bool(errors)), log)
        for error in errors:
            self.assertIn(error, log)

    def test_new_sources_and_stubs_are_checked_without_git(self):
        self.write("new_builder.py", "")
        self.write("mcp_server/nested/module.py", "")
        self.write("mcp_oauth/resource_server.pyi", "")
        self.assertFalse((self.root / ".git").exists())
        self.check(CHECK)

        self.write("new_builder.py", "answer: int = 'wrong'\n")
        self.write("mcp_server/nested/module.py", "answer: int = missing\n")
        self.write("mcp_oauth/resource_server.pyi", "def token() -> Unknown: ...\n")
        self.write("pyliftover/__init__.pyi", "def convert() -> Unknown: ...\n")
        self.check("-m", "mypy", errors=("new_builder.py:1: error:", "[assignment]"))
        self.check("-m", "ruff", "check", "--output-format=concise", errors=(
            "mcp_server/nested/module.py:1:15: F821",
            "mcp_oauth/resource_server.pyi:1:16: F821",
            "pyliftover/__init__.pyi:1:18: F821",
        ))

    def test_unlisted_root_and_nested_server_modules_fail_even_when_clean(self):
        self.write("new.py", "")
        self.write("mcp_server/nested/module.py", "")
        self.write(".ruff.toml", 'include = ["clean.py", "mcp_server/**/*.py", "*.pyi"]\n')
        self.write("mypy.ini", "[mypy]\nfiles = *.py, mcp_server/__init__.py, mcp_oauth, pyliftover\n")
        self.check(CHECK, errors=(
            "Ruff scope missing: ['new.py']",
            "mypy scope missing: ['mcp_server/nested/module.py']",
        ))

    def test_tracked_sources_missing_from_the_worktree_fail(self):
        path = self.write("tracked.py", "")
        subprocess.run(["git", "init", "-q"], cwd=self.root, check=True, timeout=10)
        subprocess.run(["git", "add", path.name], cwd=self.root, check=True, timeout=10)
        path.unlink()
        self.check(CHECK, errors=(
            "Ruff scope missing: ['tracked.py']",
            "mypy scope missing: ['tracked.py']",
        ))

    def test_incompatible_return_is_a_type_failure(self):
        self.write("clean.py", "def answer() -> int:\n    return 'wrong'\n")
        self.check("-m", "mypy", errors=("clean.py:2: error:", "[return-value]"))

    def test_omitted_call_argument_is_a_type_failure(self):
        self.write("clean.py", "def answer(seed: int) -> int:\n    return seed\n\nanswer()\n")
        self.check("-m", "mypy", errors=('Missing positional argument "seed"', "[call-arg]"))

    def test_missing_annotations_and_errors_in_untyped_bodies_fail(self):
        self.write("clean.py", "def answer():\n    return len(42)\n")
        self.check("-m", "mypy", errors=("[no-untyped-def]", "[arg-type]"))

    def test_ruff_rejects_undefined_names_and_bugbear_violations(self):
        self.write("clean.py", "answer = missing\npaired = list(zip([1], [2]))\n")
        self.check("-m", "ruff", "check", errors=("F821", "B905"))

    def test_new_suppression_is_rejected_even_for_an_exempt_file_and_rule(self):
        registration = "from . import tools as _tools  # noqa: F401\n"
        self.write("mcp_server/server.py", registration)
        self.check(CHECK)
        self.write("mcp_server/server.py", registration + "from . import extra as _extra  # noqa: F401\n")
        self.check("-m", "ruff", "check")
        self.check(CHECK, errors=("mcp_server/server.py:2: F401 `.extra` imported but unused",))

    def test_complexity_limit_is_twenty(self):
        def function(decisions):
            branches = "".join(f"    if x == {i}:\n        return {i}\n" for i in range(decisions))
            return f"def classify(x: int) -> int:\n{branches}    return -1\n"

        self.write("clean.py", function(19))
        self.check("-m", "ruff", "check")
        self.write("clean.py", function(20))
        self.check("-m", "ruff", "check", errors=("C901", "21 > 20"))
