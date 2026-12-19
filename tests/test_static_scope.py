"""Exercise the real pinned checkers in a disposable checkout without Git."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest

CHECK = Path(__file__).with_name("check_static_scope.py").resolve()
PROJECT = """\
[tool.ruff]
target-version = "py312"
include = ["clean.py", "legacy.py", "mcp_server/**/*.py"]

[tool.mypy]
files = [
    "clean.py",
]
disallow_untyped_defs = true
check_untyped_defs = true
"""


class StaticScopeTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.project = self.root / "pyproject.toml"
        self.project.write_text(PROJECT)
        self.clean = self.root / "clean.py"
        self.clean.write_text("def answer() -> int:\n    return 42\n")
        self.legacy = self.root / "legacy.py"
        self.legacy.write_text("def old():\n    return 1\n")
        self.debt = self.root / "tests/data/interface/static-debt.json"
        self.debt.parent.mkdir(parents=True)
        self.allowed = {"mypy": {"legacy.py": {"no-untyped-def": 1}}, "ruff": {}}
        self.debt.write_text(json.dumps(self.allowed))

    def check(self, error=None, *, update=False):
        result = subprocess.run([sys.executable, CHECK, *(["--update"] if update else [])],
                                cwd=self.root, capture_output=True, text=True, timeout=60)
        log = result.stdout + result.stderr
        if error is None:
            self.assertEqual(result.returncode, 0, log)
        else:
            self.assertNotEqual(result.returncode, 0, log)
            self.assertIn(error, log)

    def test_unlisted_root_and_nested_server_modules_fail_even_when_clean(self):
        extra = self.root / "new.py"
        extra.touch()
        self.check("Ruff scope mismatch: ['new.py']")
        extra.unlink()
        nested = self.root / "mcp_server/subpackage/module.py"
        nested.parent.mkdir(parents=True)
        nested.touch()
        self.check("mypy scope mismatch: ['mcp_server/subpackage/module.py']")

    def test_undefined_name_is_a_lint_failure(self):
        self.clean.write_text("answer = missing\n")
        self.check("ruff clean.py: {'F821': 1}")

    def test_incompatible_return_is_a_type_failure(self):
        self.clean.write_text("def answer() -> int:\n    return 'wrong'\n")
        self.check("mypy clean.py: {'return-value': 1}")

    def test_update_cannot_approve_an_extra_error_in_an_outstanding_file(self):
        self.legacy.write_text(self.legacy.read_text() + "def extra():\n    return 2\n")
        self.check("mypy legacy.py: {'no-untyped-def': 1}", update=True)
        self.assertEqual(json.loads(self.debt.read_text()), self.allowed)

    def test_type_fix_cannot_hide_new_bugbear_diagnostic(self):
        self.legacy.write_text("def old() -> int:\n    return len(list(zip([1], [2])))\n")
        self.check("ruff legacy.py: {'B905': 1}", update=True)
        self.assertEqual(self.project.read_text(), PROJECT)
        self.assertEqual(json.loads(self.debt.read_text()), self.allowed)

    def test_fix_must_reduce_inventory_and_promote_clean_file(self):
        self.check()
        self.legacy.write_text("def old() -> int:\n    return 1\n")
        self.check("Reduce allowances")
        self.check(update=True)
        self.assertEqual(json.loads(self.debt.read_text()), {"mypy": {}, "ruff": {}})
        direct = tomllib.loads(self.project.read_text())["tool"]["mypy"]["files"]
        self.assertEqual(direct, ["clean.py", "legacy.py"])
        self.check()

    def test_complexity_allowance_cannot_transfer_to_another_function(self):
        def function(name, decisions):
            branches = "".join(f"    if x == {i}:\n        return {i}\n" for i in range(decisions))
            return f"def {name}(x: int) -> int:\n{branches}    return -1\n"

        self.allowed["ruff"]["clean.py"] = {"C901 existing": 1}
        self.debt.write_text(json.dumps(self.allowed))
        self.clean.write_text(function("existing", 20) + function("new", 19))
        self.check()
        self.clean.write_text(function("existing", 19) + function("new", 20))
        self.check("ruff clean.py: {'C901 new': 1}")
