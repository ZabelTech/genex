"""Verify default Ruff and mypy discovery from the checkout root."""

import json
import os
from pathlib import Path
import subprocess
import sys

from mypy.main import process_options


PACKAGES = ("mcp_server", "mcp_oauth", "pyliftover")
RUFF_EXEMPTIONS = {
    # These imports register the public MCP interface. See test_interface_contract.
    ("mcp_server/server.py", "F401", f"`.{module}` imported but unused")
    for module in ("tools", "clinical", "resources", "vocabulary", "prompts", "pgx", "lineage")
} | {
    # These instance hooks are exercised by test_service_auth and test_publication_sessions.
    ("mcp_server/app.py", "B010", "mcp._mcp_server.run = _run_session"),
    ("mcp_server/app.py", "B010",
     "mcp._mcp_server.create_initialization_options = _create_init_options_list_changed"),
}


def in_scope(path):
    if len(path.parts) == 1:
        return path.suffix == ".py"
    return path.parts[0] in PACKAGES and path.suffix in {".py", ".pyi"}


def expected_sources():
    paths = {path for path in Path().glob("*.py") if path.is_file()}
    for package in PACKAGES:
        paths.update(path for path in Path(package).rglob("*.py*")
                     if in_scope(path) and path.is_file())

    # Test runner snapshots have no Git metadata. In a checkout, the index
    # also catches tracked sources that are absent from this working tree.
    if Path(".git").exists():
        output = subprocess.check_output(["git", "ls-files", "-z", "--", "*.py", "*.pyi"])
        tracked = (Path(os.fsdecode(name)) for name in output.split(b"\0") if name)
        paths.update(path for path in tracked if in_scope(path))
    return paths


def check_ruff_exemptions():
    result = subprocess.run(
        [sys.executable, "-m", "ruff", "check", "--ignore-noqa", "--output-format=json-lines"],
        capture_output=True, text=True,
    )
    if result.returncode not in (0, 1):
        raise SystemExit(result.stderr or f"Ruff failed with exit {result.returncode}")
    remaining = RUFF_EXEMPTIONS.copy()
    unexpected = []
    for line in result.stdout.splitlines():
        diagnostic = json.loads(line)
        path = str(Path(diagnostic["filename"]).relative_to(Path.cwd()))
        rule = diagnostic["code"]
        message = diagnostic["message"]
        if rule == "B010" and diagnostic["fix"]:
            message = diagnostic["fix"]["edits"][0]["content"]
        identity = (path, rule, message)
        if identity in remaining:
            remaining.remove(identity)
        else:
            unexpected.append(f"{path}:{diagnostic['location']['row']}: {rule} {message}")
    if unexpected:
        raise SystemExit("Unexpected Ruff diagnostics with noqa disabled:\n" + "\n".join(unexpected))


def check():
    expected = expected_sources()
    output = subprocess.check_output(
        [sys.executable, "-m", "ruff", "check", "--show-files"], text=True,
    )
    linted = {Path(path).absolute() for path in output.splitlines()}

    # Ask the pinned mypy to resolve its default targets, just as its CLI does.
    sources, _ = process_options([])
    typed = {Path(source.path).absolute() for source in sources if source.path is not None}
    missing = []
    for checker, actual in (("Ruff", linted), ("mypy", typed)):
        if omitted := sorted(str(path) for path in expected if path.absolute() not in actual):
            missing.append(f"{checker} scope missing: {omitted}")
    if missing:
        raise SystemExit("\n".join(missing))
    check_ruff_exemptions()
    print(f"Ruff and mypy cover all {len(expected)} application sources and stubs")


if __name__ == "__main__":
    check()
