"""Run python -m tests.check_static_scope from the checkout root.

After fixing diagnostics, use --update and review the diff. This can only
lower allowances, promoting clean files to the default mypy check.
"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import subprocess
import sys
import tomllib

PROJECT = Path("pyproject.toml")
DEBT = Path("tests/data/interface/static-debt.json")


def sources():
    return {str(path) for pattern in ("*.py", "mcp_server/**/*.py")
            for path in Path().glob(pattern) if path.is_file()}


def diagnostics(*args):
    # Both pinned tools report one JSON object per line and exit 1 on findings.
    result = subprocess.run([sys.executable, "-m", *args], stdout=subprocess.PIPE, text=True)
    lines = result.stdout.strip().splitlines()
    if result.returncode not in (0, 1) or (result.returncode and not lines):
        raise SystemExit(f"{args[0]} failed ({result.returncode}): {result.stdout}")
    return map(json.loads, lines)


def inventory(paths):
    mypy = defaultdict(Counter)
    ruff = defaultdict(Counter)
    for item in diagnostics("mypy", "--output=json", *sorted(paths)):
        if item["severity"] == "error":
            mypy[item["file"]][item["code"]] += 1
    for item in diagnostics("ruff", "check", "--select=F,B,C901", "--output-format=json-lines",
                            "--config=lint.mccabe.max-complexity=20", *sorted(paths)):
        rule = item["code"]
        if rule == "C901":
            # Never transfer an allowance from a simplified function to a new one.
            rule += " " + item["message"].split("`")[1]
        path = Path(item["filename"]).relative_to(Path.cwd())
        ruff[str(path)][rule] += 1
    return {"mypy": mypy, "ruff": ruff}


def reject_increases(actual, allowed):
    errors = []
    for tool, files in actual.items():
        for path, counts in sorted(files.items()):
            added = counts - Counter(allowed[tool].get(path, {}))
            if added:
                errors.append(f"{tool} {path}: {dict(added)}")
    if errors:
        raise SystemExit("New diagnostics:\n" + "\n".join(errors))


def files_block(paths):
    return "files = [\n" + "".join(f"    {json.dumps(path)},\n" for path in paths) + "]"


def check(update):
    paths = sources()
    project = PROJECT.read_text()
    direct = tomllib.loads(project)["tool"]["mypy"]["files"]
    allowed = json.loads(DEBT.read_text())
    output = subprocess.check_output([sys.executable, "-m", "ruff", "check", "--show-files"],
                                     text=True)
    linted = {str(Path(path).relative_to(Path.cwd())) for path in output.splitlines()}
    if paths != linted:
        raise SystemExit(f"Ruff scope mismatch: {sorted(paths ^ linted)}")
    expected = paths - allowed["mypy"].keys()
    if set(direct) != expected:
        raise SystemExit(f"mypy scope mismatch: {sorted(expected ^ set(direct))}")

    actual = inventory(paths)
    reject_increases(actual, allowed)
    if actual != allowed:
        if not update:
            raise SystemExit("Reduce allowances with python -m tests.check_static_scope --update")
        clean = paths - actual["mypy"].keys()
        if clean != set(direct):
            old = files_block(direct)
            if project.count(old) != 1:
                raise SystemExit("Cannot safely update mypy files in pyproject.toml")
            direct = sorted(clean, key=lambda path: ("/" in path, path))
            PROJECT.write_text(project.replace(old, files_block(direct)))
        DEBT.write_text(json.dumps(actual, indent=2, sort_keys=True) + "\n")
        print(f"Updated {DEBT}. Review changes to the inventory and mypy targets.")
    print(f"Checked {len(paths)} sources, {len(direct)} clean mypy targets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true", help="record reductions and promote clean files")
    check(parser.parse_args().update)
