"""Run both required suites in disposable copies. See tests/README.md."""

import argparse
from collections import Counter
import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
INVENTORY = Path("tests/inventory.txt")
RUNNERS = ("unittest", "upload")
TOOLS = ("bcftools", "samtools", "bgzip", "tabix")


def preflight():
    missing = [tool for tool in TOOLS if not shutil.which(tool)]
    if missing:
        raise SystemExit("Missing required tools: " + ", ".join(missing))
    return {tool: subprocess.check_output([tool, "--version"], errors="replace",
                                         timeout=10).splitlines()[0] for tool in TOOLS}


def snapshot(dest):
    """Use tracked working files (including local edits) without ignored data."""
    files = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
    checksums = {}
    for name in files.decode().split("\0")[:-1]:
        path = Path(name)
        if path.parts[0] in {"uploads", "ref", "data"} or path.name == ".env":
            continue
        source = ROOT / path
        if not source.exists():  # unstaged deletion
            continue
        if source.resolve() != source:
            raise SystemExit(f"Cannot isolate linked file {name}")
        target = dest / path
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source, target)
        if name.startswith("tests/data/") or (name.startswith("mcp_server/") and path.suffix == ".json"):
            checksums[name] = hashlib.sha256(target.read_bytes()).hexdigest()
    return checksums


def environment(repo, seed, runner):
    env = dict(PATH=os.environ["PATH"], HOME=str(repo.parent), TMPDIR=str(repo.parent),
               PYTHONHASHSEED=str(seed), PYTHONNOUSERSITE="1", GENOSCOPE_USAGE_LOG="off",
               PYTHONPATH=str(repo / "tests/isolated"), LC_ALL="C.UTF-8",
               COVERAGE_PROCESS_START=str(repo / ".coveragerc"))
    if runner == "upload":
        env["GENOSCOPE_REQUIRE_AUTH"] = "0"
    return env


def cases(suite):
    for item in suite:
        if isinstance(item, unittest.TestSuite):
            yield from cases(item)
        else:
            yield item


def shuffled(suite, rng):
    """Keep class and module fixtures contiguous, including setUpClass."""
    items = [shuffled(item, rng) if isinstance(item, unittest.TestSuite) else item
             for item in suite]
    rng.shuffle(items)
    return unittest.TestSuite(items)


def check_ids(label, collected, expected):
    if not collected:
        raise SystemExit(f"Empty {label} suite")
    if len(set(collected)) != len(collected):
        raise SystemExit(f"Duplicate {label} IDs")
    if Counter(collected) != Counter(expected):
        missing = sorted(set(expected) - set(collected))
        added = sorted(set(collected) - set(expected))
        raise SystemExit(f"{label} inventory mismatch: missing={missing}, added={added}")


class Result(unittest.TextTestResult):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.passed = []

    def addSuccess(self, test):
        super().addSuccess(test)
        self.passed.append(test.id())


def execute(suite, collected):
    result = unittest.TextTestRunner(resultclass=Result).run(suite)
    report = dict(collected=collected, passed=result.passed,
                  failures=[case.id() for case, _ in result.failures],
                  errors=[case.id() for case, _ in result.errors],
                  skipped=[case.id() for case, _ in result.skipped],
                  expected_failures=[case.id() for case, _ in result.expectedFailures],
                  unexpected_successes=[case.id() for case in result.unexpectedSuccesses])
    return report


def worker(name, args):
    import coverage
    import sitecustomize
    if not hasattr(sitecustomize, "guard") or not coverage.Coverage.current():
        raise SystemExit("Missing loopback guard or coverage")
    seed = int(os.environ["PYTHONHASHSEED"])
    random.seed(seed)
    if name == "upload":
        from tests import test_upload
        suite = test_upload.suite()
    else:
        loader = unittest.TestLoader()
        suite = loader.discover("tests")
        if loader.errors:
            raise SystemExit("\n".join(loader.errors))
    if args.shuffle is not None:
        suite = shuffled(suite, random.Random(seed))
    collected = [case.id() for case in cases(suite)]
    output = Path(f"{name}.json")
    output.write_text(json.dumps({"collected": collected}, indent=2))
    if args.update_inventory:
        check_ids(name, collected, collected)
        return
    prefix = name + " "
    expected = [line.removeprefix(prefix) for line in INVENTORY.read_text().splitlines()
                if line.startswith(prefix)]
    check_ids(name, collected, expected)
    report = execute(suite, collected)
    output.write_text(json.dumps(report, indent=2))
    print(name, " ".join(f"{key}={len(ids)}" for key, ids in report.items()), flush=True)


def clean(report):
    """A zero exit before completing the report must not count as a pass."""
    return (bool(report.get("collected"))
            and Counter(report.get("passed", [])) == Counter(report["collected"])
            and not any(ids for key, ids in report.items() if key not in {"collected", "passed"}))


def run(args, tmp):
    seed = args.shuffle if args.shuffle is not None else 37
    results = ROOT / "test-results"
    if not args.update_inventory:
        results.mkdir(exist_ok=True)
        for key in (*RUNNERS, "coverage", "versions"):
            (results / f"{key}.json").unlink(missing_ok=True)
    versions = dict(
        tools=preflight(), python=sys.version, seed=seed,
        rerun="python -m tests.run_suite" + (f" --shuffle {seed}" if args.shuffle is not None else ""),
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        dirty=bool(subprocess.check_output(["git", "status", "--porcelain", "-uno"], cwd=ROOT)),
        packages={dist.name: dist.version for dist in metadata.distributions()},
        fixtures=snapshot(tmp / "source"),
        unmeasured=("Native processes and Python children that cannot flush coverage "
                    "(terminated pool workers and the SIGKILL journal test)"),
    )
    print(json.dumps(versions, sort_keys=True), flush=True)
    if not args.update_inventory:
        (results / "versions.json").write_text(json.dumps(versions, indent=2, sort_keys=True))

    inventory = []
    completed = set()
    for name in RUNNERS:
        repo = tmp / name / "repo"
        shutil.copytree(tmp / "source", repo)
        env = environment(repo, seed, name)
        cmd = [sys.executable, "-m", "tests.run_suite", "--worker", name, *sys.argv[1:]]
        status = subprocess.run(cmd, cwd=repo, env=env, timeout=40 * 60)
        report = repo / f"{name}.json"
        if not report.is_file():
            continue
        data = json.loads(report.read_text())
        if args.update_inventory:
            inventory.extend(f"{name} {case}\n" for case in sorted(data["collected"]))
        else:
            shutil.copyfile(report, results / report.name)
            if not clean(data):
                continue
        if status.returncode == 0 and list(repo.glob(".coverage.*")):
            completed.add(name)
    failed = {"unittest", "upload"} - completed
    if failed:
        raise SystemExit("Failed or missing runner or coverage: " + ", ".join(sorted(failed)))
    if args.update_inventory:
        (ROOT / INVENTORY).write_text("".join(inventory))
        print(f"Review {len(inventory)} IDs in {INVENTORY}")
        return

    # Both copies have identical source paths relative to their working directories.
    base = [sys.executable, "-m", "coverage"]
    for command in (["combine", *(str(tmp / name / "repo") for name in RUNNERS)],
                    ["json", "-o", str(results / "coverage.json")], ["report", "--skip-covered"]):
        subprocess.run(base + command, cwd=tmp / "source", check=True, timeout=120)


def main():
    if not __debug__:
        raise SystemExit("Tests require unoptimized Python (remove -O or PYTHONOPTIMIZE)")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shuffle", type=int, help="hash and shuffle seed (0 to 4294967295)")
    parser.add_argument("--update-inventory", action="store_true", help="collect only and rewrite reviewed IDs")
    parser.add_argument("--worker", choices=RUNNERS, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.shuffle is not None and not 0 <= args.shuffle < 2**32:
        parser.error("seed outside PYTHONHASHSEED range")
    if args.worker:
        worker(args.worker, args)
    else:
        with tempfile.TemporaryDirectory(prefix="genoscope-tests-") as tmp:
            run(args, Path(tmp))


if __name__ == "__main__":
    main()
