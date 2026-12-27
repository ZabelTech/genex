"""Fail when a newer release repairs a published security advisory for a pinned package.

    python -m tests.check_advisories

Asks PyPI about every version in constraints.txt. PyPI republishes the advisories of the
Python Packaging Advisory Database and GitHub. This needs the network, so it is a CI job of
its own and no part of the offline suites. An advisory without a repaired release only
warns, because a deployment waits for this check and no change here could clear it.
"""
import json
from pathlib import Path
import re
from urllib.error import HTTPError
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
UNREPAIRED = "no repaired release yet"


def fetch(name, version):
    with urlopen(f"https://pypi.org/pypi/{name}/{version}/json", timeout=30) as reply:
        return json.load(reply)["vulnerabilities"]


def problems(constraints, requirements, fetch=fetch):
    # Packages installed from Git are pinned by commit and unknown to PyPI.
    own = set(re.findall(r"^([\w.-]+) @ git", requirements, re.M))
    pins = re.findall(r"^([\w.-]+)==(\S+)$", constraints, re.M)
    if not pins:
        raise SystemExit("No pinned versions found in constraints.txt")
    found = []
    for name, version in pins:
        if name in own:
            continue
        try:
            advisories = [a for a in fetch(name, version) if not a.get("withdrawn")]
        except HTTPError as error:
            found.append(f"{name}=={version}: PyPI answers {error.code}")
            continue
        for ids, fixed in sorted({(a["id"], ", ".join(a["fixed_in"])) for a in advisories}):
            found.append(f"{name}=={version}: {ids}, {f'fixed in {fixed}' if fixed else UNREPAIRED}")
    return found


def report(lines):
    # GitHub shows ::warning:: lines on the page of the run.
    print("\n".join(f"::warning::{line}" for line in lines) or "No published advisory for any pinned version")
    if not all(line.endswith(UNREPAIRED) for line in lines):
        raise SystemExit("Some pinned versions need a newer release or could not be checked")


if __name__ == "__main__":
    report(problems((ROOT / "constraints.txt").read_text(), (ROOT / "requirements.txt").read_text()))
