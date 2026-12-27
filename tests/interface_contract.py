"""Capture from the checkout at cwd, including revisions predating this script.

Use the same interpreter for both checkouts. Keep the four JSON documents per
revision outside the repository. Capture only writes new files. For example:

    python /path/to/tests/interface_contract.py capture /tmp/baseline
    python /path/to/tests/interface_contract.py capture /tmp/candidate
    python /path/to/tests/interface_contract.py compare /tmp/baseline /tmp/candidate

Compare exits nonzero for any difference, including changed list order. It also
accepts the original 96b6e7e capture directory as the first argument.
"""

import argparse
import ast
from contextlib import closing, contextmanager
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
from unittest.mock import patch


def next_args(page):
    """Treat the call as data, including quoted/delimited filter values."""
    text = page["more_results"] if isinstance(page, dict) else page.more_results
    call = text.split("Next page: ", 1)[1].rsplit(").", 1)[0] + ")"
    parsed = ast.parse(call, mode="eval").body
    return {kw.arg: ast.literal_eval(kw.value) for kw in parsed.keywords}


def sample_results(send, genome):
    """Keep JSON-RPC results intact. IDs and transport headers are session-local."""
    results = {}

    def call(key, method, **params):
        request = dict(jsonrpc="2.0", method=method, params=params)
        if key:
            request["id"] = len(results) + 1
        response = send(request)
        if key:
            if response["id"] != request["id"] or "result" not in response:
                raise ValueError(response)
            results[key] = response["result"]

    call("initialize", "initialize", protocolVersion="2025-06-18", capabilities={},
         clientInfo=dict(name="contract", version="1"))
    call(None, "notifications/initialized")
    call("tools", "tools/list")
    call("resources", "resources/list")
    call("resourceTemplates", "resources/templates/list")
    call("prompts", "prompts/list")
    for key, kind, limit, offset in [
        ("success", "prs_topics", 2, 10),
        ("error", "bogus", 2, 0),
        ("page", "prs_topics", 2, 1),
        ("truncated", "prs_topics", 12, 0),
    ]:
        call(key, "tools/call", name="list_vocabulary",
             arguments=dict(kind=kind, limit=limit, offset=offset))

    with closing(sqlite3.connect(genome)) as db:
        db.execute("DELETE FROM prs_precomputed")
        db.commit()
    call("stale", "tools/call", name="polygenic_scores", arguments={})
    return results


@contextmanager
def stdio_connection(running=False, setup=""):
    """Keep the original transport live while a test changes its inputs."""
    code = ("import mcp_server.prs_refresh as refresh\n"
            f"refresh.refresh_prs_precompute = lambda: {running!r}\n"
            f"{setup}\n"
            "from mcp_server.server import main\nmain()")
    command = [sys.executable, "-c", code]
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
        def send(request):
            print(json.dumps(request), file=proc.stdin, flush=True)
            if "id" in request:
                return json.loads(proc.stdout.readline())

        try:
            yield send
        finally:
            proc.stdin.close()
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                proc.kill()
                raise
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, command)


def stdio(genome, running):
    with stdio_connection(running) as send:
        return sample_results(send, genome)


@contextmanager
def http_connection(client):
    """Keep distinct session headers even when connections share a TestClient."""
    headers = {"accept": "application/json, text/event-stream"}

    def send(request):
        response = client.post("/mcp", json=request, headers=headers)
        response.raise_for_status()
        if session := response.headers.get("mcp-session-id"):
            headers["mcp-session-id"] = session
        if "id" in request:
            return json.loads(next(line[6:] for line in response.text.splitlines()
                                   if line.startswith("data: ")))

    try:
        yield send
    finally:
        if "mcp-session-id" in headers:
            client.delete("/mcp", headers=headers).raise_for_status()


def http(genome, running):
    import webapp
    from fastapi.testclient import TestClient

    with patch("mcp_server.prs_refresh.refresh_prs_precompute", return_value=running), \
            TestClient(webapp.app, base_url="http://127.0.0.1:8000") as client, \
            http_connection(client) as send:
        return sample_results(send, genome)


def worker(mode, running, output):
    if mode == "http":
        import webapp  # noqa: F401  Load the real mount before fixtures register any tools.
    from tests.test_api_upgrades import build_topics_world
    from tests.test_discover import use

    with tempfile.TemporaryDirectory() as tmp:
        topics = {f"Topic {i:02d} " + "x" * 300: ["PGS001"] for i in range(12)}
        paths = build_topics_world(tmp, topics)
        with closing(sqlite3.connect(paths["genome"])) as db:
            db.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)",
                           [("build", "GRCh37"), ("subject_name", "Fixture"), ("subject_age", "41")])
            db.commit()
        transport = http if mode == "http" else stdio
        with use(paths):
            result = transport(paths["genome"], running)
        with output.open("x", encoding="utf-8") as file:
            print(json.dumps(result, indent=2, ensure_ascii=False), file=file)


def differences(expected, actual, path="$"):
    """Emit every changed field, distinguishing bool from int and null from absent."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        for key in sorted(expected.keys() - actual.keys()):
            yield f"{path}.{key}: removed {expected[key]!r}"
        for key in sorted(actual.keys() - expected.keys()):
            yield f"{path}.{key}: added {actual[key]!r}"
        for key in sorted(expected.keys() & actual.keys()):
            yield from differences(expected[key], actual[key], f"{path}.{key}")
    elif isinstance(expected, list) and isinstance(actual, list):
        for i, (left, right) in enumerate(zip(expected, actual)):
            yield from differences(left, right, f"{path}[{i}]")
        for i in range(len(actual), len(expected)):
            yield f"{path}[{i}]: removed {expected[i]!r}"
        for i in range(len(expected), len(actual)):
            yield f"{path}[{i}]: added {actual[i]!r}"
    elif type(expected) is not type(actual) or expected != actual:
        yield f"{path}: {expected!r} -> {actual!r}"


def capture(directory):
    directory.mkdir(exist_ok=True, parents=True)
    if any(directory.iterdir()):
        raise FileExistsError(f"Capture directory must be empty: {directory}")
    for running in (True, False):
        for mode in ("stdio", "http"):
            output = directory / f"{mode}-{running}.json"
            with tempfile.TemporaryDirectory() as home:
                env = dict(PATH=os.environ["PATH"], HOME=home, TMPDIR=home,
                           PYTHONPATH=os.pathsep.join([str(Path.cwd() / "tests/isolated"), os.getcwd()]),
                           PYTHONHASHSEED="37", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
                           GENOSCOPE_REQUIRE_AUTH="0", GENOSCOPE_USAGE_LOG="off",
                           GENOSCOPE_MAX_RESPONSE_CHARS="2000")
                if "COVERAGE_PROCESS_START" in os.environ:
                    env["COVERAGE_PROCESS_START"] = os.environ["COVERAGE_PROCESS_START"]
                subprocess.run([sys.executable, __file__, mode, str(output), str(running)],
                               env=env, check=True, timeout=60)


def read(directory, mode, running):
    return json.loads((directory / f"{mode}-{running}.json").read_text(encoding="utf-8"))


def compare(before, after):
    failed = False
    for running in (True, False):
        for mode in ("stdio", "http"):
            diff = list(differences(read(before, mode, running), read(after, mode, running)))
            print(f"{mode}-{running}: {len(diff)} differences", *diff, sep="\n")
            failed |= bool(diff)
    return int(failed)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(required=True, dest="command")
    commands.add_parser("capture").add_argument("directory", type=Path)
    diff = commands.add_parser("compare")
    diff.add_argument("before", type=Path)
    diff.add_argument("after", type=Path)
    args = parser.parse_args()
    if args.command == "capture":
        capture(args.directory)
    else:
        return compare(args.before, args.after)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] in ("http", "stdio"):
        worker(sys.argv[1], sys.argv[3] == "True", Path(sys.argv[2]))
    else:
        sys.exit(main())
