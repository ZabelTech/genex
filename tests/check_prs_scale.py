"""Offline score-enabled upload benchmark. Requires Linux and a systemd user bus.

Example: python -m tests.check_prs_scale --scratch /path/on/disk --case smoke
Add --candidate REF --pairs 5 --case 4m to compare commits on identical inputs.
JSON Lines on stdout contains per-trial results and comparison warnings.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager
import hashlib
from importlib.metadata import version
import json
import logging
import os
from pathlib import Path
import platform
import secrets
import signal
import shutil
import sqlite3
from statistics import median
import subprocess
import sys
import tarfile
import tempfile
import threading
import time

# Bind the validator from the driver's checkout before sys.path is pointed
# at a historical service archive. Fixture generation still uses that archive.
if __package__:
    from . import check_scale as projections
else:
    import check_scale as projections

SAFE = "65d5c7f9f3b45e3678af89d946da6cb104056c70"
DRIVER = Path(__file__).resolve()
ROOT = DRIVER.parents[1]
CASES = {"smoke": 2_200, "250k": 250_000, "1m": 1_000_000, "4m": 4_000_000}
CAP = 8 * 2**30
BUDGET = 6 * 2**30
CHROMS = range(1, 23)
LARGE, SMALL, GAP = ("PGS_SYNTH_DENSE", "PGS_SYNTH_SMALL", "PGS_SYNTH_UNCOVERED")
TRAIT = "Synthetic probe"
COUNTS = ("observed", "supplied_reference", "assumed", "imputed", "unusable",
          "estimated", "filtered", "no_coverage", "unresolved_split", "unknown_filter")
REQUIRED = {"normalize", "annotate", "build_db", "callable", "prs_precompute",
            "allele_freq", "genome_summary", "pmids"}
SKIPPED = {"catalogs", "metadata", "fulltext"}
PAGE_RESTART = {
    "error": True, "error_type": "invalid_continuation", "entity": "continuation",
    "message": "Missing, stale or mismatched page continuation.",
    "suggestion": "Discard previous pages. Restart from the first page and follow more_results exactly.",
}


def emit(event, **fields):
    print(json.dumps({"event": event, **fields}, sort_keys=True), flush=True)


def require(actual, expected, label):
    if actual != expected:
        raise AssertionError(f"{label}: expected {expected!r}, got {actual!r}")


def sites(n, chrom):
    return n // len(CHROMS) + int(chrom <= n % len(CHROMS))


def supplements(n):
    return 0 if n == CASES["smoke"] else 2694


def model_rows(n, count):
    for chrom in CHROMS:
        for i in range(1, sites(n, chrom) + 1):
            yield LARGE, str(chrom), 5 * i, "G", "A", 1, 0.25, "A"
        for pos in (6, 7):
            yield LARGE, str(chrom), pos, "G", "A", 1, 0.25, "A"
    for sid, positions in ((SMALL, (5, 6, 10)), (GAP, (5, 7))):
        for pos in positions:
            yield sid, "1", pos, "G", "A", 1, 0.25, "A"
    for i in range(count):
        chrom = i % len(CHROMS) + 1
        for j in range(1, 33):
            yield f"PGS_SYNTH_{i:04d}", str(chrom), 5 * j, "G", "A", 1, 0.25, "A"


def raw_dense(n):
    return n + sum(sites(n, chrom) // 2 for chrom in CHROMS) + len(CHROMS) / 2


def build_inputs(source, n):
    # This runs against the fixed fixture-source archive, including its catalog DDL.
    import build_prs_models
    from mcp_server.scoring import SCORING_VERSION
    from tests.check_scale import fixture

    source.mkdir()
    fixture(source, n)
    (source / "coverage.bed").write_text("".join(
        f"chr{chrom}\t0\t6\tcallable\t30\n" for chrom in CHROMS))
    catalog = source / "data" / "prs.db"
    count = supplements(n)
    with closing(sqlite3.connect(catalog)) as db, db:
        build_prs_models.create_schema(db)
        scores = [(LARGE, TRAIT, n + 44), (SMALL, TRAIT, 3), (GAP, TRAIT, 2)]
        scores.extend((f"PGS_SYNTH_{i:04d}", "Synthetic catalog", 32) for i in range(count))
        db.executemany("INSERT INTO prs_scores VALUES (?, ?, NULL, 'beta', ?, 'GRCh37', NULL)", scores)
        db.executemany("INSERT INTO prs_models VALUES (?, ?, ?, ?, ?, ?, ?, ?)", model_rows(n, count))
        db.executescript(build_prs_models._INDEXES)
        raw = raw_dense(n)
        db.executemany("INSERT INTO prs_distributions VALUES (?, 'EUR', ?, 'synthetic', 200)", [
            (LARGE, json.dumps([0, raw - 1, raw, raw + 1, 2 * raw])),
            (SMALL, "[0,3,4,5,12]"), (GAP, "[0,1,1.5,2,4]"),
        ])
        db.execute("INSERT INTO prs_meta VALUES ('distributions_version', ?)", (str(SCORING_VERSION),))
    updated = source / "refresh.db"
    shutil.copyfile(catalog, updated)
    with closing(sqlite3.connect(updated)) as db, db:
        changed = db.execute("UPDATE prs_models SET weight=3 WHERE score_id=? AND pos=5", (SMALL,))
        require(changed.rowcount, 1, "changed model weights")
    emit("fixture_shape", variants=n, scores=count + 3, dense_model_rows=n + 44,
         small_model_rows=[3, 2], supplemental_model_rows=32 * count, distribution_version=SCORING_VERSION,
         coverage_intervals=len(CHROMS), total_model_rows=n + 49 + 32 * count)


def evidence(observed, supplied, gaps):
    return (observed, supplied, 0, gaps, 0, 0, 0, gaps, 0, 0)


def expected_rows(n, updated, *, include_supplements=True):
    count = supplements(n) if include_supplements else 0
    return {
        LARGE: (raw_dense(n), n + 22, n + 44, evidence(n, 22, 22)),
        SMALL: (5.0 if updated else 3.0, 3, 3, evidence(2, 1, 0)),
        GAP: (1.5, 1, 2, evidence(1, 0, 1)),
        **{f"PGS_SYNTH_{i:04d}": (48.0, 32, 32, evidence(32, 0, 0))
           for i in range(count)},
    }


def validate_cache(genome, n, updated):
    from mcp_server import config, prs_store

    path = config.prs_db_path()
    require(prs_store.precompute_fresh(str(genome), path), True, "cache freshness")
    with closing(sqlite3.connect(genome.as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("BEGIN")
        revision, sig, source, coverage_revision, count = db.execute(
            "SELECT revision, catalog_sig, coverage_source, coverage_revision, score_count "
            "FROM prs_precompute_meta").fetchone()
        require((source, bool(coverage_revision)), ("provided", True), "coverage provenance")
        require(sig, prs_store.precompute_sig(path), "cache catalog signature")
        expected = expected_rows(n, updated)
        require(count, len(expected), "score metadata count")
        for sid, raw, used, mapped, pal, fraction, abs_sum, stamp, build, *counts in db.execute(
            "SELECT score_id, raw_score, variants_used, variants_mapped, palindromic, ref_frac,"
            "abs_sum, catalog_sig, refresh_revision, " + ", ".join(COUNTS) + " FROM prs_precomputed"
        ):
            require((raw, used, mapped, tuple(counts)), expected.pop(sid, None), f"{sid} cache row")
            require((pal, fraction, abs_sum, stamp, build), (0, 0.0, raw, sig, revision),
                    f"{sid} cache invariants")
        require(list(expected), [], "missing cache rows")
    return revision


def validate_scores(payload, n, updated):
    order = [SMALL, LARGE, GAP] if updated else [LARGE, SMALL, GAP]
    require(payload["total_matches"], len(order), "public score count")
    require([f["score_id"] for f in payload["factors"]], order, "public score order")
    rows = expected_rows(n, updated, include_supplements=False)
    percentiles = {LARGE: 50.0, SMALL: 70.0 if updated else 30.0, GAP: None}
    for factor in payload["factors"]:
        sid = factor["score_id"]
        raw, used, mapped, counts = rows[sid]
        pct = percentiles[sid]
        require(tuple(factor[key] for key in ("raw_score", "variants_used", "variants_mapped",
                                              "variants_total", "coverage", "percentile",
                                              "reference_population", "rank_withheld_reason")),
                (raw, used, mapped, mapped, round(used / mapped, 4), pct,
                 "EUR" if pct is not None else None, "insufficient_support" if sid == GAP else None),
                f"{sid} public score")
        require(factor["evidence"], dict(zip(COUNTS, counts, strict=True)), f"{sid} public evidence")


def validate_phases(status, visible, layout=projections.CURRENT):
    outcomes = {key: value for key, (value, _) in status["phase_outcomes"].items()}
    require(outcomes, {**dict.fromkeys(REQUIRED, "done"), **dict.fromkeys(SKIPPED, "skipped")},
            "upload phases")
    projections.validate_projection(visible, outcomes, layout)
    began, = [when for phase, when in status["phase_log"] if phase == "prs_precompute"]
    return status["phase_outcomes"]["prs_precompute"][1] - began


def request(session, name, **arguments):
    start = time.monotonic()
    result = session.request("tools/call", {"name": name, "arguments": arguments})
    elapsed = time.monotonic() - start
    require(result["isError"], False, f"{name} transport result")
    return result["structuredContent"]["result"], elapsed


def lookup(session, chrom, pos, *, missing=None):
    out, elapsed = request(session, "query_variant", chrom=str(chrom), pos=pos)
    if missing == "untracked":
        require((out.get("error"), out.get("entity"), out.get("message")),
                (True, "variant", f"variant {chrom}:{pos} not found in this genome"),
                f"uncovered lookup chr{chrom}:{pos}")
        return elapsed
    require(out.get("error", False), False, f"lookup chr{chrom}:{pos}, response {out}")
    require(out["query_build"], "GRCh37", "lookup build")
    if missing:
        require((out["status"], out["total_matches"], out["variants"]), (missing, 0, []),
                f"lookup chr{chrom}:{pos}")
    else:
        row, = out["variants"]
        index = pos // 5
        require((out["status"], out["total_matches"]), ("variant", 1), f"lookup chr{chrom}:{pos}")
        require(tuple(row[key] for key in ("chrom", "pos", "ref", "alt", "gt", "dp", "gq",
                                         "qual", "filter", "rsid")),
                (f"chr{chrom}", pos, "A", "G", "0/1" if index % 2 else "1/1", 30, 99, 60.0,
                 "PASS", f"rs{1000000+chrom}" if index == 1 else None), "lookup variant")
    return elapsed


def score_request(session, n, updated, *, refreshing=False):
    # Every request starts from page one, including the first after
    # InvalidContinuation and the required retry after publication.
    payload, elapsed = request(session, "polygenic_scores", trait=TRAIT, population="EUR")
    if refreshing and payload.get("entity") == "prs_precomputed":
        require((payload.get("error"), payload.get("error_type"), payload.get("message")),
                (True, "error", "matched PRS scores are not precomputed for the current catalog"),
                f"refresh rejection, response {payload}")
        return "stale", elapsed
    if refreshing and payload == PAGE_RESTART:
        emit("refresh_page_restart", response=payload, elapsed_s=elapsed)
        return "page_restart", elapsed
    require(payload.get("error", False), False, f"score tool, response {payload}")
    validate_scores(payload, n, updated)
    return "scored", elapsed


def distribution(timings):
    values = sorted(timings)
    if not values:
        return None
    return {"count": len(values), "median": median(values),
            "p95": values[(95 * len(values) + 99) // 100 - 1]}


def initial(client, n, repo, layout):
    import webapp
    from mcp_server import config
    from tests.service_client import Session

    start = time.monotonic()
    with (repo / "scale.vcf.gz").open("rb") as vcf, (repo / "coverage.bed").open("rb") as bed:
        response = client.post("/upload", files={
            "file": ("scale.vcf.gz", vcf, "application/gzip"),
            "coverage": ("coverage.bed", bed, "text/plain"),
        })
    require(response.status_code, 202, "upload HTTP status")
    job = response.json()["job_id"]
    home = webapp._job_dir(job)
    try:
        reported = None
        while (status := webapp._get(job))["state"] in ("queued", "running"):
            phase = status.get("phase")
            if phase and phase != reported:
                emit("upload_phase", phase=phase)
                reported = phase
            time.sleep(0.05)
        elapsed = time.monotonic() - start
        require(status["state"], "done", "job state")
        view = client.get(f"/status/{job}")
        require(view.status_code, 200, "status HTTP result")
        precompute_s = validate_phases(status, view.json(), layout)
        genome = webapp._result_db(home)
        stamp = webapp._publication(home, validate_schema=True)
        require(isinstance(stamp, int) and stamp > 0, True, "publication stamp")
        require(config.genome_db_path(), str(genome), "active publication")
        with closing(sqlite3.connect(genome.as_uri() + "?mode=ro", uri=True)) as db:
            require(db.execute("SELECT COUNT(*), COUNT(rsid) FROM variants").fetchone(), (n, 22),
                    "variant and annotated counts")
        revision = validate_cache(genome, n, updated=False)
        session = Session(client)
        _, score_s = score_request(session, n, updated=False)
        samples = [lookup(session, chrom, 5 * i) for chrom in CHROMS for i in (1, 2, sites(n, chrom))]
        samples.extend((lookup(session, 1, 6, missing="homozygous_reference"),
                        lookup(session, 1, 7, missing="untracked")))
        emit("initial", upload_s=elapsed, precompute_s=precompute_s,
             lookup_s=distribution(samples), score_s=score_s, phases={
                 key: outcome[0] for key, outcome in status["phase_outcomes"].items()})
    except Exception:
        if (home / "run.log").is_file():
            print((home / "run.log").read_text(), file=sys.stderr, flush=True)
        raise
    return genome, revision


def refresh(client, genome, n, old_revision):
    from mcp_server import config, prs_lock, prs_refresh, prs_store
    from tests.service_client import Session

    log = genome.parent / "prs_refresh.log"
    catalog = Path(config.prs_db_path())
    started = time.monotonic()
    (catalog.parent.parent / "refresh.db").replace(catalog)
    require(prs_store.precompute_fresh(str(genome), str(catalog)), False, "swapped catalog is stale")
    lookup_session, score_session = Session(client), Session(client)
    samples, score_times = [], {"stale": [], "scored": [], "page_restart": []}
    with ThreadPoolExecutor(max_workers=2) as pool:
        def read_pair():
            probe = pool.submit(lookup, lookup_session, 1, 5)
            state, duration = pool.submit(score_request, score_session, n, True, refreshing=True).result()
            score_times[state].append(duration)
            samples.append(probe.result())

        # Force one observable stale read while the genuine background child
        # can start but cannot publish. The production lock also protects the
        # baseline and candidate from racing two writers on very small cases.
        with prs_lock.prs_writer_lock(genome) as locked:
            require(locked, True, "refresh gate acquired")
            require(prs_refresh.refresh_prs_precompute(), True, "background refresh requested")
            with prs_refresh._refresh_lock:
                worker = prs_refresh._refreshing[str(genome)]
            read_pair()
            require({key: len(value) for key, value in score_times.items()},
                    {"stale": 1, "scored": 0, "page_restart": 0}, "reads with publication held")
            emit("refresh_started", held_lookup_s=samples.pop(), held_score_s=score_times["stale"].pop())
            released = time.monotonic()
        while worker.is_alive():
            read_pair()
            worker.join(timeout=0.1)
        completed = time.monotonic()
        require(log.read_text().count("PRS refresh started"), 1, "refresh attempts")
        require(log.read_text().count("PRS refresh succeeded"), 1, "refresh success")
        require(bool(samples), True, "lookup requests overlapped the rebuild")
        _, fresh_s = score_request(score_session, n, updated=True)
        fresh_lookup_s = lookup(lookup_session, 1, 5)
    revision = validate_cache(genome, n, updated=True)
    require(revision != old_revision, True, "refresh cache changed")
    emit("refresh", refresh_s=completed - started, rebuild_s=completed - released,
         concurrent_lookup_s=distribution(samples), stale_score_s=distribution(score_times["stale"]),
         ready_score_s=distribution(score_times["scored"]),
         page_restart_score_s=distribution(score_times["page_restart"]), post_refresh_lookup_s=fresh_lookup_s,
         post_refresh_score_s=fresh_s)
    return revision


def boot(repo, n, stage, state, layout):
    started = time.monotonic()
    sys.path.insert(0, str(repo))
    from fastapi.testclient import TestClient
    import webapp
    from mcp_server import config, scoring
    from tests.service_client import Session

    for name in ("httpx", "mcp", "mcp_server.prs_refresh"):
        logging.getLogger(name).setLevel(logging.WARNING)
    require(Path(webapp.__file__).resolve().parent, repo, "webapp archive")
    require(config.SCRIPT_DIR, repo, "config archive")
    with TestClient(webapp.app, base_url="http://127.0.0.1:8000", follow_redirects=False) as client:
        boot_s = time.monotonic() - started
        if stage == "serve":
            emit("runtime", scoring_version=scoring.SCORING_VERSION)
            genome, revision = initial(client, n, repo, layout)
            revision = refresh(client, genome, n, revision)
            state.write_text(json.dumps({"genome": str(genome), "revision": revision}))
        else:
            previous = json.loads(state.read_text())
            genome = Path(previous["genome"])
            require(config.genome_db_path(), str(genome), "restart publication")
            view = client.get("/status/" + genome.parent.name)
            require(view.status_code, 200, "restart status HTTP result")
            outcomes = {**dict.fromkeys(REQUIRED, "done"), **dict.fromkeys(SKIPPED, "skipped")}
            projections.validate_projection(view.json(), outcomes, layout, recovered=True)
            session = Session(client)
            _, score_s = score_request(session, n, updated=True)
            lookup_s = lookup(session, 1, 5)
            require(validate_cache(genome, n, updated=True), previous["revision"], "restart reused rows")
            from mcp_server import prs_refresh

            with prs_refresh._refresh_lock:
                require(list(prs_refresh._refreshing), [], "restart has no rebuild in flight")
            log = genome.parent / "prs_refresh.log"
            require(log.read_text().count("PRS refresh started"), 1, "restart rebuilt zero scores")
            emit("restart", startup_s=boot_s, restart_s=time.monotonic() - started, score_s=score_s,
                 lookup_s=lookup_s, rebuilds=0)


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fingerprints(path):
    return {str(file.relative_to(path)): {"bytes": file.stat().st_size, "sha256": file_hash(file)}
            for file in sorted(path.rglob("*")) if file.is_file()}


def cgroup():
    line, = [line for line in Path("/proc/self/cgroup").read_text().splitlines() if line.startswith("0::")]
    return Path("/sys/fs/cgroup") / line[3:].lstrip("/")


def memory_events(group):
    return {key: int(count) for key, count in
            (line.split() for line in (group / "memory.events").read_text().splitlines())}


def disk_bytes(root, group):
    # Include open temporary files that were unlinked (e.g. spooled uploads).
    seen = set()
    total = 0

    def add(path):
        nonlocal total
        try:
            stat = path.stat()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            return
        key = stat.st_dev, stat.st_ino
        if key not in seen:
            seen.add(key)
            total += stat.st_blocks * 512

    for directory, _, filenames in os.walk(root):
        for name in filenames:
            add(Path(directory, name))
    for pid in (group / "cgroup.procs").read_text().splitlines():
        for fd in Path(f"/proc/{pid}/fd").glob("*"):
            try:
                target = os.readlink(fd)
            except (FileNotFoundError, ProcessLookupError, PermissionError):
                continue
            if target.startswith(str(root) + "/") and target.endswith(" (deleted)"):
                add(fd)
    return total


@contextmanager
def observe_trial(work):
    group = cgroup()
    require(int((group / "memory.max").read_text()), CAP, "dedicated cgroup memory.max")
    start = time.monotonic()
    before = memory_events(group)
    stop = threading.Event()
    initial_disk = disk_bytes(work, group)
    peak = initial_disk

    def sample():
        nonlocal peak
        while not stop.wait(0.25):
            peak = max(peak, disk_bytes(work, group))

    def terminated(signum, _frame):
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, terminated)
    watcher = threading.Thread(target=sample, daemon=True)
    watcher.start()
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)
        stop.set()
        watcher.join()
        after = memory_events(group)
        end = disk_bytes(work, group)
        emit("resources", elapsed_s=time.monotonic() - start, memory_limit_bytes=CAP,
             memory_peak_bytes=int((group / "memory.peak").read_text()),
             memory_events={key: value - before[key] for key, value in after.items()},
             allocated_disk_peak_sampled_bytes=max(peak, end), allocated_disk_start_bytes=initial_disk,
             allocated_disk_final_bytes=end, disk_sample_s=0.25,
             cpu_set=sorted(os.sched_getaffinity(0)))


def child(*args, cwd, tmp):
    env = {**os.environ, "HOME": str(tmp), "TMPDIR": str(tmp)}
    subprocess.run([sys.executable, DRIVER, *map(str, args)], cwd=cwd, env=env, check=True)


def trial_in_unit(repo, source, n, layout):
    tmp = repo.parent / "tmp"
    tmp.mkdir()
    with observe_trial(repo.parent):
        # Copy under the same memory cap as the service. This includes setup
        # and page cache in the conservative whole-trial peak.
        shutil.copytree(source, repo, dirs_exist_ok=True)
        expected = fingerprints(source)
        copied = {name: {"bytes": (repo / name).stat().st_size, "sha256": file_hash(repo / name)}
                  for name in expected}
        require(copied, expected, "trial fixture identity")
        emit("trial_inputs", files=copied)
        state = repo.parent / "warm.json"
        child("_serve", n, state, layout, cwd=repo, tmp=tmp)
        child("_restart", n, state, layout, cwd=repo, tmp=tmp)


def archive(revision, repo):
    repo.mkdir()
    with subprocess.Popen(["git", "archive", revision], cwd=ROOT, stdout=subprocess.PIPE) as git:
        with tarfile.open(fileobj=git.stdout, mode="r|") as files:
            files.extractall(repo, filter="data")
        require(git.wait(), 0, "git archive exit status")


def resolve(ref):
    return subprocess.check_output(
        ["git", "rev-parse", "--verify", "--end-of-options", ref + "^{commit}"],
        cwd=ROOT, text=True).strip()


def unit(action, *args, cpus, repo, timeout):
    cmd = ["systemd-run", "--user", "--pipe", "--collect", "--wait", "-p", "MemoryAccounting=yes",
           "-p", f"MemoryMax={CAP}", "-p", "MemorySwapMax=0", "-p", "OOMPolicy=continue",
           "-p", f"RuntimeMaxSec={timeout}", "-p", "TimeoutStopSec=5",
           "/usr/bin/env", "-i", f"PATH={os.environ['PATH']}", "LC_ALL=C.UTF-8",
           f"PYTHONPATH={repo / 'tests' / 'isolated'}", "PYTHONDONTWRITEBYTECODE=1",
           "PYTHONNOUSERSITE=1", "PYTHONHASHSEED=37", "GENOSCOPE_USAGE_LOG=off",
           "GENOSCOPE_REQUIRE_AUTH=0", "GENOSCOPE_AS_SIGNING_KEY=" + secrets.token_hex(32),
           f"HOME={repo.parent}", f"TMPDIR={repo.parent}",
           "taskset", "-c", ",".join(map(str, cpus)), sys.executable, "-u", DRIVER, action,
           *map(str, args)]
    events = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        for line in proc.stdout:
            try:
                payload = json.loads(line)
            except json.JSONDecodeError:
                print(line, file=sys.stderr, end="", flush=True)
                continue
            events[payload["event"]] = payload
            print(line, end="", flush=True)
        return proc.wait(), events


def summarize(results):
    paths = {
        "upload_s": ("initial", "upload_s"),
        "initial_precompute_s": ("initial", "precompute_s"),
        "initial_lookup_median_s": ("initial", "lookup_s", "median"),
        "initial_lookup_p95_s": ("initial", "lookup_s", "p95"),
        "initial_score_s": ("initial", "score_s"),
        "refresh_s": ("refresh", "refresh_s"),
        "refresh_lookup_median_s": ("refresh", "concurrent_lookup_s", "median"),
        "refresh_lookup_p95_s": ("refresh", "concurrent_lookup_s", "p95"),
        "restart_s": ("restart", "restart_s"),
        "restart_lookup_s": ("restart", "lookup_s"),
        "restart_score_s": ("restart", "score_s"),
        "post_refresh_lookup_s": ("refresh", "post_refresh_lookup_s"),
        "post_refresh_score_s": ("refresh", "post_refresh_score_s"),
        "memory_peak_bytes": ("resources", "memory_peak_bytes"),
        "disk_peak_sampled_bytes": ("resources", "allocated_disk_peak_sampled_bytes"),
    }
    medians = {}
    for label, trials in results.items():
        data = {}
        for metric, path in paths.items():
            samples = []
            for trial in trials:
                value = trial
                for field in path:
                    value = value[field]
                samples.append(value)
            data[metric] = median(samples)
        medians[label] = data
    changes = {}
    if "candidate" in medians:
        changes = {metric: medians["candidate"][metric] / baseline - 1
                   for metric, baseline in medians["baseline"].items() if baseline}
    emit("medians", values=medians, candidate_change=changes,
         warnings=[name for name, change in changes.items() if change > 0.20])


def versions(cpus):
    cpu_model = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                     if line.startswith("model name"))
    packages = ("fastapi", "starlette", "httpx", "mcp", "numpy", "pydantic", "mcp-oauth")
    tools = ("bcftools", "samtools", "bgzip", "tabix")
    return dict(cpu_model=cpu_model, cpu_set=cpus, platform=platform.platform(),
                python=platform.python_version(), sqlite=sqlite3.sqlite_version,
                dependencies={name: version(name) for name in packages},
                tools={name: subprocess.check_output([name, "--version"], text=True, errors="replace").splitlines()[0]
                       for name in tools})


def benchmark(args):
    available = os.sched_getaffinity(0)
    cpus = tuple(map(int, args.cpus.split(","))) if args.cpus else tuple(sorted(available)[:2])
    if len(set(cpus)) != 2 or not set(cpus) <= available:
        raise ValueError("specify two distinct available CPUs")
    refs = {"baseline": resolve(args.baseline)}
    if args.candidate:
        refs["candidate"] = resolve(args.candidate)
    layouts = {"baseline": projections.baseline_layout(refs["baseline"], args.baseline_layout)}
    if "candidate" in refs:
        layouts["candidate"] = projections.CURRENT
    emit("configuration", **versions(cpus), revisions=refs, fixture_revision=SAFE,
         phase_layouts=layouts, projection_sha256=file_hash(Path(projections.__file__)),
         driver_sha256=file_hash(DRIVER), budget_bytes=BUDGET, trials=args.pairs,
         timeout_s=args.timeout, hash_seed=37, scope="synthetic capacity")
    all_passed = True
    args.scratch = args.scratch.resolve()
    args.scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="prs-scale-", dir=args.scratch) as root:
        work = Path(root)
        fixture_repo = work / "generator"
        archive(SAFE, fixture_repo)
        for case in args.case or CASES:
            n = CASES[case]
            source = work / case
            rc, _ = unit("_generate", fixture_repo, source, n, cpus=cpus, repo=fixture_repo,
                         timeout=args.timeout)
            if rc:
                emit("fixture_failed", case=case, exit_code=rc)
                all_passed = False
                continue
            emit("fixture", case=case, files=fingerprints(source))
            results = {label: [] for label in refs}
            for repeat in range(1, args.pairs + 1):
                order = list(refs.items())
                if repeat % 2 == 0:
                    order.reverse()
                for label, revision in order:
                    with tempfile.TemporaryDirectory(prefix="trial-", dir=work) as trial:
                        repo = Path(trial) / "repo"
                        archive(revision, repo)
                        emit("trial_start", case=case, repeat=repeat, revision=revision, label=label,
                             phase_layout=layouts[label])
                        rc, events = unit("_trial", repo, source, n, layouts[label], cpus=cpus, repo=repo,
                                          timeout=args.timeout)
                        resources = events.get("resources", {})
                        cap_peak = resources.get("memory_peak_bytes")
                        oom = any(resources.get("memory_events", {}).get(key, 0)
                                  for key in ("oom", "oom_kill", "oom_group_kill"))
                        complete = (not rc and all(stage in events for stage in
                                                    ("initial", "refresh", "restart", "resources")))
                        within_budget = cap_peak is not None and cap_peak <= BUDGET
                        emit("trial_end", case=case, repeat=repeat, label=label, revision=revision,
                             exit_code=rc, complete=complete, memory_peak_bytes=cap_peak, oom=oom,
                             within_memory_budget=within_budget)
                        all_passed &= complete and within_budget and not oom
                        if complete:
                            results[label].append(events)
            if all(len(samples) == args.pairs for samples in results.values()):
                summarize(results)
            else:
                emit("incomplete", case=case, completed={k: len(v) for k, v in results.items()})
            shutil.rmtree(source)
    return 0 if all_passed else 1


def main():
    args = sys.argv[1:]
    if args and args[0] == "_generate":
        repo, source, n = args[1:]
        sys.path.insert(0, repo)
        build_inputs(Path(source), int(n))
    elif args and args[0] == "_trial":
        repo, source, n, layout = args[1:]
        trial_in_unit(Path(repo), Path(source), int(n), layout)
    elif args and args[0] in ("_serve", "_restart"):
        stage, n, state, layout = args
        boot(Path.cwd(), int(n), stage[1:], Path(state), layout)
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--scratch", type=Path, required=True, help="directory on disk for synthetic trials")
        parser.add_argument("--case", choices=CASES, action="append", help="repeat for multiple cases")
        parser.add_argument("--baseline", default=SAFE, help="local commit reference (default: SAFE)")
        parser.add_argument("--baseline-layout", choices=projections.LAYOUTS)
        parser.add_argument("--candidate", help="local commit reference for paired comparisons")
        parser.add_argument("--pairs", type=int, default=1, help="trials per revision and case")
        parser.add_argument("--cpus", help="two comma-separated CPU numbers (default: first two available)")
        parser.add_argument("--timeout", type=int, default=3600, help="per-unit wall timeout in seconds")
        parsed = parser.parse_args()
        if parsed.pairs < 1 or parsed.timeout < 1:
            parser.error("--pairs and --timeout must be positive")
        raise SystemExit(benchmark(parsed))


if __name__ == "__main__":
    main()
