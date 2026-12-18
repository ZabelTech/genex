"""Offline inventory and disposable Docker rehearsal. See DEPLOY.md.

Only inventory reads an operator-supplied path. The exercise writes exclusively
to fresh volumes. A retained rollback fixture is mounted read-only on reuse.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import time
from collections.abc import Iterator
from contextlib import closing, contextmanager
from pathlib import Path
from typing import Any
from unittest.mock import patch

ROOT = Path("/data")
UPLOADS = ROOT / "uploads"
PRS = ROOT / "data/prs.db"
RESULT = "result.sqlite"


def manifest(root: Path) -> dict[str, str]:
    """Fail on links, special files and unreadable subtrees. Hash file contents."""
    files = {}

    def visit(path: Path) -> None:
        key = str(path.relative_to(root))
        path.lstat()
        if path.is_symlink():
            raise ValueError(f"Unexpected symlink {key}")
        if path.is_dir():
            files[key] = "directory"
            for child in sorted(path.iterdir()):
                visit(child)
        elif path.is_file():
            with path.open("rb") as stream:
                files[key] = hashlib.file_digest(stream, "sha256").hexdigest()
        else:
            raise ValueError(f"Unexpected special file {key}")

    visit(root)
    return files


def fingerprint(files: dict[str, str]) -> str:
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()


def standalone(path: Path) -> sqlite3.Connection:
    # immutable=1 would silently skip uncheckpointed commits.
    for suffix in ("-wal", "-journal", "-shm"):
        if Path(str(path) + suffix).exists():
            raise ValueError(f"Recover a separate copy before inventorying {path}")
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)


def inspect_genome(path: Path, *, direct: bool = False) -> dict[str, Any]:
    from mcp_server import publication
    from mcp_server.coverage import coverage_metadata
    from mcp_server.errors import GenoscopeError
    from mcp_server.sqlite_checks import has_table

    job = path.parent
    info: dict[str, Any] = {
        "vcf": [n for n in ("input.vcf", "input.vcf.gz") if (job / n).is_file()],
        "bed": [n for n in ("callable.bed", "callable.bed.gz") if (job / n).is_file()],
        "state": "no-result",
    }
    if not path.is_file():
        return info
    info["state"] = "incompatible"
    try:
        with closing(standalone(path)) as db:
            if db.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
                return info
            stamp, pid, bound = publication._identity(db)
            info.update(stamp=stamp, publication_id=pid, bound_job=bound,
                        build=dict(db.execute("SELECT key,value FROM meta WHERE key='build'")).get("build"),
                        proof_present=bool(db.execute("SELECT 1 FROM meta WHERE key='literature_v1'").fetchone()),
                        snapshot_bytes=db.execute("PRAGMA page_size").fetchone()[0] *
                                       db.execute("PRAGMA page_count").fetchone()[0])
            if not direct and stamp == "pending":
                info["state"] = "pending"
                return info
            if has_table(db, "callable_regions"):
                info["coverage"], info["revision"] = coverage_metadata(db)
            publication.require_genome_schema(db)
            publication._require_direct_build(db)
            info["variants"] = db.execute("SELECT count(*) FROM variants").fetchone()[0]
            if direct:
                info["state"] = "direct"
            elif not publication._complete(stamp):
                info["state"] = "unmarked"
            elif pid is None and bound is None:
                info["state"] = "marked"
            elif bound == job.name and isinstance(pid, str) and re.fullmatch("[0-9a-f]{32}", pid):
                info["state"] = "bound"
    except (sqlite3.Error, GenoscopeError):
        pass
    return info


def inventory(root: Path, direct: Path | None = None) -> dict[str, Any]:
    """Read only a stopped, standalone tree. Never open a registry-selected database."""
    from mcp_server import publication

    if not root.is_dir():
        raise ValueError("Expected a volume root")
    files = manifest(root)
    uploads = root / "uploads"
    pointer = publication._read_registry(uploads)
    report: dict[str, Any] = {
        "manifest": files, "sha256": fingerprint(files),
        "bytes": sum((root / k).stat().st_size for k, v in files.items() if v != "directory"),
        "registry": pointer.state, "registry_job": pointer.job_id,
        "jobs": {p.name: inspect_genome(p / RESULT) for p in sorted(uploads.iterdir())
                 if p.is_dir()} if uploads.exists() else {},
        "catalogs": {},
    }
    if pointer.job_id:
        path = uploads / pointer.job_id / RESULT
        info = report["jobs"].get(pointer.job_id, {})
        if (info.get("state") != "bound" or pointer.publication_id != info["publication_id"]
                or path.stat().st_ino != pointer.inode):
            report["registry"] = "unavailable"
    if direct is not None:
        if direct.is_absolute() or ".." in direct.parts or not (root / direct).is_file():
            raise ValueError("Supply the direct database relative to the inventory root")
        report["direct"] = inspect_genome(root / direct, direct=True)
    for name in files:
        path = root / name
        if path.parent == root / "data" and path.suffix in (".db", ".sqlite"):
            with closing(standalone(path)) as db:
                versions = {"user_version": db.execute("PRAGMA user_version").fetchone()[0]}
                if db.execute("SELECT 1 FROM sqlite_master WHERE name='prs_meta'").fetchone():
                    versions.update(db.execute("SELECT key,value FROM prs_meta"))
                report["catalogs"][name] = versions
    return report


def check_capacity(report: dict[str, Any], free: int, scratch: int, transfers: int) -> int:
    """Minimum additional bytes for two copies, rebuilds and concurrent exports."""
    if min(free, scratch, transfers) < 0:
        raise ValueError("Negative space estimate")
    genomes = [*report["jobs"].values(), report.get("direct", {})]
    largest = max(g.get("snapshot_bytes", 0) for g in genomes)
    required = 2 * report["bytes"] + scratch + transfers * largest
    if free < required:
        raise ValueError(f"Insufficient space, need at least {required} bytes, have {free}")
    return required


def sources(job: Path, info: dict[str, Any], *, provided: bool) -> tuple[Path, Path | None]:
    if (len(info["vcf"]) != 1 or len(info["bed"]) != int(provided)
            or (info.get("coverage") == "provided" and not provided)
            or any(not (job / name).stat().st_size for name in info["vcf"] + info["bed"])):
        raise ValueError("Missing or ambiguous source VCF or coverage")
    return job / info["vcf"][0], job / info["bed"][0] if provided else None


# Below this point, all data and credentials are synthetic.
def twice(case: str, direct: Path | None = None) -> dict[str, Any]:
    before = manifest(ROOT)
    report = inventory(ROOT, direct)
    assert report == inventory(ROOT, direct)
    assert before == report["manifest"] == manifest(ROOT)
    print(case, json.dumps(report, sort_keys=True))
    return report


@contextmanager
def service() -> Iterator[Any]:
    from tests import image_service as probe
    from tests.service_client import auth_environment, client, signing_key

    env = auth_environment(probe.BASE, signing_key())
    with patch.dict(os.environ, env), subprocess.Popen(
        ["uvicorn", "webapp:app", "--port", "8080", "--log-level", "warning"],
    ) as server:
        try:
            with client(probe.BASE) as http:
                probe.health(http, os.environ["GIT_COMMIT_SHA"])
                yield http
        finally:
            server.terminate()
            server.wait(timeout=30)


def verify_result() -> None:
    from mcp_server import config
    from mcp_server.coverage import coverage_metadata

    with closing(config.connect_ro("genome")) as db:
        assert dict(db.execute("SELECT key,value FROM meta"))["subject_name"] == "A"
        assert db.execute("SELECT count(*) FROM variants").fetchone()[0] == 2
        assert tuple(db.execute("SELECT alt,gt FROM variants WHERE rsid='rs53576'").fetchone()) == ("G", "0/1")
        assert coverage_metadata(db)[0] == "provided"
        assert db.execute("SELECT raw_score FROM prs_precomputed").fetchone()[0] == 0.25
    print("Verified", os.environ["GIT_COMMIT_SHA"], "A, 2 variants, G 0/1, provided coverage, score 0.25")


def seed_old() -> None:
    from build_prs_models import SCHEMA
    from tests import image_service as probe

    with closing(sqlite3.connect(PRS)) as db, db:
        db.executescript(SCHEMA)
        db.execute("INSERT INTO prs_scores(score_id,variants_number) VALUES ('test',1)")
        db.execute("INSERT INTO prs_models VALUES ('test','3',5,'G','A',0.25,0.2,'A')")
        db.execute("INSERT INTO prs_meta VALUES ('distributions_version','3')")
    with service() as http:
        job = probe.upload(http, "A")
        probe.wait_until("legacy job", lambda: probe.get(http, "/status/" + job)["state"] == "done")
        assert probe.get(http, "/current") == {"job_id": job}
        probe.check_variant(http, "A")
    verify_result()
    print("Rollback fixture", job, fingerprint(manifest(ROOT)))


def activate(job: str, *args: str) -> None:
    subprocess.run([sys.executable, "-m", "mcp_server.publication", "activate", job, *args],
                   check=True, timeout=30)


def forward() -> None:
    from mcp_server import artifacts, prs_store, publication
    from mcp_server.errors import GenoscopeError
    from tests import image_service as probe
    from tests.service_client import expect

    old, = UPLOADS.iterdir()
    legacy = twice("marked")
    assert legacy["sha256"] == os.environ["SOURCE_SHA256"]
    assert legacy["registry"] == "migration_required"
    assert legacy["jobs"][old.name]["state"] == "marked"
    assert legacy["catalogs"]["data/prs.db"]["distributions_version"] == "3"
    with closing(standalone(PRS)) as db:
        assert not prs_store.distributions_current(db)
    direct = ROOT / "direct"
    shutil.copytree(old, direct)
    target = direct / RESULT
    os.environ["GENOME_DB"] = str(target)
    assert twice("direct", target.relative_to(ROOT))["direct"]["state"] == "direct"
    verify_result()
    del os.environ["GENOME_DB"]

    # Synthesize older and interrupted layouts on the disposable copy only.
    unmarked = ROOT / "archive"
    shutil.copytree(old, unmarked)
    with closing(sqlite3.connect(unmarked / RESULT)) as db, db:
        db.execute("DELETE FROM meta WHERE key='published_ns'")
    old.rename(ROOT / "saved")
    assert twice("empty")["registry"] == "empty"
    raw = UPLOADS / "unmarked"
    unmarked.rename(raw)
    assert twice("unmarked")["jobs"][raw.name]["state"] == "unmarked"
    (ROOT / "saved").rename(old)
    pending = UPLOADS / "interrupted"
    shutil.copytree(old, pending)
    with closing(sqlite3.connect(pending / RESULT)) as db, db:
        db.execute("UPDATE meta SET value='pending' WHERE key='published_ns'")
    mixed = twice("mixed")
    assert mixed["jobs"][pending.name]["state"] == "pending"
    assert publication.resolve(UPLOADS).state == "migration_required"
    for job, adopt in ((old, False), (raw, True), (pending, True)):
        try:
            publication.activate(UPLOADS, job.name, adopt_legacy=adopt)
        except GenoscopeError:
            assert publication.resolve(UPLOADS).state == "migration_required"
        else:
            raise AssertionError("Unexpected activation")

    activate(old.name, "--adopt-legacy")
    assert publication.resolve(UPLOADS).job_id == old.name
    assert (old / "pmids.tsv").exists() and not artifacts.read(old)
    assert not prs_store.precompute_fresh(str(old / RESULT), str(PRS))
    subprocess.run([sys.executable, "build_prs_precomputed.py", "--genome", str(old / RESULT),
                    "--prs", str(PRS), "--if-stale"], check=True, timeout=60)
    assert prs_store.precompute_fresh(str(old / RESULT), str(PRS))
    verify_result()
    vcf, bed = sources(raw, mixed["jobs"][raw.name], provided=True)
    assert bed and vcf.read_text() == probe.A and bed.read_text() == "chr3\t0\t12\t30\n"
    original = manifest(raw)
    with service() as http:
        expect(http.get(f"/download/{old.name}/pmids"), 404)
        expect(http.get(f"/download/{pending.name}/sqlite"), 404)
        probe.check_download(http, old.name, probe.meta(old.name))
        response = http.post("/upload", data={"name": "A"}, files={
            "file": (vcf.name, vcf.read_bytes()), "coverage": (bed.name, bed.read_bytes())})
        new = expect(response, 202).json()["job_id"]
        probe.wait_until("reprocessing", lambda: probe.get(http, "/status/" + new)["state"] == "done")
        assert probe.get(http, "/current")["active_job_id"] == new
        probe.check_variant(http, "A")
        probe.check_download(http, new, probe.meta(new))
        expect(http.get(f"/download/{new}/pmids"), 200)
    assert original == manifest(raw)
    assert prs_store.precompute_fresh(str(UPLOADS / new / RESULT), str(PRS))
    verify_result()
    assert twice("migrated")["registry_job"] == new
    registry = UPLOADS / publication.REGISTRY
    with patch("os.replace", side_effect=OSError("switch failed")):
        try:
            publication.activate(UPLOADS, old.name)
        except OSError:
            assert publication.resolve(UPLOADS).job_id == new
        else:
            raise AssertionError("Expected failed registry replacement")
    for damaged in (False, True):
        if damaged:
            registry.write_text("{}")
        else:
            registry.unlink()
        assert twice("damaged" if damaged else "lost")["registry"] == "unavailable"
        assert publication.resolve(UPLOADS).state == "unavailable"
        activate(new)
        assert publication.resolve(UPLOADS).job_id == new
        verify_result()
    print("Migrated bytes on disk", subprocess.check_output(["du", "-sB1", ROOT], text=True).strip())


def rehearse(old: str, candidate: str, volume: str | None, expected: str | None,
             old_commit: str, candidate_commit: str) -> None:
    for image, commit in ((old, old_commit), (candidate, candidate_commit)):
        if not re.fullmatch(r"sha256:[0-9a-f]{64}", image):
            raise ValueError("Use full local Docker image IDs")
        env = subprocess.check_output(["docker", "image", "inspect", "--format", "{{json .Config.Env}}", image])
        versions = [v for v in json.loads(env) if v.startswith("GIT_COMMIT_SHA=")]
        if not re.fullmatch(r"[a-f0-9]{40}", commit) or versions != ["GIT_COMMIT_SHA=" + commit]:
            raise ValueError(f"Image {image} does not match expected commit {commit}")
        print(image, commit, flush=True)
    scripts = subprocess.check_output([
        "git", "archive", "HEAD", "tests/__init__.py", "tests/test_e2e_ingest.py", "tests/image_service.py",
        "tests/service_client.py", "tests/rehearse_migration.py"])
    print("Probe archive sha256", hashlib.sha256(scripts).hexdigest(), flush=True)

    def fresh() -> str:
        return subprocess.check_output(["docker", "volume", "create"], text=True).strip()

    def run(image: str, mount: str, command: str, *extra: str, capture: bool = False) -> bytes:
        result = subprocess.run(["docker", "run", "--rm", "-i", "--network=none", "-v", mount,
                        "-e", "PYTHONPATH=/tmp", "-e", "GENOSCOPE_USAGE_LOG=off",
                        "--entrypoint", "sh", *extra, image, "-ec", "tar -C /tmp -xf -; " + command],
                       input=scripts, timeout=240, check=True, stdout=subprocess.PIPE if capture else None)
        return result.stdout or b""

    invoke = "python -c 'from tests.rehearse_migration import "
    if (volume is None) != (expected is None):
        raise ValueError("Supply both fixture volume ID and manifest hash, or neither")
    if volume is None:
        volume = fresh()
        print("Retain rollback", old, volume, flush=True)
        run(old, volume + ":/data", "python -c 'from tests.image_service import seed; seed()'; exec /app/entrypoint.sh " +
            invoke + "seed_old; seed_old()'")
    else:
        if not re.fullmatch(r"[a-f0-9]{64}", volume):
            raise ValueError("Expected a disposable fixture volume ID")
        subprocess.run(["docker", "volume", "inspect", volume], check=True, stdout=subprocess.DEVNULL)
    source = volume + ":/data:ro"
    check = invoke + "verify_result, fingerprint, manifest, ROOT; verify_result(); print(fingerprint(manifest(ROOT)))'"

    def verify_source() -> str:
        output = run(old, source, check, "--user", "appuser", capture=True).decode()
        print(output, flush=True)
        return output.splitlines()[-1]

    digest = verify_source()
    if expected is not None and digest != expected:
        raise ValueError("Wrong rollback fixture")
    for attempt in (1, 2):
        copy = fresh()
        print("Forward", attempt, candidate, copy, flush=True)
        try:
            run(candidate, copy + ":/data", "cp -a /source/. /data/; chown appuser /data; exec /app/entrypoint.sh " +
                invoke + "forward; forward()'", "-v", volume + ":/source:ro",
                "-e", "SOURCE_SHA256=" + digest)
        finally:
            subprocess.run(["docker", "volume", "rm", copy], check=True)
    start = time.monotonic()
    if verify_source() != digest:
        raise AssertionError("Rollback fixture changed")
    print("Read-only rollback probe seconds", time.monotonic() - start)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(required=True, dest="mode")
    scan = modes.add_parser("inventory")
    scan.add_argument("root", type=Path)
    scan.add_argument("--direct", type=Path)
    scan.add_argument("--destination", type=Path, required=True)
    scan.add_argument("--scratch-bytes", type=int, required=True)
    scan.add_argument("--transfers", type=int, required=True)
    scan.add_argument("--reprocess", nargs=2, metavar=("JOB", "COVERAGE"), action="append", default=[])
    exercise = modes.add_parser("rehearse")
    exercise.add_argument("old")
    exercise.add_argument("candidate")
    exercise.add_argument("--old-commit", required=True)
    exercise.add_argument("--candidate-commit", required=True)
    exercise.add_argument("--volume")
    exercise.add_argument("--sha256")
    args = parser.parse_args()
    if args.mode == "rehearse":
        rehearse(args.old, args.candidate, args.volume, args.sha256, args.old_commit, args.candidate_commit)
    else:
        report = inventory(args.root, args.direct)
        free = shutil.disk_usage(args.destination).free
        print(json.dumps(report, sort_keys=True, indent=2))
        for job, coverage in args.reprocess:
            if job not in report["jobs"] or coverage not in ("provided", "none"):
                parser.error("Use --reprocess JOB provided|none for each source job")
            sources(args.root / "uploads" / job, report["jobs"][job], provided=coverage == "provided")
        required = check_capacity(report, free, args.scratch_bytes, args.transfers)
        print(f"Additional bytes required {required}, available {free}", file=sys.stderr)


if __name__ == "__main__":
    main()
