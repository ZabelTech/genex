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
BASELINE_COMMIT = "381e361ec917d344ef596d3d1e3cf63cc741a610"
# (distribution version, coverage version, summary version, registry present)
PREDECESSORS = {
    "12ce32d1d9d02051c576012bdd353cfd964ad151": (3, 1, 3, False),
    "9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5": (4, 1, 3, True),
    BASELINE_COMMIT: (4, 5, 4, True),
}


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


def derived(db: sqlite3.Connection, catalog: tuple[str, set[str]] | None) -> dict[str, Any]:
    """Keep provenance, cache validity and publication state separate."""
    from mcp_server import prs_store, variant_identity, variant_stats
    from mcp_server.sqlite_checks import has_table

    meta = dict(db.execute("SELECT key,value FROM meta"))
    bundle = variant_identity.catalog_bundle(db)
    stats = meta.get("genome_summary_stats")
    try:
        version = json.loads(stats).get("stats_version")
    except (AttributeError, TypeError, ValueError, RecursionError):
        version = None
    report = {
        "subject": meta.get("subject_name"),
        "rsid_bundle": bundle,
        "matched_rows": db.execute("SELECT count(*) FROM variants WHERE " +
                                   variant_identity.MATCHED).fetchone()[0] if bundle else 0,
        "summary_version": version,
        "summary_current": variant_stats.stored_stats(db, stats) is not None,
        "score_signatures": [],
        "score_revision": None,
    }
    if has_table(db, "prs_precomputed"):
        columns = {r[1] for r in db.execute("PRAGMA table_info(prs_precomputed)")}
        report["score_rows"] = db.execute("SELECT count(*) FROM prs_precomputed").fetchone()[0]
        if "catalog_sig" in columns:
            report["score_signatures"] = [r[0] for r in db.execute(
                "SELECT DISTINCT catalog_sig FROM prs_precomputed ORDER BY catalog_sig")]
        if catalog:
            snapshot = prs_store.read_snapshot(db, *catalog)
            if snapshot:
                report["score_revision"] = snapshot.revision
    return report


def inspect_genome(path: Path, catalog: tuple[str, set[str]] | None = None,
                   *, direct: bool = False) -> dict[str, Any]:
    from mcp_server import prs_store, publication
    from mcp_server.coverage import coverage_metadata
    from mcp_server.errors import GenoscopeError
    from mcp_server.sqlite_checks import has_table

    job = path.parent
    info: dict[str, Any] = {
        "vcf": [n for n in ("input.vcf", "input.vcf.gz") if (job / n).is_file()],
        "bed": [n for n in ("callable.bed", "callable.bed.gz") if (job / n).is_file()],
        "state": "no-result",
        "decision": "unknown",
    }
    if not path.is_file():
        return info
    info["state"] = "incompatible"
    try:
        with closing(standalone(path)) as db:
            if db.execute("PRAGMA quick_check(1)").fetchone() != ("ok",):
                return info
            # A contradiction is identifiable even on an interrupted or
            # unmarked job. Lack of metadata cannot turn it into a clean job.
            if has_table(db, "callable_regions") and db.execute(
                    "SELECT 1 FROM callable_regions WHERE status='callable' AND "
                    "typeof(mean_dp) IN ('integer','real') AND mean_dp=0 LIMIT 1").fetchone():
                info["decision"] = "affected"
            stamp, pid, bound = publication._identity(db)
            info.update(stamp=stamp, publication_id=pid, bound_job=bound,
                        build=dict(db.execute("SELECT key,value FROM meta WHERE key='build'")).get("build"),
                        proof_present=bool(db.execute("SELECT 1 FROM meta WHERE key='literature_v1'").fetchone()),
                        snapshot_bytes=db.execute("PRAGMA page_size").fetchone()[0] *
                                       db.execute("PRAGMA page_count").fetchone()[0])
            publication.require_storage_build(db, direct=direct)
            if not direct and stamp == "pending":
                info["state"] = "pending"
                return info
            if has_table(db, "callable_regions"):
                info["coverage"], info["revision"] = coverage_metadata(db)
            publication.require_genome_schema(db)
            info["variants"] = db.execute("SELECT count(*) FROM variants").fetchone()[0]
            info.update(derived(db, catalog))
            if direct:
                info["state"] = "direct"
            elif not publication._complete(stamp):
                info["state"] = "unmarked"
            elif pid is None and bound is None:
                info["state"] = "marked"
            elif bound == job.name and isinstance(pid, str) and re.fullmatch("[0-9a-f]{32}", pid):
                info["state"] = "bound"
            # Keep publication state distinct from the ability to export old
            # cache bytes. Catalog freshness is reported separately.
            prs_store.require_exportable_scores(db)
            if info["state"] in ("marked", "bound", "direct"):
                info["decision"] = "clean"
    except (sqlite3.Error, GenoscopeError, OSError):
        pass
    return info


def inventory(root: Path, direct: Path | None = None) -> dict[str, Any]:
    """Read only a stopped, standalone tree. Never open a registry-selected database."""
    from mcp_server import prs_store, publication, scoring, variant_stats

    if not root.is_dir():
        raise ValueError("Expected a volume root")
    files = manifest(root)
    uploads = root / "uploads"
    pointer = publication._read_registry(uploads)
    catalog = None
    prs = root / "data/prs.db"
    if prs.is_file():
        with closing(standalone(prs)) as db:
            catalog = (prs_store.precompute_sig(str(prs)), prs_store.catalog_score_ids(db))
    report: dict[str, Any] = {
        "manifest": files, "sha256": fingerprint(files),
        "bytes": sum((root / k).stat().st_size for k, v in files.items() if v != "directory"),
        "registry": pointer.state, "registry_job": pointer.job_id,
        "generation": pointer.generation,
        "reference": {k: v for k, v in files.items() if k.startswith("ref/")},
        "target_versions": {"summary": variant_stats.STATS_VERSION, "scoring": scoring.SCORING_VERSION,
                            "coverage": prs_store.COVERAGE_VERSION},
        "jobs": {p.name: inspect_genome(p / RESULT, catalog) for p in sorted(uploads.iterdir())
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
        report["direct"] = inspect_genome(root / direct, catalog, direct=True)
    for name in files:
        path = root / name
        if path.parent == root / "data" and path.suffix in (".db", ".sqlite"):
            with closing(standalone(path)) as db:
                versions = {"user_version": db.execute("PRAGMA user_version").fetchone()[0]}
                if db.execute("SELECT 1 FROM sqlite_master WHERE name='prs_meta'").fetchone():
                    versions.update(db.execute("SELECT key,value FROM prs_meta"))
                report["catalogs"][name] = versions
    entries = [*report["jobs"].values(), *([report["direct"]] if direct is not None else [])]
    report["counts"] = {key: sum(item["decision"] == key for item in entries)
                        for key in ("affected", "clean", "unknown")}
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
            or (info.get("coverage") == "estimated" and provided)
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
def service(*, pause: bool = False) -> Iterator[tuple[Any, subprocess.Popen]]:
    from tests import image_service as probe
    from tests.service_client import auth_environment, client, signing_key

    env = auth_environment(probe.BASE, signing_key())
    app = ["tests.image_service:paused_app", "--factory"] if pause else ["webapp:app"]
    with patch.dict(os.environ, env), subprocess.Popen(
        ["uvicorn", *app, "--port", "8080", "--log-level", "warning"],
    ) as server:
        try:
            with client(probe.BASE) as http:
                probe.health(http, os.environ["GIT_COMMIT_SHA"])
                yield http, server
        finally:
            if server.poll() is None:
                server.terminate()
                server.wait(timeout=30)


def catalog() -> None:
    """Independent synthetic distributions for the scoring version of this image."""
    from build_prs_models import SCHEMA
    from mcp_server.scoring import SCORING_VERSION

    # A and B both carry the observed allele at 3:5. Only A supplies measured
    # coverage at 3:4. With 25 panel entries the midranks are 20 and 2.
    with closing(sqlite3.connect(PRS)) as db, db:
        db.executescript(SCHEMA)
        for sid, pos, effect, ref, weight in (("PGS1", 5, "G", "A", 0.25), ("PGS2", 4, "A", "G", 1)):
            db.execute("INSERT INTO prs_scores VALUES (?, ?, ?, 'beta', 1, 'GRCh37', NULL)",
                       (sid, sid, sid))
            db.execute("INSERT INTO prs_models VALUES (?, '3', ?, ?, ?, ?, 0.8, ?)",
                       (sid, pos, effect, ref, weight, ref))
            panel = [0] + [weight] * 8 + [2 * weight] * 16
            payload = {"lattice": panel, "complete": True} if SCORING_VERSION == 5 else panel
            db.execute("INSERT INTO prs_distributions VALUES (?, 'EUR', ?, 'synthetic', 25)",
                       (sid, json.dumps(payload)))
        db.execute("INSERT INTO prs_meta VALUES ('distributions_version', ?)", (str(SCORING_VERSION),))


def originals(name: str) -> dict[str, tuple[str, str]]:
    from tests import image_service as probe

    if name == "A":
        return {"file": ("input.vcf", probe.A), "coverage": ("callable.bed", "chr3\t0\t12\t30\n")}
    assert name == "B"
    # An unlisted alternate allele carrying a misleading input identifier.
    sparse = probe.A.replace("chr1\t10\t.\tG\tA", "chr1\t10\trs999999\tG\tT")
    assert sparse != probe.A
    return {"file": ("input.vcf", sparse)}


def submit(http: Any, name: str, files: dict[str, tuple[str, str]], *, wait: bool = True) -> str:
    from tests import image_service as probe
    from tests.service_client import expect

    response = http.post("/upload", data={"name": name}, files=files)
    job = expect(response, 202).json()["job_id"]
    if wait:
        def finished() -> bool:
            status = probe.get(http, "/status/" + job)
            if status["state"] in ("queued", "running"):
                return False
            assert status["state"] == "done", status
            return True

        probe.wait_until("upload " + job, finished)
    return job


def compare(http: Any, job: str, name: str, *, prior: bool = False, restored: bool = False) -> None:
    from mcp_server import prs_store
    from mcp_server.schemas import DiscoverOut, ErrorOut, PrsOut, VariantsOut
    from tests import image_service as probe
    from tests.service_client import Session, expect

    legacy_ids = prior and os.environ["REHEARSAL_SOURCE_SHA"] != BASELINE_COMMIT
    current = probe.get(http, "/current")
    assert current.get("active_job_id", current["job_id"]) == job, current
    status = probe.get(http, "/status/" + job)
    values = probe.meta(job)
    copied_proof = restored and "literature_v1" in values
    expected = {"sqlite", "vcf"} if copied_proof else {"sqlite", "vcf", "pmids"}
    assert status["state"] == "done" and set(status["downloads"]) == expected, status
    assert prs_store.precompute_fresh(str(UPLOADS / job / RESULT), str(PRS))
    session = Session(http)
    summary = probe.summary(session)
    assert (summary.subject.name, summary.variants.total, summary.variants.heterozygous) == (name, 2, 1)
    assert summary.variants.no_rsid == int(not legacy_ids and name == "B")
    if name == "A":
        assert summary.coverage.callable_bases == 12
    probe.check_variant(http, "A")  # shared observed call
    row, = session.call("query_variant", VariantsOut, chrom="1", pos=10).variants
    assert (row.ref, row.alt, row.gt) == ("G", "A" if name == "A" else "T", "1/1")
    if name == "A":
        assert row.rsid == "rs1801133"
    elif legacy_ids:
        assert row.rsid == "rs999999"
    else:
        assert (row.rsid, row.submitted_id, row.rsid_status) == (None, "rs999999", "unmatched")
        assert session.call("query_variant", ErrorOut, rsid="rs999999").error_type == "not_found"
    if not prior:
        lifted = session.call("query_variant", VariantsOut, chrom="1", pos=201, build="GRCh38")
        assert lifted.variants == [row] and lifted.query_build == "GRCh38"

    scores = session.call("polygenic_scores", PrsOut, population="EUR")
    observed, absent = sorted(scores.factors, key=lambda x: x.score_id)
    assert (observed.score_id, observed.raw_score, observed.percentile) == ("PGS1", 0.25, 20)
    eligible = legacy_ids or name == "A"
    assert (absent.score_id, absent.raw_score, absent.variants_used, absent.percentile) == (
        "PGS2", 0, int(eligible), 2 if eligible else None)
    if not legacy_ids:
        assert observed.evidence.observed == 1
        assert absent.evidence.supplied_reference == int(eligible)
        assert absent.evidence.assumed == int(not eligible)
        assert absent.rank_withheld_reason == (None if eligible else "no_support")
        assert observed.selection_eligible and absent.selection_eligible == eligible
        assert absent.selection_excluded_reason == (None if eligible else "rank_withheld")
        assert scores.ranked_excluded == summary.annotation.polygenic_scores_ranked_excluded == 0
        assert summary.annotation.polygenic_scores_withheld == int(not eligible)
    assert summary.annotation.polygenic_scores_evaluated == 1 + int(eligible)
    deck = session.call("discover", DiscoverOut, lens="polygenic_extremes",
                        population="EUR", min_evidence="B")
    grades = [(x.id, x.evidence.grade) for x in deck.insights]
    assert grades == ([("PGS2", "B")] if eligible else []), grades
    digest = probe.check_download(http, job, values, resume="publication_id" in values)
    pmids = expect(http.get(f"/download/{job}/pmids"), 404 if copied_proof else 200)
    ids = {line.split("\t")[0] for line in pmids.text.splitlines()[1:]} if not copied_proof else set()
    if not copied_proof:
        assert ids == {"rs53576"} | ({row.rsid} if row.rsid else set()), ids
    vcf = expect(http.get(f"/download/{job}/vcf"), 200)
    assert vcf.content == (UPLOADS / job / "input.rsid.vcf.gz").read_bytes()
    print("Compared", name, job, "1:10", row.rsid, "3:5 observed", observed.percentile,
          "3:4", absent.percentile, getattr(absent, "rank_withheld_reason", None),
          "grades", grades, "sqlite SHA256", digest, "PMID inputs", sorted(ids) or "copy proof invalid")


def seed_old() -> None:
    catalog()
    with service() as (http, _):
        for name in ("B", "A"):
            job = submit(http, name, originals(name))
            compare(http, job, name, prior=True)
    print("Rollback fixture", job, fingerprint(manifest(ROOT)))


def verify_result() -> None:
    """Only the old image reads its original, untouched volume."""
    from mcp_server import config, prs_store

    from tests import image_service as probe

    path = Path(config.genome_db_path())
    values = probe.meta(path.parent.name)
    if "publication_id" in values:
        from mcp_server import artifacts
        assert artifacts.available(artifacts.read(path.parent), "pmids")
        print("Original PMID proof remains valid")
    else:
        assert "literature_v1" not in values and (path.parent / "pmids.tsv").is_file()
        print("Pre-registry original has PMID bytes but no completion proof")
    assert prs_store.precompute_fresh(str(path), str(PRS))
    with closing(config.connect_ro("genome")) as db:
        assert dict(db.execute("SELECT key,value FROM meta"))["subject_name"] == "A"
        assert tuple(db.execute("SELECT alt,gt FROM variants WHERE rsid='rs53576'").fetchone()) == ("G", "0/1")
        scores = db.execute("SELECT score_id,raw_score FROM prs_precomputed").fetchall()
        assert dict(scores) == {"PGS1": 0.25, "PGS2": 0.0}, "seed a fresh two-subject rehearsal fixture"
    print("Verified", os.environ["GIT_COMMIT_SHA"], path, "A, G 0/1, original scores")


def activate(job: str, *, rollback: bool = False, live: bool = False) -> None:
    subprocess.run([sys.executable, "-m", "mcp_server.publication",
                    "rollback" if rollback else "activate", job, "--uploads", str(UPLOADS),
                    *(["--live"] if live else [])],
                   check=True, timeout=35)


def restore() -> None:
    """Start the old image on its own clean clone, including its registry if present."""
    from mcp_server import prs_store
    from tests import image_service as probe

    assert fingerprint(manifest(ROOT)) == os.environ["SOURCE_SHA256"]
    # Simulate operator withdrawal of B's provenance. Old readers have no
    # coverage guard. Quarantine the whole job on this clone before startup.
    jobs = {probe.meta(j.name)["subject_name"]: j for j in UPLOADS.iterdir() if j.is_dir()}
    active, withheld = jobs["A"].name, jobs["B"]
    assert {j.name for j in UPLOADS.iterdir() if j.is_dir()} == {active, withheld.name}
    held = ROOT / "held"
    withheld.rename(held)
    before = manifest(held)
    if (UPLOADS / ".active.json").exists():
        assert json.loads((UPLOADS / ".active.json").read_text())["job_id"] == active
        activate(active)  # cp changed the result inode
    with service() as (http, _):
        probe.wait_until("old catalog copy refresh", lambda: prs_store.precompute_fresh(
            str(UPLOADS / active / RESULT), str(PRS)))
        compare(http, active, "A", prior=True, restored=True)
        for kind in ("sqlite", "vcf", "pmids"):
            probe.expect(http.get(f"/download/{withheld.name}/{kind}"), 404)
    assert manifest(held) == before
    disk("restored")


def disk(stage: str) -> None:
    print(stage, "allocated bytes", subprocess.check_output(["du", "-sB1", ROOT], text=True).strip())


def preflight() -> None:
    report = twice("read-only source")
    assert report["sha256"] == os.environ["SOURCE_SHA256"]
    if report["registry_job"]:
        assert report["registry"] == "active"
        assert report["jobs"][report["registry_job"]]["subject"] == "A"
    else:
        assert report["registry"] == "migration_required"
    free = shutil.disk_usage(ROOT).free
    print("Additional bytes required", check_capacity(report, free, 64 << 20, 2), "available", free)
    disk("source")


def check_unverified(old: Path) -> None:
    """No original inputs on this direct copy. Keep it private and unchanged."""
    from mcp_server import artifacts, prs_store, publication, variant_stats

    directory = ROOT / "private"
    directory.mkdir()
    path = directory / RESULT
    shutil.copyfile(old / RESULT, path)
    before = manifest(directory)
    info = twice("missing source", path.relative_to(ROOT))["direct"]
    assert info["state"] == "direct" and not info["rsid_bundle"]
    try:
        sources(directory, info, provided=True)
    except ValueError:
        pass
    else:
        raise AssertionError("Reprocessing requires originals")
    with closing(publication.direct(str(path)).connect()) as db:
        publication.require_storage_build(db, direct=True)
        assert not db.execute("SELECT 1 FROM variants WHERE rsid IS NOT NULL").fetchone()
        row = db.execute("SELECT submitted_id,rsid_status,alt,gt FROM variants WHERE pos=5").fetchone()
        assert tuple(row) == ("rs53576", "unverified", "G", "0/1")
        assert sum(r["norsid"] for r in variant_stats.variant_stats(db)["chroms"]) == 2
    assert not prs_store.precompute_fresh(str(path), str(PRS))
    assert not artifacts.available(artifacts.read(old), "pmids")
    assert manifest(directory) == before


def isolate() -> dict[str, dict[str, tuple[str, str]]]:
    from mcp_server import publication

    report = twice("prior")
    assert report["sha256"] == os.environ["SOURCE_SHA256"]
    assert report["target_versions"] == {"scoring": 5, "coverage": 5, "summary": 4}
    source_sha = os.environ["REHEARSAL_SOURCE_SHA"]
    scoring, coverage, summary, registry = PREDECESSORS[source_sha]
    assert report["reference"]["ref/GRCh37_chr.fa.gz"]
    assert report["reference"]["ref/dbsnp_GRCh37_chr.vcf.gz"]
    version = report["catalogs"]["data/prs.db"]["distributions_version"]
    assert version == str(scoring)
    jobs = {info["subject"]: job for job, info in report["jobs"].items()}
    assert len(report["jobs"]) == 2 and jobs.keys() == {"A", "B"}
    modern = report["registry_job"] is not None
    assert modern == registry
    if modern:
        assert report["registry_job"] == jobs["A"]
        assert report["registry"] == "unavailable"  # copied inode
    else:
        assert report["registry"] == "migration_required"
    inputs = {}
    for name, job in jobs.items():
        info = report["jobs"][job]
        assert info["state"] == ("bound" if modern else "marked")
        assert info["build"] == "GRCh37" and info["variants"] == 2
        verified_ids = source_sha == BASELINE_COMMIT
        assert bool(info["rsid_bundle"]) == verified_ids
        assert info["matched_rows"] == (2 if name == "A" else 1) * int(verified_ids)
        assert info["summary_version"] == summary and info["summary_current"] == verified_ids
        sig, = info["score_signatures"]
        assert sig.endswith(f":v{version}:coverage{coverage}") and not info["score_revision"]
        vcf, bed = sources(UPLOADS / job, info, provided=name == "A")
        files = {"file": (vcf.name, vcf.read_text())}
        if bed:
            files["coverage"] = (bed.name, bed.read_text())
        assert files == originals(name)
        inputs[name] = files
    if source_sha != BASELINE_COMMIT:
        check_unverified(UPLOADS / jobs["A"])
    # Old jobs can be downloaded by ID independently of MCP selection.
    # Preserve the entire old tree outside of serving paths before startup.
    UPLOADS.rename(ROOT / "held")
    UPLOADS.mkdir()
    assert publication.resolve(UPLOADS).state == "empty"
    return inputs


def reject_build(active: str) -> None:
    from mcp_server import publication
    from mcp_server.errors import GenoscopeError

    wrong = UPLOADS / "wrong"
    wrong.mkdir()
    target = wrong / RESULT
    shutil.copyfile(UPLOADS / active / RESULT, target)
    with closing(sqlite3.connect(target)) as db, db:
        publication.require_storage_build(db)
        db.execute("DELETE FROM meta WHERE key IN ('publication_job','publication_id')")
        db.execute("UPDATE meta SET value='GRCh38' WHERE key='build'")
    before = manifest(UPLOADS)
    try:
        publication.activate(UPLOADS, wrong.name, adopt_legacy=True)
    except GenoscopeError as exc:
        assert "meta.build" in str(exc)
    else:
        raise AssertionError("Incompatible assembly adopted")
    assert manifest(UPLOADS) == before and publication.resolve(UPLOADS).job_id == active
    print("Wrong build rejected, generation and candidate unchanged")


def interrupt(http: Any, server: subprocess.Popen, files: dict[str, tuple[str, str]], point: str) -> str:
    from tests import image_service as probe

    lock = probe.DATA / (point + ".pause")
    ready = probe.DATA / (point + ".ready")
    lock.touch()
    job = submit(http, "B", files, wait=False)
    probe.wait_until(point, lambda: ready.exists() and ready.read_text() == job)
    status = probe.get(http, "/status/" + job)
    assert status["state"] == "running" and not status["downloads"]
    server.kill()
    assert server.wait(timeout=10) == -9
    lock.unlink()
    print("SIGKILL", point, job)
    return job


def refresh(http: Any, job: str) -> None:
    """Block the real refresh to observe the stale interval deterministically."""
    import fcntl
    from mcp_server import prs_store, publication
    from mcp_server.schemas import ErrorOut, PrsOut
    from tests import image_service as probe
    from tests.service_client import Session

    path = UPLOADS / job / RESULT
    revision = prs_store.current_revision()
    assert revision
    session = Session(http)
    page = session.call("polygenic_scores", PrsOut, limit=1)
    token, = re.findall(r"continuation='([a-f0-9]+)'", page.more_results)
    # Deliberate fault injection on this disposable fixture. Production
    # writers must never enter through an offline lease under a live owner.
    with open(str(path) + ".prs-precompute.lock", "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("BEGIN IMMEDIATE")
            publication.require_storage_build(db)
            db.execute("UPDATE prs_precomputed SET refresh_revision='interrupted' WHERE score_id='PGS2'")
        assert not prs_store.precompute_fresh(str(path), str(PRS))
        unavailable = Session(http).call("polygenic_scores", ErrorOut, score_id="PGS1")
        assert unavailable.entity == "prs_precomputed"
    probe.wait_until("refresh", lambda: prs_store.precompute_fresh(str(path), str(PRS)))
    assert prs_store.current_revision() not in (None, revision)
    stale = session.call("polygenic_scores", ErrorOut, continuation=token, offset=1, limit=1)
    assert stale.error_type == "invalid_continuation" and "first page" in stale.suggestion
    print("Stale row blocked all ranks until completed refresh", revision, "->", prs_store.current_revision())


def check_old_panel(files: dict[str, tuple[str, str]]) -> None:
    """A raw precompute cannot make a predecessor reference panel current."""
    from mcp_server.schemas import PrsOut
    from tests.service_client import Session

    with service() as (http, _):
        trial = submit(http, "A", files)
        out = Session(http).call("polygenic_scores", PrsOut, population="EUR")
        assert out.total_matches == 2 and all(
            item.percentile is None and item.rank_withheld_reason == "reference_distribution_outdated"
            for item in out.factors)
    print("Old panel withheld both percentiles on trial", trial)
    UPLOADS.rename(ROOT / "old-panel-trial")
    UPLOADS.mkdir()


def forward() -> None:
    from mcp_server import prs_store, publication
    from mcp_server.schemas import ErrorOut
    from tests import image_service as probe
    from tests.service_client import Session, expect

    inputs = isolate()
    held = manifest(ROOT / "held")
    disk("before rebuild")
    with closing(standalone(PRS)) as db:
        current = prs_store.distributions_current(db)
    if not current:
        check_old_panel(inputs["A"])
    PRS.rename(ROOT / "old-prs.db")
    catalog()
    chain = ROOT / "synthetic.chain"
    chain.write_text("chain 1 chr1 1000 + 200 300 chr1 1000 + 9 109 1\n100\n")
    os.environ["LIFTOVER_CHAIN"] = str(chain)
    with service(pause=True) as (http, server):
        for old in (ROOT / "held").iterdir():
            if old.is_dir():
                expect(http.get(f"/download/{old.name}/sqlite"), 404)
                expect(http.get(f"/download/{old.name}/pmids"), 404)
        active = submit(http, "A", inputs["A"])
        compare(http, active, "A")
        previous = publication.resolve(UPLOADS)
        pending = interrupt(http, server, inputs["B"], "publish")
    assert publication.resolve(UPLOADS) == previous
    assert probe.meta(pending)["published_ns"] == "pending"
    with service(pause=True) as (http, server):
        status = probe.get(http, "/status/" + pending)
        assert status["state"] == "error" and status["downloads"] == []
        expect(http.get(f"/download/{pending}/sqlite"), 404)
        assert probe.get(http, "/current")["job_id"] == pending
        compare(http, active, "A")
        retained = interrupt(http, server, inputs["B"], "committed")
    committed = publication.resolve(UPLOADS)
    assert committed.job_id == retained and committed.generation != previous.generation
    with service() as (http, _):
        assert probe.get(http, "/current")["active_job_id"] == retained
        compare(http, retained, "B")
        refresh(http, retained)
        compare(http, retained, "B")
    report = twice("rebuilt")
    for job, count in ((active, 2), (retained, 1)):
        info = report["jobs"][job]
        assert info["rsid_bundle"] and info["matched_rows"] == count
        assert info["summary_current"] and info["score_revision"]
        assert info["proof_present"] and info["state"] == "bound"
    with closing(publication.direct(str(UPLOADS / active / RESULT)).connect()) as db:
        row = db.execute("SELECT rsid,rsid_status FROM variants WHERE pos=5").fetchone()
        assert tuple(row) == ("rs53576", "matched")
    assert report["jobs"][pending]["state"] == "pending"
    assert report["registry_job"] == retained and report["registry"] == "active"

    # The worker selects each upload only within isolated staging. Switch
    # to the intended subject explicitly once both comparisons pass.
    with service() as (http, _):
        session = Session(http)
        assert probe.summary(session).subject.name == "B"
        activate(active, live=True)
        stale = session.call("genome_summary", ErrorOut)
        assert stale.error_type == "reconnect_required" and "first page" in stale.suggestion
        compare(http, active, "A")
        activate(retained, rollback=True, live=True)
        compare(http, retained, "B")
        activate(active, live=True)
        compare(http, active, "A")
    reject_build(active)
    registry = UPLOADS / publication.REGISTRY
    saved = registry.read_bytes()
    with patch("os.replace", side_effect=OSError("switch failed")):
        try:
            publication.activate(UPLOADS, retained)
        except OSError:
            assert registry.read_bytes() == saved and publication.resolve(UPLOADS).job_id == active
        else:
            raise AssertionError("Expected failed registry replacement")
    for damaged in (False, True):
        if damaged:
            registry.write_text("{}")
        else:
            registry.unlink()
        assert publication.resolve(UPLOADS).state == "unavailable"
        activate(active)
        assert publication.resolve(UPLOADS).job_id == active
    assert manifest(ROOT / "held") == held
    assert all(prs_store.precompute_fresh(str(UPLOADS / job / RESULT), str(PRS)) for job in (active, retained))
    print("Selected A", active, "retained B", retained, "interrupted", pending, "error")
    disk("candidate")


def rehearse(old: str, candidate: str, volume: str | None, expected: str | None,
             old_commit: str, candidate_commit: str, *, scratch: Path | None = None,
             receipt: Path | None = None, run_id: str | None = None) -> None:
    from tests.check_image import discard_volume, fresh_volume, image_record, verify_image, write_receipt

    if bool(receipt) != bool(run_id) or not __debug__:
        raise ValueError("Require Python assertions and supply both --receipt and --run-id or neither")

    if old_commit not in PREDECESSORS:
        raise ValueError("No migration contract for the predecessor commit")
    if candidate_commit != subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip():
        raise ValueError("Check out the candidate commit before archiving the probes")
    for image, commit in ((old, old_commit), (candidate, candidate_commit)):
        if not re.fullmatch(r"[a-f0-9]{40}", commit):
            raise ValueError("Use full commit IDs")
        verify_image(image, commit)
        print(image, commit, flush=True)
    scripts = subprocess.check_output([
        "git", "archive", "HEAD", "tests/__init__.py", "tests/test_e2e_ingest.py", "tests/image_service.py",
        "tests/service_client.py", "tests/rehearse_migration.py"])
    print("Probe archive sha256", hashlib.sha256(scripts).hexdigest(), flush=True)

    def run(image: str, mount: str, command: str, *extra: str, capture: bool = False) -> bytes:
        result = subprocess.run(
            ["docker", "run", "--rm", "-i", "--pull=never", "--network=none", "-v", mount,
             "-e", "PYTHONPATH=/tmp", "-e", "GENOSCOPE_USAGE_LOG=off",
             "-e", "REHEARSAL_SOURCE_SHA=" + old_commit,
             "--entrypoint", "sh", *extra, image, "-ec", "tar -C /tmp -xf -; " + command],
            input=scripts, timeout=240, check=True, stdout=subprocess.PIPE if capture else None)
        return result.stdout or b""

    invoke = "python -c 'from tests.rehearse_migration import "
    if (volume is None) != (expected is None):
        raise ValueError("Supply both fixture volume ID and manifest hash, or neither")
    if volume is None:
        volume, backing = fresh_volume(scratch)
        print("Retain rollback", old, volume, "backing", backing, flush=True)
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
    run(candidate, source, invoke + "preflight; preflight()'", "--user", "appuser",
        "-e", "SOURCE_SHA256=" + digest)
    copies = []
    for step, image in (("forward", candidate), ("forward", candidate), ("restore", old)):
        start = time.monotonic()
        copy, device = fresh_volume(scratch)
        print(step, image, copy, flush=True)
        try:
            run(image, copy + ":/data", "cp -a /source/. /data/; chown appuser /data; exec /app/entrypoint.sh " +
                invoke + f"{step}; {step}()'", "-v", volume + ":/source:ro",
                "-e", "SOURCE_SHA256=" + digest)
            elapsed = time.monotonic() - start
            copies.append(dict(step=step, image=image, volume=copy, seconds=elapsed))
            print(step, "seconds", elapsed, flush=True)
        finally:
            discard_volume(copy, device, candidate)
    start = time.monotonic()
    after = verify_source()
    if after != digest:
        raise AssertionError("Rollback fixture changed")
    print("Read-only rollback probe seconds", time.monotonic() - start)
    if receipt:
        write_receipt(receipt, dict(
            version=1, run=run_id, candidate=candidate_commit, local_id=candidate,
            probes=hashlib.sha256(scripts).hexdigest(),
            previous=image_record(old, old_commit, scratch),
            source=volume, before=digest, after=after, copies=copies))


def _private_inventory(args: argparse.Namespace) -> None:
    """Only anonymous counts may be printed. Keep the report on protected storage."""
    if args.private_report.resolve().is_relative_to(args.root.resolve()):
        raise ValueError("Invalid report destination")
    report = inventory(args.root, args.direct)
    for job, coverage in args.reprocess:
        if job not in report["jobs"] or coverage not in ("provided", "none"):
            raise ValueError("Invalid source selection")
        sources(args.root / "uploads" / job, report["jobs"][job], provided=coverage == "provided")
    report["additional_bytes"] = check_capacity(
        report, shutil.disk_usage(args.destination).free, args.scratch_bytes, args.transfers)
    if manifest(args.root) != report["manifest"]:
        raise ValueError("Source changed during inventory")
    encoded = json.dumps(report, sort_keys=True, indent=2) + "\n"
    fd = os.open(args.private_report, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as file:
            file.write(encoded)
    except BaseException:
        args.private_report.unlink(missing_ok=True)
        raise
    print(json.dumps(report["counts"], sort_keys=True))


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        # argparse normally repeats unrecognized arguments and invalid values.
        if "inventory" in sys.argv:
            self.exit(2, "Invalid inventory arguments. See inventory --help.\n")
        super().error(message)


def main() -> None:
    parser = _Parser(description=__doc__)
    modes = parser.add_subparsers(required=True, dest="mode")
    scan = modes.add_parser("inventory")
    scan.add_argument("root", type=Path)
    scan.add_argument("--direct", type=Path)
    scan.add_argument("--private-report", required=True, type=Path)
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
    if "rehearse" in sys.argv:
        from tests.check_image import add_receipt_options
        add_receipt_options(exercise)
    args = parser.parse_args()
    if args.mode == "rehearse":
        rehearse(args.old, args.candidate, args.volume, args.sha256, args.old_commit, args.candidate_commit,
                 scratch=args.scratch, receipt=args.receipt, run_id=args.run_id)
    else:
        try:
            _private_inventory(args)
        except (OSError, sqlite3.Error, TypeError, ValueError, RuntimeError, OverflowError):
            parser.exit(1, "Inventory incomplete. Hold all results and verify the stopped copy, "
                           "sources, capacity and private report destination.\n")


if __name__ == "__main__":
    main()
