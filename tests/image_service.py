"""Container-side synthetic fixtures and probes for image and recovery tests."""
from __future__ import annotations

import hashlib
import json
import logging
import os
import pwd
import re
import sqlite3
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path

import httpx

from mcp_server import prs_store
from mcp_server.auth_server import make_session
from mcp_server.schemas import ErrorOut, GenomeSummaryOut, VariantsOut
from tests import test_e2e_ingest as fixture
from tests.service_client import Session, bearer, client, expect, initialize

BASE = "http://127.0.0.1:8080"
DATA = Path("/data/data")
UPLOADS = Path("/data/uploads")
OWNERSHIP_PROBE = DATA / "ownership-probe"
SYMLINK_TARGET = Path("/data/symlink-target")
A = fixture.INPUT_VCF.replace("chr1,length=15>", f"chr1,length={fixture.GRCH37_CHR1_LENGTH}>")
B = A.replace("\tA\tG\t60", "\tA\tT\t60").replace("0/1:30", "1/1:30")
# Catalogs are seeded, PRS absent, and the local PMID index deliberately has no hits.
LEGACY_PHASES = [
    ("normalize", "Normalize", "done"),
    ("annotate", "Annotate rsIDs", "done"),
    ("build_db", "Build database", "done"),
    ("callable", "Callable regions", "done"),
    ("catalogs", "Prepare catalogs", "skipped"),
    ("prs_precompute", "PRS precompute", "skipped"),
    ("pmids", "Find PubMed IDs", "done"),
    ("metadata", "PubMed metadata", "skipped"),
    ("fulltext", "Full text", "skipped"),
]
PHASES = [*LEGACY_PHASES[:6],
          ("allele_freq", "Allele frequencies", "done"),
          ("genome_summary", "Genome summary", "done"),
          *LEGACY_PHASES[6:]]


def check_projection(status, *, layout="current-11", recovered=False, unknown=False):
    """Use the declared fixture, never choose an oracle from the observed rows."""
    assert layout in ("current-11", "legacy-9")
    if layout == "current-11":
        assert status["log_tail"] == ""
        expected = PHASES
    else:
        expected = [] if recovered else LEGACY_PHASES
    if unknown:
        assert recovered and layout == "current-11"
        expected = [(key, label, "unknown") for key, label, _ in PHASES]
    assert status["phase"] == ("" if recovered else "done")
    rows = [(row["key"], row["label"], row["status"]) for row in status["phases"]]
    assert rows == expected, rows
    if recovered:
        assert status["elapsed_total"] is None
        assert all(row["elapsed"] is None and "progress" not in row for row in status["phases"])


def seed():
    ref = Path("/data/ref")
    ref.mkdir()
    DATA.mkdir()
    fixture._build_reference(ref / "GRCh37_chr.fa", chr1_length=fixture.GRCH37_CHR1_LENGTH)
    records = fixture.DBSNP_VCF.replace("chr1,length=15>", f"chr1,length={fixture.GRCH37_CHR1_LENGTH}>")
    records = records.replace("chr1\t10\t", "chr3\t5\trs53576\tA\tT\t.\t.\t.\nchr1\t10\t")
    sites = records.replace("#CHROM", """##genoscope_freq_source=synthetic
##genoscope_freq_samples=5
##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency">
#CHROM""").replace("\t.\t.\t.\n", "\t.\t.\tAC=2;AN=10;AF=0.2\n")
    for filename, vcf in (("dbsnp_GRCh37_chr.vcf.gz", records),
                          ("1000G_phase3_sites_GRCh37_chr.vcf.gz", sites)):
        path = ref / filename
        with path.open("wb") as out:
            subprocess.run(["bgzip", "-c"], input=vcf.encode(), stdout=out, check=True)
        subprocess.run(["tabix", "-p", "vcf", path], check=True)
    fixture._build_snpedia(DATA / "snpedia.db")
    with closing(sqlite3.connect(DATA / "snpedia_rsid2pmid.sqlite")) as db:
        db.execute("CREATE TABLE rsid2pmid (rsid TEXT, pmid TEXT)")


def seed_ownership_probe():
    app = pwd.getpwnam("appuser")
    OWNERSHIP_PROBE.mkdir()
    os.chown(OWNERSHIP_PROBE, app.pw_uid, app.pw_gid)
    wrong_group = OWNERSHIP_PROBE / "wrong-group"
    wrong_group.touch()
    os.chown(wrong_group, app.pw_uid, 0)
    SYMLINK_TARGET.mkdir()
    (SYMLINK_TARGET / "untouched").touch()
    (OWNERSHIP_PROBE / "link").symlink_to(SYMLINK_TARGET, target_is_directory=True)


def check_catalog_ownership(*, restarted):
    catalog = DATA / "snpedia.db"
    owner = (os.geteuid(), os.getegid())
    for path in (catalog, Path("/data/ref/GRCh37_chr.fa.gz"), OWNERSHIP_PROBE / "wrong-group"):
        stat = path.stat()
        assert (stat.st_uid, stat.st_gid) == owner, f"startup did not repair ownership of {path}"
    for path in (SYMLINK_TARGET, SYMLINK_TARGET / "untouched"):
        stat = path.stat()
        assert (stat.st_uid, stat.st_gid) == (0, 0), f"ownership repair followed a symlink to {path}"

    identity = {
        "sha256": hashlib.sha256(catalog.read_bytes()).hexdigest(),
        "signature": prs_store.precompute_sig(str(catalog)),
    }
    snapshot = OWNERSHIP_PROBE / "catalog-identity.json"
    if restarted:
        before = json.loads(snapshot.read_text())
        assert identity["sha256"] == before["sha256"], "restart changed catalog bytes"
        assert identity["signature"] == before["signature"], "restart invalidated the catalog signature"
        print("Restart preserved catalog ownership, bytes and PRS signature")
    else:
        snapshot.write_text(json.dumps(identity))
        print("Startup repaired root and group ownership without following the symlink")


def wait_until(description, predicate, timeout=45):
    deadline = time.monotonic() + timeout
    while not predicate():
        if time.monotonic() >= deadline:
            raise TimeoutError(description)
        time.sleep(0.05)


def paused_app():
    """Uvicorn factory used only in the throwaway interruption container."""
    import webapp
    from mcp_server import genome_summary

    def pause(point, value):
        lock = DATA / (point + ".pause")
        if lock.exists():
            (DATA / (point + ".ready")).write_text(value)
            wait_until("release " + point, lambda: not lock.exists(), timeout=90)

    publish, read_meta = webapp._publish_result, genome_summary.meta_values

    def around_publication(job_dir):
        pause("publish", job_dir.name)
        result = publish(job_dir)
        pause("committed", job_dir.name)
        return result

    def after_first_read(gn):
        meta = read_meta(gn)
        pause("summary", meta["subject_name"])
        return meta

    webapp._publish_result = around_publication
    genome_summary.meta_values = after_first_read
    return webapp.app


def get(http, path):
    return expect(http.get(path), 200).json()


def health(http, commit):
    def ready():
        try:
            info = get(http, "/health")
        except httpx.ConnectError:
            return False
        assert info["ok"] and info["commit"] == commit and info["dbsnp_ready"] is True, info
        return True

    wait_until("HTTP readiness", ready)
    uid = next(line for line in Path("/proc/1/status").read_text().splitlines()
               if line.startswith("Uid:"))
    assert all(int(value) != 0 for value in uid.split()[1:]), uid
    assert not os.getenv("GENOME_DB")
    expect(http.get("/current"), 401)
    for path in ("/mcp", "/mcp/"):
        expect(initialize(http, path), 401)
    key, = get(http, "/.well-known/jwks.json")["keys"]
    http.headers.update(bearer(BASE, os.environ["GENOSCOPE_AS_SIGNING_KEY"], kid=key["kid"]))


def private_smoke(http, *, commit, mode, job, identity, known, uploads):
    """Compare protected expectations on one loopback instance. Never emit private values."""
    def require(condition, label):
        if not condition:
            raise ValueError(f"Private release check failed: {label}")

    require(http.base_url.host in ("127.0.0.1", "::1") and not http.follow_redirects
            and http.headers.get("Authorization", "").startswith("Bearer "), "private client")
    require(re.fullmatch("[0-9a-f]{40}", commit) and type(uploads) is bool, "policy")
    require(mode in ("active", "direct", "empty"), "mode")
    require((isinstance(job, str) and job) if mode == "active" else job is None, "job")
    if mode == "empty":
        require(known is None and identity is None, "empty expectation")
    else:
        require(isinstance(identity, str) and re.fullmatch("[0-9a-f]{64}", identity), "identity")
        require(isinstance(known, (tuple, list)) and len(known) == 4
                and all(isinstance(item, str) and item for item in known)
                and re.fullmatch("rs[0-9]+", known[0]), "known result")

    with client(http.base_url) as anonymous:
        require(anonymous.get("/release-readiness").status_code == 401, "readiness authentication")
        require(anonymous.get("/current").status_code == 401, "selection authentication")
        require(initialize(anonymous, "/mcp").status_code == 401, "MCP authentication")
        require(get(anonymous, "/health")["ok"] is True, "liveness")

    def snapshot():
        info = get(http, "/release-readiness")
        current = get(http, "/current")
        require(info["commit"] == commit, "version")
        require(info["state"] == current["selection_state"] == mode, "selection")
        require(current["active_job_id"] == job and info["identity"] == identity, "identity")
        require(not uploads or info["upload_ready"] is True, "upload readiness")
        return info

    before = snapshot()
    session = Session(http)
    if mode == "empty":
        error = session.call("query_variant", ErrorOut, rsid="rs1")
        require(error.error and error.entity == "genome" and error.error_type == "not_found", "empty result")
    else:
        result = session.call("query_variant", VariantsOut, rsid=known[0])
        require(result.total_matches == len(result.variants) == 1, "result count")
        row = result.variants[0]
        require((row.rsid, row.ref, row.alt, row.gt) == tuple(known), "known result")
    require(snapshot() == before, "selection changed")


def upload(http, name, files=None):
    files = files or {"file": (name + ".vcf", A if name == "A" else B),
                      "coverage": ("coverage.bed", "chr3\t0\t12\t30\n")}
    # A bearer only reads. Uploading takes the owner's browser session.
    session = {"Cookie": "genoscope_session=" + make_session("tester")}
    result = expect(http.post("/upload", headers=session, data={"name": name}, files=files), 202)
    job = result.json()["job_id"]
    assert re.fullmatch("[a-f0-9]{32}", job)
    return job


def meta(job):
    path = UPLOADS / job / "result.sqlite"
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        return dict(db.execute("SELECT key,value FROM meta"))


def check_download(http, job, values, *, resume=True):
    url = f"/download/{job}/sqlite"
    full = expect(http.get(url), 200)
    digest = hashlib.sha256(full.content).hexdigest()
    with tempfile.TemporaryDirectory() as root:
        path = Path(root) / "download.sqlite"
        path.write_bytes(full.content)
        with closing(sqlite3.connect(path.as_uri() + "?immutable=1", uri=True)) as db:
            assert db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
            assert dict(db.execute("SELECT key,value FROM meta")) == values
            assert db.execute("SELECT count(*) FROM variants").fetchone() == (2,)
            with closing(sqlite3.connect(f"file:{UPLOADS / job}/result.sqlite?mode=ro", uri=True)) as source:
                for table in ("variants", "prs_precomputed", "prs_precompute_meta"):
                    if source.execute("SELECT 1 FROM sqlite_master WHERE name=?", (table,)).fetchone():
                        query = f"SELECT * FROM {table} ORDER BY 1"
                        assert db.execute(query).fetchall() == source.execute(query).fetchall()
    if not resume:  # pre-registry images supplied only a full download
        return digest
    tag = full.headers["etag"]
    assert tag == f'"{digest}"'
    tail = expect(http.get(url, headers={"Range": "bytes=17-", "If-Range": tag}), 206)
    assert tail.headers["etag"] == tag and full.content[17:] == tail.content
    assert expect(http.get(url, headers={"Range": "bytes=17-"}), 200).content == full.content
    return digest


def published(http, job, name):
    def finished():
        status = get(http, "/status/" + job)
        state = status["state"]
        if state in ("queued", "running"):
            assert not status["downloads"]
            return False
        assert state == "done", state
        check_projection(status)
        assert sorted(status["downloads"]) == ["pmids", "sqlite", "vcf"]
        return True

    wait_until(f"publication of {name}", finished)
    values = meta(job)
    assert int(values["published_ns"]) > 0
    assert re.fullmatch("[a-f0-9]{32}", values["publication_id"])
    assert values["publication_job"] == job
    assert values["subject_name"] == name and values["build"] == "GRCh37"
    assert json.loads(values["genome_summary_stats"])["row_count"] == 2
    assert json.loads(values["variant_freq_counts"])["seen"] == 2
    check_download(http, job, values)
    pmids = expect(http.get(f"/download/{job}/pmids"), 200).text.splitlines()
    assert sorted(pmids) == ["rs1801133\t\t", "rs53576\t\t", "rsid\tpmid\tsource"]
    assert get(http, "/current") == {
        "job_id": job, "active_job_id": job, "selection_state": "active"}
    with client(BASE) as anonymous:
        expect(anonymous.get(f"/status/{job}"), 401)
        expect(anonymous.get(f"/download/{job}/sqlite"), 401)
    print(f"{name} published, two annotated variants, expected phase outcomes verified")


def check_variant(http, name):
    out = Session(http).call("query_variant", VariantsOut, rsid="rs53576")
    row, = out.variants
    assert row.rsid == "rs53576" and row.ref == "A"
    assert (row.alt, row.gt) == {"A": ("G", "0/1"), "B": ("T", "1/1")}[name]
    assert row.frequency.af == 0.2


def pending(http, job):
    ready = DATA / "publish.ready"

    def blocked():
        status = get(http, "/status/" + job)
        assert status["state"] in ("queued", "running"), (status["state"], status["phase"])
        return ready.exists() and ready.read_text() == job

    wait_until("worker before SQLite publication", blocked)
    assert meta(job)["published_ns"] == "pending"
    status = get(http, "/status/" + job)
    assert status["state"] == "running" and not status["downloads"]
    expect(http.get(f"/download/{job}/sqlite"), 404)
    check_variant(http, "A")


def summary(session):
    return session.call("genome_summary", GenomeSummaryOut)


def resume(http):
    interrupted = (DATA / "publish.ready").read_text()
    assert meta(interrupted)["published_ns"] == "pending"
    assert get(http, "/current") == {
        "job_id": interrupted, "active_job_id": (DATA / "previous").read_text(),
        "selection_state": "active"}
    status = get(http, "/status/" + interrupted)
    assert status["state"] == "error" and status["downloads"] == []
    check_projection(status, recovered=True, unknown=True)
    expect(http.get(f"/download/{interrupted}/sqlite"), 404)
    check_variant(http, "A")
    session = Session(http)
    before = summary(session)
    assert (before.subject.name, before.annotation.snpedia.genotypes_carried) == ("A", 2)
    assert before.coverage.callable_bases == 12

    job = upload(http, "B")
    assert job != interrupted
    pending(http, job)
    with ThreadPoolExecutor(max_workers=1) as pool:
        (DATA / "summary.pause").touch()
        future = pool.submit(summary, session)
        ready = DATA / "summary.ready"
        try:
            wait_until("summary read A", lambda: ready.exists() and ready.read_text() == "A", 10)
            (DATA / "publish.pause").unlink()
            published(http, job, "B")
        finally:
            (DATA / "summary.pause").unlink()
        # Subject comes from the first connection. SNPedia opens the genome
        # again, after B became current. Both reads must still describe A.
        assert future.result(timeout=15) == before, "mixed genomes in one summary"
    stale = session.call("genome_summary", ErrorOut)
    assert stale.error_type == "reconnect_required" and stale.entity == "genome"
    assert "new MCP session" in stale.suggestion
    after = summary(Session(http))
    assert (after.subject.name, after.annotation.snpedia.genotypes_carried) == ("B", 1)
    assert (before.variants.heterozygous, after.variants.heterozygous) == (1, 0)
    check_variant(http, "B")


def run(step, commit):
    with client(BASE) as http:
        health(http, commit)
        if step in ("publish-a", "interrupt-b", "resume-b"):
            check_catalog_ownership(restarted=step != "publish-a")
        if step in ("publish-a", "broken-schema"):
            private_smoke(http, commit=commit, mode="empty", job=None, identity=None, known=None, uploads=True)
            job = upload(http, "A")
            published(http, job, "A")
            check_variant(http, "A")
            from mcp_server import publication

            selected = publication.resolve(UPLOADS)
            identity = hashlib.sha256(json.dumps([job, meta(job)["publication_id"], selected.generation]).encode())
            private_smoke(http, commit=commit, mode="active", job=job, identity=identity.hexdigest(),
                          known=("rs53576", "A", "G", "0/1"), uploads=True)
            (DATA / "previous").write_text(job)
        if step == "broken-schema":
            job = upload(http, "B")
            published(http, job, "B")
            check_variant(http, "B")
            with closing(sqlite3.connect(UPLOADS / job / "result.sqlite")) as db, db:
                db.execute("ALTER TABLE variants DROP COLUMN gq")
            error = Session(http).call("query_variant", ErrorOut, rsid="rs53576")
            assert error.error is True and error.entity == "genome"
        elif step == "interrupt-b":
            previous = (DATA / "previous").read_text()
            assert get(http, "/current") == {
                "job_id": previous, "active_job_id": previous, "selection_state": "active"}
            status = get(http, "/status/" + previous)
            assert status["state"] == "done" and "sqlite" in status["downloads"]
            check_projection(status, recovered=True)
            expect(http.get(f"/download/{previous}/sqlite"), 200)
            check_variant(http, "A")
            (DATA / "publish.pause").touch()
            pending(http, upload(http, "B"))
        elif step == "resume-b":
            resume(http)
        elif step != "publish-a":
            raise ValueError(step)


if __name__ == "__main__":
    if Path(__file__).resolve().parents[1] != Path("/data"):
        raise RuntimeError("run python -m tests.check_image to create the disposable volume")
    if not __debug__:
        raise RuntimeError("image checks require Python assertions")
    logging.disable(logging.INFO)
    if sys.argv[1:] == ["seed"]:
        print("Expected worker outcomes", PHASES)
        seed()
        seed_ownership_probe()
    else:
        run(*sys.argv[1:])
