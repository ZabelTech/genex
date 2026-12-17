#!/usr/bin/env python3
"""Web frontend that wraps the bash annotation pipeline.

Flow: upload a VCF -> background job runs annotate_vcf.sh -> the annotated
result is parsed into a per-upload SQLite DB -> the SQLite file and the
annotated VCF are offered for download.

This app deliberately PREFLIGHTS the dbSNP cache and fails a job fast if the
final dbsnp_<build>_<style>.vcf.gz(.tbi) is missing, so a web request can never
trigger annotate_rsids.sh's multi-hour 25 GB auto-download. Completing that
cache is an offline operator task.
"""

from __future__ import annotations

import os
import re
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from contextlib import asynccontextmanager, closing, contextmanager, suppress
from datetime import datetime, timezone
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.templating import Jinja2Templates
from starlette.requests import Request

import ncbi_eutils as ncbi
from mcp_server import config

# ─── Paths / config ───────────────────────────────────────────────────────
SCRIPT_DIR = Path(__file__).resolve().parent
UPLOADS = SCRIPT_DIR / "uploads"
TEMPLATES = Jinja2Templates(directory=str(SCRIPT_DIR / "templates"))
ANNOTATE = SCRIPT_DIR / "annotate_vcf.sh"

# Load NCBI_EMAIL / NCBI_API_KEY from a local .env into the environment so the
# literature subprocesses (spawned by run_job) inherit them. Real env vars set
# at launch still take precedence.
ncbi.load_env(str(SCRIPT_DIR / ".env"))

MAX_UPLOAD_BYTES = 500 * 1024 * 1024  # 500 MB
CHUNK = 1024 * 1024  # 1 MB
PIPELINE_TIMEOUT = 2 * 60 * 60  # 2 h hard ceiling (preflight removes the worst case)
LIT_TIMEOUT = 6 * 60 * 60  # generous backstop per literature step ("no cap" chosen)
LOG_TAIL_LINES = 50
INSERT_BATCH = 5000

# Canonical work phases shown as a stepper in the UI, in execution order.
# normalize/annotate/build_db produce the annotation result; the last three are
# the best-effort literature pipeline (rsID -> PMID -> metadata -> full text).
WORK_PHASES = [
    ("normalize", "Normalize"),
    ("annotate", "Annotate rsIDs"),
    ("build_db", "Build database"),
    ("callable", "Callable regions"),
    ("catalogs", "Prepare catalogs"),
    ("prs_precompute", "PRS precompute"),
    ("pmids", "Find PubMed IDs"),
    ("metadata", "PubMed metadata"),
    ("fulltext", "Full text"),
]

# ─── Build/style detection (mirrors annotate_rsids.sh) ────────────────────
_BUILD_BY_LEN = {"249250621": "GRCh37", "248956422": "GRCh38"}
_CONTIG_RE = re.compile(r"^(chr)?([0-9]+|X|Y|MT?)$")


def _header_lines(vcf: Path) -> list[str]:
    """Return the VCF header lines, or raise if bcftools can't read it."""
    out = subprocess.run(
        ["bcftools", "view", "-h", str(vcf)],
        capture_output=True, text=True, check=True,
    )
    return out.stdout.splitlines()


def detect_build(header: list[str]) -> str:
    for line in header:
        m = re.search(r"ID=(?:chr)?1,length=([0-9]+)", line)
        if m:
            return _BUILD_BY_LEN.get(m.group(1), f"UNKNOWN_LEN_{m.group(1)}")
    return "UNKNOWN_NO_CONTIG"


def detect_chr_style(header: list[str]) -> str:
    for line in header:
        m = re.match(r"##contig=<ID=([^,]+)", line)
        if m and _CONTIG_RE.match(m.group(1)):
            return "chr" if m.group(1).startswith("chr") else "nochr"
    return "nochr"


def format_tags(header: list[str]) -> set[str]:
    tags = set()
    for line in header:
        m = re.match(r"##FORMAT=<ID=([^,]+)", line)
        if m:
            tags.add(m.group(1))
    return tags


def _require_one_sample(header: list[str]) -> None:
    """bcftools [%GT] concatenates all samples. Every step must see just one."""
    columns = next((line.split("\t") for line in header if line.startswith("#CHROM\t")), [])
    samples = columns[9:]
    if len(samples) != 1 or not samples[0].strip():
        raise ValueError(f"expected exactly one VCF sample, found {len(samples)}")


def dbsnp_ready(build: str, style: str) -> bool:
    """True iff the exact cache annotate_rsids.sh needs exists and is indexed."""
    if build.startswith("UNKNOWN"):
        return False
    db = SCRIPT_DIR / "ref" / f"dbsnp_{build}_{style}.vcf.gz"
    return db.is_file() and ((db.with_suffix(db.suffix + ".tbi")).is_file()
                             or (db.with_suffix(db.suffix + ".csi")).is_file())


# ─── Job registry ─────────────────────────────────────────────────────────
# In-memory; disk (uploads/<id>/) is the source of truth for completed results.
_jobs: dict[str, dict] = {}
_jobs_lock = threading.Lock()
_executor = ThreadPoolExecutor(max_workers=1)  # one annotation at a time


def _set(job_id: str, **fields) -> None:
    with _jobs_lock:
        _jobs.setdefault(job_id, {}).update(fields)


def _get(job_id: str) -> dict | None:
    with _jobs_lock:
        j = _jobs.get(job_id)
        return dict(j) if j else None


def _enter_phase(job_id: str, phase: str) -> None:
    """Record a phase transition with its start time, under the lock."""
    now = time.time()
    with _jobs_lock:
        j = _jobs.setdefault(job_id, {})
        j["phase"] = phase
        j.setdefault("phase_log", []).append((phase, now))


def _finish_phase(job_id: str, phase: str, status: str) -> None:
    """Record an explicit terminal outcome for a phase: 'done' | 'failed' |
    'skipped'. Lets best-effort literature phases display accurately even when
    the job overall still finishes 'done'."""
    now = time.time()
    with _jobs_lock:
        j = _jobs.setdefault(job_id, {})
        j.setdefault("phase_outcomes", {})[phase] = (status, now)


def _job_dir(job_id: str) -> Path:
    return UPLOADS / job_id


def _final_vcf(job_dir: Path) -> Path | None:
    """The pipeline output. annotate_vcf.sh writes <base>.rsid.vcf.gz and we name
    the input 'input.vcf[.gz]', so the name is deterministic; fall back to a glob
    if that ever changes."""
    exact = job_dir / "input.rsid.vcf.gz"
    if exact.is_file():
        return exact
    matches = list(job_dir.glob("*.rsid.vcf.gz"))
    return matches[0] if len(matches) == 1 else None


def _result_db(job_dir: Path) -> Path:
    return job_dir / "result.sqlite"


def _publish_result(job_dir: Path) -> None:
    """One SQLite commit makes a complete job visible to every reader."""
    uri = _result_db(job_dir).resolve().as_uri() + "?mode=rw"
    with closing(sqlite3.connect(uri, uri=True)) as db, db:
        updated = db.execute("UPDATE meta SET value=? WHERE key='published_ns' AND value='pending'",
                             (str(time.time_ns()),))
        if updated.rowcount != 1:
            raise RuntimeError("expected a pending result before publication")


def _coverage_track(job_dir: Path) -> Path | None:
    """An optional coverage/callability BED bundled with the upload (mosdepth/GATK
    CallableLoci/gVCF-derived), used to build the genome's callable_regions track. A
    variant-only VCF carries no depth, so this is absent for most uploads; when present
    it lets PRS scoring tell hom-ref from no-coverage (see build_callable_regions.py)."""
    for name in ("coverage.bed", "callable.bed", "coverage.bed.gz", "callable.bed.gz"):
        if (job_dir / name).is_file():
            return job_dir / name
    cands = list(job_dir.glob("*.coverage.bed")) + list(job_dir.glob("*.callable.bed"))
    return cands[0] if cands else None


def _orig_stem(job_id: str) -> str:
    j = _get(job_id) or {}
    name = j.get("source_filename") or "result"
    return re.sub(r"\.vcf(\.gz)?$", "", name, flags=re.IGNORECASE) or "result"


def _publication_time(job_dir: Path) -> int | None:
    try:
        return config.upload_published_ns(_result_db(job_dir))
    except (sqlite3.Error, OSError) as exc:
        raise HTTPException(503, "Result temporarily unavailable. Please retry.") from exc


def _is_done(job_id: str) -> bool:
    """Whether the job has finished successfully. Mirrors the /status download
    gate so direct GETs can't fetch a still-being-written result.sqlite/VCF."""
    j = _get(job_id)
    if j is not None and j.get("state") != "done":
        return False
    return _publication_time(_job_dir(job_id)) is not None


# Downloadable artifacts: key -> (job-dir filename | None=special, media type,
# download-name suffix appended to the original upload stem). Order = UI order.
_ARTIFACTS: dict[str, tuple[str | None, str, str]] = {
    "sqlite":   ("result.sqlite", "application/x-sqlite3", ".sqlite"),
    "vcf":      (None,            "application/gzip", ".rsid.vcf.gz"),  # via _final_vcf
    "pmids":    ("pmids.tsv",     "text/tab-separated-values", ".pmids.tsv"),
    "pubmed":   ("pubmed.sqlite", "application/x-sqlite3", ".pubmed.sqlite"),
    "fulltext": ("fulltext.tgz",  "application/gzip", ".fulltext.tgz"),
}


def _artifact_path(job_id: str, key: str) -> Path | None:
    """Existing file for a download key, or None if unknown/absent."""
    job_dir = _job_dir(job_id)
    if key == "vcf":
        return _final_vcf(job_dir)
    spec = _ARTIFACTS.get(key)
    if spec is None:
        return None
    p = job_dir / spec[0]
    return p if p.is_file() else None


# ─── VCF -> SQLite ─────────────────────────────────────────────────────────
DDL = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE variants (
    id     INTEGER PRIMARY KEY,
    chrom  TEXT    NOT NULL,
    pos    INTEGER NOT NULL,
    rsid   TEXT,
    ref    TEXT    NOT NULL,
    alt    TEXT    NOT NULL,
    qual   REAL,
    filter TEXT,
    gt     TEXT,
    dp     INTEGER,
    gq     INTEGER,
    info   TEXT
);
CREATE INDEX idx_variants_pos  ON variants(chrom, pos);
CREATE INDEX idx_variants_rsid ON variants(rsid);
"""


def _none_if_dot(v: str) -> str | None:
    return None if v == "." else v


def _int_or_none(v: str) -> int | None:
    return None if v in (".", "") else int(v)


def _float_or_none(v: str) -> float | None:
    return None if v in (".", "") else float(v)


def parse_to_sqlite(vcf: Path, db_path: Path, meta: dict,
                    progress_cb=None) -> tuple[int, int]:
    """Parse the annotated VCF into db_path. Returns (total, with_rsid).

    progress_cb, if given, is called with the running parsed-row count after
    each batch flush (and once at the end) so callers can publish live progress.
    """
    header = _header_lines(vcf)
    _require_one_sample(header)
    # Keep both the previous file and the uploads/*/result.sqlite selector
    # insulated from a partial build, including failures at proc.wait().
    with tempfile.TemporaryDirectory(dir=db_path.parent, prefix=".parse-") as tmp:
        staged = Path(tmp) / db_path.name
        counts = _write_variants(vcf, staged, meta, header, progress_cb)
        staged.replace(db_path)
        return counts


@contextmanager
def _query_lines(vcf: Path, fmt: str):
    # A stderr pipe could fill up while we stream stdout. Collect it separately
    # and read it only after waiting for the exit status.
    with tempfile.TemporaryFile() as errors:
        proc = subprocess.Popen(
            ["bcftools", "query", "-f", fmt, str(vcf)],
            stdout=subprocess.PIPE, stderr=errors, text=True,
        )
        assert proc.stdout is not None
        try:
            yield proc.stdout
        except BaseException:
            # A malformed row or SQLite error can end iteration before EOF.
            proc.kill()
            raise
        finally:
            proc.stdout.close()
            rc = proc.wait()
        if rc != 0:
            errors.seek(0)
            err = errors.read().decode(errors="replace").strip()
            raise RuntimeError(f"bcftools query failed (rc={rc}): {err}")


def _write_variants(vcf: Path, db_path: Path, meta: dict, header: list[str],
                    progress_cb) -> tuple[int, int]:
    present = format_tags(header)
    have_dp = "DP" in present
    have_gq = "GQ" in present

    fmt = (r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO\t[%GT]"
           + (r"\t[%DP]" if have_dp else "")
           + (r"\t[%GQ]" if have_gq else "")
           + r"\n")

    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)

        total = with_rsid = 0
        with _query_lines(vcf, fmt) as lines:
            batch: list[tuple] = []
            for line in lines:
                line = line.rstrip("\n")
                if not line:
                    continue
                cols = line.split("\t")
                # core(8) + GT(1) [+DP] [+GQ]
                base = cols[:9]
                chrom, pos, vid, ref, alt, qual, filt, info, gt = base
                idx = 9
                dp = _int_or_none(cols[idx]) if have_dp else None
                idx += 1 if have_dp else 0
                gq = _int_or_none(cols[idx]) if have_gq else None
                rsid = _none_if_dot(vid)
                if rsid is not None:
                    with_rsid += 1
                total += 1
                batch.append((chrom, int(pos), rsid, ref, alt,
                              _float_or_none(qual), filt, _none_if_dot(gt),
                              dp, gq, info))
                if len(batch) >= INSERT_BATCH:
                    conn.executemany(
                        "INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq,info)"
                        " VALUES (?,?,?,?,?,?,?,?,?,?,?)", batch)
                    batch.clear()
                    if progress_cb:
                        progress_cb(total)
            if batch:
                conn.executemany(
                    "INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq,info)"
                    " VALUES (?,?,?,?,?,?,?,?,?,?,?)", batch)
            if progress_cb:
                progress_cb(total)

        rate = (with_rsid / total * 100) if total else 0.0
        meta_rows = {
            **meta,
            "total_variants": str(total),
            "variants_with_rsid": str(with_rsid),
            "annotation_rate": f"{rate:.1f}",
        }
        conn.executemany("INSERT INTO meta(key,value) VALUES (?,?)",
                         list(meta_rows.items()))
        conn.commit()
        return total, with_rsid
    finally:
        conn.close()


# ─── Literature pipeline (best-effort, post-annotation) ───────────────────
LIT_SCRIPTS = {  # phase -> script filename
    "pmids": "rsid_to_pmid.py",
    "metadata": "pmid_metadata.py",
    "fulltext": "pmc_fulltext.py",
}
# Prebuilt rsID->PMID indexes. When present, the pmids phase resolves by a local
# join — instant, no NCBI, no rate limit, no cap. LitVar (build_litvar.py) is
# text-mined; SNPedia (build_snpedia.py) is curated. Either or both are unioned
# (deduped) by rsid_to_pmid.py; both absent falls back to the dbSNP elink path.
LITVAR_DB = SCRIPT_DIR / "data" / "litvar_rsid2pmid.sqlite"
SNPEDIA_DB = SCRIPT_DIR / "data" / "snpedia_rsid2pmid.sqlite"


def _run_step(job_id: str, phase: str, log_path: Path, job_dir: Path,
              script: str, *args: str) -> int:
    """Run one literature script as a subprocess of this interpreter (so
    ncbi_eutils imports resolve and the venv is reused), teeing its output to the
    run log. Inherits the environment (NCBI_EMAIL/NCBI_API_KEY). Returns the rc."""
    _enter_phase(job_id, phase)
    with open(log_path, "a") as logfh:
        logfh.write(f"\n=== {phase}: {script} {' '.join(args)} ===\n")
        logfh.flush()
        return subprocess.run(
            [sys.executable, str(SCRIPT_DIR / script), *args],
            stdout=logfh, stderr=subprocess.STDOUT, cwd=str(job_dir),
            text=True, timeout=LIT_TIMEOUT).returncode


def _safe_step(job_id: str, phase: str, log_path: Path, job_dir: Path,
               log, script: str, *args: str) -> str:
    """Run a step and record its outcome. rc 0 -> done, 2 -> skipped (nothing to
    do), anything else (or an exception/timeout) -> failed. Never raises."""
    try:
        rc = _run_step(job_id, phase, log_path, job_dir, script, *args)
        outcome = "done" if rc == 0 else ("skipped" if rc == 2 else "failed")
        log(f"{phase}: exit {rc} -> {outcome}")
    except Exception as e:  # noqa: BLE001 — best-effort; degrade this step
        outcome = "failed"
        log(f"{phase}: errored -> failed ({e})")
    _finish_phase(job_id, phase, outcome)
    return outcome


def _make_tgz(src_dir: Path, dest: Path, log) -> None:
    """Tar+gzip src_dir/ into dest using `gzip -1` in a dedicated process.

    The full-text bundle is a regenerable convenience artifact, not archival, and
    can hold 100k+ files / tens of GB. Gzipping that in-process at the default
    level 9 is pathologically slow (CPU- and GIL-bound — observed ~70 KB/s);
    `gzip -1` in a subprocess runs off the GIL at ~15 MB/s (~200x). `tar -C parent
    name` preserves the same `<dir>/...` layout the previous tarfile call produced.
    Writes to a .tmp and renames on success, so an interrupted run never leaves a
    partial .tgz that the (existence-based) download endpoint would serve as
    complete."""
    if not src_dir.is_dir():
        return
    tmp = dest.with_name(dest.name + ".tmp")
    try:
        subprocess.run(
            ["tar", "-C", str(src_dir.parent), "--use-compress-program", "gzip -1",
             "-cf", str(tmp), src_dir.name],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        tmp.replace(dest)
    except Exception as e:  # noqa: BLE001 — best-effort bundle; record and move on
        tmp.unlink(missing_ok=True)
        detail = getattr(e, "stderr", "") or str(e)
        log(f"failed to build {dest.name}: {str(detail).strip()[:300]}")


def _count_ro(db: Path, sql: str) -> int | None:
    if not db.is_file():
        return None
    try:
        conn = sqlite3.connect(str(db))
        try:
            return conn.execute(sql).fetchone()[0]
        finally:
            conn.close()
    except sqlite3.Error:
        return None


def _lit_summary(job_dir: Path) -> str:
    parts: list[str] = []
    pmids_tsv = job_dir / "pmids.tsv"
    if pmids_tsv.is_file():
        # Stream the file (one row per (rsid, pmid) — millions at WGS scale) and
        # count distinct PMIDs without reading it all into memory.
        seen: set[str] = set()
        try:
            with open(pmids_tsv, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.rstrip("\n")
                    if not line or line == "rsid\tpmid\tsource":
                        continue
                    cols = line.split("\t")
                    pmid = cols[1].strip() if len(cols) > 1 else ""
                    if pmid:
                        seen.add(pmid)
            parts.append(f"{len(seen)} PMIDs")
        except OSError:
            pass
    n_meta = _count_ro(job_dir / "pubmed.sqlite", "SELECT count(*) FROM articles")
    if n_meta is not None:
        parts.append(f"{n_meta} metadata records")
    n_ft = _count_ro(job_dir / "fulltext" / "manifest.sqlite",
                     "SELECT count(*) FROM fulltext WHERE status='downloaded'")
    if n_ft is not None:
        parts.append(f"{n_ft} full-text")
    return "Literature: " + (", ".join(parts) if parts else "no results") + "."


def _run_literature(job_id: str, job_dir: Path, log_path: Path, log,
                    with_rsid: int) -> str:
    """Run rsID->PMID->metadata->full-text after annotation. Best-effort: each
    step records its own phase outcome and the job still finishes 'done'."""
    # The SNPedia loci catalog is distinct from its rsID->PMID mapping. Pass
    # it in either mode to include allele-compatible IDs at the same locus.
    loci = Path(config.snpedia_db_path()).resolve()
    loci_args = ["--loci-db", str(loci)] if loci.is_file() else []
    if with_rsid <= 0 and not loci_args:
        for ph in ("pmids", "metadata", "fulltext"):
            _finish_phase(job_id, ph, "skipped")
        log("No rsIDs annotated — skipping literature pipeline.")
        return "Literature: skipped (no rsIDs)."

    # Prefer the local joins (instant, no NCBI, no cap) when the prebuilt indexes
    # exist; LitVar (text-mined) and SNPedia (curated) are unioned + deduped by
    # rsid_to_pmid.py. With neither index, fall back to the dbSNP elink path.
    local_args: list[str] = []
    if LITVAR_DB.is_file():
        local_args += ["--local-db", str(LITVAR_DB)]
    if SNPEDIA_DB.is_file():
        local_args += ["--snpedia-db", str(SNPEDIA_DB)]
    if local_args:
        srcs = ", ".join(p.name for p in (LITVAR_DB, SNPEDIA_DB) if p.is_file())
        log(f"pmids: local join against {srcs} (no NCBI calls)")
    source_args = local_args or ["--source", "dbsnp"]
    pmids = _safe_step(job_id, "pmids", log_path, job_dir, log,
                       LIT_SCRIPTS["pmids"], "--from-sqlite", "result.sqlite",
                       *source_args, *loci_args, "-o", "pmids.tsv")
    if pmids != "done":
        for ph in ("metadata", "fulltext"):
            _finish_phase(job_id, ph, "skipped")
        return f"Literature: PMID lookup {pmids}; metadata/full-text skipped."

    # metadata and full text both read pmids.tsv and are independent of each other.
    # pmid_metadata.py builds the articles_fts relevance index itself after the
    # upsert, so the MCP-served corpus (config.pubmed_db_path → genome sibling)
    # ranks well with no extra step here.
    _safe_step(job_id, "metadata", log_path, job_dir, log,
               LIT_SCRIPTS["metadata"], "pmids.tsv", "-o", "pubmed.sqlite")
    # When metadata produced pubmed.sqlite, reuse the PMCIDs it already captured
    # (authoritative) so fulltext skips the slow PMID->PMCID ID-Converter pass —
    # only PMIDs metadata missed get resolved. If the DB is absent (metadata
    # failed/skipped), fulltext resolves them all itself.
    ft_args = ["pmids.tsv", "--outdir", "fulltext"]
    if (job_dir / "pubmed.sqlite").is_file():
        ft_args += ["--from-sqlite", "pubmed.sqlite"]
    ft = _safe_step(job_id, "fulltext", log_path, job_dir, log,
                    LIT_SCRIPTS["fulltext"], *ft_args)
    if ft == "done":
        _make_tgz(job_dir / "fulltext", job_dir / "fulltext.tgz", log)
    return _lit_summary(job_dir)


# ─── Worker ───────────────────────────────────────────────────────────────
def run_job(job_id: str, input_path: Path) -> None:
    # Fly's proxy stops an auto_stop machine when no requests arrive, even mid-pipeline;
    # keep_awake pings our own /health through the proxy until the job ends (no-op off Fly).
    with keep_awake():
        _run_job_body(job_id, input_path)


def _run_job_body(job_id: str, input_path: Path) -> None:
    job_dir = _job_dir(job_id)
    log_path = job_dir / "run.log"
    _set(job_id, state="running", phase="preparing", started=time.time())

    def log(msg: str) -> None:
        with open(log_path, "a") as fh:
            fh.write(msg + "\n")

    def finish(**fields) -> None:
        _set(job_id, ended_at=time.time(), **fields)

    try:
        # 1. Validate it's a readable VCF + detect build/style.
        # If gzip, check integrity first so a truncated/corrupt upload gives a
        # clear error instead of a generic bcftools "not a readable VCF".
        if input_path.name.endswith(".gz"):
            chk = subprocess.run(["gzip", "-t", str(input_path)],
                                 capture_output=True, text=True)
            if chk.returncode != 0:
                msg = ("upload is gzip but corrupt or truncated — re-create it "
                       f"and re-upload ({chk.stderr.strip()})")
                log("VALIDATION FAILED: " + msg)
                finish(state="error", message=msg)
                return
        try:
            header = _header_lines(input_path)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(f"not a readable VCF: {e.stderr.strip()}") from e

        build = detect_build(header)
        style = detect_chr_style(header)
        log(f"Detected build={build}, chr_style={style}")
        _set(job_id, build=build, chr_style=style)

        # 2. Preflight dbSNP — never trigger the 25 GB auto-download from here.
        if not dbsnp_ready(build, style):
            db = f"ref/dbsnp_{build}_{style}.vcf.gz"
            msg = (f"dbSNP not ready for {build}/{style}: missing {db}(.tbi). "
                   "The cache is incomplete or absent; complete it offline. "
                   "The app will not download 25 GB.")
            log("PREFLIGHT FAILED: " + msg)
            finish(state="error", message=msg)
            return

        _require_one_sample(header)
        # 3. Run the existing pipeline (writes <base>.rsid.vcf.gz).
        # Stream stdout line-by-line so we can detect phase markers and capture
        # the post-normalization variant count live, while still teeing to run.log.
        log(f"Launching annotate_vcf.sh on {input_path.name} ...")
        proc = subprocess.Popen(
            ["bash", str(ANNOTATE), str(input_path)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=str(job_dir),
            text=True, bufsize=1, start_new_session=True,
        )
        timed_out = threading.Event()

        def _stop_pipeline() -> None:
            # The bash script starts several workers. A surviving worker keeps
            # the stdout pipe open even after the shell itself has terminated.
            with suppress(ProcessLookupError):
                os.killpg(proc.pid, signal.SIGKILL)

        def _kill_on_timeout() -> None:
            timed_out.set()
            _stop_pipeline()

        watchdog = threading.Timer(PIPELINE_TIMEOUT, _kill_on_timeout)
        watchdog.start()
        try:
            assert proc.stdout is not None
            with proc.stdout, open(log_path, "a") as logfh:
                for line in proc.stdout:
                    logfh.write(line)
                    logfh.flush()
                    if "=== Stage 1" in line:
                        _enter_phase(job_id, "normalize")
                    elif "=== Stage 2" in line:
                        _enter_phase(job_id, "annotate")
                    m = re.search(
                        r"Variants (?:in input|after PASS\+norm):\s*(\d+)", line)
                    if m:
                        _set(job_id, total_variants=int(m.group(1)))
            rc = proc.wait()
        except BaseException:
            _stop_pipeline()
            proc.wait()
            raise
        finally:
            watchdog.cancel()
        log(f"Pipeline exit code: {rc}")

        if timed_out.is_set():
            raise RuntimeError(
                f"pipeline exceeded the {PIPELINE_TIMEOUT // 3600} h timeout "
                "and was killed; see run.log")

        soft_warning = None
        if rc == 2:
            # annotate_rsids.sh exits 2 (>100 variants, 0 new rsIDs) AFTER writing
            # + indexing the output. Treat as soft success but surface it.
            soft_warning = ("Pipeline reported zero new rsIDs (exit 2) — check "
                            "normalization/positions. Result still produced.")
            log("WARNING: " + soft_warning)
        elif rc != 0:
            raise RuntimeError(f"pipeline failed (exit {rc}); see run.log")

        # 4. Locate output.
        final = _final_vcf(job_dir)
        if final is None:
            raise RuntimeError("annotated VCF not found after pipeline")

        # 5. Parse to SQLite.
        log(f"Parsing {final.name} -> result.sqlite ...")
        _enter_phase(job_id, "build_db")
        _set(job_id, parsed_variants=0)
        job = _get(job_id) or {}
        meta = {
            "source_filename": job.get("source_filename", ""),
            "build": build,
            "chr_style": style,
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "pipeline_exit_code": str(rc),
            "published_ns": "pending",
        }
        # Subject demographics captured at upload (optional) -> result.sqlite meta,
        # where the MCP server reads them for its description (config.genome_demographics).
        for k in ("subject_name", "subject_sex", "subject_age"):
            if job.get(k):
                meta[k] = job[k]
        total, with_rsid = parse_to_sqlite(
            final, _result_db(job_dir), meta,
            progress_cb=lambda n: _set(job_id, parsed_variants=n))
        log(f"Wrote {total} variants ({with_rsid} with rsID) to result.sqlite")
        for ph in ("normalize", "annotate", "build_db"):
            _finish_phase(job_id, ph, "done")

        # 5a. Both coverage paths need the original VCF to mask filtered calls.
        # Only the estimator may skip (no usable depth or filtered calls).
        cov = _coverage_track(job_dir)
        if cov is not None:
            outcome = _safe_step(job_id, "callable", log_path, job_dir, log,
                                 "build_callable_regions.py", cov.name, "--genome",
                                 "result.sqlite", "--vcf", input_path.name)
            if outcome != "done":
                raise RuntimeError("could not ingest the supplied coverage track; see run.log")
        else:
            outcome = _safe_step(job_id, "callable", log_path, job_dir, log,
                                 "estimate_callable_regions.py", input_path.name,
                                 "--genome", "result.sqlite")
            if outcome == "failed":
                raise RuntimeError("could not estimate coverage; see run.log")

        # 5b. PRS precompute (best-effort): score every catalog PRS against this genome
        # once, writing prs_precomputed into result.sqlite, so polygenic_scores is a keyed
        # lookup instead of the multi-million-row prs_models scan that hangs at query time.
        # Exit 2 -> skipped when no PRS catalog (data/prs.db) is built; a failure never
        # fails the job — the annotation result written above already stands.
        # 5a'. Catalog prerequisites the box can build for itself (best-effort; exit 2 ->
        # skipped when both are already there). Two deployments in a row shipped without
        # them because they were manual DEPLOY §0 steps: a seeded snpedia.db with no
        # `genoset_attrs` (every genoset finding silently absent) and no prepared 1000
        # Genomes sites file (build_allele_freq exits 2, so the genome gets no population
        # frequencies). Runs before both steps that depend on it.
        _safe_step(job_id, "catalogs", log_path, job_dir, log, "prepare_catalogs.py")
        _safe_step(job_id, "prs_precompute", log_path, job_dir, log,
                   "build_prs_precomputed.py", "--genome", "result.sqlite")
        # 5b'. allele frequencies (best-effort; exit 2 -> skipped when the 1000 Genomes
        # reference file is not prepared on this machine). Before 5c so the stored
        # summary stats can include the frequency counts. `catalogs` above is what
        # keeps this from skipping on a volume where nobody ran setup.sh by hand.
        _safe_step(job_id, "allele_freq", log_path, job_dir, log,
                   "build_allele_freq.py", "--genome", "result.sqlite")
        # 5c. genome_summary variant statistics (best-effort; tool falls back to a live scan).
        _safe_step(job_id, "genome_summary", log_path, job_dir, log,
                   "build_genome_summary.py", "--genome", "result.sqlite")

        # 6. Literature pipeline (best-effort): rsID -> PMID -> metadata -> full
        # text. annotate_vcf.sh keeps its intermediate in a tmpdir, so there's
        # nothing to clean up. Failures here never discard the annotation result
        # written above — the job still finishes 'done'.
        try:
            lit = _run_literature(job_id, job_dir, log_path, log, with_rsid)
        except Exception as e:  # noqa: BLE001 — never fail the job for lit errors
            log(f"literature pipeline error: {e}")
            lit = "Literature: error (see log)."

        msg = f"Done: {total} variants, {with_rsid} with rsID."
        if soft_warning:
            msg += " " + soft_warning
        if lit:
            msg += " " + lit
        _publish_result(job_dir)
        finish(state="done", phase="done", message=msg)
    except Exception as e:  # noqa: BLE001 — fail loud, never leave 'running'
        finish(state="error", message=str(e))
        with suppress(OSError):  # even a full volume must release the worker
            log(f"ERROR: {e}")


# ─── App ──────────────────────────────────────────────────────────────────
def _recover_jobs_from_disk() -> None:
    UPLOADS.mkdir(exist_ok=True)
    # Repopulate the registry from disk so old download links survive a restart.
    for d in UPLOADS.iterdir():
        if not d.is_dir() or d.name in _jobs:
            continue
        try:
            published = config.upload_published_ns(_result_db(d))
        except (sqlite3.Error, OSError):
            continue  # transient lock: allow status/download to retry on demand
        if published is not None:
            _set(d.name, state="done", message="(recovered from disk)")
        elif _result_db(d).is_file() or (d / "run.log").is_file():
            _set(d.name, state="error", message="(incomplete; recovered from disk)")


# genoscope-mcp mounted in the same process (mcp.spec.md §15). streamable_http_app()
# must be called before the session manager is accessed (created lazily there); the
# manager is then run inside the webapp's lifespan so it starts/stops with the app.
from mcp_server import auth as mcp_auth  # noqa: E402
from mcp_server import auth_server as mcp_auth_server  # noqa: E402
from mcp_server.server import mcp as genoscope_mcp  # noqa: E402
from mcp_server.prs_refresh import keep_awake, refresh_prs_precompute  # noqa: E402

_mcp_app = genoscope_mcp.streamable_http_app()


@asynccontextmanager
async def lifespan(app: FastAPI):
    _recover_jobs_from_disk()
    # After a deploy (scoring-code change) or a prs.db swap the served genome's PRS
    # precompute is stale: rebuild it in the background (no-op when fresh / no prs.db).
    refresh_prs_precompute()
    async with genoscope_mcp.session_manager.run():
        yield


app = FastAPI(title="VCF annotation", lifespan=lifespan)
# OAuth gate on the MCP surface (public-mcp-auth.spec.md): the protected-resource
# metadata at the root, and the gate wrapping the mounted /mcp app. Default fail-closed
# (require auth); the local single-user run sets GENOSCOPE_REQUIRE_AUTH=0 to bypass.
for _route in mcp_auth.protected_resource_routes():
    app.router.routes.append(_route)
# Self-hosted authorization server (self-hosted-oauth-as.spec.md), when enabled — the
# AS metadata / JWKS / authorize / token endpoints at the app root.
for _route in mcp_auth_server.auth_server_routes():
    app.router.routes.append(_route)
# First-party browser login for the webapp UI (public-mcp-deploy.spec.md §1).
for _route in mcp_auth_server.webapp_login_routes():
    app.router.routes.append(_route)
app.mount("/mcp", mcp_auth.RequireAuthMiddleware(_mcp_app))


class _McpSlashNormalizer:
    """Serve the MCP transport at both /mcp and /mcp/. The transport is mounted at
    /mcp and serves at the mount root, so Starlette would 307-redirect a bare /mcp ->
    /mcp/. MCP clients (e.g. Claude) don't replay the POST body + Authorization header
    across that redirect, so the connection silently fails. Rewrite an exact /mcp
    request to /mcp/ in process (no HTTP redirect) so both forms reach the handler."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope.get("type") == "http" and scope.get("path") == "/mcp":
            scope = dict(scope)
            scope["path"] = "/mcp/"
            raw = scope.get("raw_path")
            if raw is not None:
                scope["raw_path"] = raw + b"/"
        await self.app(scope, receive, send)


# Gate the webapp UI (/, /upload, /download, ...) behind a session cookie or bearer
# token, redirecting unauthenticated browsers to /login. Self-bypasses locally
# (GENOSCOPE_REQUIRE_AUTH=0). Outermost: public/bootstrap paths and /mcp pass through.
app.add_middleware(mcp_auth_server.WebappSessionMiddleware)
# Outermost: normalize bare /mcp -> /mcp/ before routing so the mount serves both.
app.add_middleware(_McpSlashNormalizer)


def _phase_view(j: dict) -> tuple[list[dict], float | None]:
    """Build the stepper rows + total elapsed from a job's phase_log/timing.

    Returns (phases, elapsed_total). elapsed_total is None for jobs that have no
    timing (e.g. recovered from disk after a restart)."""
    started = j.get("started")
    if started is None:
        return [], None

    now = time.time()
    state = j.get("state")
    terminal = state in ("done", "error")
    ended = j.get("ended_at")
    starts = dict(j.get("phase_log", []))  # each work phase appears once

    outcomes = j.get("phase_outcomes", {})

    phases: list[dict] = []
    for idx, (key, label) in enumerate(WORK_PHASES):
        if key in outcomes:
            # Explicit terminal outcome (done/failed/skipped) wins — needed for
            # best-effort literature phases that may fail/skip while the job as a
            # whole still finishes 'done'.
            status, end = outcomes[key]
            start = starts.get(key, end)
            elapsed = max(0.0, end - start)
        elif key not in starts:
            phases.append({"key": key, "label": label,
                           "status": "pending", "elapsed": 0.0})
            continue
        else:
            # Started, no recorded outcome yet — infer positionally (this covers
            # the currently-running phase and any transient state).
            start = starts[key]
            end = next((starts[nk] for nk, _ in WORK_PHASES[idx + 1:] if nk in starts),
                       None)
            is_last_started = end is None
            if is_last_started:
                end = ended if (terminal and ended) else now
            elapsed = max(0.0, end - start)
            if not is_last_started or state == "done":
                status = "done"
            elif state == "error":
                status = "failed"
            else:
                status = "active"

        row = {"key": key, "label": label, "status": status,
               "elapsed": round(elapsed, 1)}

        if key == "build_db":
            total = j.get("total_variants")
            parsed = j.get("parsed_variants", 0)
            eta = None
            if status == "active" and total and parsed > 0 and elapsed > 0:
                eta = max(0.0, (total - parsed) / (parsed / elapsed))
            row["progress"] = {"parsed": parsed, "total": total,
                               "eta": round(eta, 1) if eta is not None else None}
        phases.append(row)

    elapsed_total = round((ended if (terminal and ended) else now) - started, 1)
    return phases, elapsed_total


def _read_log_tail(job_dir: Path) -> str:
    log_path = job_dir / "run.log"
    if not log_path.is_file():
        return ""
    lines = log_path.read_text(errors="replace").splitlines()
    return "\n".join(lines[-LOG_TAIL_LINES:])


def _public_base_url(request: Request) -> str:
    """The origin as a browser sees it, e.g. `https://host`.

    uvicorn runs without --proxy-headers (Dockerfile CMD), so behind Fly's TLS proxy the
    ASGI scheme is plain `http` while the browser spoke HTTPS. Trust `X-Forwarded-Proto`
    for the scheme and the `Host` header for the authority, falling back to the request's
    own view when the headers are absent (a direct local run).
    """
    proto = (request.headers.get("x-forwarded-proto") or request.url.scheme)
    proto = proto.split(",")[0].strip() or "https"
    host = request.headers.get("host") or request.url.netloc
    return f"{proto}://{host}"


@app.get("/", response_class=HTMLResponse)
def index(request: Request):
    return TEMPLATES.TemplateResponse("index.html", {"request": request})


@app.get("/connect", response_class=HTMLResponse)
def connect(request: Request):
    """How to point an AI assistant at this genome: the MCP address and the steps.

    The upload UI links here once a job reaches `done`, so the moment the pipeline
    finishes the person is told the thing they built is reachable and how. The address
    is rendered rather than typed into the template because it differs per deployment,
    and because the `/mcp` suffix is load-bearing: without it a client cannot discover
    the resource to request a token for.
    """
    return TEMPLATES.TemplateResponse(
        "connect.html",
        {"request": request, "mcp_url": f"{_public_base_url(request)}/mcp"})


@app.get("/health")
def health():
    # Report readiness for the build the prepared reference targets (GRCh37/chr).
    return {"ok": True, "commit": os.environ.get("GIT_COMMIT_SHA", "unknown"),
            "dbsnp_ready": dbsnp_ready("GRCh37", "chr")}


def _clean_demographics(name: str | None, sex: str | None,
                        age: str | None) -> dict:
    """Validate the optional subject fields from the upload form into
    meta keys (subject_name/subject_sex/subject_age). Each is optional; an
    invalid value is a 400 (never silently dropped). Returns only the keys given."""
    demo: dict[str, str] = {}
    nm = (name or "").strip()
    if nm:
        if len(nm) > 100:
            raise HTTPException(400, "name too long (max 100 characters)")
        demo["subject_name"] = nm
    sx = (sex or "").strip().lower()
    if sx:
        if sx not in {"male", "female", "other"}:
            raise HTTPException(400, "sex must be one of: male, female, other")
        demo["subject_sex"] = sx
    ag = (age or "").strip()
    if ag:
        try:
            years = int(ag) if ag.isdecimal() else -1
        except ValueError:  # Python's integer digit limit
            years = -1
        if not 0 <= years <= 120:
            raise HTTPException(400, "age must be a whole number between 0 and 120")
        demo["subject_age"] = str(years)
    return demo


async def _save_upload(file: UploadFile, job_dir: Path, stem: str, what: str) -> Path:
    """Stream an upload to job_dir/<stem>[.gz], enforcing the size limit. Routed by
    content, not filename: a gzip magic-byte prefix means gzip whatever the
    extension. Raises HTTPException (the caller removes job_dir)."""
    first = await file.read(CHUNK)
    if not first:
        raise HTTPException(400, f"uploaded {what} is empty")
    is_gz = first[:2] == b"\x1f\x8b"
    path = job_dir / (f"{stem}.gz" if is_gz else stem)
    size = 0
    with open(path, "wb") as out:
        chunk = first
        while chunk:
            size += len(chunk)
            if size > MAX_UPLOAD_BYTES:
                raise HTTPException(413, f"{what} upload exceeds 500 MB limit")
            out.write(chunk)
            chunk = await file.read(CHUNK)
    return path


@app.post("/upload", status_code=202)
async def upload(file: UploadFile,
                 coverage: UploadFile | None = File(None),
                 name: str | None = Form(None),
                 sex: str | None = Form(None),
                 age: str | None = Form(None)):
    if not file or not file.filename:
        raise HTTPException(400, "no file provided")
    # Validate the optional subject fields before creating any job state.
    demographics = _clean_demographics(name, sex, age)

    job_id = uuid.uuid4().hex
    job_dir = _job_dir(job_id)
    # Reserve the job before the first await. A concurrent /clean either sees
    # this job as busy or has already selected the older directories to delete.
    with _jobs_lock:
        job_dir.mkdir(parents=True)
        _jobs[job_id] = dict(state="queued", message="queued",
                             source_filename=file.filename, **demographics)

    # bcftools is the final VCF validator either way (so a VCF named sample.gz /
    # sample.txt / no extension is still accepted); the filename is kept only for
    # display + download naming.
    try:
        input_path = await _save_upload(file, job_dir, "input.vcf", "file")
        # Optional coverage/callability BED (e.g. mosdepth --quantize output): saved
        # as callable.bed[.gz] so the pipeline's `callable` phase ingests it before
        # PRS precompute (see _coverage_track, build_callable_regions.py).
        if coverage is not None and coverage.filename:
            await _save_upload(coverage, job_dir, "callable.bed", "coverage file")
        _executor.submit(run_job, job_id, input_path)
    except BaseException:
        # Also release the reservation if the client disconnects mid-stream.
        shutil.rmtree(job_dir, ignore_errors=True)
        with _jobs_lock:
            _jobs.pop(job_id, None)
        raise

    return {"job_id": job_id}


@app.get("/status/{job_id}")
def status(job_id: str):
    job_dir = _job_dir(job_id)
    j = _get(job_id)
    if j is None and not job_dir.is_dir():
        raise HTTPException(404, "unknown job")
    if j is None:
        j = {"state": "done" if _is_done(job_id) else "error",
             "message": "(recovered from disk)"}
    elif j.get("state") == "done" and not _is_done(job_id):
        j.update(state="error", message="Published result unavailable")

    state = j.get("state", "unknown")
    # Only offer downloads once the job is done — outputs are written
    # incrementally, so exposing them mid-run would serve partial files.
    downloads = []
    if state == "done":
        downloads = [k for k in _ARTIFACTS if _artifact_path(job_id, k) is not None]

    phases, elapsed_total = _phase_view(j)

    return JSONResponse({
        "job_id": job_id,
        "state": state,
        "phase": j.get("phase", ""),
        "message": j.get("message", ""),
        "phases": phases,
        "elapsed_total": elapsed_total,
        "log_tail": _read_log_tail(job_dir),
        "downloads": downloads,
    })


@app.get("/current")
def current():
    """Reattach to the newest job, including newer running or failed uploads.

    Rank completed jobs like MCP. Background cache writes touch the directory,
    so use the original input for jobs without a publication timestamp.
    """
    def submitted(directory, names):
        for name in names:
            try:
                return (directory / name).stat().st_mtime_ns
            except FileNotFoundError:
                continue
        return None

    inputs = ("input.vcf", "input.vcf.gz")
    published, unfinished = [], []
    for directory in UPLOADS.glob("*"):
        if not directory.is_dir():
            continue
        stamp = _publication_time(directory)
        if stamp is not None:
            published.append((stamp, directory.name))
        else:
            started = submitted(directory, (*inputs, "run.log"))
            if started is not None:
                unfinished.append((started, directory.name))

    stamp, job = max(published, default=(0, None))
    if unfinished:
        # B can be queued while A is being built. Finishing A should not
        # switch the status page away from B. MCP still serves A until B publishes.
        newest, pending = max(unfinished)
        original = submitted(_job_dir(job), inputs) if job else None
        if not job or newest > (original if original is not None else stamp):
            job = pending
    return {"job_id": job}


@app.post("/clean")
def clean():
    """Delete all jobs (uploads dirs + in-memory registry) so a fresh job can
    start. Refused while a job is queued/running to avoid pulling files out from
    under the worker."""
    try:
        with _jobs_lock:
            busy = any(j.get("state") in ("queued", "running") for j in _jobs.values())
            if busy:
                raise HTTPException(409, "a job is still running — wait for it to finish")
            # glob silently skips unreadable directories.
            directories = []
            with suppress(FileNotFoundError), os.scandir(UPLOADS) as entries:
                directories = [Path(e.path) for e in entries if e.is_dir()]
            jobs = list(_jobs)
        # A new upload can start during deletion and must keep its files and registry entry.
        removed = 0
        for d in directories:
            try:
                shutil.rmtree(d)
            except FileNotFoundError:
                # On Python 3.12 a missing child can also interrupt rmtree.
                if d.exists():
                    raise
                continue
            removed += 1
    except OSError as exc:
        raise HTTPException(503, "Unable to remove all jobs. Please retry.") from exc
    with _jobs_lock:
        for job_id in jobs:
            _jobs.pop(job_id, None)
    return {"ok": True, "removed": removed}


@app.get("/download/{job_id}/{artifact}")
def download(job_id: str, artifact: str):
    """Serve any registered artifact (sqlite, vcf, pmids, pubmed, fulltext).
    Gated on the job being done so a still-being-written file is never served."""
    if artifact not in _ARTIFACTS:
        raise HTTPException(404, "unknown artifact")
    if not _is_done(job_id):
        raise HTTPException(404, f"{artifact} not available")
    path = _artifact_path(job_id, artifact)
    if path is None:
        raise HTTPException(404, f"{artifact} not available")
    _, media_type, suffix = _ARTIFACTS[artifact]
    return FileResponse(str(path), media_type=media_type,
                        filename=f"{_orig_stem(job_id)}{suffix}")
