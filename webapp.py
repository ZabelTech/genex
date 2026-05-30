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

import re
import shutil
import sqlite3
import subprocess
import tempfile
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from contextlib import asynccontextmanager
from datetime import datetime, timezone
from pathlib import Path

from fastapi import FastAPI, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.templating import Jinja2Templates
from starlette.requests import Request

# ─── Paths / config ───────────────────────────────────────────────────────
SCRIPT_DIR = Path(__file__).resolve().parent
UPLOADS = SCRIPT_DIR / "uploads"
TEMPLATES = Jinja2Templates(directory=str(SCRIPT_DIR / "templates"))
ANNOTATE = SCRIPT_DIR / "annotate_vcf.sh"

MAX_UPLOAD_BYTES = 500 * 1024 * 1024  # 500 MB
CHUNK = 1024 * 1024  # 1 MB
PIPELINE_TIMEOUT = 2 * 60 * 60  # 2 h hard ceiling (preflight removes the worst case)
LOG_TAIL_LINES = 50
INSERT_BATCH = 5000

# Canonical work phases shown as a stepper in the UI, in execution order.
WORK_PHASES = [
    ("normalize", "Normalize"),
    ("annotate", "Annotate rsIDs"),
    ("build_db", "Build database"),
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


def dbsnp_ready(build: str, style: str) -> bool:
    """True iff the exact cache annotate_rsids.sh needs exists and is indexed."""
    if build.startswith("UNKNOWN"):
        return False
    db = SCRIPT_DIR / f"dbsnp_{build}_{style}.vcf.gz"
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


def _orig_stem(job_id: str) -> str:
    j = _get(job_id) or {}
    name = j.get("source_filename") or "result"
    return re.sub(r"\.vcf(\.gz)?$", "", name, flags=re.IGNORECASE) or "result"


def _is_done(job_id: str) -> bool:
    """Whether the job has finished successfully. Mirrors the /status download
    gate so direct GETs can't fetch a still-being-written result.sqlite/VCF."""
    j = _get(job_id)
    if j is not None:
        return j.get("state") == "done"
    # Not in the registry (e.g. server restarted): complete only if the result
    # DB — the last artifact written — is present on disk.
    return _result_db(_job_dir(job_id)).is_file()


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
    present = format_tags(header)
    have_dp = "DP" in present
    have_gq = "GQ" in present

    fmt = (r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO\t[%GT]"
           + (r"\t[%DP]" if have_dp else "")
           + (r"\t[%GQ]" if have_gq else "")
           + r"\n")

    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)

        total = with_rsid = 0
        # stderr -> temp file, not a pipe: we only read it on error (after the
        # stdout loop), so a PIPE could fill its ~64 KB buffer on a chatty VCF
        # and deadlock the child while we wait on stdout.
        stderr_tmp = tempfile.TemporaryFile()
        try:
            proc = subprocess.Popen(
                ["bcftools", "query", "-f", fmt, str(vcf)],
                stdout=subprocess.PIPE, stderr=stderr_tmp, text=True,
            )
            batch: list[tuple] = []
            assert proc.stdout is not None
            for line in proc.stdout:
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

            rc = proc.wait()
            if rc != 0:
                stderr_tmp.seek(0)
                err = stderr_tmp.read().decode(errors="replace").strip()
                raise RuntimeError(f"bcftools query failed (rc={rc}): {err}")
        finally:
            stderr_tmp.close()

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


# ─── Worker ───────────────────────────────────────────────────────────────
def run_job(job_id: str, input_path: Path) -> None:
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
            db = f"dbsnp_{build}_{style}.vcf.gz"
            msg = (f"dbSNP not ready for {build}/{style}: missing {db}(.tbi). "
                   "The cache is incomplete or absent; complete it offline. "
                   "The app will not download 25 GB.")
            log("PREFLIGHT FAILED: " + msg)
            finish(state="error", message=msg)
            return

        # 3. Run the existing pipeline (writes <base>.rsid.vcf.gz).
        # Stream stdout line-by-line so we can detect phase markers and capture
        # the post-normalization variant count live, while still teeing to run.log.
        log(f"Launching annotate_vcf.sh on {input_path.name} ...")
        proc = subprocess.Popen(
            ["bash", str(ANNOTATE), str(input_path)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=str(job_dir),
            text=True, bufsize=1,
        )
        timed_out = threading.Event()

        def _kill_on_timeout() -> None:
            timed_out.set()
            proc.kill()

        watchdog = threading.Timer(PIPELINE_TIMEOUT, _kill_on_timeout)
        watchdog.start()
        try:
            with open(log_path, "a") as logfh:
                assert proc.stdout is not None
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
        meta = {
            "source_filename": (_get(job_id) or {}).get("source_filename", ""),
            "build": build,
            "chr_style": style,
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "pipeline_exit_code": str(rc),
        }
        total, with_rsid = parse_to_sqlite(
            final, _result_db(job_dir), meta,
            progress_cb=lambda n: _set(job_id, parsed_variants=n))
        log(f"Wrote {total} variants ({with_rsid} with rsID) to result.sqlite")

        # 6. Nothing to clean: annotate_vcf.sh keeps its PASS+norm intermediate
        # in its own tmpdir, so the job dir holds only the input, the annotated
        # VCF (+index), result.sqlite, and run.log.

        msg = f"Done: {total} variants, {with_rsid} with rsID."
        if soft_warning:
            msg += " " + soft_warning
        finish(state="done", phase="done", message=msg)
    except Exception as e:  # noqa: BLE001 — fail loud, never leave 'running'
        log(f"ERROR: {e}")
        finish(state="error", message=str(e))


# ─── App ──────────────────────────────────────────────────────────────────
def _recover_jobs_from_disk() -> None:
    UPLOADS.mkdir(exist_ok=True)
    # Repopulate the registry from disk so old download links survive a restart.
    for d in UPLOADS.iterdir():
        if not d.is_dir() or d.name in _jobs:
            continue
        if _result_db(d).is_file():
            _set(d.name, state="done", message="(recovered from disk)")
        elif (d / "run.log").is_file():
            _set(d.name, state="error", message="(incomplete; recovered from disk)")


@asynccontextmanager
async def lifespan(app: FastAPI):
    _recover_jobs_from_disk()
    yield


app = FastAPI(title="VCF annotation", lifespan=lifespan)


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

    phases: list[dict] = []
    for idx, (key, label) in enumerate(WORK_PHASES):
        if key not in starts:
            phases.append({"key": key, "label": label,
                           "status": "pending", "elapsed": 0.0})
            continue
        start = starts[key]
        # This phase ends when the next started work phase begins; if it's the
        # last one, at ended_at (terminal) or now (still running).
        end = next((starts[nk] for nk, _ in WORK_PHASES[idx + 1:] if nk in starts),
                   None)
        is_last_started = end is None
        if is_last_started:
            end = ended if (terminal and ended) else now
        elapsed = max(0.0, end - start)

        if not is_last_started:
            status = "done"
        elif state == "done":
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


@app.get("/", response_class=HTMLResponse)
def index(request: Request):
    return TEMPLATES.TemplateResponse("index.html", {"request": request})


@app.get("/health")
def health():
    # Report readiness for the build the prepared reference targets (GRCh37/chr).
    return {"ok": True, "dbsnp_ready": dbsnp_ready("GRCh37", "chr")}


@app.post("/upload", status_code=202)
async def upload(file: UploadFile):
    if not file or not file.filename:
        raise HTTPException(400, "no file provided")

    job_id = uuid.uuid4().hex
    job_dir = _job_dir(job_id)
    job_dir.mkdir(parents=True)

    is_gz = file.filename.lower().endswith(".gz")
    input_path = job_dir / ("input.vcf.gz" if is_gz else "input.vcf")

    size = 0
    try:
        with open(input_path, "wb") as out:
            while chunk := await file.read(CHUNK):
                size += len(chunk)
                if size > MAX_UPLOAD_BYTES:
                    raise HTTPException(413, "upload exceeds 500 MB limit")
                out.write(chunk)
    except HTTPException:
        shutil.rmtree(job_dir, ignore_errors=True)
        raise
    if size == 0:
        shutil.rmtree(job_dir, ignore_errors=True)
        raise HTTPException(400, "uploaded file is empty")

    _set(job_id, state="queued", message="queued",
         source_filename=file.filename)
    _executor.submit(run_job, job_id, input_path)
    return {"job_id": job_id}


@app.get("/status/{job_id}")
def status(job_id: str):
    job_dir = _job_dir(job_id)
    j = _get(job_id)
    if j is None and not job_dir.is_dir():
        raise HTTPException(404, "unknown job")
    if j is None:  # known on disk but not in registry
        j = {"state": "done" if _result_db(job_dir).is_file() else "error",
             "message": "(recovered from disk)"}

    state = j.get("state", "unknown")
    # Only offer downloads once the job is done — bcftools/sqlite write their
    # outputs incrementally, so exposing them mid-run would serve partial files.
    downloads = []
    if state == "done":
        if _result_db(job_dir).is_file():
            downloads.append("sqlite")
        if _final_vcf(job_dir) is not None:
            downloads.append("vcf")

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
    """The most recent job, so the page can reattach on load (running or done).
    'Most recent' = newest job dir by mtime. Returns {"job_id": null} if none."""
    job_id = None
    if UPLOADS.is_dir():
        dirs = [d for d in UPLOADS.iterdir() if d.is_dir()]
        if dirs:
            job_id = max(dirs, key=lambda d: d.stat().st_mtime).name
    return {"job_id": job_id}


@app.post("/clean")
def clean():
    """Delete all jobs (uploads dirs + in-memory registry) so a fresh job can
    start. Refused while a job is queued/running to avoid pulling files out from
    under the worker."""
    with _jobs_lock:
        busy = any(j.get("state") in ("queued", "running") for j in _jobs.values())
    if busy:
        raise HTTPException(409, "a job is still running — wait for it to finish")
    removed = 0
    if UPLOADS.is_dir():
        for d in UPLOADS.iterdir():
            if d.is_dir():
                shutil.rmtree(d, ignore_errors=True)
                removed += 1
    with _jobs_lock:
        _jobs.clear()
    return {"ok": True, "removed": removed}


@app.get("/download/{job_id}/sqlite")
def download_sqlite(job_id: str):
    # Gate on done, not mere file existence: result.sqlite is written
    # incrementally during build_db and would be partial mid-run.
    if not _is_done(job_id):
        raise HTTPException(404, "result.sqlite not available")
    db = _result_db(_job_dir(job_id))
    if not db.is_file():
        raise HTTPException(404, "result.sqlite not available")
    return FileResponse(str(db), media_type="application/x-sqlite3",
                        filename=f"{_orig_stem(job_id)}.sqlite")


@app.get("/download/{job_id}/vcf")
def download_vcf(job_id: str):
    # Same gate: the annotated VCF is written incrementally during annotate.
    if not _is_done(job_id):
        raise HTTPException(404, "annotated VCF not available")
    vcf = _final_vcf(_job_dir(job_id))
    if vcf is None:
        raise HTTPException(404, "annotated VCF not available")
    return FileResponse(str(vcf), media_type="application/gzip",
                        filename=f"{_orig_stem(job_id)}.rsid.vcf.gz")
