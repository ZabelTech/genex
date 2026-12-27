#!/usr/bin/env python3
"""Web frontend that wraps the bash annotation pipeline.

Flow: upload a VCF -> background job runs annotate_vcf.sh -> the annotated
result is parsed into a per-upload SQLite DB -> the SQLite file and the
annotated VCF are offered for download.

Uploads use the deployed GRCh37/chr reference. Preflight checks the indexed
FASTA and dbSNP cache and passes those paths to the annotator. Preparing the
bundle is an offline operator task.
"""

from __future__ import annotations

import asyncio
import gzip
import hashlib
import zlib
import json
import logging
import math
import os
import re
import secrets
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from collections.abc import AsyncIterator, Callable, Iterator, Mapping
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import ExitStack, asynccontextmanager, contextmanager, suppress
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import partial
from itertools import takewhile
from pathlib import Path
from typing import IO, Literal, Unpack

from fastapi import FastAPI, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, Response, StreamingResponse
from fastapi.templating import Jinja2Templates
from pydantic import BaseModel
from starlette.requests import ClientDisconnect, Request
from starlette.types import ASGIApp, Receive, Scope, Send

import ncbi_eutils as ncbi
import sqlite_export
from mcp_server import admission, artifacts, config, prs_lock, prs_refresh, publication, variant_identity
from mcp_server.errors import GenoscopeError
from upload_jobs import (
    TIMED_BUILDERS, read_form, read_outcomes, save_outcomes,
    Demographics, Job, JobFields, JobState, Outcome, Phase, SubmittedJob, TerminalJob,
    job_record, phase_view,
)

# ─── Paths / config ───────────────────────────────────────────────────────
SCRIPT_DIR = Path(__file__).resolve().parent
UPLOADS = SCRIPT_DIR / "uploads"
TEMPLATES = Jinja2Templates(directory=str(SCRIPT_DIR / "templates"))
ANNOTATE = SCRIPT_DIR / "annotate_vcf.sh"

# Load local settings from .env into the environment. Real env vars set at launch
# still take precedence.
ncbi.load_env(str(SCRIPT_DIR / ".env"))

MAX_UPLOAD_BYTES = 1024 * 1024 * 1024  # 1 GB
CHUNK = 1024 * 1024  # 1 MB
PART_BYTES = 8 * 1024 * 1024  # largest part of a browser upload (PART_BYTES in index.html)
TRANSFER_IDLE = 5 * 60  # an upload in parts ends when nothing arrives for this long
FINISH_WAIT = 20  # seconds one request waits for the check of a received file
PIPELINE_TIMEOUT = 2 * 60 * 60  # 2 h hard ceiling (preflight removes the worst case)
LIT_TIMEOUT = 6 * 60 * 60  # generous backstop per literature step ("no cap" chosen)
INSERT_BATCH = 5000

# ─── Upload reference ──────────────────────────────────────────────────
_UPLOAD_BUILD = "GRCh37"
_UPLOAD_STYLE = "chr"
_GRCH37_CHR1_LENGTH = 249250621
_BUILD_BY_LEN = {_GRCH37_CHR1_LENGTH: _UPLOAD_BUILD, 248956422: "GRCh38"}
_CONTIG_RE = re.compile(r"^(chr)?([0-9]+|X|Y|MT?)$")
_CONTIG_ID = re.compile(r"(?:^|,)ID=([^,>]+)")
_CONTIG_LENGTH = re.compile(r"(?:^|,)length=([0-9]+)(?:,|$)")


def _header_lines(vcf: Path) -> list[str]:
    """Return the VCF header lines, or raise if bcftools can't read it."""
    out = subprocess.run(
        ["bcftools", "view", "-h", str(vcf)],
        capture_output=True, text=True, check=True, timeout=PIPELINE_TIMEOUT,
    )
    return out.stdout.splitlines()


def _vcf_contigs(header: list[str]) -> dict[str, int | None]:
    contigs = {}
    for line in header:
        if line.startswith("##contig=<") and line.endswith(">"):
            fields = line.removeprefix("##contig=<").removesuffix(">")
            name, length = _CONTIG_ID.search(fields), _CONTIG_LENGTH.search(fields)
            if name:
                contigs[name[1]] = int(length[1]) if length else None
    return contigs


def detect_build(header: list[str]) -> str:
    contigs = _vcf_contigs(header)
    for chrom in ("chr1", "1"):
        if (length := contigs.get(chrom)) is not None:
            return _BUILD_BY_LEN.get(length, f"UNKNOWN_LEN_{length}")
    return "UNKNOWN_NO_CONTIG"


def _chr_style(contigs: dict[str, int | None]) -> str:
    styles = {"chr" if name.startswith("chr") else "nochr"
              for name in contigs if _CONTIG_RE.fullmatch(name)}
    return "mixed" if len(styles) > 1 else next(iter(styles), "nochr")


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


@dataclass(frozen=True)
class _ReferenceBundle:
    fasta: Path
    dbsnp: Path
    lengths: dict[str, int]


def _reference_bundle() -> _ReferenceBundle:
    fasta, dbsnp = config.annotation_reference_paths()
    fai = fasta.with_suffix(".gz.fai")
    gzi = fasta.with_suffix(".gz.gzi")
    for path in (fasta, fai, gzi, dbsnp):
        if not path.is_file():
            raise ValueError(f"Reference bundle not ready: missing {path.name}. Prepare it offline.")
    if not any(dbsnp.with_suffix(f".gz.{suffix}").is_file() for suffix in ("tbi", "csi")):
        raise ValueError(f"Reference bundle not ready: missing {dbsnp.name}.tbi or .csi. "
                         "Prepare it offline.")

    lengths: dict[str, int] = {}
    try:
        with fai.open() as index:
            for line in index:
                name, length, _, _, _ = line.rstrip("\n").split("\t")
                size = int(length)
                if name in lengths or size <= 0:
                    raise ValueError("Invalid FASTA index entry")
                lengths[name] = size
    except (OSError, ValueError) as exc:
        raise ValueError(f"Cannot read FASTA index {fai.name}.") from exc
    if lengths.get("chr1") != _GRCH37_CHR1_LENGTH:
        raise ValueError(f"FASTA {fasta.name} does not have the GRCh37 chr1 length.")

    try:
        # Anyone may ask /health, so read the header here instead of starting bcftools.
        with gzip.open(dbsnp, "rt") as lines:
            header = [line.rstrip("\n") for line in
                      takewhile(lambda line: line.startswith("#"), lines)]
    except (OSError, EOFError, ValueError, zlib.error) as exc:
        raise ValueError(f"Cannot read dbSNP header from {dbsnp.name}.") from exc
    contigs = _vcf_contigs(header)
    chr1 = contigs.get("chr1", 0)
    # NCBI declares no lengths, so the cache that setup.sh builds has none. It names the build.
    if chr1 is None and any(line.startswith("##reference=GRCh37") for line in header):
        chr1 = _GRCH37_CHR1_LENGTH
    if chr1 != _GRCH37_CHR1_LENGTH or _chr_style(contigs) != _UPLOAD_STYLE:
        raise ValueError(f"dbSNP {dbsnp.name} is not a GRCh37 chr-prefixed cache.")
    # Cache headers can retain scaffolds whose records were excluded during setup.
    for name, size_in_cache in contigs.items():
        if size_in_cache is not None and name in lengths and size_in_cache != lengths[name]:
            raise ValueError(f"dbSNP and FASTA lengths differ for {name}.")
    return _ReferenceBundle(fasta, dbsnp, lengths)


def dbsnp_ready() -> bool:
    try:
        _reference_bundle()
    except (OSError, ValueError, RuntimeError):
        return False
    return True


# ─── Job registry ─────────────────────────────────────────────────────────
# In-memory; disk (uploads/<id>/) is the source of truth for completed results.
_jobs: dict[str, Job] = {}
_jobs_lock = threading.Lock()
_submission_lock = threading.RLock()
_executor = ThreadPoolExecutor(max_workers=1)  # one annotation at a time
_logger = logging.getLogger(__name__)


def _set(job_id: str, *, state: JobState | None = None, **fields: Unpack[JobFields]) -> None:
    with _jobs_lock:
        current = _jobs.get(job_id)
        if current is None:
            _jobs[job_id] = job_record(state or "running", fields)
        else:
            current.update(fields)
            if state is not None:
                _jobs[job_id] = job_record(state, current)


def _get(job_id: str) -> Job | None:
    with _jobs_lock:
        job = _jobs.get(job_id)
        if job is None:
            return None
        snapshot = job.copy()
        if "phase_log" in job:
            snapshot["phase_log"] = job["phase_log"].copy()
        if "phase_outcomes" in job:
            snapshot["phase_outcomes"] = job["phase_outcomes"].copy()
        return snapshot


def _enter_phase(job_id: str, phase: Phase) -> None:
    """Record a phase transition with its start time, under the lock."""
    now = time.time()
    with _jobs_lock:
        j = _jobs.setdefault(job_id, {"state": "running"})
        j["phase"] = phase
        j.setdefault("phase_log", []).append((phase, now))


def _finish_phase(job_id: str, phase: Phase, status: Outcome) -> None:
    """Record each step independently of the overall publication state."""
    now = time.time()
    with _jobs_lock:
        j = _jobs.setdefault(job_id, {"state": "running"})
        j.setdefault("phase_outcomes", {})[phase] = (status, now)


def _job_dir(job_id: str) -> Path:
    return UPLOADS / job_id


def _result_db(job_dir: Path) -> Path:
    return job_dir / "result.sqlite"


def _publish_result(job_dir: Path) -> None:
    """Commit a complete result, verify it, then advance the active selection."""
    publication.publish(job_dir)


def _coverage_track(job_dir: Path) -> Path | None:
    """An optional coverage/callability BED bundled with the upload (mosdepth/GATK
    CallableLoci/gVCF-derived), used to build the genome's callable_regions track. A
    variant-only VCF carries no depth, so this is absent for most uploads; when present
    it lets PRS scoring tell hom-ref from no-coverage (see build_callable_regions.py)."""
    for name in ("callable.bed", "callable.bed.gz"):
        if (job_dir / name).is_file():
            return job_dir / name
    return None


def _orig_stem(job_id: str) -> str:
    j = _get(job_id)
    name = (j and j.get("source_filename")) or "result"
    return re.sub(r"\.vcf(\.gz)?$", "", name, flags=re.IGNORECASE) or "result"


def _publication(
    job_dir: Path, *, validate_schema: bool = False,
) -> int | Literal["pending"] | None:
    try:
        return config.upload_publication(_result_db(job_dir), validate_schema=validate_schema)
    except (sqlite3.Error, OSError) as exc:
        raise HTTPException(503, "Result temporarily unavailable. Please retry.") from exc


def _job_status(job_id: str) -> Job:
    """Recover on demand. Check the same result for status and every download."""
    j = _get(job_id)
    if j is not None and j.get("state") != "done":
        return j
    directory = _job_dir(job_id)
    if j is None and not directory.is_dir():
        raise HTTPException(404, "unknown job")
    try:
        stamp = _publication(directory, validate_schema=True)
    except GenoscopeError as exc:
        message = " ".join(filter(None, (exc.message, exc.suggestion)))
    else:
        if isinstance(stamp, int):
            return j or {"state": "done", "message": "(recovered from disk)"}
        message = ("Incomplete or unavailable result. Check the active selection and storage. "
                   "Reprocess the original VCF.")
    if j is None:
        return {"state": "error", "message": message}
    j["message"] = message
    return job_record("error", j)


def _is_done(job_id: str) -> bool:
    return _job_status(job_id).get("state") == "done"


# Downloadable artifacts: key -> (job-dir filename, media type,
# download-name suffix appended to the original upload stem). Order = UI order.
_ARTIFACTS: dict[str, tuple[str, str, str]] = {
    "sqlite":   ("result.sqlite", "application/x-sqlite3", ".sqlite"),
    "vcf":      ("input.rsid.vcf.gz", "application/gzip", ".rsid.vcf.gz"),
    "pmids":    ("pmids.tsv",     "text/tab-separated-values", ".pmids.tsv"),
    "pubmed":   ("pubmed.sqlite", "application/x-sqlite3", ".pubmed.sqlite"),
    "fulltext": ("fulltext.tgz",  "application/gzip", ".fulltext.tgz"),
}


def _artifact_path(job_id: str, key: str,
                   stages: dict[str, artifacts.Stage] | None = None) -> Path | None:
    """Existing file for a download key, or None if unknown/absent."""
    job_dir = _job_dir(job_id)
    spec = _ARTIFACTS.get(key)
    if spec is None:
        return None
    if key in artifacts.STAGES:
        if stages is None:
            stages = artifacts.read(job_dir)
        if not artifacts.available(stages, artifacts.STAGES[key]):
            return None
    p = job_dir / spec[0]
    if key == "sqlite" and not sqlite_export.scores_available(p):
        return None
    return p if p.is_file() else None


# ─── VCF -> SQLite ─────────────────────────────────────────────────────────
DDL = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE variants (
    id     INTEGER PRIMARY KEY,
    chrom  TEXT    NOT NULL,
    pos    INTEGER NOT NULL,
    rsid   TEXT,
    submitted_id TEXT,
    rsid_status TEXT NOT NULL DEFAULT 'unverified',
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
""" + variant_identity.ALIAS_DDL


def _none_if_dot(v: str) -> str | None:
    return None if v == "." else v


def _int_or_none(v: str) -> int | None:
    # Some callers write decimals. Rounding down keeps 19.9 below a threshold of 20.
    number = _float_or_none(v)
    return math.floor(number) if number is not None and math.isfinite(number) else None


def _float_or_none(v: str) -> float | None:
    return None if v in (".", "") else float(v)


def parse_to_sqlite(
    vcf: Path, db_path: Path, meta: Mapping[str, str],
    progress_cb: Callable[[int], None] | None = None, *, annotated: bool = False,
) -> tuple[int, int]:
    """Parse the annotated VCF into db_path. Returns (total, with_rsid).

    Set annotated only for a trusted run of annotate_vcf.sh. Raw inputs,
    even those with annotation-like headers, never supply verified IDs.
    progress_cb, if given, is called with the running parsed-row count after
    each batch flush (and once at the end) so callers can publish live progress.
    """
    header = _header_lines(vcf)
    _require_one_sample(header)
    # Keep both the previous file and the uploads/*/result.sqlite selector
    # insulated from a partial build, including failures at proc.wait().
    with (prs_lock.genome_writer(db_path),
          tempfile.TemporaryDirectory(dir=db_path.parent, prefix=".parse-") as tmp):
        staged = Path(tmp) / db_path.name
        bundle = variant_identity.annotation_bundle(header) if annotated else None
        counts = _write_variants(vcf, staged, meta, header, progress_cb, bundle)
        admission.recheck(db_path.parent)
        staged.replace(db_path)
        return counts


@contextmanager
def _query_lines(vcf: Path, fmt: str) -> Iterator[IO[str]]:
    # Never spool attacker-controlled diagnostics on the system temp mount.
    seconds = admission.timeout(vcf.parent, PIPELINE_TIMEOUT)
    proc = subprocess.Popen(
        ["bcftools", "query", "-f", fmt, str(vcf)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
    )
    assert proc.stdout is not None
    watchdog = threading.Timer(seconds, lambda: proc.kill())
    try:
        watchdog.start()
        yield proc.stdout
    except BaseException:
        proc.kill()
        raise
    finally:
        proc.stdout.close()
        rc = proc.wait()
        watchdog.cancel()
    if rc != 0:
        raise RuntimeError(f"bcftools query failed (rc={rc})")


def _require_declared_contigs(vcf: Path, contigs: dict[str, int | None],
                              reference: dict[str, int]) -> None:
    # VCF bodies can contain contigs without a matching header declaration.
    with _query_lines(vcf, "%CHROM\n") as rows:
        for row in rows:
            name = row.rstrip("\n")
            if name not in contigs:
                raise ValueError(f"VCF contig {name} is not declared in the header.")
            if name not in reference:
                raise ValueError(f"VCF contig {name} is absent from the reference FASTA.")


_VariantRow = tuple[
    int, str, int, str | None, str | None, str, str, str, float | None, str,
    str | None, int | None, int | None, str,
]


def _insert_variants(conn: sqlite3.Connection, rows: list[_VariantRow],
                     aliases: list[tuple[str, int]]) -> None:
    conn.executemany(
        "INSERT INTO variants(id,chrom,pos,rsid,submitted_id,rsid_status,ref,alt,qual,filter,gt,dp,gq,info)"
        " VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    conn.executemany("INSERT INTO variant_aliases(rsid,variant_id) VALUES (?,?)", aliases)
    rows.clear()
    aliases.clear()


def _write_variants(
    vcf: Path, db_path: Path, meta: Mapping[str, str], header: list[str],
    progress_cb: Callable[[int], None] | None, bundle: str | None,
) -> tuple[int, int]:
    present = format_tags(header)
    have_dp = "DP" in present
    have_gq = "GQ" in present

    fmt = (r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO\t[%GT]"
           + (r"\t[%DP]" if have_dp else "")
           + (r"\t[%GQ]" if have_gq else "")
           + r"\n")

    conn = sqlite3.connect(str(db_path))
    try:
        limit = admission.allowance(db_path.parent.parent, 1)
        pages = limit // conn.execute("PRAGMA page_size").fetchone()[0]
        if pages < 1:
            raise admission.Full("result database")
        conn.execute(f"PRAGMA max_page_count={pages}")
        conn.execute("PRAGMA temp_store=MEMORY")
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=FULL")
        conn.executescript(DDL)

        total = with_rsid = 0
        with _query_lines(vcf, fmt) as lines:
            batch: list[_VariantRow] = []
            aliases: list[tuple[str, int]] = []
            batch_bytes = 0
            for line in iter(lambda: lines.readline(16 * admission.MiB + 1), ""):
                if len(line) > 16 * admission.MiB:
                    raise admission.Full("query record")
                batch_bytes += len(line)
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
                submitted, matches, status = variant_identity.identifiers(vid, info, bundle)
                with_rsid += bool(matches)
                total += 1
                batch.append((total, chrom, int(pos), matches[0] if matches else None,
                              submitted, status, ref, alt, _float_or_none(qual), filt,
                              _none_if_dot(gt), dp, gq, info))
                aliases.extend((alias, total) for alias in matches[1:])
                if len(batch) >= INSERT_BATCH or batch_bytes >= 16 * admission.MiB:
                    batch_bytes = 0
                    admission.timeout(db_path.parent.parent, PIPELINE_TIMEOUT)
                    _insert_variants(conn, batch, aliases)
                    if progress_cb:
                        progress_cb(total)
            if batch:
                _insert_variants(conn, batch, aliases)
            if progress_cb:
                progress_cb(total)

        rate = (with_rsid / total * 100) if total else 0.0
        meta_rows = {
            **{k: v for k, v in meta.items() if k not in ("rsid_source", "rsid_bundle")},
            **({"rsid_source": variant_identity.SOURCE, "rsid_bundle": bundle} if bundle else {}),
            "total_variants": str(total),
            "variants_with_rsid": str(with_rsid),
            "annotation_rate": f"{rate:.1f}",
        }
        conn.executemany("INSERT INTO meta(key,value) VALUES (?,?)",
                         list(meta_rows.items()))
        admission.recheck(db_path.parent.parent)
        conn.commit()
        return total, with_rsid
    finally:
        conn.close()


# ─── Literature pipeline (best-effort, post-annotation) ───────────────────
# Prebuilt rsID->PMID indexes. The pmids phase resolves by a local join. LitVar
# (build_litvar.py) is text-mined; SNPedia (build_snpedia.py) is curated. Either or
# both are unioned (deduped) by rsid_to_pmid.py. With neither, the phase is skipped.
LITVAR_DB = SCRIPT_DIR / "data" / "litvar_rsid2pmid.sqlite"
SNPEDIA_DB = SCRIPT_DIR / "data" / "snpedia_rsid2pmid.sqlite"


def _run_step(job_id: str, phase: Phase, log_path: Path, job_dir: Path,
              script: str, *args: str) -> int:
    """Run one script as a subprocess of this interpreter (so the venv is reused),
    teeing its output to the run log. Returns the rc."""
    _enter_phase(job_id, phase)
    timeout = prs_refresh.PRS_TIMEOUT if phase == Phase.PRS_PRECOMPUTE else LIT_TIMEOUT
    # The PMID lookup only reads the result. Every other step may extend it.
    grown = 0 if phase == Phase.PMIDS else _result_db(job_dir).stat().st_size
    command = admission.prefix(job_dir, phase, grown=grown)
    with prs_lock.volume(job_dir.parent) as fd, open(log_path, "a") as logfh:
        if logfh.tell() >= 4 * admission.MiB:
            raise admission.Full("log")
        logfh.write(f"\n=== {phase}: {script} {' '.join(args)} ===\n")
        logfh.flush()
        status = subprocess.run(
            [*command, sys.executable, str(SCRIPT_DIR / script), *args],
            stdout=logfh, stderr=subprocess.STDOUT, cwd=str(job_dir),
            text=True, timeout=admission.timeout(job_dir, timeout),
            pass_fds=(fd,), env=prs_lock.child_env((fd,))).returncode
    admission.check_exit(status)
    admission.recheck(job_dir)
    return status


def _safe_step(
    job_id: str, phase: Phase, log_path: Path, job_dir: Path,
    log: Callable[[str], None], script: str, *args: str,
) -> Outcome:
    """Run a step and record its outcome. rc 0 -> done, 2 -> skipped (nothing to
    do). The frequency and summary builders also distinguish timeouts.
    Other errors -> failed. Storage faults abort publication."""
    try:
        rc = _run_step(job_id, phase, log_path, job_dir, script, *args)
        admission.check_exit(rc)
        outcome: Outcome = "done" if rc == 0 else ("skipped" if rc == 2 else "failed")
        log(f"{phase}: exit {rc}" if phase == Phase.PMIDS else f"{phase}: exit {rc} -> {outcome}")
    except Exception as e:  # noqa: BLE001 — best-effort; degrade this step
        if admission.storage_fault(e):
            raise
        outcome = "failed"
        if phase == Phase.PRS_PRECOMPUTE or phase in TIMED_BUILDERS:
            # TimeoutExpired includes the command and filesystem paths.
            timed_out = isinstance(e, (subprocess.TimeoutExpired, TimeoutError))
            if timed_out and phase in TIMED_BUILDERS:
                outcome = "timeout"
            reason = "timed out" if timed_out else "errored"
            log(f"{phase}: {reason} -> {outcome}")
        else:
            log(f"{phase}: errored -> failed ({e})")
    if phase == Phase.PRS_PRECOMPUTE and outcome == "failed":
        # Later enrichment steps need to open the result read-only.
        if not prs_lock.recover_prs_journal(_result_db(job_dir)):
            log("PRS journal recovery deferred")
    # The PMID lookup finishes after the parent verifies the child report.
    if phase != Phase.PMIDS:
        _finish_phase(job_id, phase, outcome)
    return outcome


def _verify_pmids(path: Path, counts: artifacts.Counts) -> None:
    # The writer emits each rsID as one contiguous group and a single
    # empty row for a confirmed miss. Stream the millions of links.
    hits = misses = 0
    previous = None
    with path.open() as rows:
        if next(rows, "") != "rsid\tpmid\tsource\n":
            raise ValueError("Missing PMID header")
        for line in rows:
            rsid, pmid, source = line.rstrip("\n").split("\t")
            if not rsid or bool(pmid) != bool(source) or not line.endswith("\n"):
                raise ValueError("Malformed PMID row")
            if pmid:
                if not pmid.isascii() or not pmid.isdigit():
                    raise ValueError("Invalid PMID")
                hits += rsid != previous
            else:
                misses += 1
            previous = rsid
    if (hits, misses) != (counts.completed, counts.unavailable):
        raise ValueError("Incomplete PMID output")


def _run_literature(
    job_id: str, job_dir: Path, log_path: Path, log: Callable[[str], None], with_rsid: int,
) -> str:
    """List the papers cited for this genome's rsIDs. Best-effort: the job still finishes 'done'.

    An upload reads only the catalogs prepared on this server. It asks no other service,
    because rsIDs and PMIDs reveal which variants a person carries. Titles, abstracts and
    evidence come from the article catalog that all uploads share (config.pubmed_db_path)."""
    prs_lock.service_owner(job_dir.parent)
    counts: artifacts.Counts | None = artifacts.Counts(0, 0, 0, 0)
    stage = artifacts.Stage("skipped", counts)
    loci = Path(config.snpedia_db_path()).resolve()
    loci_args = ["--loci-db", str(loci)] if loci.is_file() else []
    source_args: list[str] = []
    if LITVAR_DB.is_file():
        source_args += ["--local-db", str(LITVAR_DB)]
    if SNPEDIA_DB.is_file():
        source_args += ["--snpedia-db", str(SNPEDIA_DB)]
    # Without a source argument the standalone CLI would query NCBI.
    if source_args and (with_rsid > 0 or loci_args):
        srcs = ", ".join(p.name for p in (LITVAR_DB, SNPEDIA_DB) if p.is_file())
        log(f"pmids: local join against {srcs} (no NCBI calls)")
        # A fresh directory keeps a stale report or partial rows out of this attempt.
        work = Path(tempfile.mkdtemp(prefix=".literature-", dir=job_dir)).resolve()
        output, report = work / "pmids.tsv", work / "pmids.json"
        counts = None
        try:
            outcome = _safe_step(job_id, Phase.PMIDS, log_path, job_dir, log, "rsid_to_pmid.py",
                                 "--from-sqlite", "result.sqlite", *source_args, *loci_args,
                                 "-o", str(output), "--report", str(report))
            counts = artifacts.Counts(**json.loads(report.read_text()))
            if outcome == "skipped" and not counts.requested:
                stage = artifacts.Stage("skipped", counts)
            else:
                if outcome != "done" or counts.failed or not counts.requested:
                    raise ValueError("Incomplete request batch")
                _verify_pmids(output, counts)
                output.replace(job_dir / "pmids.tsv")
                stage = artifacts.Stage.verified(job_dir, "pmids", counts)
        except Exception as exc:
            stage = artifacts.Stage("failed", counts)
            if isinstance(exc, admission.Full):
                # The genome is complete. Only this private directory holds partial files.
                # The final recheck still stops the upload if the volume itself is short.
                shutil.rmtree(work)
            elif admission.storage_fault(exc):
                raise
            log(f"pmids: incomplete output withheld ({exc})")
    _finish_phase(job_id, Phase.PMIDS, stage.status)
    admission.recheck(job_dir)
    artifacts.save(job_dir, {"pmids": stage})
    return f"Literature: pmids {stage.status}."


# ─── Worker ───────────────────────────────────────────────────────────────
def run_job(job_id: str, input_path: Path) -> None:
    with _submission_lock:
        # submit() can enqueue work before failing to start an executor thread.
        # Wait for submission or rollback before touching the job's files.
        job = _get(job_id)
        if (job is None or job["state"] != "queued" or not job.get("_lease")
                or job["_lease"] is not admission.current(input_path.parent)):
            return
    try:
        _run_job_body(job_id, input_path)
    except Exception as exc:
        _worker_failed(job_id, type(exc).__name__)


def _worker_failed(job_id: str, detail: str | None) -> None:
    with _jobs_lock:
        job = _jobs.get(job_id)
        if job is not None and job["state"] in ("queued", "running"):
            job["ended_at"] = time.time()
            job["message"] = "Upload worker failed. Please retry."
            _jobs[job_id] = job_record("error", job)
            detail = detail or "returned without a terminal state"
    if detail is not None:
        _logger.error("Upload worker %s failed: %s", job_id, detail)


def _upload_finished(job_id: str, future: Future[None]) -> None:
    with _jobs_lock:
        job = _jobs.get(job_id)
        if job and (lease := job.pop("_lease", None)):
            lease.release()
    if future.cancelled():
        _worker_failed(job_id, "cancelled")
    else:
        error = future.exception()
        _worker_failed(job_id, type(error).__name__ if error is not None else None)


class _InputRejected(Exception):
    """Validation or preflight error already written to the run log."""


@dataclass(frozen=True)
class _Upload:
    job_id: str
    input_path: Path
    directory: Path

    @property
    def log_path(self) -> Path:
        return self.directory / "run.log"

    def log(self, msg: str) -> None:
        with prs_lock.volume(self.directory.parent), open(self.log_path, "a") as fh:
            if fh.tell() + len(msg.encode()) > 4 * admission.MiB:
                raise admission.Full("log")
            fh.write(msg + "\n")

    def step(self, phase: Phase, script: str, *args: str) -> Outcome:
        return _safe_step(self.job_id, phase, self.log_path, self.directory, self.log, script, *args)

    def validate(self) -> _ReferenceBundle:
        # If gzip, check integrity first so a truncated/corrupt upload gives a
        # clear error instead of a generic bcftools "not a readable VCF".
        if self.input_path.name.endswith(".gz"):
            chk = subprocess.run(["gzip", "-t", str(self.input_path)],
                                 capture_output=True, text=True, timeout=PIPELINE_TIMEOUT)
            if chk.returncode != 0:
                msg = "upload is gzip but corrupt or truncated — re-create it and re-upload"
                self.log("VALIDATION FAILED: " + msg)
                raise _InputRejected(msg)
        try:
            header = _header_lines(self.input_path)
        except subprocess.CalledProcessError as e:
            raise _InputRejected("Not a readable VCF. Check the original file and retry.") from e

        build = detect_build(header)
        contigs = _vcf_contigs(header)
        style = _chr_style(contigs)
        self.log(f"Detected build={build}, chr_style={style}")
        _set(self.job_id, build=build, chr_style=style)

        try:
            _require_one_sample(header)
            if style == "mixed":
                raise ValueError("VCF uses mixed chromosome names. Use GRCh37 with chr-prefixed chromosomes.")
            if (build, style) != (_UPLOAD_BUILD, _UPLOAD_STYLE):
                raise ValueError("Uploads require GRCh37 with chr-prefixed chromosomes.")
            bundle = _reference_bundle()
            # Callers declare every contig of their own reference, unused decoys included.
            for name, length in contigs.items():
                if length is not None and length != bundle.lengths.get(name, length):
                    raise ValueError(f"VCF and reference FASTA lengths differ for {name}.")
            _require_declared_contigs(self.input_path, contigs, bundle.lengths)
        except ValueError as exc:
            self.log(f"PREFLIGHT FAILED: {exc}")
            # A malformed header can put arbitrary text in a contig identifier.
            detail = str(exc)
            if not re.fullmatch(r"[a-zA-Z0-9._ :,()-]{1,256}", detail):
                detail = "Check the VCF header and contigs against the GRCh37 reference."
            raise _InputRejected(detail) from exc
        return bundle

    def annotate(self, bundle: _ReferenceBundle) -> tuple[Path, int, str | None]:
        input_path, job_id = self.input_path, self.job_id
        # Stream stdout line-by-line so we can detect phase markers and capture
        # the post-normalization variant count live, while still teeing to run.log.
        self.log(f"Launching annotate_vcf.sh on {input_path.name} ...")
        output = self.directory / _ARTIFACTS["vcf"][0]
        seconds = admission.timeout(self.directory, PIPELINE_TIMEOUT)
        proc = subprocess.Popen(
            [*admission.prefix(self.directory, "annotate"), "bash", str(ANNOTATE), str(input_path), str(output), str(bundle.fasta), str(bundle.dbsnp)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=str(self.directory),
            text=True, bufsize=1, start_new_session=True,
            pass_fds=(prs_lock.service_owner(self.directory.parent),),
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

        watchdog = threading.Timer(seconds, _kill_on_timeout)
        try:
            assert proc.stdout is not None
            with proc.stdout as output_stream, open(self.log_path, "a") as logfh:
                watchdog.start()
                for line in iter(lambda: output_stream.readline(CHUNK), ""):
                    if logfh.tell() + len(line.encode()) > 4 * admission.MiB:
                        raise admission.Full("log")
                    logfh.write(line)
                    logfh.flush()
                    if "=== Stage 1" in line:
                        _enter_phase(job_id, Phase.NORMALIZE)
                    elif "=== Stage 2" in line:
                        _enter_phase(job_id, Phase.ANNOTATE)
                    m = re.search(r"Variants after PASS\+norm:\s*(\d+)", line)
                    if m:
                        _set(job_id, total_variants=int(m.group(1)))
            rc = proc.wait()
        except BaseException:
            _stop_pipeline()
            proc.wait()
            raise
        finally:
            watchdog.cancel()
        self.log(f"Pipeline exit code: {rc}")

        if timed_out.is_set():
            raise TimeoutError(
                f"pipeline exceeded the {PIPELINE_TIMEOUT // 3600} h timeout "
                "and was killed; see run.log")

        admission.check_exit(rc)
        admission.recheck(self.directory)
        warning = self._check_pipeline_exit(rc)
        final = _artifact_path(job_id, "vcf")
        if final is None:
            raise RuntimeError("annotated VCF not found after pipeline")
        return final, rc, warning

    def _check_pipeline_exit(self, rc: int) -> str | None:
        if rc == 0:
            return None
        if rc == 2:
            # annotate_vcf.sh exits 2 only after writing and indexing the output.
            warning = ("Pipeline reported zero new rsIDs (exit 2) — check "
                       "normalization/positions. Result still produced.")
            self.log("WARNING: " + warning)
            return warning
        if rc == 3:
            raise _InputRejected(
                "Reference allele mismatch during normalization. Check the VCF against the GRCh37 reference.")
        raise RuntimeError(f"pipeline failed (exit {rc}); see run.log")

    def build_database(self, final: Path, build: str, style: str, rc: int) -> tuple[int, int]:
        job_id, job_dir = self.job_id, self.directory
        self.log(f"Parsing {final.name} -> result.sqlite ...")
        _enter_phase(job_id, Phase.BUILD_DB)
        _set(job_id, parsed_variants=0)
        job = _get(job_id)
        assert job is not None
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
        for key, value in (("subject_name", job.get("subject_name")),
                           ("subject_sex", job.get("subject_sex")),
                           ("subject_age", job.get("subject_age"))):
            if value:
                meta[key] = value
        total, with_rsid = parse_to_sqlite(
            final, _result_db(job_dir), meta, annotated=True,
            progress_cb=lambda n: _set(job_id, parsed_variants=n))
        self.log(f"Wrote {total} variants ({with_rsid} with rsID) to result.sqlite")
        for ph in (Phase.NORMALIZE, Phase.ANNOTATE, Phase.BUILD_DB):
            _finish_phase(job_id, ph, "done")

        # Both paths mask filtered calls using the original VCF. Only the
        # estimator can skip, when it has neither depth nor calls to mask.
        cov = _coverage_track(job_dir)
        if cov is not None:
            outcome = self.step(Phase.CALLABLE, "build_callable_regions.py", cov.name,
                                "--genome", "result.sqlite", "--vcf", self.input_path.name)
            if outcome != "done":
                raise _InputRejected("Could not ingest the supplied coverage track. Check the BED and retry.")
        else:
            outcome = self.step(Phase.CALLABLE, "estimate_callable_regions.py",
                                self.input_path.name, "--genome", "result.sqlite")
            if outcome == "failed":
                raise _InputRejected("Could not estimate coverage. Check the original VCF and retry.")
        return total, with_rsid

    def enrich(self, with_rsid: int) -> str:
        # Genosets and frequency sites are operator tasks. This step only checks for genosets.
        self.step(Phase.CATALOGS, "prepare_catalogs.py", "--skip-sites")
        self.step(Phase.PRS_PRECOMPUTE, "build_prs_precomputed.py", "--genome", "result.sqlite")
        self.step(Phase.ALLELE_FREQ, "build_allele_freq.py", "--genome", "result.sqlite")
        self.step(Phase.GENOME_SUMMARY, "build_genome_summary.py", "--genome", "result.sqlite")
        try:
            return _run_literature(self.job_id, self.directory, self.log_path, self.log, with_rsid)
        except Exception as e:  # noqa: BLE001 — never fail the job for lit errors
            if admission.storage_fault(e):
                raise
            self.log(f"literature pipeline error: {e}")
            return "Literature unavailable."

    def process(self) -> str:
        prs_lock.service_owner(self.directory.parent)
        admission.recheck(self.directory)
        bundle = self.validate()
        final, rc, warning = self.annotate(bundle)
        total, with_rsid = self.build_database(final, _UPLOAD_BUILD, _UPLOAD_STYLE, rc)
        literature = self.enrich(with_rsid)

        message = f"Done: {total} variants, {with_rsid} with rsID."
        if warning:
            message += " " + warning
        if literature:
            message += " " + literature
        try:
            admission.recheck(self.directory)
            if job := _get(self.job_id):
                save_outcomes(self.directory, job)
            _publish_result(self.directory)
        except Exception:
            # A failure returning from activation cannot undo a visible switch.
            active = publication.resolve(self.directory.parent)
            if active.state != "active" or active.job_id != self.job_id:
                raise
            message += " Check activation durability before restarting."
        return message


def _run_job_body(job_id: str, input_path: Path) -> None:
    prs_lock.service_owner(UPLOADS)
    worker = _Upload(job_id, input_path, _job_dir(job_id))
    _set(job_id, state="running", phase="preparing", started=time.time())
    terminal: TerminalJob | None = None
    try:
        # Cleanup must wait for teardown even if the activation is already visible.
        with keep_awake():
            try:
                terminal = {"state": "done", "phase": "done", "message": worker.process()}
            except Exception as exc:
                message = ("Storage limit reached or write failed. Check space and inodes before "
                           "resubmitting." if admission.storage_fault(exc) else str(exc))
                # Worker diagnostics can contain command lines, paths or private input.
                public = "Upload failed. Verify the input and storage before retrying."
                if admission.storage_fault(exc) or isinstance(exc, _InputRejected):
                    public = message
                elif isinstance(exc, (TimeoutError, subprocess.TimeoutExpired)):
                    public = "Upload timed out. Check worker capacity before retrying."
                terminal = {"state": "error", "message": message, "public_message": public}
                if not isinstance(exc, _InputRejected):
                    with suppress(OSError):  # even a full volume must release the worker
                        worker.log(f"ERROR: {exc}")
    finally:
        if terminal is not None:
            terminal["ended_at"] = time.time()
            _set(job_id, **terminal)


# ─── App ──────────────────────────────────────────────────────────────────
# genoscope-mcp mounted in the same process (mcp.spec.md §15). streamable_http_app()
# must be called before the session manager is accessed (created lazily there); the
# manager is then run inside the webapp's lifespan so it starts/stops with the app.
from mcp_server import auth as mcp_auth  # noqa: E402
from mcp_server import auth_server as mcp_auth_server  # noqa: E402
from mcp_server.server import mcp as genoscope_mcp  # noqa: E402
from mcp_server.prs_refresh import keep_awake, refresh_prs_precompute  # noqa: E402

_mcp_app = genoscope_mcp.streamable_http_app()


@asynccontextmanager
async def lifespan(app: FastAPI) -> AsyncIterator[None]:
    prs_refresh.keep_awake_settings()
    prs_lock.service_owner(UPLOADS)
    with publication.writer(UPLOADS):
        sqlite_export.recover(UPLOADS)
        # A previous process may have died during publication. Restore read-only
        # access before verifying the selected upload, even if the catalog is absent.
        if genome := os.getenv("GENOME_DB"):
            prs_lock.recover_prs_journal(genome)
        else:
            prs_lock.recover_upload_journals(UPLOADS)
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

    def __init__(self, app: ASGIApp) -> None:
        self.app = app

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope.get("type") == "http" and scope.get("path") == "/mcp":
            scope = dict(scope)
            scope["path"] = "/mcp/"
            raw = scope.get("raw_path")
            if raw is not None:
                scope["raw_path"] = raw + b"/"
        await self.app(scope, receive, send)


# Gate the webapp UI (/, /upload, /download, ...) behind a session cookie, redirecting
# unauthenticated browsers to /login. A bearer token can read but not upload or clear.
# Self-bypasses locally (GENOSCOPE_REQUIRE_AUTH=0). Outermost: public/bootstrap paths and
# /mcp pass through.
app.add_middleware(mcp_auth_server.WebappSessionMiddleware)
# Outermost: normalize bare /mcp -> /mcp/ before routing so the mount serves both.
app.add_middleware(_McpSlashNormalizer)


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
def index(request: Request) -> HTMLResponse:
    return TEMPLATES.TemplateResponse(request, "index.html")


@app.get("/connect", response_class=HTMLResponse)
def connect(request: Request) -> HTMLResponse:
    """How to point an AI assistant at this genome: the MCP address and the steps.

    The upload UI links here once a job reaches `done`, so the moment the pipeline
    finishes the person is told the thing they built is reachable and how. The address
    is rendered rather than typed into the template because it differs per deployment,
    and because the `/mcp` suffix is load-bearing: without it a client cannot discover
    the resource to request a token for.
    """
    return TEMPLATES.TemplateResponse(
        request, "connect.html", {"mcp_url": f"{_public_base_url(request)}/mcp"})


async def _hold() -> AsyncIterator[bytes]:
    while prs_refresh.awake():
        yield b"\n"
        await asyncio.sleep(1)


@app.get("/health", response_model=None)
def health(request: Request) -> dict[str, bool | str] | StreamingResponse:
    # The app's own request stays open while work runs (prs_refresh.keep_awake).
    if secrets.compare_digest(request.headers.get(prs_refresh.HOLD_HEADER, "").encode(),
                              prs_refresh.hold_token.encode()):
        return StreamingResponse(_hold(), media_type="text/plain")
    # Report readiness for the build the prepared reference targets (GRCh37/chr).
    return {"ok": True, "commit": os.environ.get("GIT_COMMIT_SHA", "unknown"),
            "dbsnp_ready": dbsnp_ready()}


def _upload_ready() -> bool:
    # Take the same bounded, transient admission as intake, without reserving
    # a job, saving input or changing the publication registry.
    try:
        prs_refresh.keep_awake_settings()
        with admission.hold(UPLOADS, "upload"):
            return (bool(prs_lock.child_fds(UPLOADS)) and os.access(UPLOADS, os.W_OK | os.X_OK)
                    and publication.resolve(UPLOADS).state in ("empty", "cleared", "active")
                    and dbsnp_ready())
    except (OSError, ValueError):
        return False


@app.get("/release-readiness", include_in_schema=False)
def release_readiness(request: Request) -> JSONResponse:
    """Authenticated local observation for a stopped-traffic release check."""
    # WebappSessionMiddleware already verifies credentials. For this probe
    # reject browser cookies, proxy traffic and the local auth bypass too.
    if (not config.require_auth() or not request.client
            or request.client.host not in ("127.0.0.1", "::1")
            or any(h in request.headers for h in ("cookie", "forwarded", "x-forwarded-for"))
            or not request.headers.get("authorization", "").startswith("Bearer ")):
        raise HTTPException(403)
    path = os.getenv("GENOME_DB")
    selected = publication.direct(path).verified() if path else publication.resolve(UPLOADS)
    identity = None
    if selected.state == "active":
        value = [selected.job_id, selected.publication_id, selected.generation]
        identity = hashlib.sha256(json.dumps(value).encode()).hexdigest()
    elif selected.state == "direct" and path:
        try:
            info = os.stat(path)
        except OSError as error:
            raise HTTPException(503) from error
        if (info.st_dev, info.st_ino) != (selected.device, selected.inode):
            raise HTTPException(503)
        stamp = [path, info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns]
        identity = hashlib.sha256(json.dumps(stamp).encode()).hexdigest()
    elif selected.state != "empty":
        raise HTTPException(503)
    return JSONResponse({
        "commit": os.getenv("GIT_COMMIT_SHA"),
        "state": selected.state, "identity": identity, "generation": selected.generation,
        "upload_ready": _upload_ready(),
    }, headers={"Cache-Control": "no-store"})


def _clean_demographics(name: str | None, sex: str | None,
                        age: str | None) -> Demographics:
    """Validate the optional subject fields from the upload form into
    meta keys (subject_name/subject_sex/subject_age). Each is optional; an
    invalid value is a 400 (never silently dropped). Returns only the keys given."""
    demo: Demographics = {}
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


def _file_limit() -> int:
    return min(MAX_UPLOAD_BYTES, admission.limits.file)


def _blocks(path: Path, compressed: bool) -> Iterator[bytes]:
    # zlib checks every member's CRC and size. Bound both compressed work
    # and inflated output per iteration, even for empty members or long
    # gzip headers, so cancellation can be observed before the next block.
    decoder = None
    with path.open("rb") as stream:
        while chunk := stream.read(65536):
            if not compressed:
                yield chunk
                continue
            while chunk:
                if decoder is None:
                    decoder = zlib.decompressobj(31)
                yield decoder.decompress(chunk, 65536)
                if decoder.eof:
                    chunk = decoder.unused_data
                    decoder = None
                else:
                    chunk = decoder.unconsumed_tail
    if decoder is not None:
        raise HTTPException(400, "Uploaded gzip is corrupt or truncated.")


async def _decoded(path: Path, compressed: bool) -> None:
    limits = admission.limits
    size = headers = contigs = members = 0
    partial = b""
    try:
        for block in _blocks(path, compressed):
            await asyncio.sleep(0)
            size += len(block)
            members += 1
            if size > limits.decoded or members > 1048576:
                raise HTTPException(413, "Decoded file or compression work limit exceeded.")
            rows = (partial + block).split(b"\n")
            partial = rows.pop()
            if len(partial) > limits.line:
                raise HTTPException(413, "Decoded line too long.")
            for line in rows:
                if line.startswith(b"#"):
                    headers += len(line) + 1
                    contigs += int(line.startswith(b"##contig="))
                if (len(line) + 1 > limits.line or headers > limits.header or contigs > limits.contigs):
                    raise HTTPException(413, "Decoded header, contig or line limit exceeded.")
        if partial.startswith(b"#") and (headers + len(partial) > limits.header or
                                        contigs + int(partial.startswith(b"##contig=")) > limits.contigs):
            raise HTTPException(413, "Decoded header or contig limit exceeded.")
    except zlib.error as exc:
        raise HTTPException(400, "Uploaded gzip is corrupt or truncated.") from exc
    if not size:
        raise HTTPException(400, "Uploaded file is empty.")


async def _save_upload(file: UploadFile, job_dir: Path, stem: str, what: str) -> Path:
    """Stream an upload to job_dir/<stem>[.gz], enforcing the size limit. Routed by
    content, not filename: a gzip magic-byte prefix means gzip whatever the
    extension. Raises HTTPException (the caller removes job_dir)."""
    prs_lock.service_owner(job_dir.parent)
    first = await file.read(CHUNK)
    if not first:
        raise HTTPException(400, f"uploaded {what} is empty")
    is_gz = first[:2] == b"\x1f\x8b"
    path = job_dir / (f"{stem}.gz" if is_gz else stem)
    lease = admission.current(job_dir)
    if lease is None:
        raise OSError("Missing upload reservation")
    # HTTP sizes were measured while spooling. Direct callers can supply
    # streams of unknown size, so enforce the remaining budget on every write.
    room = lease.input_room(file.size or 0)
    size = 0
    with open(path, "xb") as out:
        chunk = first
        while chunk:
            size += len(chunk)
            if size > _file_limit():
                raise HTTPException(413, f"{what} upload exceeds 1 GB limit")
            if size > room:
                raise admission.Full("job inputs")
            # A slow volume can take seconds, so write and sync beside the event loop.
            if await asyncio.to_thread(out.write, chunk) != len(chunk):
                raise OSError("Short upload write")
            chunk = await file.read(CHUNK)
        out.flush()
        await asyncio.to_thread(os.fsync, out.fileno())
    await _decoded(path, is_gz)
    return path


def _discard_upload(job_id: str, job_dir: Path, cancelled: threading.Event) -> None:
    with _jobs_lock:
        cancelled.set()
        reserved = _jobs.pop(job_id, None)
    if reserved is not None:
        prs_lock.service_owner(job_dir.parent)
        # Forget this attempt even if its directory cannot be removed.
        with suppress(OSError):
            publication.finish_intake(job_dir, accepted=False)
        shutil.rmtree(job_dir, ignore_errors=True)


def _storage_response(exc: OSError) -> HTTPException:
    if isinstance(exc, BlockingIOError):
        return HTTPException(409, "Upload or cleanup in progress. Check current status before retrying.")
    if admission.storage_fault(exc):
        area = exc.area if isinstance(exc, admission.Full) else "storage"
        return HTTPException(507, f"Upload {area} limit reached. Check space and inodes, "
                            "finish downloads and verify backups before removing any results.")
    return HTTPException(503, "Cannot verify upload storage. Check current status and storage before retrying.")


@contextmanager
def _intake_errors() -> Iterator[None]:
    try:
        yield
    except ClientDisconnect as exc:
        raise HTTPException(400, "Upload interrupted. Check current status before retrying.") from exc
    except TimeoutError as exc:
        raise HTTPException(408, "Upload timed out. Check current status and retry.") from exc
    except OSError as exc:
        raise _storage_response(exc) from exc


@app.post("/upload", status_code=202, response_model=None)
async def receive_upload(request: Request) -> dict[str, str]:
    with _intake_errors():
        prs_lock.service_owner(UPLOADS)
        lease = await asyncio.to_thread(admission.Lease(UPLOADS, "upload").reserve)
        try:
            async with asyncio.timeout(admission.limits.intake):
                with ExitStack() as stack:
                    form = await read_form(request, stack, UPLOADS, _file_limit())
                    # The browser may leave once its bytes are here.
                    stack.enter_context(keep_awake())
                    return await upload(
                        form.files["file"], form.files.get("coverage"), form.values.get("name"),
                        form.values.get("sex"), form.values.get("age"), lease=lease, spools=stack,
                    )
        except BaseException:
            lease.release()
            raise


class TransferStart(BaseModel):
    filename: str
    size: int
    name: str | None = None
    sex: str | None = None
    age: str | None = None


class _Transfer:
    """A browser upload that arrives in parts, so a dropped connection costs one part.

    It holds the upload reservation and an unnamed spool until the file is handed to
    upload(). It lives in this process only. A restart ends it."""

    def __init__(self, start: TransferStart) -> None:
        self.id = uuid.uuid4().hex
        self.start = start
        self.received = 0
        self.closed = False
        self.result: asyncio.Task[dict[str, str]] | None = None
        self.lock = asyncio.Lock()
        self.deadline = time.monotonic() + admission.limits.intake
        self.timer: asyncio.TimerHandle | None = None
        self.stack = ExitStack()
        self.lease = admission.Lease(UPLOADS, "upload")

    def open(self) -> None:
        prs_lock.service_owner(UPLOADS)
        self.lease.reserve()
        try:
            self.spool = self.stack.enter_context(tempfile.TemporaryFile(dir=UPLOADS))
            # Between two parts no request is open.
            self.stack.enter_context(keep_awake())
        except BaseException:
            self.close()
            raise

    def close(self) -> None:
        self.closed = True
        if self.timer:
            self.timer.cancel()
        self.stack.close()
        self.lease.release()

    def touch(self) -> None:
        """Restart the idle limit, never past the limit for the whole intake."""
        if self.timer:
            self.timer.cancel()
        if not self.closed and self.result is None:
            wait = max(0.0, min(TRANSFER_IDLE, self.deadline - time.monotonic()))
            self.timer = asyncio.get_running_loop().call_later(wait, self._expire)

    def _expire(self) -> None:
        if self.lock.locked():
            self.timer = asyncio.get_running_loop().call_later(1, self._expire)
        elif self.result is None:
            self.close()

    async def add(self, offset: int, data: bytearray) -> int:
        """Append a part and return how much of the file is here.

        A browser repeats a part when the reply is lost, and may do so on its own.
        Only the part that continues the file counts. The page goes on from the reply."""
        async with self.lock:
            _open_transfer(self.id)
            if self.result is None and offset == self.received:
                if offset + len(data) > self.start.size:
                    raise HTTPException(413, "Upload is larger than announced.")
                await asyncio.to_thread(self._store, offset, data)
                self.received += len(data)
            self.touch()
            return self.received

    def _store(self, offset: int, data: bytearray) -> None:
        self.spool.seek(offset)
        if self.spool.write(data) != len(data):
            raise OSError("Short spool write")
        self.spool.flush()

    async def finish(self) -> asyncio.Task[dict[str, str]]:
        async with self.lock:
            _open_transfer(self.id)
            if self.result is None:
                if self.received != self.start.size:
                    raise HTTPException(400, "Upload is incomplete. Please retry.")
                self.result = asyncio.create_task(self._submit())
                self.touch()
            return self.result

    async def _submit(self) -> dict[str, str]:
        try:
            with _intake_errors():
                async with asyncio.timeout(admission.limits.intake):
                    self.spool.seek(0)
                    return await upload(
                        UploadFile(self.spool, size=self.received, filename=self.start.filename),
                        None, self.start.name, self.start.sex, self.start.age,
                        lease=self.lease, spools=self.stack,
                    )
        except BaseException:
            self.close()
            raise


_transfer: _Transfer | None = None  # the only one, like the reservation it holds


def _open_transfer(transfer_id: str) -> _Transfer:
    if _transfer is None or _transfer.id != transfer_id or (_transfer.closed and _transfer.result is None):
        raise HTTPException(404, "Upload expired or replaced by a newer one. Start again.")
    return _transfer


@app.post("/upload/parts", status_code=201, response_model=None)
async def begin_transfer(start: TransferStart) -> dict[str, str]:
    """Start an upload in parts. An unfinished earlier one, such as from a reloaded page, ends."""
    global _transfer
    _clean_demographics(start.name, start.sex, start.age)
    if not start.filename or start.size <= 0:
        raise HTTPException(400, "uploaded file is empty")
    if start.size > _file_limit():
        raise HTTPException(413, "file upload exceeds 1 GB limit")
    if (previous := _transfer) is not None:
        async with previous.lock:
            if previous.result is None:
                previous.close()
    transfer = _Transfer(start)
    with _intake_errors():
        await asyncio.to_thread(transfer.open)
    _transfer = transfer
    transfer.touch()
    return {"transfer_id": transfer.id}


@app.put("/upload/parts/{transfer_id}", response_model=None)
async def receive_part(transfer_id: str, offset: int, request: Request) -> dict[str, int]:
    transfer = _open_transfer(transfer_id)
    data = bytearray()
    with _intake_errors():
        stream = request.stream()
        while True:
            async with asyncio.timeout(admission.limits.idle):
                chunk = await anext(stream, None)
            if chunk is None:
                break
            data += chunk
            if len(data) > PART_BYTES:
                raise HTTPException(413, "Upload part too large.")
            transfer.touch()
        # Kept only when complete, so a repeated part cannot mix with a broken one.
        return {"received": await transfer.add(offset, data)}


@app.post("/upload/parts/{transfer_id}", status_code=202, response_model=None)
async def finish_transfer(transfer_id: str) -> dict[str, str | None]:
    """Check and queue the received file. A null job_id means ask again: the check of a
    large file outlasts a proxy's idle limit. Repeats return the same job."""
    result = await _open_transfer(transfer_id).finish()
    await asyncio.wait({result}, timeout=FINISH_WAIT)
    return {"job_id": result.result()["job_id"] if result.done() else None}


async def upload(
    file: UploadFile,
    coverage: UploadFile | None = None,
    name: str | None = None,
    sex: str | None = None,
    age: str | None = None,
    *, lease: admission.Lease | None = None, spools: ExitStack | None = None,
) -> dict[str, str]:
    if not file or not file.filename:
        raise HTTPException(400, "no file provided")
    # Validate the optional subject fields before creating any job state.
    demographics = _clean_demographics(name, sex, age)
    try:
        prs_refresh.keep_awake_settings()
    except ValueError as exc:
        raise HTTPException(503, "Upload worker configuration is invalid.") from exc

    job_id = uuid.uuid4().hex
    source_filename = file.filename
    inputs = [getattr(file, "size", None) or 0]
    if coverage is not None and coverage.filename:
        inputs.append(getattr(coverage, "size", None) or 0)
    job_dir = _job_dir(job_id)
    # Waiting for a cleanup or an activation integrity check must not block
    # the event loop. The executor callback may outlive a cancelled request.
    cancelled = threading.Event()

    def reserve() -> None:
        nonlocal lease
        try:
            with publication.writer(UPLOADS):
                if cancelled.is_set():
                    return
                if lease is None:
                    lease = admission.Lease(UPLOADS, "upload").reserve()
                if cancelled.is_set():
                    lease.release()
                    return
                lease.directory = job_dir
                # Include the directory before creating it. Unknown direct streams
                # start at one block.
                lease.input_room(1, *inputs)
                publication.reserve(UPLOADS, job_id, lease)
                with _jobs_lock:
                    if cancelled.is_set():
                        return
                    job_dir.mkdir()
                    _jobs[job_id] = SubmittedJob(state="queued", message="queued", _lease=lease,
                                                 source_filename=source_filename, **demographics)
        except BlockingIOError as exc:
            raise HTTPException(409, "Upload volume busy. Please retry.") from exc
        except GenoscopeError as exc:
            raise HTTPException(503, "Verify or migrate the active selection before uploading.") from exc
        except OSError as exc:
            raise _storage_response(exc) from exc

    # bcftools is the final VCF validator either way (so a VCF named sample.gz /
    # sample.txt / no extension is still accepted); the filename is kept only for
    # display + download naming.
    try:
        await asyncio.to_thread(reserve)
        assert lease is not None
        lease.input_room(*inputs)
        input_path = await _save_upload(file, job_dir, "input.vcf", "file")
        # Optional coverage/callability BED (e.g. mosdepth --quantize output): saved
        # as callable.bed[.gz] so the pipeline's `callable` phase ingests it before
        # PRS precompute (see _coverage_track, build_callable_regions.py).
        if coverage is not None and coverage.filename:
            await _save_upload(coverage, job_dir, "callable.bed", "coverage file")
        if spools is not None:
            spools.close()
        lease.check()
    except BaseException as exc:
        # Also release the reservation if the client disconnects mid-stream.
        _discard_upload(job_id, job_dir, cancelled)
        if lease is not None and spools is None:
            lease.release()
        if isinstance(exc, OSError):
            raise _storage_response(exc) from exc
        raise

    with _submission_lock:
        try:
            lease.started = time.monotonic()
            future = _executor.submit(run_job, job_id, input_path)
            publication.finish_intake(job_dir, accepted=True)
        except BaseException as exc:
            _discard_upload(job_id, job_dir, cancelled)
            lease.release()
            if isinstance(exc, OSError) and admission.storage_fault(exc):
                raise _storage_response(exc) from exc
            if isinstance(exc, (OSError, RuntimeError)):
                raise HTTPException(503, "Unable to start the upload worker. Please retry.") from exc
            raise
    future.add_done_callback(partial(_upload_finished, job_id))
    return {"job_id": job_id}


@app.get("/status/{job_id}")
def status(job_id: str) -> JSONResponse:
    job_dir = _job_dir(job_id)
    j = _job_status(job_id)

    state = j.get("state", "unknown")
    # Only offer downloads once the job is done — outputs are written
    # incrementally, so exposing them mid-run would serve partial files.
    downloads = []
    stages = {}
    if state == "done":
        stages = artifacts.read(job_dir)
        downloads = [k for k in _ARTIFACTS if _artifact_path(job_id, k, stages) is not None]

    recovered = read_outcomes(job_dir) if state == "done" and "started" not in j else None
    phases, elapsed_total = phase_view(j, time.time(), recovered)

    return JSONResponse({
        "job_id": job_id,
        "state": state,
        "phase": j.get("phase", ""),
        "message": j.get("public_message", j.get("message", "")),
        "phases": phases,
        "elapsed_total": elapsed_total,
        "log_tail": "",  # Compatibility field. Child diagnostics stay local.
        "downloads": downloads,
        **({"literature": {key: value.public() for key, value in stages.items()}} if stages else {}),
    })


@app.get("/current", response_model=None)
def current() -> dict[str, str | None]:
    """Show upload progress separately from the genome served by MCP."""
    selected = (publication.direct(path).verified() if (path := os.getenv("GENOME_DB"))
                else publication.resolve(UPLOADS))
    if selected.state == "busy":
        raise HTTPException(503, "Active genome busy or awaiting recovery. Please retry.")
    active = selected.job_id if selected.state == "active" else None
    job = selected.job_id
    # A bookmark is useful after a worker crash. It has no authority to
    # activate a result, including one committed just before an interruption.
    recent = publication.last_upload(UPLOADS)
    if recent and recent != job and _job_dir(recent).is_dir():
        live = _get(recent)
        if live and live["state"] in ("queued", "running", "error"):
            job = recent
        elif selected.state == "direct" or not _result_db(_job_dir(recent)).exists():
            job = recent
        else:
            # A busy, unrelated job must not hide a successful rollback.
            with suppress(HTTPException):
                if _publication(_job_dir(recent)) == "pending":
                    job = recent
    return {"job_id": job, "active_job_id": active, "selection_state": selected.state}


@app.post("/clean", response_model=None)
def clean() -> dict[str, bool | int]:
    """Durably clear the selection before removing any job, even on partial failure."""
    try:
        with publication.writer(UPLOADS), admission.hold(UPLOADS, "clean"), ExitStack() as locks:
            with _jobs_lock:
                if any(j["state"] in ("queued", "running") for j in _jobs.values()):
                    raise HTTPException(409, "a job is still running — wait for it to finish")
                with os.scandir(UPLOADS) as entries:
                    directories = [Path(e.path) for e in entries if e.is_dir(follow_symlinks=False)]
                jobs = list(_jobs)
            for directory in directories:
                locks.enter_context(prs_lock.job_lock(directory, exclusive=True))
            publication.clear(UPLOADS)
            removed = 0
            for directory in directories:
                try:
                    shutil.rmtree(directory)
                except FileNotFoundError:
                    # On Python 3.12 a missing child can also interrupt rmtree.
                    if directory.exists():
                        raise
                    continue
                removed += 1
            with _jobs_lock:
                for job_id in jobs:
                    _jobs.pop(job_id, None)
    except BlockingIOError as exc:
        raise HTTPException(409, "Upload volume busy. Please retry.") from exc
    except OSError as exc:
        raise HTTPException(503, "Unable to remove all jobs. Please retry.") from exc
    return {"ok": True, "removed": removed}


class _ArtifactDownload(FileResponse):
    """Keep cleanup out until the last byte is consumed, including ranges."""

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        with ExitStack() as stack:
            try:
                stack.enter_context(prs_lock.job_lock(Path(self.path).parent, exclusive=False))
            except OSError:
                await JSONResponse({"detail": "Download unavailable. Retry after cleanup."},
                                   status_code=409)(scope, receive, send)
                return
            # pathsend would let the server open it after releasing the lock.
            await super().__call__({**scope, "extensions": {}}, receive, send)


@app.get("/download/{job_id}/{artifact}")
def download(job_id: str, artifact: str) -> Response:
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
    filename = f"{_orig_stem(job_id)}{suffix}"
    if artifact == "sqlite":
        try:
            return sqlite_export.SQLiteDownload(path, media_type, filename)
        except (OSError, sqlite3.Error, GenoscopeError) as exc:
            raise HTTPException(503, "Result temporarily unavailable. Please retry.") from exc
    return _ArtifactDownload(str(path), media_type=media_type, filename=filename)
