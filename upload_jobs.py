"""Upload registry records and the public stepper projection.

webapp owns synchronization, execution and recovery. No timing is reconstructed
for jobs recovered from disk.
"""
from __future__ import annotations

import asyncio
import os
import re
import tempfile
from contextlib import ExitStack
from fastapi import HTTPException, UploadFile
from starlette.requests import Request
from mcp_server.admission import Lease
from dataclasses import asdict, dataclass
from enum import StrEnum, auto
import json
from pathlib import Path
from typing import Literal, NotRequired, TypedDict


def _unique_record(pairs: list[tuple[str, object]]) -> dict[str, object]:
    record = dict(pairs)
    if len(record) != len(pairs):
        raise ValueError("Duplicate enrichment field")
    return record


@dataclass(frozen=True)
class Enrichment:
    """One upload's outbound permissions. Only its server-written record grants access."""

    remote_dbsnp: bool
    remote_metadata: bool
    remote_fulltext: bool

    def save(self, directory: Path) -> None:
        from mcp_server import prs_lock

        record = {"job_id": directory.name, **asdict(self)}
        with (prs_lock.volume(directory.parent),
              (directory / "enrichment.json").open("x", encoding="utf-8") as out):
            text = json.dumps(record)
            if out.write(text) != len(text):
                raise OSError("Short permission write")
            out.flush()
            os.fsync(out.fileno())

    @classmethod
    def load(cls, directory: Path) -> Enrichment:
        # Legacy, incomplete, copied or damaged records never authorize a call.
        local = cls(False, False, False)
        path = directory / "enrichment.json"
        try:
            if path.is_symlink() or not path.is_file():
                return local
            record = json.loads(path.read_bytes(), object_pairs_hook=_unique_record)
            if not isinstance(record, dict) or record.pop("job_id", None) != directory.name:
                return local
            if any(type(value) is not bool for value in record.values()):
                return local
            return cls(**record)  # all three fields required, no extras
        except (OSError, ValueError, TypeError, RecursionError):
            return local


class Phase(StrEnum):
    NORMALIZE = auto()
    ANNOTATE = auto()
    BUILD_DB = auto()
    CALLABLE = auto()
    CATALOGS = auto()
    PRS_PRECOMPUTE = auto()
    ALLELE_FREQ = auto()
    GENOME_SUMMARY = auto()
    PMIDS = auto()
    METADATA = auto()
    FULLTEXT = auto()


# Frequency and summary have live phase names and outcomes, but no stepper row.
DISPLAY = (
    (Phase.NORMALIZE, "Normalize"),
    (Phase.ANNOTATE, "Annotate rsIDs"),
    (Phase.BUILD_DB, "Build database"),
    (Phase.CALLABLE, "Callable regions"),
    (Phase.CATALOGS, "Prepare catalogs"),
    (Phase.PRS_PRECOMPUTE, "PRS precompute"),
    (Phase.PMIDS, "Find PubMed IDs"),
    (Phase.METADATA, "PubMed metadata"),
    (Phase.FULLTEXT, "Full text"),
)

Outcome = Literal["done", "failed", "skipped"]
JobState = Literal["queued", "running", "done", "error"]


class Demographics(TypedDict, total=False):
    subject_name: str
    subject_sex: str
    subject_age: str


class JobFields(Demographics, total=False):
    _lease: Lease
    source_filename: str
    message: str
    phase: Phase | Literal["preparing", "done"]
    started: float
    ended_at: float
    build: str
    chr_style: str
    total_variants: int
    parsed_variants: int
    phase_log: list[tuple[Phase, float]]
    phase_outcomes: dict[Phase, tuple[Outcome, float]]


class SubmittedJob(JobFields):
    state: Literal["queued"]


class RunningJob(JobFields):
    state: Literal["running"]


class TerminalJob(JobFields):
    state: Literal["done", "error"]


Job = SubmittedJob | RunningJob | TerminalJob


def job_record(state: JobState, fields: JobFields) -> Job:
    """Preserve exactly the available fields across a state transition."""
    if state == "queued":
        return {**fields, "state": state}
    if state == "running":
        return {**fields, "state": state}
    return {**fields, "state": state}


class Progress(TypedDict):
    parsed: int
    total: int | None
    eta: float | None


class PhaseRow(TypedDict):
    key: Phase
    label: str
    status: Outcome | Literal["pending", "active"]
    elapsed: float
    progress: NotRequired[Progress]


def phase_view(job: Job, now: float) -> tuple[list[PhaseRow], float | None]:
    """Project a locked snapshot onto the nine visible rows."""
    started = job.get("started")
    if started is None:
        return [], None

    state = job["state"]
    ended = job.get("ended_at")
    stop = ended if state in ("done", "error") and ended else now
    starts = dict(job.get("phase_log", []))
    outcomes = job.get("phase_outcomes", {})
    rows: list[PhaseRow] = []
    for idx, (key, label) in enumerate(DISPLAY):
        status: Outcome | Literal["pending", "active"]
        if key in outcomes:
            # Explicit outcomes win, including failures within a successful job.
            status, end = outcomes[key]
            start = starts.get(key, end)
        elif key not in starts:
            rows.append({"key": key, "label": label, "status": "pending", "elapsed": 0.0})
            continue
        else:
            start = starts[key]
            following = next((starts[k] for k, _ in DISPLAY[idx + 1:] if k in starts), None)
            end = following if following is not None else stop
            if following is not None or state == "done":
                status = "done"
            elif state == "error":
                status = "failed"
            else:
                status = "active"

        elapsed = max(0.0, end - start)
        row: PhaseRow = {"key": key, "label": label, "status": status, "elapsed": round(elapsed, 1)}
        if key == Phase.BUILD_DB:
            total = job.get("total_variants")
            parsed = job.get("parsed_variants", 0)
            eta = None
            if status == "active" and total and parsed > 0 and elapsed > 0:
                eta = round(max(0.0, (total - parsed) / (parsed / elapsed)), 1)
            row["progress"] = {"parsed": parsed, "total": total, "eta": eta}
        rows.append(row)
    return rows, round(stop - started, 1)


def _disposition(raw: bytes) -> tuple[str, str | None]:
    from email.parser import BytesHeaderParser

    if len(raw) > 16384:
        raise HTTPException(413, "Part headers too large.")
    part = BytesHeaderParser().parsebytes(raw + b"\r\n\r\n")
    if (part.defects or part.get_content_disposition() != "form-data"
            or len(part.get_all("content-disposition", [])) != 1
            or part.get("content-transfer-encoding") is not None):
        raise HTTPException(400, "Invalid form headers.")
    params = part.get_params(header="content-disposition", unquote=True) or []
    names = [name for name, value in params]
    if len(names) != len(set(names)):
        raise HTTPException(400, "Duplicate form parameter.")
    name = part.get_param("name", header="content-disposition")
    if not isinstance(name, str):
        raise HTTPException(400, "Invalid form field.")
    return name, part.get_filename()


_PERMISSIONS = {"remote_dbsnp", "remote_metadata", "remote_fulltext"}


class _Parts:
    """Parse just the multipart subset used by the upload form.

    Carry only one delimiter across reads. Files go to unnamed, accounted
    spools on the upload filesystem. There is no system temp fallback.
    """
    def __init__(self, boundary: bytes, stack: ExitStack, root: Path, limit: int):
        self.marker = b"\r\n--" + boundary
        self.stack, self.root, self.limit = stack, root, limit
        self.buffer = bytearray(b"\r\n")
        self.state = "boundary"
        self.files: dict[str, UploadFile] = {}
        self.values: dict[str, str] = {}
        self.scalar = bytearray()
        self.total_files = 0

    def _begin(self, raw: bytes) -> None:
        self.key, filename = _disposition(raw)
        if self.key in self.files or self.key in self.values:
            raise HTTPException(400, "Duplicate form field.")
        self.size = 0
        if self.key in ("file", "coverage") and filename:
            stream = self.stack.enter_context(tempfile.TemporaryFile(dir=self.root))
            self.files[self.key] = UploadFile(stream, filename=filename)
        elif self.key == "coverage" and filename == "":
            # Browsers may submit an unselected optional file input. Count
            # the part for duplicate detection and require an empty value.
            self.scalar.clear()
        elif self.key in _PERMISSIONS | {"name", "sex", "age"} and filename is None:
            self.scalar.clear()
        else:
            raise HTTPException(400, "Unexpected form field or missing filename.")

    def _write(self, data: bytearray) -> None:
        self.size += len(data)
        if self.key in self.files:
            if self.size > self.limit:
                raise HTTPException(413, "Upload exceeds the per-file limit.")
            self.total_files += len(data)
            if self.files[self.key].file.write(data) != len(data):
                raise OSError("Short spool write")
        elif self.key == "coverage" and self.size:
            raise HTTPException(400, "Missing upload filename.")
        elif self.size <= 4096:
            self.scalar.extend(data)
        else:
            raise HTTPException(413, "Form field exceeds 4 KiB.")

    def _end(self) -> None:
        if self.key in self.files:
            self.files[self.key].file.seek(0)
        else:
            try:
                self.values[self.key] = self.scalar.decode()
            except UnicodeError as exc:
                raise HTTPException(400, "Invalid text field.") from exc

    def feed(self, data: bytes) -> None:
        buf = self.buffer
        buf.extend(data)
        n = len(self.marker)
        while True:
            if self.state == "boundary":
                if len(buf) < n + 2:
                    return
                if not buf.startswith(self.marker) or buf[n:n+2] not in (b"--", b"\r\n"):
                    raise HTTPException(400, "Invalid multipart delimiter.")
                self.state = "done" if buf[n:n+2] == b"--" else "header"
                del buf[:n+2]
            elif self.state == "header":
                pos = buf.find(b"\r\n\r\n")
                if pos < 0:
                    if len(buf) > 16387:
                        raise HTTPException(413, "Part headers too large.")
                    return
                self._begin(bytes(buf[:pos]))
                del buf[:pos+4]
                self.state = "data"
            elif self.state == "data":
                pos = buf.find(self.marker)
                if pos < 0:
                    self._write(buf[:-n])
                    del buf[:-n]
                    return
                self._write(buf[:pos])
                del buf[:pos]
                self._end()
                self.state = "boundary"
            elif len(buf) > 2:
                raise HTTPException(400, "Unexpected multipart trailer.")
            else:
                return

    def permitted(self, key: str) -> bool:
        value = self.values.get(key, "false").lower()
        if value in ("1", "on", "yes", "true", "t", "y"):
            return True
        if value in ("0", "off", "no", "false", "f", "n"):
            return False
        raise HTTPException(422, "Invalid permission value.")


async def read_form(request: Request, stack: ExitStack, root: Path, limit: int) -> _Parts:
    from email.message import Message
    from mcp_server.admission import limits

    headers = request.headers
    lengths = headers.getlist("content-length")
    transfer = headers.getlist("transfer-encoding")
    if (len(lengths) > 1 or len(headers.getlist("content-type")) != 1 or
            (lengths and not re.fullmatch(r"[0-9]{1,19}", lengths[0])) or
            (transfer and (lengths or [t.lower() for t in transfer] != ["chunked"]))):
        raise HTTPException(400, "Invalid request framing.")
    length = int(lengths[0]) if lengths else None
    maximum = 2 * limit + limits.framing
    if length is not None and length > maximum:
        raise HTTPException(413, "Request too large.")
    if len(headers["content-type"]) > 4096 or headers.get("content-encoding", "identity") != "identity":
        raise HTTPException(400, "Invalid upload encoding.")
    content = Message()
    content["Content-Type"] = headers["content-type"]
    boundary = content.get_boundary() or ""
    if (content.get_content_type() != "multipart/form-data" or
            not re.fullmatch(r"[ -~]{1,70}", boundary) or
            sum(k == "boundary" for k, _ in content.get_params() or []) != 1):
        raise HTTPException(400, "Invalid multipart boundary.")
    parts = _Parts(boundary.encode(), stack, root, limit)
    total = 0
    stream = request.stream()
    while True:
        async with asyncio.timeout(limits.idle):
            chunk = await anext(stream, None)
        if chunk is None:
            break
        for offset in range(0, len(chunk), 65536):
            block = chunk[offset:offset+65536]
            total += len(block)
            if total > maximum:
                raise HTTPException(413, "Request too large.")
            if length is not None and total > length:
                raise HTTPException(400, "Incorrect request length.")
            parts.feed(block)
            # Discount only a possible partial file delimiter until EOF.
            if total - parts.total_files > limits.framing + len(parts.marker):
                raise HTTPException(413, "Multipart overhead exceeds limit.")
            await asyncio.sleep(0)
    if (parts.state != "done" or parts.buffer not in (b"", b"\r\n") or
            (length is not None and length != total) or "file" not in parts.files):
        raise HTTPException(400, "Incomplete upload or incorrect request length.")
    if total - parts.total_files > limits.framing:
        raise HTTPException(413, "Multipart overhead exceeds limit.")
    return parts
