"""Upload registry records and the public stepper projection.

webapp owns synchronization, execution and recovery. No timing is reconstructed
for jobs recovered from disk.
"""
from __future__ import annotations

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
            json.dump(record, out)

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
