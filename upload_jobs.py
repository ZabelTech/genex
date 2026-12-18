"""Upload registry records and the public stepper projection.

webapp owns synchronization, execution and recovery. No timing is reconstructed
for jobs recovered from disk.
"""
from __future__ import annotations

from enum import StrEnum, auto
from typing import Literal, NotRequired, TypedDict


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
