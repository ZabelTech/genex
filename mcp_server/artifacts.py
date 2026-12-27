"""Completion proofs for optional upload outputs.

Only the worker promotes files. Child reports, leftovers and SQLite checkpoints
are never read by public consumers. The completion record lives in the pending
genome and becomes visible under the same publication marker as the genome.
"""
from __future__ import annotations

import json
import sqlite3
import stat
from contextlib import closing
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Literal

FILES = {"pmids": ("pmids.tsv",), "metadata": ("pubmed.sqlite",),
         "fulltext": ("fulltext/manifest.sqlite", "fulltext.tgz")}
STAGES = {"pmids": "pmids", "pubmed": "metadata", "fulltext": "fulltext"}


@dataclass(frozen=True)
class Counts:
    requested: int
    completed: int
    unavailable: int
    failed: int

    def __post_init__(self) -> None:
        if (any(type(n) is not int or n < 0 for n in vars(self).values())
                or self.completed + self.unavailable + self.failed != self.requested):
            raise ValueError("Invalid literature counts")

    def write(self, report: str | None) -> None:
        if report:
            Path(report).write_text(json.dumps(asdict(self)))


@dataclass(frozen=True)
class Stage:
    status: Literal["done", "failed", "skipped"]
    counts: Counts | None = None
    files: list[list[int]] | None = None

    @classmethod
    def verified(cls, job: Path, key: str, counts: Counts) -> Stage:
        # Capture immediately after promotion, before running more children.
        return cls("done", counts, _signature(job, key))

    def public(self) -> dict[str, object]:
        return {"status": self.status, "counts": asdict(self.counts) if self.counts else None}

    def complete(self) -> bool:
        return bool(self.status == "done" and self.files and self.counts and self.counts.requested
                    and not self.counts.failed)


def _signature(job: Path, stage: str) -> list[list[int]]:
    """Immutable upload outputs. A copy with new inodes needs reprocessing."""
    result = []
    for name in FILES[stage]:
        path = job / name
        info = path.lstat()
        if path.parent.is_symlink() or not stat.S_ISREG(info.st_mode) or not info.st_size:
            raise ValueError("Missing or invalid literature output")
        if name.endswith(".sqlite") and any(Path(str(path) + suffix).exists()
                                             for suffix in ("-wal", "-journal")):
            raise ValueError("Expected standalone SQLite output")
        result.append([info.st_ino, info.st_size, info.st_ctime_ns])
    return result


def save(job: Path, stages: dict[str, Stage]) -> None:
    """Bind the final paths to this pending job, before activation."""
    record = {key: asdict(stage) for key, stage in stages.items()}
    uri = (job / "result.sqlite").resolve().as_uri() + "?mode=rw"
    with closing(sqlite3.connect(uri, uri=True)) as db, db:
        db.execute("INSERT OR REPLACE INTO meta(key,value) SELECT 'literature_v1',? "
                   "WHERE EXISTS (SELECT 1 FROM meta WHERE key='published_ns' AND value='pending')",
                   (json.dumps(record),))


def read(job: Path) -> dict[str, Stage]:
    """Fail closed for legacy jobs, damaged proofs and changed files."""
    try:
        uri = (job / "result.sqlite").resolve().as_uri() + "?mode=ro"
        with closing(sqlite3.connect(uri, uri=True, timeout=0.25)) as db:
            meta = dict(db.execute("SELECT key,value FROM meta WHERE key IN "
                                   "('literature_v1','publication_job','published_ns')"))
        if meta["publication_job"] != job.name or int(meta["published_ns"]) <= 0:
            return {}
        record = json.loads(meta["literature_v1"])
        if not isinstance(record, dict):
            return {}
        result = {}
        for key in FILES:
            if key not in record:
                continue
            row = record[key]
            if row["status"] not in ("failed", "skipped", "done"):
                return {}
            counts = Counts(**row["counts"]) if row["counts"] is not None else None
            stage = Stage(row["status"], counts, row["files"])
            if stage.status == "done":
                try:
                    if not stage.complete() or stage.files != _signature(job, key):
                        stage = Stage("failed", counts)
                except (ValueError, OSError):
                    stage = Stage("failed", counts)
            result[key] = stage
        return result
    except (OSError, sqlite3.Error, TypeError, KeyError, ValueError, RecursionError, OverflowError):
        return {}


def available(stages: dict[str, Stage], stage: str) -> bool:
    return stage in stages and stages[stage].complete()
