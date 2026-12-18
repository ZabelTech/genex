"""Shared chromosome keys and coverage provenance for builders and read-only tools."""
from __future__ import annotations

import sqlite3
from typing import Literal, cast

from .errors import GenoscopeError

_CoverageSource = Literal["estimated", "provided"]


def chrom_key(chrom: object) -> str:
    """Canonical key for lookups. Keep the original label on returned records."""
    name = str(chrom)
    if name[:3].lower() == "chr":
        name = name[3:]
    if name.upper() in ("MT", "M"):
        return "MT"
    return name.upper() if name.upper() in ("X", "Y") else name


def chrom_aliases(chrom: object) -> tuple[str, ...]:
    key = chrom_key(chrom)
    if key == "MT":
        return ("MT", "M", "chrM", "chrMT")
    return (key, f"chr{key}")


def coverage_metadata(conn: sqlite3.Connection) -> tuple[_CoverageSource, str]:
    """A present track needs both stamps written in the coverage transaction."""
    try:
        rows = conn.execute("SELECT key,value FROM callable_regions_meta "
                            "WHERE key IN ('source','revision')").fetchall()
    except sqlite3.OperationalError as exc:
        if getattr(exc, "sqlite_errorcode", None) != sqlite3.SQLITE_ERROR:
            raise
        raise GenoscopeError("Cannot read coverage metadata. Reprocess the original upload.",
                             entity="genome") from exc
    meta: dict[str, object] = dict(rows)
    source, revision = meta.get("source"), meta.get("revision")
    if (len(rows) != 2 or source not in ("estimated", "provided")
            or not isinstance(revision, str) or not revision.strip()):
        raise GenoscopeError("Invalid coverage metadata. Reprocess the original upload.",
                             entity="genome")
    return cast(_CoverageSource, source), revision


def coverage_source(conn: sqlite3.Connection) -> _CoverageSource:
    return coverage_metadata(conn)[0]
