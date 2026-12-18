"""Shared chromosome keys, coverage lookups and provenance."""
from __future__ import annotations

import sqlite3
from bisect import bisect_right
from collections.abc import Callable
from itertools import pairwise
from typing import Literal, cast

from .errors import GenoscopeError
from .sqlite_checks import has_table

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


def build_callable_lookup(conn: sqlite3.Connection) -> Callable[[str, int], bool] | None:
    """Index callable intervals by canonical chromosome key and 1-based position.

    Return None if the track is absent. In a measured track, only `callable`
    intervals can support a reference call at a site without a stored genotype.
    Gaps, filtered sites and low or no coverage all return False. The coverage
    builder validates that intervals do not overlap across chromosome aliases.
    """
    if not has_table(conn, "callable_regions"):
        return None
    coverage_source(conn)
    starts: dict[str, list[int]] = {}
    ends: dict[str, list[int]] = {}
    for chrom, start, end in conn.execute(
            "SELECT chrom,start,end FROM callable_regions WHERE status='callable' "
            "ORDER BY chrom,start"):
        key = chrom_key(chrom)
        starts.setdefault(key, []).append(int(start))
        ends.setdefault(key, []).append(int(end))
    for key, coords in starts.items():
        # A BED can mix '1' and 'chr1', which sort separately in SQLite.
        if any(a > b for a, b in pairwise(coords)):
            pairs = sorted(zip(coords, ends[key]))
            starts[key] = [start for start, _ in pairs]
            ends[key] = [end for _, end in pairs]

    def callable_at(key: str, pos: int) -> bool:
        coords = starts.get(key)
        if not coords:
            return False
        index = bisect_right(coords, pos) - 1
        return index >= 0 and pos <= ends[key][index]

    return callable_at
