"""Shared chromosome keys, coverage lookups and provenance."""
from __future__ import annotations

import sqlite3
from bisect import bisect_right
from collections.abc import Callable, Iterable
from itertools import product
from operator import itemgetter
from typing import Literal, cast

from .errors import GenoscopeError
from .sqlite_checks import has_table

_CoverageSource = Literal["estimated", "provided"]
CoverageStatus = Literal["filtered", "no_coverage", "estimated_coverage", "homozygous_reference"]
CoverageLookup = Callable[[str, int], CoverageStatus]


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


_VCF_PREFIXES = ("", *("".join(chars) for chars in product("Cc", "Hh", "Rr")))


def variant_chrom_aliases(chrom: object) -> tuple[str, ...]:
    """VCF rows retain their original case, unlike imported coverage intervals.
    Enumerate spellings for indexed (chrom, pos) queries without folding contig IDs.
    """
    key = chrom_key(chrom)
    names: tuple[str, ...]
    if key == "MT":
        names = ("M", "m", "MT", "Mt", "mT", "mt")
    elif key in ("X", "Y"):
        names = (key, key.lower())
    else:
        names = (key,)
    return tuple(prefix + name for prefix in _VCF_PREFIXES for name in names)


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


def _interval_status(source: _CoverageSource, status: str) -> CoverageStatus:
    if status == "filtered":
        return "filtered"
    if status != "callable":
        return "no_coverage"
    return "estimated_coverage" if source == "estimated" else "homozygous_reference"


def callable_status(
    conn: sqlite3.Connection, sites: Iterable[tuple[str, int]],
) -> tuple[CoverageStatus, float | None] | None:
    """Distinguish a confirmed reference, estimated depth and an excluded site.

    Coverage describes a single site and cannot resolve competing placements.
    Uploaded intervals are validated across aliases, so only the most recent start
    for each spelling can cover a position.
    """
    locations = {(chrom_key(ch), int(pos)) for ch, pos in sites}
    if len(locations) != 1 or not has_table(conn, "callable_regions"):
        return None
    ch, p = locations.pop()
    source = coverage_source(conn)
    for name in chrom_aliases(ch):
        row = conn.execute(
            "SELECT status,mean_dp,end FROM callable_regions "
            "WHERE chrom=? AND start<=? ORDER BY start DESC LIMIT 1", (name, p)).fetchone()
        if row and row[2] >= p:
            status = _interval_status(source, row[0])
            return status, None if status == "filtered" else row[1]
    return None


def build_coverage_lookup(conn: sqlite3.Connection) -> CoverageLookup | None:
    """Snapshot the track for scoring, preserving failed calls and inferred depth.

    Only absent tracks return None. Inside a track, gaps and low depth, including
    entirely missing chromosomes, give no coverage. Coordinates are 1-based inclusive.
    """
    if not has_table(conn, "callable_regions"):
        return None
    source = coverage_source(conn)
    intervals: dict[str, list[tuple[int, int, CoverageStatus]]] = {}
    for chrom, start, end, status in conn.execute(
            "SELECT chrom,start,end,status FROM callable_regions "
            "WHERE status IN ('callable','filtered') ORDER BY chrom,start"):
        intervals.setdefault(chrom_key(chrom), []).append(
            (int(start), int(end), _interval_status(source, status)))
    # SQLite sorts '1' and 'chr1' separately. The importer rejects overlaps.
    for rows in intervals.values():
        rows.sort()

    def status_at(key: str, pos: int) -> CoverageStatus:
        rows = intervals.get(key)
        if rows:
            index = bisect_right(rows, pos, key=itemgetter(0)) - 1
            if index >= 0 and pos <= rows[index][1]:
                return rows[index][2]
        return "no_coverage"

    return status_at


def build_callable_lookup(conn: sqlite3.Connection) -> Callable[[str, int], bool] | None:
    """Depth-only lookup for callers that assess track provenance separately."""
    status_at = build_coverage_lookup(conn)
    if status_at is None:
        return None

    def callable_at(key: str, pos: int) -> bool:
        return status_at(key, pos) in ("homozygous_reference", "estimated_coverage")

    return callable_at
