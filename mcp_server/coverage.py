"""Shared chromosome keys, coverage lookups and provenance."""
from __future__ import annotations

import sqlite3
from bisect import bisect_right
from collections.abc import Callable, Iterable
from itertools import pairwise, product
from typing import Literal, cast

from .errors import GenoscopeError
from .sqlite_checks import has_table

_CoverageSource = Literal["estimated", "provided"]
_CoverageStatus = Literal["filtered", "no_coverage", "estimated_coverage", "homozygous_reference"]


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


def callable_status(
    conn: sqlite3.Connection, sites: Iterable[tuple[str, int]],
) -> tuple[_CoverageStatus, float | None] | None:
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
            if row[0] == "filtered":
                return "filtered", None
            if row[0] != "callable":
                return "no_coverage", row[1]
            if source == "estimated":
                return "estimated_coverage", row[1]
            return "homozygous_reference", row[1]
    return None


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
