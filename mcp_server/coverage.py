"""Shared chromosome keys, coverage lookups and provenance."""
from __future__ import annotations

import sqlite3
from bisect import bisect_right
from collections.abc import Callable, Iterable, Mapping
from functools import lru_cache
from itertools import product
from operator import itemgetter
from typing import Literal, NamedTuple, cast
from uuid import uuid4

from .errors import GenoscopeError
from .genotypes import replaced_span

_CoverageSource = Literal["estimated", "provided"]
CoverageStatus = Literal["deleted", "filtered", "no_coverage", "estimated_coverage",
                         "homozygous_reference"]
CoverageLookup = Callable[[str, int], CoverageStatus | None]
SPAN_WINDOW = 1000    # a longer called deletion is not found from the sites it covers


@lru_cache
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


# The revision prefix distinguishes a missing witness from an older import.
# Each trigger belongs to one generation of the table. Dropping/recreating
# the table loses its triggers even if the metadata and scores survive.
_GUARD_PREFIX = "guard1-"
_ORIGIN_TOKEN = "origins_"


def guarded_revision(revision: str) -> bool:
    return revision.startswith(_GUARD_PREFIX)


def _triggers(token: str, table: str = "callable_regions") -> dict[str, str]:
    statements = {}
    prefix = "coverage" if table == "callable_regions" else "origins"
    invalidate = ("DELETE FROM coverage_witness" if table == "callable_regions"
                  else "DELETE FROM coverage_origins WHERE chrom='' AND start=0")
    for operation in ("INSERT", "UPDATE", "DELETE"):
        name = f"{prefix}_changed_{operation.lower()}_{token}"
        statements[name] = (f"CREATE TRIGGER {name} AFTER {operation} ON {table} "
                            f"BEGIN {invalidate}; END")
    return statements


def guard_track(conn: sqlite3.Connection, source: str, *, origins: bool = False) -> str:
    """Bind the final intervals to their stamps in the import or upgrade transaction."""
    token = uuid4().hex
    if origins:
        token = _ORIGIN_TOKEN + token
        # The reserved empty chromosome is impossible on import. A local
        # marker keeps the triggers independent of a legacy witness restore.
        conn.execute("INSERT INTO coverage_origins VALUES ('',0,?)", (_GUARD_PREFIX + token,))
        for sql in _triggers(token, "coverage_origins").values():
            conn.execute(sql)
    else:
        # Rescoring a legacy track cannot recover its input syntax. Do not
        # carry an unrelated side table over from a partial restore.
        conn.execute("DROP TABLE IF EXISTS coverage_origins")
    revision = _GUARD_PREFIX + token
    conn.execute("CREATE TABLE coverage_witness(source TEXT NOT NULL, revision TEXT NOT NULL)")
    conn.execute("INSERT INTO coverage_witness VALUES (?,?)", (source, revision))
    for sql in _triggers(token).values():
        conn.execute(sql)
    conn.execute("DELETE FROM callable_regions_meta WHERE key IN ('source','revision')")
    conn.execute("INSERT INTO callable_regions_meta VALUES ('source',?),('revision',?)",
                 (source, revision))
    return revision


def _check_witness(conn: sqlite3.Connection, source: str, revision: str) -> None:
    triggers = dict(conn.execute(
        "SELECT name,sql FROM sqlite_master WHERE type='trigger' AND name GLOB 'coverage_changed_*'"))
    witness = conn.execute(
        "SELECT type FROM sqlite_master WHERE name='coverage_witness' COLLATE NOCASE").fetchone()
    if not guarded_revision(revision):
        if triggers or witness:
            raise _unsafe()
        # A partial restore might replace the whole track with a legacy copy
        # while leaving scores from a guarded generation.
        if conn.execute("SELECT 1 FROM sqlite_master WHERE name='prs_precompute_meta' "
                        "COLLATE NOCASE").fetchone() and _checked_query(
                conn, "SELECT 1 FROM prs_precompute_meta WHERE coverage_revision GLOB ? LIMIT 1",
                (_GUARD_PREFIX + "*",)).fetchone():
            raise _unsafe()
        return
    if (not witness or witness[0] != "table"
            or triggers != _triggers(revision.removeprefix(_GUARD_PREFIX))):
        raise _unsafe()
    token = revision.removeprefix(_GUARD_PREFIX)
    if token.startswith(_ORIGIN_TOKEN):
        origins = dict(conn.execute(
            "SELECT name,sql FROM sqlite_master WHERE type='trigger' AND name GLOB 'origins_changed_*'"))
        if source != "provided" or origins != _triggers(token, "coverage_origins"):
            raise _unsafe()
        marker = _checked_query(conn, "SELECT origin FROM coverage_origins "
                                "WHERE chrom='' AND start=0").fetchone()
        if not marker or marker[0] != revision:
            raise _unsafe()
    rows = _checked_query(conn, "SELECT source,revision FROM coverage_witness LIMIT 2").fetchall()
    if len(rows) != 1 or tuple(rows[0]) != (source, revision):
        raise _unsafe()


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
    _check_witness(conn, str(source), revision)
    return cast(_CoverageSource, source), revision


def coverage_source(conn: sqlite3.Connection) -> _CoverageSource:
    return coverage_metadata(conn)[0]


# Use this exact expression for the check and the optional partial index.
# SQLite maintains it even when a writer changes rows without changing stamps.
# Older files fall back to a scan. NULL is legal for a status-only BED.
_INVALID = """typeof(chrom)!='text' OR trim(chrom)='' OR typeof(start)!='integer'
 OR typeof(end)!='integer' OR start<0 OR end<start
 OR status IS NULL OR status NOT IN ('callable','filtered','low_coverage','no_coverage')
 OR (mean_dp IS NOT NULL AND (typeof(mean_dp) NOT IN ('integer','real')
     OR mean_dp<0 OR mean_dp>1.7976931348623157e308
     OR (status='callable' AND mean_dp=0)))"""
COVERAGE_INDEX = "CREATE INDEX ix_invalid_coverage ON callable_regions(start) WHERE " + _INVALID


def _unsafe() -> GenoscopeError:
    return GenoscopeError("Invalid or unverifiable coverage evidence", entity="genome",
                          suggestion="Isolate this result and reprocess verified original inputs.")


# Trackless scores may contain assumed dosages and filtered calls, but
# these three counts require a track. Keep the normal check index-only.
_TRACK_COUNTS = "supplied_reference IS NOT 0 OR estimated IS NOT 0 OR no_coverage IS NOT 0"
TRACK_COUNTS_INDEX = "CREATE INDEX ix_track_counts ON prs_precomputed(score_id) WHERE " + _TRACK_COUNTS


def _check_trackless_cache(conn: sqlite3.Connection) -> None:
    """A partial restore can lose both track tables and even the score stamps."""
    layout = dict(conn.execute(
        "SELECT name,type FROM sqlite_master WHERE name COLLATE NOCASE IN "
        "('prs_precomputed','prs_precompute_meta')"))
    if any(name not in ("prs_precomputed", "prs_precompute_meta") or kind != "table"
           for name, kind in layout.items()):
        raise _unsafe()
    if "prs_precompute_meta" in layout and _checked_query(
            conn, "SELECT 1 FROM prs_precompute_meta WHERE coverage_source IS NOT NULL "
                  "OR coverage_revision IS NOT NULL LIMIT 1").fetchone():
        raise _unsafe()
    if "prs_precomputed" in layout:
        # Legacy scores predate both refresh revisions and evidence counts.
        # They are stale but can still be rebuilt on a genuine trackless file.
        columns = {r[1].lower() for r in conn.execute("PRAGMA table_info(prs_precomputed)")}
        if columns.intersection({"refresh_revision", "supplied_reference", "estimated", "no_coverage"}):
            if _checked_query(conn, "SELECT 1 FROM prs_precomputed WHERE "
                          + _TRACK_COUNTS + " LIMIT 1").fetchone():
                raise _unsafe()


def _track_present(conn: sqlite3.Connection) -> bool:
    layout = dict(conn.execute(
        "SELECT name,type FROM sqlite_master WHERE name COLLATE NOCASE IN "
        "('callable_regions','callable_regions_meta')"))
    if not layout:
        if conn.execute("SELECT 1 FROM sqlite_master WHERE name COLLATE NOCASE IN "
                        "('coverage_witness','coverage_origins') OR name GLOB 'coverage_changed_*'").fetchone():
            raise _unsafe()
        _check_trackless_cache(conn)
        return False
    if layout != {"callable_regions": "table", "callable_regions_meta": "table"}:
        raise _unsafe()
    return True


def _checked_query(conn: sqlite3.Connection, query: str, values: tuple[object, ...] = ()) -> sqlite3.Cursor:
    try:
        return conn.execute(query, values)
    except sqlite3.OperationalError as exc:
        if getattr(exc, "sqlite_errorcode", None) != sqlite3.SQLITE_ERROR:
            raise
        raise _unsafe() from exc


def verified_track(conn: sqlite3.Connection) -> tuple[_CoverageSource | None, str | None]:
    """Verify persisted evidence, even on a cache hit or an old standalone file."""
    if not _track_present(conn):
        return None, None
    if _checked_query(conn, "SELECT 1 FROM callable_regions WHERE " + _INVALID + " LIMIT 1").fetchone():
        raise _unsafe()
    return coverage_metadata(conn)


def _interval_status(source: _CoverageSource, status: str) -> CoverageStatus:
    if status == "filtered":
        return "filtered"
    if status != "callable":
        return "no_coverage"
    return "estimated_coverage" if source == "estimated" else "homozygous_reference"


def callable_status(
    conn: sqlite3.Connection, sites: Iterable[tuple[str, int]],
) -> tuple[CoverageStatus, float | None] | None:
    """Keep the original two-field projection used by variant and trait lookups."""
    evidence = site_coverage(conn, sites)
    return (evidence.status, evidence.mean_dp) if evidence else None


CoverageOrigin = Literal["filtered", "no_coverage", "estimated", "supplied_explicit",
                         "supplied_depth", "supplied_unknown"]


class SiteCoverage(NamedTuple):
    status: CoverageStatus
    mean_dp: float | None
    origin: CoverageOrigin


def site_coverage(conn: sqlite3.Connection, sites: Iterable[tuple[str, int]]) -> SiteCoverage | None:
    """Distinguish an inferred reference, estimated depth and an excluded site.

    Coverage describes a single site and cannot resolve competing placements.
    Uploaded intervals are validated across aliases, so only the most recent start
    for each spelling can cover a position.
    """
    locations = {(chrom_key(ch), int(pos)) for ch, pos in sites}
    if len(locations) != 1 or not _track_present(conn):
        return None
    ch, p = locations.pop()
    source, revision = coverage_metadata(conn)
    for name in chrom_aliases(ch):
        row = _checked_query(
            conn, f"SELECT status,mean_dp,end,({_INVALID}),start FROM callable_regions "
            "WHERE chrom=? AND start<=? ORDER BY start DESC LIMIT 1", (name, p)).fetchone()
        if row and row[3]:
            raise _unsafe()
        if row and row[2] >= p:
            status = _interval_status(source, row[0])
            if status == "filtered":
                return SiteCoverage(status, None, "filtered")
            if status == "no_coverage":
                return SiteCoverage(status, row[1], "no_coverage")
            if status == "estimated_coverage":
                return SiteCoverage(status, row[1], "estimated")
            if not revision.startswith(_GUARD_PREFIX + _ORIGIN_TOKEN):
                return SiteCoverage(status, row[1], "supplied_unknown")
            origin = _checked_query(conn, "SELECT origin FROM coverage_origins "
                                    "WHERE chrom=? AND start=?", (name, row[4])).fetchone()
            if origin and origin[0] == "explicit":
                return SiteCoverage(status, row[1], "supplied_explicit")
            if origin and origin[0] == "depth" and row[1] is not None:
                return SiteCoverage(status, row[1], "supplied_depth")
            raise _unsafe()
    return None


def deletion_over(conn: sqlite3.Connection, chrom: str, pos: int) -> tuple[str, int] | None:
    """Where the call starts that removes or replaces this base from upstream."""
    names = variant_chrom_aliases(chrom)
    marks = ",".join("?" * len(names))
    rows = conn.execute(
        f"SELECT chrom,pos,ref,gt FROM variants WHERE chrom IN ({marks}) "
        "AND pos BETWEEN ? AND ? AND pos+length(ref)>? ORDER BY pos DESC",
        (*names, pos - SPAN_WINDOW, pos - 1, pos))
    return next(((ch, start) for ch, start, ref, gt in rows if replaced_span(start, ref, gt)), None)


Absence = Literal["supplied_reference", "assumed_reference", "deleted", "filtered", "not_covered"]
AbsenceOrigin = CoverageOrigin | Literal["deleted", "assumed", "no_track", "track_gap"]


def absent_site(conn: sqlite3.Connection, chrom: str, pos: int, *, track: bool,
                wgs: Callable[[], bool]) -> tuple[Absence, AbsenceOrigin]:
    """What a site without a row of its own shows, for every tool that would otherwise
    report the reference there: traits, models, archaic tags and drug genes.

    A called deletion outranks any depth. Supplied coverage supports the reference.
    Depth estimated from the VCF and a missing track only permit an assumption, and
    only in a whole genome.
    """
    if deletion_over(conn, chrom, pos):
        return "deleted", "deleted"
    evidence = site_coverage(conn, [(chrom, pos)])
    if evidence is None:
        if track:
            return "not_covered", "track_gap"
        return ("assumed_reference", "assumed") if wgs() else ("not_covered", "no_track")
    if evidence.status == "homozygous_reference":
        return "supplied_reference", evidence.origin
    if evidence.status == "estimated_coverage" and wgs():
        return "assumed_reference", evidence.origin
    return "filtered" if evidence.status == "filtered" else "not_covered", evidence.origin


def merge_intervals(ivs: Iterable[tuple[int, int]]) -> list[list[int]]:
    """Sorted, disjoint union of 1-based inclusive intervals."""
    out: list[list[int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def with_deletions(
    status_at: CoverageLookup | None, spans: Mapping[str, Iterable[tuple[int, int]]],
) -> CoverageLookup:
    """The same precedence for scoring: a called deletion outranks any depth over it."""
    deleted = {chrom: merge_intervals(rows) for chrom, rows in spans.items()}

    def at(key: str, pos: int) -> CoverageStatus | None:
        rows = deleted.get(key, ())
        index = bisect_right(rows, pos, key=itemgetter(0)) - 1
        if index >= 0 and pos <= rows[index][1]:
            return "deleted"
        return status_at(key, pos) if status_at is not None else None

    return at


def build_coverage_lookup(conn: sqlite3.Connection) -> CoverageLookup | None:
    """Snapshot the track for scoring, preserving failed calls and inferred depth.

    Only absent tracks return None. Inside a track, gaps and low depth, including
    entirely missing chromosomes, give no coverage. Coordinates are 1-based inclusive.
    """
    if not _track_present(conn):
        return None
    source = coverage_source(conn)
    intervals: dict[str, list[tuple[int, int, CoverageStatus]]] = {}
    # Validate in the same scan that supplies the in-memory lookup.
    for chrom, start, end, status, invalid in _checked_query(
            conn, f"SELECT chrom,start,end,status,({_INVALID}) FROM callable_regions"):
        if invalid:
            raise _unsafe()
        if status not in ("callable", "filtered"):
            continue
        intervals.setdefault(chrom_key(chrom), []).append(
            (int(start), int(end), _interval_status(source, status)))
    # Sort together after merging aliases. The importer rejects overlaps.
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
