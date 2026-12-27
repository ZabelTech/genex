"""Shared storage rules for PRS precomputes and reference distributions."""

import hashlib
import json
import math
import re
import sqlite3
from contextlib import closing
from pathlib import Path
from typing import NamedTuple

from . import config, scoring
from .coverage import guarded_revision, verified_track as coverage_stamp
from .errors import GenoscopeError
from .score_stability import Bounds, Likely

# Genome-only coverage changes must refresh raw scores without changing panel scoring.
COVERAGE_VERSION: int = 6

# An incomplete table cannot support reference sensitivity checks or floating-point ties.
PRECOMPUTED_SQL: str = (
    "SELECT score_id,raw_score,variants_used,variants_mapped,palindromic,ref_frac,abs_sum,"
    "catalog_sig,refresh_revision," + ",".join(scoring.EvidenceCounts._fields)
    + ",stability FROM prs_precomputed"
)


def _version_suffix() -> str:
    return f":v{scoring.SCORING_VERSION}:coverage{COVERAGE_VERSION}"


def catalog_version(path: str) -> str:
    main = config.catalog_sig(path)
    try:
        wal = config.catalog_sig(f"{path}-wal")
    except FileNotFoundError:
        return main
    # SQLite can create an empty WAL during a read. Only frames can change the catalog.
    return main + ":wal:" + wal if int(wal.split(":")[2]) else main


def precompute_sig(prs_path: str) -> str:
    """Signature for the catalog, shared scoring and genome coverage logic."""
    return catalog_version(prs_path) + _version_suffix()


def freq_expr(conn: sqlite3.Connection) -> str:
    """Prefer the catalog frequency, with the panel frequency as a fallback if available."""
    columns = {row[1] for row in conn.execute("PRAGMA table_info(prs_models)")}
    return ("COALESCE(effect_allele_freq, panel_eaf)" if "panel_eaf" in columns
            else "effect_allele_freq")


def distributions_current(conn: sqlite3.Connection) -> bool:
    """Check whether the panel was scored under the current shared scoring version."""
    try:
        row = conn.execute(
            "SELECT value FROM prs_meta WHERE key='distributions_version'").fetchone()
    except sqlite3.OperationalError:  # Older catalogs can lack this metadata.
        return False
    if row is None or row[0] != str(scoring.SCORING_VERSION):
        return False
    if any(row[5] for row in conn.execute("PRAGMA table_info(prs_models)")):
        return False  # A newer label cannot repair weights lost by the legacy primary key.
    if conn.execute("SELECT 1 FROM prs_meta WHERE key='distributions_panel'").fetchone():
        guards = {"prs_changed_models", "panel_prs_models_insert", "panel_prs_models_update",
                  "panel_prs_models_delete", "panel_prs_scores_update", "panel_prs_scores_delete"}
        present = {r[0] for r in conn.execute(
            "SELECT name FROM sqlite_master WHERE type IN ('trigger','table')")}
        return guards <= present
    return True


def compared_scores(conn: sqlite3.Connection) -> set[str]:
    """Scores with a distribution from the current --fill-eaf build. A later import has none."""
    if not distributions_current(conn):
        return set()
    return {row[0] for row in conn.execute("SELECT score_id FROM prs_distributions")}


class ScoreSnapshot(NamedTuple):
    revision: str
    source: str | None
    scores: dict[str, scoring.GenomeScore]


def _valid_values(raw: object, scale: object, fraction: object, pal: object) -> bool:
    return (isinstance(raw, (int, float)) and math.isfinite(raw)
            and isinstance(scale, (int, float)) and math.isfinite(scale) and scale >= abs(raw)
            and isinstance(fraction, (int, float)) and 0 <= fraction <= 1
            and type(pal) is int and pal in (0, 1))


def _valid_counts(counts: scoring.EvidenceCounts, mapped: int, used: int,
                  source: str | None) -> bool:
    if (not scoring.consistent_counts(counts, mapped)
            or type(used) is not int or used != counts.used):
        return False
    if counts.supplied_reference and source != "provided":
        return False
    if counts.estimated and source != "estimated":
        return False
    if counts.no_coverage and source is None:
        return False
    if source == "provided" and counts.assumed:
        return False
    return source != "estimated" or counts.estimated >= counts.assumed


def stability_payload(row: tuple[object, ...], bounds: Bounds | None) -> str:
    """Bind proof to score content. read_snapshot checks generation separately.

    The checksum detects accidental edits and mixed restores. It cannot certify
    an untrusted database. Unknown weights use an explicit checksummed null.
    """
    payload = json.dumps(bounds, separators=(",", ":"), allow_nan=False)
    return _checksum(row, payload) + ":" + payload


def _checksum(row: tuple[object, ...], payload: str) -> str:
    # Preserve deterministic row content across refreshes. The independently
    # validated refresh_revision is the only field that changes on a replay.
    content = row[:8] + row[9:]
    return hashlib.blake2s((repr(content) + payload).encode(), digest_size=16).hexdigest()


def _read_bounds(row: tuple[object, ...], encoded: object) -> Bounds | None:
    if not isinstance(encoded, str):
        raise ValueError
    stamp, _, payload = encoded.partition(":")
    if _checksum(row, payload) != stamp:
        raise ValueError
    values = json.loads(payload)
    if values is None:
        return None
    low, high, smallest, largest, exact, likely = values
    if not (math.isfinite(largest) and 0 <= smallest <= largest
            and -largest <= low <= high <= largest and isinstance(exact, list)):
        raise ValueError
    points = []
    for value, scale in exact:
        if not (low <= value <= high and smallest <= scale <= largest and abs(value) <= scale):
            raise ValueError
        points.append((value, scale))
    if likely is not None:
        likely = Likely(*likely)
        if not (low <= likely.mean <= high and all(0 <= v < math.inf for v in likely[1:])):
            raise ValueError
    return Bounds(low, high, smallest, largest, points, likely)


def read_snapshot(genome: sqlite3.Connection, sig: str, catalog_ids: set[str]) -> ScoreSnapshot | None:
    """Read the entire small cache, including its completion marker, in one snapshot.

    Caller owns the read transaction. A filtered query must also reject a
    partial refresh when the missing or stale row belongs to another score.
    """
    source, track = coverage_stamp(genome)
    if track is not None and not guarded_revision(track):
        return None
    try:
        meta = genome.execute(
            "SELECT revision,catalog_sig,coverage_source,coverage_revision,score_count "
            "FROM prs_precompute_meta").fetchall()
        if len(meta) != 1:
            return None
        revision, stamp, saved_source, saved_track, count = meta[0]
        if (not isinstance(revision, str) or not revision.strip() or stamp != sig
                or (source, track) != (saved_source, saved_track)
                or type(count) is not int or count != len(catalog_ids)):
            return None
        scores: dict[str, scoring.GenomeScore] = {}
        for row in genome.execute(PRECOMPUTED_SQL):
            sid, raw, used, mapped, pal, fraction, scale, row_sig, tag, *values, payload = row
            if (sid in scores or sid not in catalog_ids or row_sig != sig or tag != revision
                    or not _valid_values(raw, scale, fraction, pal)):
                return None
            counts = scoring.EvidenceCounts(*values)
            if not _valid_counts(counts, mapped, used, source):
                return None
            try:
                bounds = _read_bounds(tuple(row[:-1]), payload)
            except (TypeError, ValueError, RecursionError, OverflowError):
                return None
            scores[sid] = scoring.GenomeScore(raw, counts, mapped, bool(pal), fraction, scale, bounds)
    except sqlite3.OperationalError as exc:
        # Missing table or column in old and partially restored caches.
        if getattr(exc, "sqlite_errorcode", None) != sqlite3.SQLITE_ERROR:
            raise
        return None
    if len(scores) != count:
        return None
    return ScoreSnapshot(revision, source, scores)


def catalog_score_ids(prs: sqlite3.Connection) -> set[str]:
    return {row[0] for row in prs.execute("SELECT score_id FROM prs_scores")}


def _current_snapshot(genome: sqlite3.Connection, prs: sqlite3.Connection,
                      prs_path: str, sig: str) -> ScoreSnapshot | None:
    genome.execute("BEGIN")
    snapshot = read_snapshot(genome, sig, catalog_score_ids(prs))
    return snapshot if sig == precompute_sig(prs_path) else None


def current_revision() -> str | None:
    """Live revision for the selected genome, or None while scores are unavailable."""
    try:
        path = config.prs_db_path()
        sig = precompute_sig(path)
        with closing(config.connect_ro("prs")) as prs, closing(config.connect_ro("genome")) as gn:
            snapshot = _current_snapshot(gn, prs, path, sig)
            return snapshot.revision if snapshot and snapshot.scores else None
    except (OSError, sqlite3.Error, GenoscopeError):
        return None


def precompute_fresh(genome_path: str, prs_path: str) -> bool:
    """Check that the genome has current precomputed rows for every catalog score."""
    try:
        sig = precompute_sig(prs_path)
        genome_uri = Path(genome_path).resolve().as_uri() + "?mode=ro"
        prs_uri = Path(prs_path).resolve().as_uri() + "?mode=ro"
        with (
            closing(sqlite3.connect(genome_uri, uri=True)) as genome,
            closing(sqlite3.connect(prs_uri, uri=True)) as prs,
        ):
            return _current_snapshot(genome, prs, prs_path, sig) is not None
    except (OSError, sqlite3.Error, GenoscopeError):
        return False


def require_exportable_scores(db: sqlite3.Connection) -> None:
    """An SQLite backup includes even stale scores. Verify their coverage provenance.

    A portable snapshot may outlive its catalog or use a custom path. Validate
    internal completeness and the coverage epoch independently of that path.
    """
    layout = dict(db.execute(
        "SELECT name,type FROM sqlite_master WHERE name COLLATE NOCASE IN "
        "('prs_precomputed','prs_precompute_meta')"))
    if not layout:
        return
    if layout != {"prs_precomputed": "table", "prs_precompute_meta": "table"}:
        raise GenoscopeError("Incomplete score cache", entity="genome")
    try:
        row = db.execute("SELECT catalog_sig FROM prs_precompute_meta").fetchone()
        # Match the five stat fields emitted by config.catalog_sig.
        stat = r"\d+:\d+:\d+:-?\d+:-?\d+"
        if (row and isinstance(row[0], str)
                and re.fullmatch(stat + "(?::wal:" + stat + ")?" + _version_suffix(), row[0])):
            ids = {r[0] for r in db.execute("SELECT score_id FROM prs_precomputed")}
            if read_snapshot(db, row[0], ids) is not None:
                return
    except sqlite3.OperationalError as exc:
        if getattr(exc, "sqlite_errorcode", None) != sqlite3.SQLITE_ERROR:
            raise
    raise GenoscopeError("Cannot verify coverage for exported scores", entity="genome",
                         suggestion="Rebuild the scores on a verified genome before downloading.")
