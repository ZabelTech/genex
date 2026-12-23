#!/usr/bin/env python3
"""Precompute per-score PRS raw scores for ONE genome, so the polygenic_scores tool is a
table lookup instead of a multi-million-row scan at query time ([[prs-scoring]]). That
scan — materialising every matched score's prs_models rows plus a genome lookup per
position — is what made the tool hang and take sessions down on dense/genome-wide scores.

The genome is the small side (~5M variant calls): load it into memory once, then stream
prs_models a single time and sum each score with the shared score_evidence function. Output is
a tiny prs_precomputed table written INTO the genome DB, so a new upload (a different
genome) naturally has no precompute and gets recomputed; each row is stamped with the
catalog's file signature plus the scoring-code version, so a rebuilt prs.db or a
scoring change invalidates stale rows.

Only the expensive part — the raw dosage sum + coverage counts — is precomputed.
Percentile, coverage caveats and ancestry flags stay in the tool (they read the tiny
prs_distributions at query time), so reference-distribution changes need no rebuild here.

Defaults come from mcp_server.config, so this scores exactly the catalog + genome the
server serves. Override with --genome / --prs.
"""
from __future__ import annotations

import argparse
import math
import os
import sqlite3
import sys
import time
from contextlib import closing
from pathlib import Path
from uuid import uuid4

from mcp_server import config
from mcp_server.coverage import (
    TRACK_COUNTS_INDEX, build_coverage_lookup, chrom_key, guard_track, guarded_revision,
    with_deletions,
)
from mcp_server.errors import GenoscopeError
from mcp_server.genotypes import replaced_span
from mcp_server.prs_lock import genome_writer, prs_writer_lock, recover_upload_journals
from mcp_server.prs_store import (compared_scores, coverage_stamp, freq_expr, precompute_fresh,
                                  precompute_sig, stability_payload)
from mcp_server.scoring import EvidenceCounts, GenomeCall, score_evidence

_COUNT_COLUMNS = ", ".join(f"{key} INTEGER NOT NULL" for key in EvidenceCounts._fields)
SCHEMA = f"""
CREATE TABLE prs_precomputed (
    score_id        TEXT PRIMARY KEY,
    raw_score       REAL    NOT NULL,
    variants_used   INTEGER NOT NULL,
    variants_mapped INTEGER NOT NULL,
    palindromic     INTEGER NOT NULL,
    ref_frac        REAL    NOT NULL,  -- effect==ref fraction over in-panel sites; the tool
                                       -- flags 'homref_sensitive' on coverage-less genomes
    abs_sum         REAL    NOT NULL,  -- scale for floating-point tie comparisons
    catalog_sig     TEXT    NOT NULL,
    refresh_revision TEXT   NOT NULL,
    {_COUNT_COLUMNS},
    stability       TEXT NOT NULL
);
"""

META_SCHEMA = """
CREATE TABLE prs_precompute_meta (
    revision TEXT PRIMARY KEY,
    catalog_sig TEXT NOT NULL,
    coverage_source TEXT,
    coverage_revision TEXT,
    score_count INTEGER NOT NULL
);
"""


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", help="genome DB to score (default: config genome)")
    ap.add_argument("--prs", help="PRS catalog DB (default: config prs)")
    ap.add_argument("--if-stale", action="store_true",
                    help="skip (exit 0) when the genome already holds a fresh precompute "
                         "for this prs.db + scoring code (the background refresh path)")
    args = ap.parse_args(argv)

    genome_path = args.genome or config.genome_db_path()
    prs_path = args.prs or config.prs_db_path()
    # A hot journal can block read-only validation of the active publication.
    # Retry normal selection after recovery, never guess which upload to use.
    if not genome_path and not os.getenv("GENOME_DB") and os.path.exists(prs_path):
        recover_upload_journals(config.SCRIPT_DIR / "uploads")
        genome_path = config.genome_db_path()
    if not genome_path or not os.path.exists(genome_path):
        print(f"genome DB not found: {genome_path!r}", file=sys.stderr)
        return 1
    if not os.path.exists(prs_path):
        # No catalog to score against -> exit 2, the webapp pipeline's "skipped" code
        # (build_prs_models.py hasn't been run / data/prs.db isn't deployed).
        print(f"PRS catalog DB not found: {prs_path!r} — nothing to precompute")
        return 2

    genome = Path(genome_path).resolve()
    genome_path = str(genome)
    with prs_writer_lock(genome) as locked:
        try:
            # Recheck after waiting. Even without a lock, a read-only skip is safe.
            if args.if_stale and precompute_fresh(genome_path, prs_path):
                with closing(sqlite3.connect(genome.as_uri() + "?mode=ro", uri=True)) as gn:
                    config.require_genome_schema(gn)
                print(f"precompute already fresh for {genome_path} — nothing to do")
                return 0
            if not locked:
                print("Cannot acquire PRS precompute lock. No scores written.", file=sys.stderr)
                return 1
            return _precompute(genome_path, prs_path)
        except (GenoscopeError, sqlite3.Error) as exc:
            print(exc.message if isinstance(exc, GenoscopeError) else str(exc), file=sys.stderr)
            return 1


def _calls(gn: sqlite3.Connection) -> dict[tuple[str, int], list[GenomeCall] | None]:
    """Mirror ingest for direct databases. A failed row cannot establish a call
    or disappear into an inferred reference. Keep independent PASS records
    and explicitly called genotypes from older databases without FILTER.
    """
    by_pos: dict[tuple[str, int], list[GenomeCall] | None] = {}
    # Millions of sites repeat a few calls. Those with one equal call share a list.
    single: dict[GenomeCall, list[GenomeCall]] = {}
    for chrom, pos, ref, alt, gt, filt in gn.execute(
            "SELECT chrom, pos, ref, alt, gt, filter FROM variants"):
        key = chrom_key(chrom), int(pos)
        if filt not in ("PASS", None, "", "."):
            by_pos.setdefault(key, None)
            continue
        call = GenomeCall(ref, alt, gt, unknown_filter=filt != "PASS")
        records = by_pos.get(key)
        if records is None:
            by_pos[key] = single.setdefault(call, [call])
        elif len(records) == 1:
            by_pos[key] = [*records, call]  # never extend a shared list
        else:
            records.append(call)
    return by_pos


def _deletions(
    by_pos: dict[tuple[str, int], list[GenomeCall] | None],
) -> dict[str, list[tuple[int, int]]]:
    """Bases that called deletions remove. Their sites have no row and must not
    pass for an inferred reference."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for (chrom, pos), calls in by_pos.items():
        for call in calls or ():
            if span := replaced_span(pos, call.ref, call.gt):
                spans.setdefault(chrom, []).append(span)
    return spans


def _precompute(genome_path: str, prs_path: str) -> int:
    sig = precompute_sig(prs_path)
    genome_file = os.stat(genome_path)
    # Keep one connection across both transactions. PRAGMA data_version is
    # comparable only on that connection. mode=rw never creates a missing file.
    genome_uri = Path(genome_path).as_uri()
    with (genome_writer(Path(genome_path)),
          closing(sqlite3.connect(genome_uri + "?mode=rw", uri=True, timeout=120)) as db):
        return _score(db, genome_path, genome_file, prs_path, sig)


def _score(gn: sqlite3.Connection, genome_path: str, genome_file: os.stat_result,
           prs_path: str, sig: str) -> int:
    t0 = time.time()
    print(f"genome = {genome_path}\nprs    = {prs_path}\nsig    = {sig}", flush=True)

    # The variants, track revision and intervals must be one snapshot.
    with gn:
        gn.row_factory = sqlite3.Row
        gn.execute("BEGIN")
        version = gn.execute("PRAGMA data_version").fetchone()[0]
        config.require_genome_schema(gn)
        coverage = coverage_stamp(gn)
        by_pos = _calls(gn)
        coverage_at = with_deletions(build_coverage_lookup(gn), _deletions(by_pos))
    print(f"loaded {len(by_pos):,} positions in {time.time() - t0:.0f}s "
          f"(callable_regions track: {coverage[0] or 'absent'})", flush=True)

    # 2) stream prs_models per score in coordinate and source-row order and score it.
    revision = uuid4().hex
    # Fixed SQL prefix followed by EvidenceCounts in its declared column order.
    rows: list[tuple[object, ...]] = []
    with closing(sqlite3.connect(Path(prs_path).resolve().as_uri() + "?mode=ro", uri=True)) as prs:
        prs.row_factory = sqlite3.Row
        prs.execute("BEGIN")
        scores: list[sqlite3.Row] = prs.execute(
            "SELECT score_id, weight_type FROM prs_scores").fetchall()
        freq = freq_expr(prs)        # catalog freq, else the panel's (same as panel)
        compared = compared_scores(prs)
        for i, s in enumerate(scores, 1):
            mv: list[sqlite3.Row] = prs.execute(
                "SELECT chrom, pos, effect_allele, other_allele, weight, "
                f"{freq} AS effect_allele_freq, ref_allele FROM prs_models "
                "WHERE score_id=? ORDER BY chrom,pos,rowid", (s["score_id"],)).fetchall()
            result = score_evidence(mv, by_pos, s["weight_type"], coverage_at,
                                    s["score_id"] in compared)
            del mv  # Release this model before fetching the next one.
            if not math.isfinite(result.abs_sum):
                raise GenoscopeError("Nonfinite score contribution. Check catalog weights.",
                                     entity="prs")
            row = (s["score_id"], result.raw, result.counts.used, result.mapped,
                   int(result.palindromic), result.ref_frac, result.abs_sum,
                   sig, revision, *result.counts)
            rows.append((*row, stability_payload(row, result.bounds)))
            if i % 25 == 0 or i == len(scores):
                print(f"  scored {i}/{len(scores)}  last={s['score_id']} "
                      f"used={result.counts.used}/{result.mapped}", flush=True)

    # 3) Serialize the revision check and publication with coverage replacement.
    # executescript would implicitly commit before doing the schema change.
    with gn as out:
        out.execute("BEGIN IMMEDIATE")
        if not os.path.samestat(genome_file, os.stat(genome_path)):
            print("Genome replaced during scoring. Discarding stale scores.", file=sys.stderr)
            return 1
        if precompute_sig(prs_path) != sig:
            print("Catalog changed during scoring. Discarding stale scores.", file=sys.stderr)
            return 1
        if coverage_stamp(out) != coverage or out.execute("PRAGMA data_version").fetchone()[0] != version:
            print("Coverage changed during scoring. Discarding stale scores, retry "
                  "with the updated track.", file=sys.stderr)
            return 1
        source, track = coverage
        if source and track and not guarded_revision(track):
            # Legacy evidence has no mutation guard. Upgrade it only when
            # publishing scores from a snapshot unchanged through this lock.
            coverage = source, guard_track(out, source)
        out.execute("DROP TABLE IF EXISTS prs_precomputed")
        out.execute("DROP TABLE IF EXISTS prs_precompute_meta")
        out.execute(SCHEMA)
        out.execute(META_SCHEMA)
        if coverage == (None, None):
            out.execute(TRACK_COUNTS_INDEX)
        fields = ",".join("?" * (10 + len(EvidenceCounts._fields)))
        out.executemany(f"INSERT INTO prs_precomputed VALUES ({fields})", rows)
        out.execute("INSERT INTO prs_precompute_meta VALUES (?,?,?,?,?)",
                    (revision, sig, *coverage, len(rows)))
    print(f"wrote {len(rows)} precomputed scores -> {genome_path} "
          f"in {time.time() - t0:.0f}s total", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
