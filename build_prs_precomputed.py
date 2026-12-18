#!/usr/bin/env python3
"""Precompute per-score PRS raw scores for ONE genome, so the polygenic_scores tool is a
table lookup instead of a multi-million-row scan at query time ([[prs-scoring]]). That
scan — materialising every matched score's prs_models rows plus a genome lookup per
position — is what made the tool hang and take sessions down on dense/genome-wide scores.

The genome is the small side (~5M variant calls): load it into memory once, then stream
prs_models a single time and sum each score with the SAME _score_models the tool uses
(single source of truth — the precomputed value can't drift from a live query). Output is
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
import os
import sqlite3
import sys
import time
from contextlib import closing
from pathlib import Path

from mcp_server import config
from mcp_server.coverage import coverage_metadata
from mcp_server.errors import GenoscopeError
from mcp_server.prs_lock import prs_writer_lock, recover_upload_journals
from mcp_server.prs_refresh import precompute_fresh
from mcp_server.tools import (_norm_chrom, _score_models, _build_callable_lookup,
                               _prs_precompute_sig, _prs_freq_expr)

SCHEMA = """
CREATE TABLE prs_precomputed (
    score_id        TEXT PRIMARY KEY,
    raw_score       REAL    NOT NULL,
    variants_used   INTEGER NOT NULL,
    variants_mapped INTEGER NOT NULL,
    palindromic     INTEGER NOT NULL,
    ref_frac        REAL    NOT NULL,  -- effect==ref fraction over in-panel sites; the tool
                                       -- flags 'homref_sensitive' on coverage-less genomes
    abs_sum         REAL    NOT NULL,  -- scale for floating-point tie comparisons
    catalog_sig     TEXT    NOT NULL   -- (file signature:vN:coverageK) of prs.db + scoring code
);                                     -- version; the tool ignores rows whose sig differs
"""


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", help="genome DB to score (default: config genome)")
    ap.add_argument("--prs", help="PRS catalog DB (default: config prs)")
    ap.add_argument("--if-stale", action="store_true",
                    help="skip (exit 0) when the genome already holds a fresh precompute "
                         "for this prs.db + scoring code (the background refresh path)")
    args = ap.parse_args(argv)

    genome_path = args.genome or config.genome_db_path()
    prs_path = args.prs or config.prs_db_path()
    # A hot journal can prevent read-only discovery of the latest upload.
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
        except GenoscopeError as exc:
            print(exc.message, file=sys.stderr)
            return 1


def _coverage_revision(conn: sqlite3.Connection) -> str | None:
    """Only genomes without a track can omit the coverage revision."""
    if not conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND "
                        "name='callable_regions'").fetchone():
        return None
    return coverage_metadata(conn)[1]


def _precompute(genome_path: str, prs_path: str) -> int:
    sig = _prs_precompute_sig(prs_path)
    genome_file = os.stat(genome_path)
    genome_uri = Path(genome_path).as_uri()
    t0 = time.time()
    print(f"genome = {genome_path}\nprs    = {prs_path}\nsig    = {sig}", flush=True)

    # 1) load the genome's calls into memory, keyed exactly as the tool keys by_pos,
    # plus the optional callable-regions track so no-coverage sites are mean-imputed
    # rather than asserted hom-ref (see _score_models / _build_callable_lookup).
    by_pos: dict = {}
    with closing(sqlite3.connect(genome_uri + "?mode=ro", uri=True)) as gn:
        gn.row_factory = sqlite3.Row
        # The variants, track revision and intervals must be one snapshot.
        gn.execute("BEGIN")
        config.require_genome_schema(gn)
        revision = _coverage_revision(gn)
        n = 0
        for v in gn.execute("SELECT chrom, pos, ref, alt, gt FROM variants"):
            by_pos.setdefault((_norm_chrom(v["chrom"]), int(v["pos"])), []).append(v)
            n += 1
        callable_at = _build_callable_lookup(gn)
    print(f"loaded {n:,} genome calls -> {len(by_pos):,} positions "
          f"in {time.time() - t0:.0f}s "
          f"(callable_regions track: {'present' if callable_at else 'absent -> assume hom-ref'})",
          flush=True)

    # 2) stream prs_models per score (PK-ordered index range scan) and score it.
    rows = []
    with closing(sqlite3.connect(Path(prs_path).resolve().as_uri() + "?mode=ro", uri=True)) as prs:
        prs.row_factory = sqlite3.Row
        scores = prs.execute(
            "SELECT score_id, weight_type FROM prs_scores").fetchall()
        freq = _prs_freq_expr(prs)        # catalog freq, else the panel's (same as panel)
        for i, s in enumerate(scores, 1):
            mv = prs.execute(
                "SELECT chrom, pos, effect_allele, other_allele, weight, "
                f"{freq} AS effect_allele_freq, ref_allele FROM prs_models "
                "WHERE score_id=? ORDER BY chrom,pos", (s["score_id"],)).fetchall()
            raw, used, mapped, pal, ref_frac, abs_sum = _score_models(
                mv, by_pos, s["weight_type"], callable_at)
            rows.append((s["score_id"], raw, used, mapped, int(pal),
                         round(ref_frac, 4), abs_sum, sig))
            if i % 25 == 0 or i == len(scores):
                print(f"  scored {i}/{len(scores)}  "
                      f"last={s['score_id']} used={used}/{mapped}", flush=True)

    # 3) Serialize the revision check and publication with coverage replacement.
    # executescript would implicitly commit before doing the schema change.
    # mode=rw prevents a concurrent removal from creating an empty genome.
    with closing(sqlite3.connect(genome_uri + "?mode=rw", uri=True, timeout=120)) as out, out:
        out.execute("BEGIN IMMEDIATE")
        if not os.path.samestat(genome_file, os.stat(genome_path)):
            print("Genome replaced during scoring. Discarding stale scores.", file=sys.stderr)
            return 1
        if _prs_precompute_sig(prs_path) != sig:
            print("Catalog changed during scoring. Discarding stale scores.", file=sys.stderr)
            return 1
        if _coverage_revision(out) != revision:
            print("Coverage changed during scoring. Discarding stale scores, retry "
                  "with the updated track.", file=sys.stderr)
            return 1
        out.execute("DROP TABLE IF EXISTS prs_precomputed")
        out.execute(SCHEMA)
        out.executemany(
            "INSERT INTO prs_precomputed VALUES (?, ?, ?, ?, ?, ?, ?, ?)", rows)
    print(f"wrote {len(rows)} precomputed scores -> {genome_path} "
          f"in {time.time() - t0:.0f}s total", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
