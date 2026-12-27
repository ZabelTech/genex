#!/usr/bin/env python3
"""Ingest an LD-block BED into the `ld_blocks` table in data/snpedia.db
(mcp.spec.md §7.2).

query_findings returns one row per SNPedia genotype match. Several matches in the
same LD block (e.g. the HLA region) are correlated — their odds ratios must NOT be
multiplied. This loads a static, approximately-independent LD-block map (e.g. the
Berisa–Pickrell blocks) so query_findings can stamp each finding with a clump_id and
optionally collapse correlated findings to one lead.

Input: a BED-like, TAB-separated file, one block per line, either
    chrom  start  end                (block_id auto-assigned by line order)
    chrom  start  end  block_id       (explicit id)
BED coordinates are 0-based half-open and stored as 1-based inclusive
(start+1 .. end). LD blocks are population-specific (LD differs by ancestry); tag
the set with --population (default EUR).

  build_ld_blocks.py eur_ld_blocks.bed --snpedia data/snpedia.db --population EUR

Stdlib only.
"""

from __future__ import annotations

import argparse
import os
import sqlite3
import string
import sys


def parse_line(line: str, ordinal: int) -> tuple[str, int, int, int] | None:
    """One BED-like line -> (chrom, start_1based, end, block_id), or None for
    blank/comment lines. Raises ValueError on a malformed row (fail loud)."""
    line = line.rstrip("\n")
    if not line or line.startswith(("#", "track", "browser")):
        return None
    parts = line.split("\t")
    if len(parts) == 3:
        chrom, start, end = parts
        block_id = ordinal
    elif len(parts) == 4:
        chrom, start, end, bid = parts
        block_id = int(bid)
    else:
        raise ValueError(f"expected 3 or 4 TAB-separated columns, got {len(parts)}")
    return (chrom, int(start) + 1, int(end), block_id)  # 0-based BED -> 1-based incl.


def build(bed_path: str, db_path: str, population: str = "EUR") -> int:
    population = population.strip().upper()
    if not population:
        raise ValueError("LD map population cannot be empty")
    conn = sqlite3.connect(db_path, timeout=120)
    try:
        conn.execute("CREATE TABLE IF NOT EXISTS ld_blocks "
                     "(chrom TEXT, start INTEGER, end INTEGER, block_id INTEGER, "
                     "population TEXT, PRIMARY KEY(chrom, start, population))")
        conn.execute("CREATE INDEX IF NOT EXISTS ix_ld "
                     "ON ld_blocks(chrom, start, end)")
        # Older builds kept the supplied spelling, so replace every alias of
        # this population in the same transaction as the new map.
        conn.execute("DELETE FROM ld_blocks WHERE trim(population, ?)=? COLLATE NOCASE",
                     (string.whitespace, population))
        n, ordinal, batch = 0, 0, []
        with open(bed_path) as fh:
            for line in fh:
                rec = parse_line(line, ordinal)
                if rec is None:
                    continue
                ordinal += 1
                batch.append((*rec, population))
                n += 1
                if len(batch) >= 5000:
                    conn.executemany("INSERT OR IGNORE INTO ld_blocks "
                                     "VALUES (?,?,?,?,?)", batch)
                    batch.clear()
        if batch:
            conn.executemany("INSERT OR IGNORE INTO ld_blocks VALUES (?,?,?,?,?)",
                             batch)
        conn.commit()
        return n
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Ingest an LD-block BED into ld_blocks "
                                 "(mcp.spec.md §7.2).")
    ap.add_argument("bed", help="LD-block BED (TAB-separated)")
    ap.add_argument("--snpedia", default="data/snpedia.db")
    ap.add_argument("--population", default="EUR",
                    help="ancestry the LD map is for (LD is population-specific)")
    args = ap.parse_args(argv)
    for p in (args.bed, args.snpedia):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1
    n = build(args.bed, args.snpedia, args.population)
    print(f"Done: {n:,} ld_blocks rows ({args.population}) -> {args.snpedia}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
