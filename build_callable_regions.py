#!/usr/bin/env python3
"""Ingest a coverage / callability track into the genome's `callable_regions`
table (mcp.spec.md §7.2).

`query_variant` collapses three distinct situations into one "not found": the site
wasn't sequenced, the genome is homozygous reference (a variants-only VCF omits such
sites), or it genuinely isn't a variant. The first two are clinically opposite. This
script loads a per-interval coverage track so `query_variant` can answer
"homozygous reference (DP 40)" vs "this site wasn't reliably read" instead of a bare
negative. The data must come from upstream (mosdepth/GATK CallableLoci over the BAM,
or a gVCF's non-variant blocks) — this only ingests it.

Input: a BED-like, TAB-separated file (plain or gzipped), one interval per line, either
    chrom  start  end  mean_dp            (4 cols: status derived from depth)
    chrom  start  end  status             (4 cols: explicit status, no depth)
    chrom  start  end  status  mean_dp    (5 cols: explicit status)
The explicit-status 4-col form is mosdepth's quantized output, labelled with
    MOSDEPTH_Q0=no_coverage MOSDEPTH_Q1=low_coverage MOSDEPTH_Q2=callable \\
      mosdepth -n --quantize 0:1:10: <prefix> sample.bam   # -> <prefix>.quantized.bed.gz
BED coordinates are 0-based half-open; they are stored as 1-based inclusive
(start+1 .. end) so a VCF POS p is covered iff start < p <= end. `status` is one of
callable | low_coverage | no_coverage; derived form uses --callable-min-dp (default
10) and --low-min-dp (default 1): dp >= callable-min -> callable, >= low-min ->
low_coverage, else no_coverage.

  build_callable_regions.py coverage.bed --genome uploads/<job>/result.sqlite

Writes into the SAME result.sqlite the webapp produced (a new table; the genome
variants are untouched). Stdlib only.
"""

from __future__ import annotations

import argparse
import gzip
import os
import sqlite3
import sys


def classify(mean_dp: float, callable_min: float, low_min: float) -> str:
    """Map a mean depth to a callability status."""
    if mean_dp >= callable_min:
        return "callable"
    if mean_dp >= low_min:
        return "low_coverage"
    return "no_coverage"


_STATUSES = {"callable", "low_coverage", "no_coverage"}


def parse_line(line: str, callable_min: float, low_min: float):
    """One BED-like line -> (chrom, start_1based, end, status, mean_dp), or None for
    blank/comment lines. Raises ValueError on a malformed row (fail loud)."""
    line = line.rstrip("\n")
    if not line or line.startswith(("#", "track", "browser")):
        return None
    parts = line.split("\t")
    if len(parts) == 4 and parts[3] in _STATUSES:
        chrom, start, end, status = parts
        mean_dp = None
    elif len(parts) == 4:
        chrom, start, end, dp = parts
        mean_dp = float(dp)
        status = classify(mean_dp, callable_min, low_min)
    elif len(parts) == 5:
        chrom, start, end, status, dp = parts
        mean_dp = float(dp) if dp not in ("", ".") else None
        if status not in _STATUSES:
            raise ValueError(f"unknown status {status!r}; expected one of {_STATUSES}")
    else:
        raise ValueError(f"expected 4 or 5 TAB-separated columns, got {len(parts)}")
    return (chrom, int(start) + 1, int(end), status, mean_dp)  # 0-based BED -> 1-based incl.


def build(bed_path: str, db_path: str, callable_min: float = 10.0,
          low_min: float = 1.0) -> int:
    conn = sqlite3.connect(db_path, timeout=120)
    try:
        conn.executescript(
            "DROP TABLE IF EXISTS callable_regions;"
            "CREATE TABLE callable_regions "
            "(chrom TEXT, start INTEGER, end INTEGER, status TEXT, mean_dp REAL,"
            " PRIMARY KEY(chrom, start));"
            "CREATE INDEX ix_callable ON callable_regions(chrom, start, end);")
        n = 0
        batch = []
        with open(bed_path, "rb") as probe:
            is_gz = probe.read(2) == b"\x1f\x8b"
        with (gzip.open(bed_path, "rt") if is_gz else open(bed_path)) as fh:
            for line in fh:
                rec = parse_line(line, callable_min, low_min)
                if rec is None:
                    continue
                batch.append(rec)
                n += 1
                if len(batch) >= 5000:
                    conn.executemany(
                        "INSERT OR IGNORE INTO callable_regions VALUES (?,?,?,?,?)",
                        batch)
                    batch.clear()
        if batch:
            conn.executemany(
                "INSERT OR IGNORE INTO callable_regions VALUES (?,?,?,?,?)", batch)
        conn.commit()
        return n
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Ingest a coverage track into "
                                 "callable_regions (mcp.spec.md §7.2).")
    ap.add_argument("bed", help="BED-like coverage/callability track (TAB-separated, plain or gzipped)")
    ap.add_argument("--genome", required=True, help="the run's result.sqlite")
    ap.add_argument("--callable-min-dp", type=float, default=10.0)
    ap.add_argument("--low-min-dp", type=float, default=1.0)
    args = ap.parse_args(argv)
    for p in (args.bed, args.genome):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1
    n = build(args.bed, args.genome, args.callable_min_dp, args.low_min_dp)
    print(f"Done: {n:,} callable_regions rows -> {args.genome}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
