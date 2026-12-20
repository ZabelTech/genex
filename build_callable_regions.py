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
10, must be positive) and --low-min-dp (default 1): dp >= callable-min -> callable,
positive dp >= low-min -> low_coverage, else no_coverage. Explicit callable may
omit depth or supply positive depth. Numeric zero contradicts callable.

  build_callable_regions.py coverage.bed --genome uploads/<job>/result.sqlite --vcf raw.vcf.gz

Writes into the SAME result.sqlite the webapp produced (a new table; the genome
variants are untouched). Stdlib only.
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import sqlite3
import sys
from collections.abc import Iterator
from contextlib import closing
from pathlib import Path
from typing import IO

from mcp_server.prs_lock import genome_writer
from mcp_server.coverage import COVERAGE_INDEX, chrom_aliases, chrom_key, guard_track, verified_track

ESTIMATED_HEADER = "#genoscope_coverage=estimated"


def validate_thresholds(callable_min: float, low_min: float) -> None:
    """Require a positive callable threshold so zero cannot meet it."""
    if not (0 < callable_min < math.inf and 0 <= low_min <= callable_min):
        raise ValueError("require finite thresholds with 0 < callable_min and 0 <= low_min <= callable_min")


def classify(mean_dp: float, callable_min: float, low_min: float) -> str:
    """Map a mean depth to a callability status."""
    if mean_dp == 0:
        return "no_coverage"
    if mean_dp >= callable_min:
        return "callable"
    if mean_dp >= low_min:
        return "low_coverage"
    return "no_coverage"


_STATUSES = {"callable", "low_coverage", "no_coverage"}


Region = tuple[str, int, int, str, float | None]


def parse_line(line: str, callable_min: float, low_min: float) -> tuple[*Region, str] | None:
    """One BED-like line -> (chrom, start_1based, end, status, mean_dp, origin), or None for
    blank/comment lines. Raises ValueError on a malformed row (fail loud)."""
    line = line.rstrip("\n")
    if not line or line.startswith(("#", "track", "browser")):
        return None
    parts = line.split("\t")
    origin = "explicit"
    if len(parts) == 4 and parts[3] in _STATUSES:
        chrom, start, end, status = parts
        mean_dp = None
    elif len(parts) == 4:
        chrom, start, end, dp = parts
        mean_dp = float(dp)
        status = classify(mean_dp, callable_min, low_min)
        origin = "depth"
    elif len(parts) == 5:
        chrom, start, end, status, dp = parts
        mean_dp = float(dp) if dp not in ("", ".") else None
        if status not in _STATUSES:
            raise ValueError(f"unknown status {status!r}; expected one of {_STATUSES}")
    else:
        raise ValueError(f"expected 4 or 5 TAB-separated columns, got {len(parts)}")
    if not chrom.strip() or int(start) < 0 or int(end) <= int(start):
        raise ValueError(f"invalid BED interval {chrom}:{start}-{end}")
    if mean_dp is not None and (not math.isfinite(mean_dp) or mean_dp < 0):
        raise ValueError(f"invalid depth: {mean_dp}")
    if status == "callable" and mean_dp == 0:
        raise ValueError("callable interval has zero depth")
    if chrom not in chrom_aliases(chrom):
        chrom = chrom_key(chrom)  # normalise uncommon case (CHR1, chrm)
    return (chrom, int(start) + 1, int(end), status, mean_dp, origin)  # BED -> 1-based inclusive


def _open(path: str) -> IO[str]:
    with open(path, "rb") as probe:
        is_gz = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gz else open(path)


def _filtered_sites(vcf_path: str) -> Iterator[tuple[str, int]]:
    """The PASS-only variant store drops failed calls. Depth cannot rescue them.

    DeepVariant RefCall 0/0 records are ordinary reference candidates. All other
    discarded records and partial genotypes must block imputation at their POS,
    even for an uploaded coverage BED and even if DP is missing.
    """
    header = seen = False
    with _open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#CHROM\t"):
                    cols = line.rstrip().split("\t")
                    if header or len(cols) != 10 or not cols[-1].strip():
                        raise ValueError("coverage requires one VCF sample")
                    header = True
                continue
            fields = line.rstrip().split("\t", 10)
            if not header or len(fields) != 10:
                raise ValueError("coverage requires one VCF sample and a #CHROM header")
            pos = int(fields[1])
            if not fields[0] or pos <= 0:
                raise ValueError("invalid raw VCF position")
            seen = True
            filt = fields[6]
            fmt = fields[8].split(":")
            sample = fields[9].split(":")
            idx = fmt.index("GT") if "GT" in fmt else len(sample)
            gt = sample[idx] if idx < len(sample) else "."
            if filt == "RefCall" and gt in ("0", "0/0", "0|0"):
                continue
            if filt != "PASS" or "." in gt or not gt:
                yield chrom_key(fields[0]), pos
    if not seen:
        raise ValueError("raw VCF has no records for coverage verification")


def _regions(conn: sqlite3.Connection, estimated: bool) -> Iterator[Region]:
    """Merge a sorted BED and point exclusions in bounded memory, including gaps."""
    def interval(chrom: str, start: int, end: int, status: str, dp: float | None, origin: str) -> Region:
        # Keep the five-column track compatible with existing readers. Persist
        # provenance on each surviving fragment, never on a masked site.
        if status == "callable" and not estimated:
            conn.execute("INSERT INTO coverage_origins VALUES (?,?,?)", (chrom, start, origin))
        return chrom, start, end, status, dp

    excluded = iter(conn.execute("SELECT k,pos FROM excluded ORDER BY k,pos"))
    site = next(excluded, None)
    last = None
    for key, chrom, start, end, status, dp, origin in conn.execute(
            "SELECT k,chrom,start,end,status,dp,origin FROM incoming ORDER BY k,start"):
        if last and last[0] == key and start <= last[1]:
            raise ValueError(f"overlapping coverage intervals at {chrom}:{start}")
        last = key, end
        while site and site < (key, start):
            yield site[0], site[1], site[1], "filtered", None
            site = next(excluded, None)
        while site and site <= (key, end):
            pos = site[1]
            if start < pos:
                yield interval(chrom, start, pos - 1, status, dp, origin)
            yield chrom, pos, pos, "filtered", None
            start = pos + 1
            site = next(excluded, None)
        if start <= end:
            yield interval(chrom, start, end, status, dp, origin)
    while site:
        yield site[0], site[1], site[1], "filtered", None
        site = next(excluded, None)


def build(bed_path: str, db_path: str, callable_min: float = 10.0,
          low_min: float = 1.0, *, vcf_path: str | None = None, estimated: bool = False,
          expected_genome: os.stat_result | None = None) -> int:
    """Validate before replacing coverage. A failed import keeps the old scoring inputs."""
    estimated_header = False
    validate_thresholds(callable_min, low_min)
    # The CLI operates on an existing upload. Standalone callers can also
    # create a new database from scratch.
    target = Path(db_path).resolve().as_uri() + "?mode=rw" if expected_genome else db_path
    with (genome_writer(Path(db_path), estimate=estimated and expected_genome is not None),
          closing(sqlite3.connect(target, timeout=120, uri=expected_genome is not None)) as conn, conn):
        original = expected_genome or os.stat(db_path)
        conn.execute("CREATE TEMP TABLE incoming(k,chrom,start INTEGER,end INTEGER,status,dp,origin)")
        conn.execute("CREATE TEMP TABLE excluded(k,pos INTEGER,PRIMARY KEY(k,pos)) WITHOUT ROWID")
        with _open(bed_path) as fh:
            def rows() -> Iterator[tuple[str, *Region, str]]:
                nonlocal estimated_header
                for line in fh:
                    if line.rstrip() == ESTIMATED_HEADER:
                        estimated_header = True
                    row = parse_line(line, callable_min, low_min)
                    if row is not None:
                        yield (chrom_key(row[0]), *row)
            conn.executemany("INSERT INTO incoming VALUES (?,?,?,?,?,?,?)", rows())
        if os.path.basename(bed_path) == "callable.estimated.bed" and not estimated_header:
            raise ValueError("estimated BED lacks its source header. Rebuild from the raw VCF.")
        estimated = estimated or estimated_header
        if estimated_header and not vcf_path:
            raise ValueError("estimated coverage requires the raw VCF (--vcf)")
        if vcf_path:
            conn.executemany("INSERT OR IGNORE INTO excluded VALUES (?,?)",
                             _filtered_sites(vcf_path))
        conn.commit()  # only temporary tables so far
        if not os.path.samestat(original, os.stat(db_path)):
            raise RuntimeError("genome changed while preparing coverage")
        conn.execute("BEGIN IMMEDIATE")
        current = os.stat(db_path)
        if not os.path.samestat(original, current):
            raise RuntimeError("genome changed while waiting to write coverage")
        if current.st_nlink != 1:
            raise BlockingIOError("Refusing to write a hard-linked genome")
        # Without the original VCF even a missing table can hide lost masks.
        # Distinguish genuine trackless inputs before carrying exclusions over.
        if not vcf_path and verified_track(conn)[0] is not None:
            old = conn.execute("SELECT chrom,start FROM callable_regions WHERE status='filtered'")
            conn.executemany("INSERT OR IGNORE INTO excluded VALUES (?,?)",
                             ((chrom_key(ch), pos) for ch, pos in old))
        if not conn.execute("SELECT 1 FROM incoming LIMIT 1").fetchone():
            if not estimated:
                raise ValueError("empty coverage track")
            if not conn.execute("SELECT 1 FROM excluded LIMIT 1").fetchone():
                return 0
        # DDL participates in the transaction. executescript would commit implicitly.
        conn.execute("DROP TABLE IF EXISTS callable_regions")
        conn.execute("DROP TABLE IF EXISTS coverage_origins")
        conn.execute("DROP TABLE IF EXISTS coverage_witness")
        if not estimated:
            conn.execute("CREATE TABLE coverage_origins (chrom TEXT, start INTEGER, "
                         "origin TEXT NOT NULL, PRIMARY KEY(chrom, start)) WITHOUT ROWID")
        conn.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER,"
                     " status TEXT, mean_dp REAL, PRIMARY KEY(chrom, start))")
        n = conn.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,?)",
                             _regions(conn, estimated)).rowcount
        conn.execute("CREATE INDEX ix_callable ON callable_regions(chrom, start, end)")
        conn.execute(COVERAGE_INDEX)
        conn.execute("CREATE TABLE IF NOT EXISTS callable_regions_meta "
                     "(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        guard_track(conn, "estimated" if estimated else "provided", origins=not estimated)
        conn.execute("DROP TABLE IF EXISTS prs_precomputed")
        conn.execute("DROP TABLE IF EXISTS prs_precompute_meta")
        return n


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Ingest a coverage track into "
                                 "callable_regions (mcp.spec.md §7.2).")
    ap.add_argument("bed", help="BED-like coverage/callability track (TAB-separated, plain or gzipped)")
    ap.add_argument("--genome", required=True, help="the run's result.sqlite")
    ap.add_argument("--vcf", help="raw single-sample VCF to mask filtered and missing calls")
    ap.add_argument("--callable-min-dp", type=float, default=10.0)
    ap.add_argument("--low-min-dp", type=float, default=1.0)
    args = ap.parse_args(argv)
    for p in (args.bed, args.genome):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1
    n = build(args.bed, args.genome, args.callable_min_dp, args.low_min_dp,
              vcf_path=args.vcf, expected_genome=os.stat(args.genome))
    print(f"Done: {n:,} callable_regions rows -> {args.genome}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
