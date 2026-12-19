#!/usr/bin/env python3
"""Build a local rsID -> PMID index from the LitVar2 bulk dump.

LitVar2 publishes its entire variant<->literature dataset as a ~2 GB gzipped
JSON-Lines file (one variant per line, with an `rsid` field and a `pmids` array).
Downloading + parsing it once replaces millions of per-rsID elink/LitVar API
calls: afterwards rsID->PMID is a local SQLite join (no NCBI, no rate limit, no
cap), reusable for every upload — the same pattern annotation uses for the local
dbSNP VCF.

Output: a SQLite DB with
    rsid2pmid(rsid TEXT, pmid TEXT)   -- one row per (rsid, pmid), indexed on rsid
    meta(key TEXT, value TEXT)

  build_litvar.py            # download (if needed) + build litvar_rsid2pmid.sqlite
  build_litvar.py --gz path/litvar2_variants.json.gz -o out.sqlite

Stdlib only. Streams the gz, so peak memory/disk is small.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sqlite3
import sys
import time
import urllib.request
from collections.abc import Iterable
from datetime import datetime, timezone

LITVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/lu/LitVar/litvar2_variants.json.gz"
RSID_RE = re.compile(r"rs?(\d+)$", re.IGNORECASE)
INSERT_BATCH = 100_000

DDL = """
CREATE TABLE IF NOT EXISTS rsid2pmid (rsid TEXT, pmid TEXT);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""


def download(url: str, dest: str) -> None:
    """Stream a URL to dest (resume not attempted; re-run overwrites)."""
    print(f"Downloading {url}\n        -> {dest}", file=sys.stderr)
    req = urllib.request.Request(url, headers={"User-Agent": "build_litvar/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        total = int(resp.headers.get("Content-Length", 0))
        got = 0
        t0 = time.time()
        while chunk := resp.read(1 << 20):
            out.write(chunk)
            got += len(chunk)
            if total:
                pct = got / total * 100
                mbps = got / 1e6 / max(1e-9, time.time() - t0)
                print(f"\r  {got/1e9:.2f}/{total/1e9:.2f} GB ({pct:4.1f}%) "
                      f"{mbps:.1f} MB/s", end="", file=sys.stderr)
        print(file=sys.stderr)


def normalize_rsid(value: object) -> str | None:
    if not value:
        return None
    m = RSID_RE.match(str(value).strip())
    return f"rs{int(m.group(1))}" if m else None


class _MalformedRecord(ValueError):
    """The dump contains a line that cannot represent a variant record."""


def _parse_record(line: str) -> tuple[str, list[str], int] | None:
    line = line.strip().rstrip(",")
    if not line or line in ("[", "]"):
        return None
    try:
        record: object = json.loads(line)
    except ValueError as exc:
        raise _MalformedRecord("invalid JSON") from exc
    if not isinstance(record, dict):
        raise _MalformedRecord("variant must be an object")
    rsid = normalize_rsid(record.get("rsid"))
    if rsid is None:
        return None
    values: object = record.get("pmids")
    if values is None:
        return None
    if not isinstance(values, list):
        raise _MalformedRecord("pmids must be an array")
    pmids = []
    for value in values:
        if isinstance(value, (str, int)):
            pmid = str(value)
            if pmid.isdecimal():
                pmids.append(pmid)
    return rsid, pmids, len(values) - len(pmids)


def _insert_pairs(lines: Iterable[str], conn: sqlite3.Connection) -> tuple[int, int]:
    variants = pairs = bad_records = bad_pmids = 0
    batch: list[tuple[str, str]] = []
    t0 = time.time()
    for line_number, line in enumerate(lines, start=1):
        try:
            record = _parse_record(line)
        except _MalformedRecord:
            bad_records += 1
            continue
        if record is None:
            continue
        rsid, pmids, invalid = record
        bad_pmids += invalid
        if not pmids:
            continue
        variants += 1
        pairs += len(pmids)
        batch.extend((rsid, pmid) for pmid in pmids)
        if len(batch) >= INSERT_BATCH:
            conn.executemany("INSERT INTO rsid2pmid(rsid,pmid) VALUES (?,?)", batch)
            batch.clear()
        if line_number % 1_000_000 == 0:
            print(f"\r  {line_number/1e6:.1f}M lines, {variants} rsID variants, "
                  f"{pairs} pairs, {time.time()-t0:.0f}s", end="", file=sys.stderr)
    if batch:
        conn.executemany("INSERT INTO rsid2pmid(rsid,pmid) VALUES (?,?)", batch)
    print(file=sys.stderr)
    if bad_records or bad_pmids:
        print(f"WARNING: skipped {bad_records:,} malformed LitVar record(s) and "
              f"{bad_pmids:,} invalid PMID value(s)", file=sys.stderr)
    return variants, pairs


def build(gz_path: str, db_path: str) -> tuple[int, int]:
    """Parse the LitVar gz into db_path. Returns (rsid_variants, pairs)."""
    if os.path.exists(db_path):
        os.remove(db_path)
    conn = sqlite3.connect(db_path)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
            n_variants, n_pairs = _insert_pairs(fh, conn)

        # The dump maps several _id forms (different HGVS) of the same variant to
        # one rsID with overlapping pmid lists, so the raw pairs contain
        # duplicates. Collapse to DISTINCT (rsid,pmid) — corrects counts and
        # ~halves the DB. (Streaming-insert stays fast; we dedup in one pass.)
        print("  deduplicating (rsid,pmid) pairs ...", file=sys.stderr)
        conn.execute("CREATE TABLE _dedup (rsid TEXT, pmid TEXT)")
        conn.execute("INSERT INTO _dedup SELECT DISTINCT rsid, pmid FROM rsid2pmid")
        conn.execute("DROP TABLE rsid2pmid")
        conn.execute("ALTER TABLE _dedup RENAME TO rsid2pmid")
        print("  building index on rsid ...", file=sys.stderr)
        conn.execute("CREATE INDEX idx_r2p_rsid ON rsid2pmid(rsid)")
        distinct_pairs = conn.execute("SELECT count(*) FROM rsid2pmid").fetchone()[0]
        now = datetime.now(timezone.utc).isoformat(timespec="seconds")
        conn.executemany("INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)", [
            ("source", LITVAR_URL), ("built_utc", now),
            ("rsid_variants", str(n_variants)),
            ("pairs", str(distinct_pairs)), ("pairs_raw", str(n_pairs)),
        ])
        conn.commit()
        conn.execute("VACUUM")  # reclaim the space freed by the dropped table
        return n_variants, distinct_pairs
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Build a local rsID->PMID SQLite from the LitVar2 bulk dump.")
    ap.add_argument("--gz", default="litvar2_variants.json.gz",
                    help="path to litvar2_variants.json.gz (downloaded if missing)")
    ap.add_argument("-o", "--output", default="litvar_rsid2pmid.sqlite",
                    help="output SQLite DB (default: litvar_rsid2pmid.sqlite)")
    ap.add_argument("--url", default=LITVAR_URL, help="download URL")
    args = ap.parse_args(argv)

    if not os.path.exists(args.gz):
        try:
            download(args.url, args.gz)
        except Exception as e:  # noqa: BLE001
            print(f"ERROR: download failed: {e}", file=sys.stderr)
            return 1
    else:
        print(f"Using existing {args.gz} "
              f"({os.path.getsize(args.gz)/1e9:.2f} GB)", file=sys.stderr)

    t0 = time.time()
    n_variants, n_pairs = build(args.gz, args.output)
    sz = os.path.getsize(args.output) / 1e9
    print(f"Done in {time.time()-t0:.0f}s: {n_variants:,} rsID variants, "
          f"{n_pairs:,} distinct (rsid,pmid) pairs -> {args.output} ({sz:.2f} GB)",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
