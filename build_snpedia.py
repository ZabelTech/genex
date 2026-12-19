#!/usr/bin/env python3
"""Build a local rsID -> PMID index from the SNPedia mirror dump.

SNPedia is a curated wiki of human variants; data/snpedia_mirror.sql.gz is a
SQLite .sql dump of it, in which snpedia_variants(rsid, page_id) links each rsID
to its wiki page and snpedia_references(page_id, pmid) lists that page's
hand-picked citations. Joining the two gives curated rsID->PMID pairs that
text-mining (LitVar) can miss.

This produces the SAME schema as build_litvar.py — rsid2pmid(rsid, pmid) indexed
on rsid — so rsid_to_pmid.py's --snpedia-db reads it via the identical local
join (instant, no network, no cap).

The dump is ~930 MB uncompressed, but almost all of that is snpedia_pages.raw_json
which we don't need. Both tables we DO need are dumped as single-line INSERTs, so
we stream the gz and feed sqlite only their CREATE TABLE + INSERT statements,
never materialising the page blobs.

  build_snpedia.py            # -> snpedia_rsid2pmid.sqlite from data/snpedia_mirror.sql.gz
  build_snpedia.py --dump path/snpedia_mirror.sql.gz -o out.sqlite

Stdlib only.
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import sqlite3
import sys
import time
from collections.abc import Iterator
from datetime import datetime, timezone

DUMP_PATH = "data/snpedia_mirror.sql.gz"
WANT = ("snpedia_variants", "snpedia_references")
RSID_RE = re.compile(r"rs?(\d+)$", re.IGNORECASE)
PMID_RE = re.compile(r"^\d+$")

DDL = """
CREATE TABLE IF NOT EXISTS rsid2pmid (rsid TEXT, pmid TEXT);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""


def normalize_rsid(value: object) -> str | None:
    if not value:
        return None
    m = RSID_RE.match(str(value).strip())
    return f"rs{int(m.group(1))}" if m else None


def iter_wanted_statements(gz_path: str) -> Iterator[str]:
    """Yield the CREATE TABLE + INSERT statements for the WANT tables only.

    CREATE TABLE spans several lines (terminated by a line ending ');'); the
    INSERTs for these tables are single-line (verified: line count == row count,
    no embedded newlines). Everything else in the dump is skipped, so the huge
    snpedia_pages blobs are never read into the staging DB."""
    create_prefixes = tuple(f"CREATE TABLE {t} " for t in WANT) + tuple(
        f'CREATE TABLE "{t}" ' for t in WANT)
    insert_prefixes = tuple(f"INSERT INTO {t} " for t in WANT)
    capturing: list[str] | None = None
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if capturing is not None:
                capturing.append(line)
                if line.rstrip().endswith(");"):
                    yield "".join(capturing)
                    capturing = None
                continue
            s = line.lstrip()
            if s.startswith(create_prefixes):
                if line.rstrip().endswith(");"):
                    yield line
                else:
                    capturing = [line]
            elif s.startswith(insert_prefixes):
                yield line


def build(dump_path: str, db_path: str) -> tuple[int, int]:
    """Load the two SNPedia tables, join to (rsid, pmid), write db_path.
    Returns (rsids_with_refs, distinct_pairs)."""
    # Staging DB holds only the two small tables, parsed by sqlite itself (robust
    # to the dump's quoting) rather than by us splitting SQL by hand.
    stage = sqlite3.connect(":memory:")
    stage.executescript("".join(iter_wanted_statements(dump_path)))

    pairs: set[tuple[str, str]] = set()
    rsids_with_refs: set[str] = set()
    for rsid_raw, pmid_raw in stage.execute(
            "SELECT v.rsid, r.pmid FROM snpedia_variants v "
            "JOIN snpedia_references r ON r.page_id = v.page_id "
            "WHERE r.pmid IS NOT NULL AND r.pmid <> ''"):
        rsid = normalize_rsid(rsid_raw)
        pmid = str(pmid_raw).strip()
        if rsid is None or not PMID_RE.match(pmid):
            continue
        rsids_with_refs.add(rsid)
        pairs.add((rsid, pmid))
    stage.close()

    if os.path.exists(db_path):
        os.remove(db_path)
    conn = sqlite3.connect(db_path)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)
        conn.executemany("INSERT INTO rsid2pmid(rsid,pmid) VALUES (?,?)", pairs)
        conn.execute("CREATE INDEX idx_r2p_rsid ON rsid2pmid(rsid)")
        now = datetime.now(timezone.utc).isoformat(timespec="seconds")
        conn.executemany("INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)", [
            ("source", os.path.basename(dump_path)), ("built_utc", now),
            ("rsids_with_refs", str(len(rsids_with_refs))),
            ("pairs", str(len(pairs))),
        ])
        conn.commit()
        conn.execute("VACUUM")
        return len(rsids_with_refs), len(pairs)
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Build a local rsID->PMID SQLite from the SNPedia mirror dump.")
    ap.add_argument("--dump", default=DUMP_PATH,
                    help=f"path to the SNPedia .sql.gz dump (default: {DUMP_PATH})")
    ap.add_argument("-o", "--output", default="snpedia_rsid2pmid.sqlite",
                    help="output SQLite DB (default: snpedia_rsid2pmid.sqlite)")
    args = ap.parse_args(argv)

    if not os.path.exists(args.dump):
        print(f"ERROR: dump not found: {args.dump}", file=sys.stderr)
        return 1

    print(f"Building from {args.dump} "
          f"({os.path.getsize(args.dump)/1e6:.0f} MB gz) ...", file=sys.stderr)
    t0 = time.time()
    n_rsids, n_pairs = build(args.dump, args.output)
    sz = os.path.getsize(args.output) / 1e6
    print(f"Done in {time.time()-t0:.0f}s: {n_rsids:,} rsID(s) with references, "
          f"{n_pairs:,} distinct (rsid,pmid) pairs -> {args.output} ({sz:.1f} MB)",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
