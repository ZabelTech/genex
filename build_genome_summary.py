#!/usr/bin/env python3
"""Precompute the whole-genome variant statistics behind the `genome_summary` tool for ONE
genome, so the tool reads them with a keyed lookup instead of a ~12 s scan of every
variant row (summary-hooks spec 1.7). Stores one JSON value in the genome's `meta` table
under `genome_summary_stats`, stamped with STATS_VERSION and the row count so a later
change to the statistics (or a rewritten genome) invalidates it; the tool then falls back
to the same live computation (`mcp_server.variant_stats.variant_stats`, single implementation).

Exit codes follow build_prs_precomputed.py (webapp.py `_safe_step`): 0 written,
1 genome not found, 2 nothing to do (no `variants` table).
"""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
import time
from contextlib import closing
from pathlib import Path

from mcp_server import config
from mcp_server.errors import GenoscopeError
from mcp_server.sqlite_checks import has_table
from mcp_server.variant_stats import variant_stats

KEY = "genome_summary_stats"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", help="genome DB (default: config genome)")
    args = ap.parse_args(argv)

    path = args.genome or config.genome_db_path()
    if not path or not os.path.exists(path):
        print(f"genome DB not found: {path!r}", file=sys.stderr)
        return 1
    t0 = time.time()
    uri = Path(path).resolve().as_uri()
    try:
        original = os.stat(path)
        with closing(sqlite3.connect(uri + "?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            gn.execute("BEGIN")  # one snapshot, including frequency counts and their stamp
            if not has_table(gn, "variants"):
                print(f"no variants table in {path!r} — nothing to summarise")
                return 2
            config.require_genome_schema(gn)
            stats = variant_stats(gn)
        with closing(sqlite3.connect(uri + "?mode=rw", uri=True)) as out, out:
            out.execute("BEGIN IMMEDIATE")
            if not os.path.samestat(original, os.stat(path)):
                raise OSError("the genome changed during the summary build")
            out.execute("INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
                        (KEY, json.dumps(stats)))
    except (OSError, sqlite3.Error, GenoscopeError) as e:
        print(f"could not store genome summary: {e}", file=sys.stderr)
        return 1
    print(f"wrote {KEY} ({stats['row_count']:,} rows, {len(stats['chroms'])} contigs) "
          f"-> {path} in {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
