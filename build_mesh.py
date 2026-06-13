#!/usr/bin/env python3
"""Backfill the MeSH descriptor UI (and re-derive descriptor/major) into the
`mesh` table from `articles.raw_xml` in a pubmed.sqlite (mesh-enrichment.spec).

`pmid_metadata.py` already populates `mesh(pmid, descriptor, major)` on ingest, but
corpora built before the `ui` column existed lack it. This re-derives every
article's MeSH rows from the stored raw_xml — adding the descriptor UI (e.g.
D055070) and the `idx_mesh_descriptor` index the keyword search needs — WITHOUT
re-downloading. Idempotent (rewrites each pmid's rows). Reuses
`pmid_metadata._mesh` so there is exactly one MeSH parser. Stdlib only.

    build_mesh.py [data/pubmed.sqlite]

After this, run `build_search_index.py --pubmed PATH` to (re)build `mesh_fts`.
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import sys
import xml.etree.ElementTree as ET

from pmid_metadata import _mesh

_CHUNK = 1000  # articles per read/write batch (bounds memory: raw_xml blobs are big)


def backfill(path: str) -> tuple[int, int]:
    """Re-derive `mesh` from `articles.raw_xml`, populating `ui`. Returns
    (articles_scanned, mesh_rows_written). The caller-visible coverage is the
    distinct-pmid count, reported by main()."""
    conn = sqlite3.connect(path)
    try:
        if not conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                            "AND name='articles'").fetchone():
            raise SystemExit(f"ERROR: no 'articles' table in {path}")
        conn.execute("CREATE TABLE IF NOT EXISTS mesh "
                     "(pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT)")
        if "ui" not in {r[1] for r in conn.execute("PRAGMA table_info(mesh)")}:
            conn.execute("ALTER TABLE mesh ADD COLUMN ui TEXT")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_mesh_pmid ON mesh(pmid)")
        conn.execute(
            "CREATE INDEX IF NOT EXISTS idx_mesh_descriptor ON mesh(descriptor)")

        pmids = [r[0] for r in conn.execute(
            "SELECT pmid FROM articles WHERE raw_xml IS NOT NULL")]
        n_art = n_rows = 0
        for i in range(0, len(pmids), _CHUNK):
            chunk = pmids[i:i + _CHUNK]
            ph = ",".join("?" * len(chunk))
            rows = conn.execute(
                f"SELECT pmid, raw_xml FROM articles WHERE pmid IN ({ph})",
                chunk).fetchall()
            ins = []
            for pmid, raw in rows:
                try:
                    art = ET.fromstring(raw)
                except ET.ParseError:
                    continue  # keep this pmid's existing rows untouched
                n_art += 1
                ins.extend((pmid, m["descriptor"], m["major"], m.get("ui"))
                           for m in _mesh(art))
            # Rewrite only the pmids we successfully re-parsed (idempotent).
            parsed = {r[0] for r in rows}
            if parsed:
                pp = ",".join("?" * len(parsed))
                conn.execute(f"DELETE FROM mesh WHERE pmid IN ({pp})", list(parsed))
            if ins:
                conn.executemany(
                    "INSERT INTO mesh(pmid,descriptor,major,ui) VALUES (?,?,?,?)",
                    ins)
                n_rows += len(ins)
            conn.commit()
        return n_art, n_rows
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Backfill mesh.ui from articles.raw_xml in a pubmed.sqlite.")
    ap.add_argument("path", nargs="?", default="data/pubmed.sqlite",
                    help="pubmed.sqlite to backfill (default data/pubmed.sqlite)")
    args = ap.parse_args(argv)
    if not os.path.exists(args.path):
        print(f"ERROR: pubmed DB not found: {args.path}", file=sys.stderr)
        return 1
    n_art, n_rows = backfill(args.path)
    conn = sqlite3.connect(args.path)
    try:
        total = conn.execute("SELECT count(*) FROM articles").fetchone()[0]
        with_mesh = conn.execute(
            "SELECT count(DISTINCT pmid) FROM mesh").fetchone()[0]
        with_ui = conn.execute(
            "SELECT count(*) FROM mesh WHERE ui IS NOT NULL").fetchone()[0]
    finally:
        conn.close()
    pct = (with_mesh / total * 100) if total else 0.0
    print(f"mesh: {n_rows:,} rows over {with_mesh:,}/{total:,} articles "
          f"({pct:.1f}% with >=1 descriptor); {with_ui:,} rows carry a UI",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
