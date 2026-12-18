#!/usr/bin/env python3
"""Build the FTS5 search indexes that back relevance ranking (specs/backlog/
relevance-ranking.spec.md).

Indexes, one shared population function each:

  * `articles_fts(title, abstract)` — an external-content FTS5 table over
    `articles` in pubmed.sqlite. `journal` is deliberately NOT indexed (journal
    names match everywhere and add noise). `search_literature` queries it and
    ranks by bm25 with the title weighted above the abstract.
  * `mesh_fts(pmid, descriptor)` — an FTS5 table over the `mesh` descriptors in
    pubmed.sqlite (`pmid` UNINDEXED — it rides along for retrieval, not matching).
    Lets the literature/findings keyword search match MeSH terms (curated-vocabulary
    recall, mesh-enrichment.spec). Built only when a `mesh` table is present.
  * `snpedia_fts(rsid, title, body)` — an FTS5 table over the EXTRACTED wikitext
    (via the same `_wikitext()` the tools use), keyed by rsID/title, in
    snpedia.db. NOT external-content: the body is a transform of `raw_json`, not
    a stored column, so it's a plain FTS5 table populated by inserts.
    `mcp_server.finding_evidence.snpedia_keyword_rsids` queries it for findings.

Both are idempotent: each builder DROPs and recreates its table, so re-running
(`build_search_index.py`, or the in-builder calls) rebuilds from scratch. For the
external-content `articles_fts` we additionally issue the `'rebuild'` command so
the index is repopulated from the current `articles` content.

This module is imported by `pmid_metadata.py` (after the articles upsert) and
`build_snpedia_db.py` (after pages/genotype_attrs), and is runnable standalone to
(re)build over existing corpora without re-running ingest:

    build_search_index.py                 # both, at the default data/ paths
    build_search_index.py --pubmed PATH    # just the literature index
    build_search_index.py --snpedia PATH   # just the snpedia index

Stdlib only.
"""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys


def _wikitext(raw_json):
    """Extract the page wikitext from a snpedia_pages.raw_json blob — the first
    revision's main slot text. Kept in sync with mcp_server.findings._wikitext /
    build_snpedia_db.wikitext (same shape)."""
    try:
        j = json.loads(raw_json)
    except (json.JSONDecodeError, TypeError):
        return None
    revs = j.get("revisions") or []
    if not revs:
        return None
    r = revs[0]
    return r.get("*") or r.get("slots", {}).get("main", {}).get("*")


def _norm_rsid(title):
    """SNPedia page titles are 'Rs<digits>'; return 'rs<digits>' (lowercased) so
    the index's rsid column carries the canonical form the tools surface.
    Falls back to the raw title when it isn't an Rs-page."""
    t = (title or "").strip()
    if len(t) > 2 and t[:2].lower() == "rs" and t[2:].isdigit():
        return "rs" + t[2:]
    return t


def build_articles_fts(conn: sqlite3.Connection) -> int:
    """(Re)build `articles_fts` over `articles(title, abstract)` in an open
    pubmed.sqlite connection. External-content (content='articles'), porter-
    stemmed. Idempotent: drops + recreates, then 'rebuild' repopulates from the
    base table. Returns the indexed row count. The caller commits."""
    conn.execute("DROP TABLE IF EXISTS articles_fts")
    conn.execute(
        "CREATE VIRTUAL TABLE articles_fts USING fts5("
        "title, abstract, content='articles', content_rowid='rowid', "
        "tokenize='porter unicode61')")
    # External-content tables are populated from the base table by the 'rebuild'
    # command (idempotent — safe to re-run).
    conn.execute("INSERT INTO articles_fts(articles_fts) VALUES('rebuild')")
    return conn.execute("SELECT count(*) FROM articles_fts").fetchone()[0]


def build_mesh_fts(conn: sqlite3.Connection) -> int:
    """(Re)build `mesh_fts(pmid UNINDEXED, descriptor)` over the `mesh` table in an
    open pubmed.sqlite connection, so the keyword search can match MeSH descriptors
    (mesh-enrichment spec). `pmid` is UNINDEXED — carried for retrieval, never a
    MATCH target. Idempotent: drops + recreates. Returns the indexed row count, or 0
    (and drops any stale table) when there is no `mesh` table. The caller commits."""
    conn.execute("DROP TABLE IF EXISTS mesh_fts")
    if not _has_table(conn, "mesh"):
        return 0
    conn.execute("CREATE VIRTUAL TABLE mesh_fts USING fts5("
                 "pmid UNINDEXED, descriptor, tokenize='porter unicode61')")
    conn.execute("INSERT INTO mesh_fts(pmid,descriptor) "
                 "SELECT pmid, descriptor FROM mesh")
    return conn.execute("SELECT count(*) FROM mesh_fts").fetchone()[0]


def build_snpedia_fts(conn: sqlite3.Connection) -> int:
    """(Re)build `snpedia_fts(rsid, title, body)` over the EXTRACTED wikitext of
    `snpedia_pages` in an open snpedia.db connection. Not external-content: the
    body is `_wikitext(raw_json)`, a transform, so rows are inserted explicitly.
    Idempotent: drops + recreates and re-inserts. Returns the indexed row count.
    The caller commits."""
    conn.execute("DROP TABLE IF EXISTS snpedia_fts")
    conn.execute(
        "CREATE VIRTUAL TABLE snpedia_fts USING fts5("
        "rsid, title, body, tokenize='porter unicode61')")
    n, batch = 0, []
    for title, raw in conn.execute("SELECT title, raw_json FROM snpedia_pages"):
        body = _wikitext(raw)
        if not body:
            continue  # only prose is indexed (drops raw_json-only key/markup noise)
        batch.append((_norm_rsid(title), title, body))
        if len(batch) >= 1000:
            conn.executemany(
                "INSERT INTO snpedia_fts(rsid,title,body) VALUES (?,?,?)", batch)
            n += len(batch)
            batch = []
    if batch:
        conn.executemany(
            "INSERT INTO snpedia_fts(rsid,title,body) VALUES (?,?,?)", batch)
        n += len(batch)
    return n


def _has_table(conn, name) -> bool:
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                        "AND name=?", (name,)).fetchone() is not None


def build_pubmed_index(path: str) -> tuple[int, int]:
    """Build articles_fts and (when a `mesh` table is present) mesh_fts in the
    pubmed.sqlite at `path`. Returns (articles_indexed, mesh_rows_indexed)."""
    conn = sqlite3.connect(path)
    try:
        if not _has_table(conn, "articles"):
            raise SystemExit(f"ERROR: no 'articles' table in {path}")
        n = build_articles_fts(conn)
        m = build_mesh_fts(conn)
        conn.commit()
        return n, m
    finally:
        conn.close()


def build_snpedia_index(path: str) -> int:
    conn = sqlite3.connect(path)
    try:
        if not _has_table(conn, "snpedia_pages"):
            raise SystemExit(f"ERROR: no 'snpedia_pages' table in {path}")
        n = build_snpedia_fts(conn)
        conn.commit()
        return n
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Build the FTS5 relevance-ranking indexes over the corpora.")
    ap.add_argument("--pubmed", nargs="?", const="data/pubmed.sqlite",
                    help="build articles_fts in this pubmed.sqlite "
                         "(default data/pubmed.sqlite when given without a value)")
    ap.add_argument("--snpedia", nargs="?", const="data/snpedia.db",
                    help="build snpedia_fts in this snpedia.db "
                         "(default data/snpedia.db when given without a value)")
    args = ap.parse_args(argv)

    # No flags -> build both at their default paths.
    pubmed = args.pubmed or ("data/pubmed.sqlite"
                             if args.snpedia is None else None)
    snpedia = args.snpedia or ("data/snpedia.db"
                               if args.pubmed is None else None)

    did = False
    if pubmed:
        if not os.path.exists(pubmed):
            print(f"ERROR: pubmed DB not found: {pubmed}", file=sys.stderr)
            return 1
        n, m = build_pubmed_index(pubmed)
        print(f"articles_fts: indexed {n:,} articles in {pubmed}", file=sys.stderr)
        if m:
            print(f"mesh_fts: indexed {m:,} MeSH rows in {pubmed}", file=sys.stderr)
        did = True
    if snpedia:
        if not os.path.exists(snpedia):
            print(f"ERROR: snpedia DB not found: {snpedia}", file=sys.stderr)
            return 1
        n = build_snpedia_index(snpedia)
        print(f"snpedia_fts: indexed {n:,} pages in {snpedia}", file=sys.stderr)
        did = True
    if not did:
        print("nothing to build", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
