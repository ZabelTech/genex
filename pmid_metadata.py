#!/usr/bin/env python3
"""Download full PubMed metadata for a list of PMIDs into SQLite.

Takes PMIDs from stdin (the TSV emitted by rsid_to_pmid.py, or a bare list of
PMIDs) or from file path arguments, fetches the complete PubMed record for each
via NCBI E-utilities efetch (db=pubmed, retmode=xml), and stores it in SQLite:
structured, queryable columns (title, abstract, journal, authors, MeSH, ...)
plus a faithful re-serialization of each article's XML (lossless in content,
though not byte-identical to NCBI's response) so nothing is dropped. Stdlib only.

  rsid_to_pmid.py rs6025 ... | pmid_metadata.py -o pubmed.sqlite

NCBI etiquette: set NCBI_EMAIL and (optionally) NCBI_API_KEY in the environment,
or pass --email / --api-key, to identify yourself and raise the rate limit.
"""

from __future__ import annotations

import argparse
import os
import re
import sqlite3
import sys
import xml.etree.ElementTree as ET
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from itertools import islice
from typing import TypedDict

import build_pubtypes
import ncbi_eutils as ncbi
from mcp_server.artifacts import Counts

USER_AGENT = "pmid_metadata/1.0 (+https://github.com/; stdlib urllib)"

EFETCH_BATCH = 200         # PMIDs per efetch POST
PMID_RE = re.compile(r"^\d+$")
RSID_RE = re.compile(r"^rs\d+$", re.IGNORECASE)
TSV_HEADER = "rsid\tpmid\tsource"


# ─── Input ────────────────────────────────────────────────────────────────
def read_lines(paths: list[str]) -> list[str]:
    """Lines from the given files, or from stdin if none."""
    if not paths:
        return sys.stdin.read().splitlines()
    out: list[str] = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            out.extend(fh.read().splitlines())
    return out


def extract_pmids(lines: list[str]) -> tuple[list[str], int]:
    """Pull PMIDs from rsid_to_pmid.py TSV (pmid column) or a bare list.

    Deduped in first-seen order. Returns (pmids, skipped_count)."""
    seen: set[str] = set()
    out: list[str] = []
    skipped = 0
    for raw in lines:
        line = raw.strip()
        if not line or line == TSV_HEADER:
            continue
        # TSV row "rsid<TAB>pmid<TAB>source" -> column 1; else the line itself.
        tok = line.split("\t")[1].strip() if "\t" in line else line
        if not tok:
            continue  # no-hit TSV row (empty pmid) — not an error
        if not PMID_RE.match(tok):
            skipped += 1
            if RSID_RE.match(tok):
                # No-hit TSV row "rsid<TAB><TAB>" whose empty pmid/source columns
                # were dropped by the strip() above, leaving just the rsid.
                # Expected (that rsid has no publications), not malformed input.
                print(f"NOTE: {tok} has no PMID", file=sys.stderr)
            else:
                print(f"WARNING: skipping non-PMID token: {tok!r}", file=sys.stderr)
            continue
        if tok not in seen:
            seen.add(tok)
            out.append(tok)
    return out, skipped


# ─── efetch + XML parsing ─────────────────────────────────────────────────
def _text(el: ET.Element | None) -> str | None:
    if el is None:
        return None
    s = "".join(el.itertext()).strip()
    return s or None


def _year(article: ET.Element) -> int | None:
    pubdate = article.find(".//Journal/JournalIssue/PubDate")
    if pubdate is None:
        return None
    y = _text(pubdate.find("Year"))
    if y and y.isdigit():
        return int(y)
    medline = _text(pubdate.find("MedlineDate"))  # e.g. "1998 Dec-1999 Jan"
    if medline:
        m = re.search(r"\d{4}", medline)
        if m:
            return int(m.group(0))
    return None


class _Author(TypedDict):
    ord: int
    last_name: str | None
    fore_name: str | None
    initials: str | None
    collective_name: str | None
    affiliation: str | None


class _MeshDescriptor(TypedDict):
    descriptor: str
    ui: str | None
    major: int


class _Article(TypedDict):
    pmid: str
    title: str | None
    abstract: str | None
    journal: str | None
    journal_iso: str | None
    year: int | None
    volume: str | None
    issue: str | None
    pages: str | None
    doi: str | None
    pmcid: str | None
    language: str | None
    raw_xml: str
    authors: list[_Author]
    mesh: list[_MeshDescriptor]
    keywords: list[str]
    pub_types: list[str]


def _own_id(article: ET.Element, kind: str) -> str | None:
    """An ID of the article itself. Each work in its ReferenceList lists IDs as well."""
    for parent in ("PubmedData", "BookDocument", "PubmedBookData"):
        v = _text(article.find(f"{parent}/ArticleIdList/ArticleId[@IdType='{kind}']"))
        if v:
            return v
    return None


def parse_article(article: ET.Element) -> _Article | None:
    """Parse one <PubmedArticle>/<PubmedBookArticle> into a record dict, or None
    if it carries no PMID."""
    pmid = _text(article.find(".//MedlineCitation/PMID")) \
        or _text(article.find(".//BookDocument/PMID"))
    if not pmid:
        return None

    art = article.find(".//MedlineCitation/Article")
    journal = art.find("Journal") if art is not None else None

    rec: _Article = {
        "pmid": pmid,
        "title": _text(article.find(".//Article/ArticleTitle"))
                 or _text(article.find(".//BookDocument/ArticleTitle"))
                 or _text(article.find(".//Book/BookTitle")),
        "abstract": _abstract(article),
        "journal": _text(journal.find("Title")) if journal is not None else None,
        "journal_iso": (_text(journal.find("ISOAbbreviation"))
                        if journal is not None else None),
        "year": _year(article),
        "volume": _text(article.find(".//JournalIssue/Volume")),
        "issue": _text(article.find(".//JournalIssue/Issue")),
        "pages": _text(article.find(".//Pagination/MedlinePgn")),
        "doi": (_own_id(article, "doi")
                or _text(article.find(".//ELocationID[@EIdType='doi']"))),
        "pmcid": _own_id(article, "pmc"),
        "language": _text(article.find(".//Article/Language")),
        # Faithful re-serialization (lossless content, not byte-identical).
        "raw_xml": ET.tostring(article, encoding="unicode"),
        "authors": _authors(article),
        "mesh": _mesh(article),
        "keywords": [k for k in (_text(e) for e in article.findall(".//KeywordList/Keyword")) if k],
        "pub_types": [p for p in (_text(e) for e in article.findall(".//PublicationTypeList/PublicationType")) if p],
    }
    return rec


def _abstract(article: ET.Element) -> str | None:
    parts: list[str] = []
    for ab in article.findall(".//Abstract/AbstractText"):
        txt = "".join(ab.itertext()).strip()
        if not txt:
            continue
        label = ab.get("Label")
        parts.append(f"{label}: {txt}" if label else txt)
    return "\n".join(parts) or None


def _authors(article: ET.Element) -> list[_Author]:
    out: list[_Author] = []
    for i, au in enumerate(article.findall(".//AuthorList/Author")):
        out.append({
            "ord": i,
            "last_name": _text(au.find("LastName")),
            "fore_name": _text(au.find("ForeName")),
            "initials": _text(au.find("Initials")),
            "collective_name": _text(au.find("CollectiveName")),
            "affiliation": _text(au.find(".//AffiliationInfo/Affiliation")),
        })
    return out


def _mesh(article: ET.Element) -> list[_MeshDescriptor]:
    out: list[_MeshDescriptor] = []
    for mh in article.findall(".//MeshHeadingList/MeshHeading/DescriptorName"):
        name = _text(mh)
        if name:
            out.append({"descriptor": name, "ui": mh.get("UI"),
                        "major": 1 if mh.get("MajorTopicYN") == "Y" else 0})
    return out


def fetch_batch(pmids: list[str], params: dict[str, str],
                min_interval: float) -> list[_Article]:
    """efetch one batch of PMIDs and parse them into records."""
    data = {**params, "db": "pubmed", "retmode": "xml", "id": ",".join(pmids)}
    raw = ncbi.request(f"{ncbi.EUTILS}/efetch.fcgi", data=data,
                       user_agent=USER_AGENT, min_interval=min_interval)
    root = ET.fromstring(raw)
    if root.tag != "PubmedArticleSet" or root.find(".//ERROR") is not None:
        raise ValueError("Invalid PubMed batch response")
    records = []
    for article in root.findall("PubmedArticle") + root.findall("PubmedBookArticle"):
        rec = parse_article(article)
        if rec is not None:
            records.append(rec)
    return records


# ─── SQLite ────────────────────────────────────────────────────────────────
DDL = """
CREATE TABLE IF NOT EXISTS articles (
    pmid        TEXT PRIMARY KEY,
    title       TEXT,
    abstract    TEXT,
    journal     TEXT,
    journal_iso TEXT,
    year        INTEGER,
    volume      TEXT,
    issue       TEXT,
    pages       TEXT,
    doi         TEXT,
    pmcid       TEXT,
    language    TEXT,
    raw_xml     TEXT,
    fetched_utc TEXT,
    evidence_tier INTEGER,
    retracted     INTEGER
);
CREATE TABLE IF NOT EXISTS authors  (pmid TEXT, ord INTEGER, last_name TEXT,
    fore_name TEXT, initials TEXT, collective_name TEXT, affiliation TEXT);
CREATE TABLE IF NOT EXISTS mesh     (pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT);
CREATE TABLE IF NOT EXISTS keywords (pmid TEXT, keyword TEXT);
CREATE TABLE IF NOT EXISTS pub_types(pmid TEXT, pub_type TEXT);
CREATE TABLE IF NOT EXISTS meta     (key TEXT PRIMARY KEY, value TEXT);
CREATE INDEX IF NOT EXISTS idx_authors_pmid   ON authors(pmid);
CREATE INDEX IF NOT EXISTS idx_mesh_pmid       ON mesh(pmid);
CREATE INDEX IF NOT EXISTS idx_mesh_descriptor ON mesh(descriptor);
CREATE INDEX IF NOT EXISTS idx_keywords_pmid   ON keywords(pmid);
CREATE INDEX IF NOT EXISTS idx_pub_types_pmid  ON pub_types(pmid);
"""

_CHILD_TABLES = ("authors", "mesh", "keywords", "pub_types")


def upsert(conn: sqlite3.Connection, rec: _Article, fetched_utc: str) -> None:
    """Replace all rows for rec['pmid'] across every table (idempotent re-fetch)."""
    pmid = rec["pmid"]
    for tbl in _CHILD_TABLES:
        conn.execute(f"DELETE FROM {tbl} WHERE pmid = ?", (pmid,))
    # Evidence tier + retraction flag from the already-parsed pub_types (the
    # same rules are used by build_pubtypes.py for an offline refresh).
    evidence_tier, retracted = build_pubtypes.tier_and_retracted(rec["pub_types"])
    conn.execute(
        "INSERT OR REPLACE INTO articles(pmid,title,abstract,journal,journal_iso,"
        "year,volume,issue,pages,doi,pmcid,language,raw_xml,fetched_utc,"
        "evidence_tier,retracted) "
        "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (pmid, rec["title"], rec["abstract"], rec["journal"], rec["journal_iso"],
         rec["year"], rec["volume"], rec["issue"], rec["pages"], rec["doi"],
         rec["pmcid"], rec["language"], rec["raw_xml"], fetched_utc,
         evidence_tier, retracted))
    conn.executemany(
        "INSERT INTO authors(pmid,ord,last_name,fore_name,initials,collective_name,"
        "affiliation) VALUES (?,?,?,?,?,?,?)",
        [(pmid, a["ord"], a["last_name"], a["fore_name"], a["initials"],
          a["collective_name"], a["affiliation"]) for a in rec["authors"]])
    conn.executemany("INSERT INTO mesh(pmid,descriptor,major,ui) VALUES (?,?,?,?)",
                     [(pmid, m["descriptor"], m["major"], m.get("ui"))
                      for m in rec["mesh"]])
    conn.executemany("INSERT INTO keywords(pmid,keyword) VALUES (?,?)",
                     [(pmid, k) for k in rec["keywords"]])
    conn.executemany("INSERT INTO pub_types(pmid,pub_type) VALUES (?,?)",
                     [(pmid, p) for p in rec["pub_types"]])


# ─── main ──────────────────────────────────────────────────────────────────
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Download full PubMed metadata for PMIDs into SQLite.")
    ap.add_argument("paths", nargs="*", metavar="FILE",
                    help="files of PMIDs / rsid_to_pmid.py TSV (default: stdin)")
    ap.add_argument("-o", "--output", default="pubmed.sqlite", metavar="PATH",
                    help="SQLite database to write/extend (default: pubmed.sqlite)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="contact email for NCBI E-utilities (or $NCBI_EMAIL)")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="NCBI API key for a higher rate limit (or $NCBI_API_KEY)")
    ap.add_argument("--workers", type=int, default=6,
                    help="concurrent efetch batches (default 6). The shared "
                         "throttle still caps the aggregate at NCBI's rate limit.")
    ap.add_argument("--report", metavar="PATH", help="write JSON item counts for the upload worker")
    args = ap.parse_args(argv)

    try:
        lines = read_lines(args.paths)
    except OSError as e:
        print(f"ERROR: could not read input: {e}", file=sys.stderr)
        return 2
    pmids, skipped = extract_pmids(lines)
    if not pmids:
        print(f"ERROR: no valid PMIDs to fetch ({skipped} skipped).",
              file=sys.stderr)
        return 2

    params = ncbi.etiquette_params("pmid_metadata", args.email, args.api_key)
    interval = ncbi.rate_interval(args.api_key)

    print(f"Fetching metadata for {len(pmids)} PMID(s) ...", file=sys.stderr)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")

    conn = sqlite3.connect(args.output)
    try:
        # Verify an existing corpus before modifying it or contacting NCBI.
        existing = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        try:
            if "articles" in existing:
                conn.execute("SELECT evidence_tier,retracted FROM articles LIMIT 0")
            if "mesh" in existing:
                conn.execute("SELECT ui FROM mesh LIMIT 0")
        except sqlite3.OperationalError as exc:
            print(f"ERROR: incompatible PubMed schema ({exc}). Rebuild into a fresh database.",
                  file=sys.stderr)
            return 1
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)

        fetched: set[str] = set()
        failed_batches = 0
        batches = [pmids[i:i + EFETCH_BATCH]
                   for i in range(0, len(pmids), EFETCH_BATCH)]
        n_batches = len(batches)
        # Fetch batches concurrently (I/O-bound); the thread-safe throttle keeps
        # the aggregate request rate under NCBI's cap. Only this main thread
        # writes to SQLite (single writer) — workers just fetch + parse. Each
        # batch is committed on arrival, so a failure rolls back only that batch.
        done_n = 0
        # Bounded sliding window. Submitting all batches up front and holding their
        # futures until the loop ends retains every finished batch's parsed records
        # (each carrying a full raw_xml blob), so memory grows with the corpus and
        # OOMs at whole-genome scale (~158k PMIDs killed an 8 GB host at ~batch 300).
        # Keeping only ~2x workers batches in flight caps peak memory regardless of
        # corpus size; results are freed as each future is popped.
        window = max(2, args.workers) * 2
        pending = iter(batches)
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            inflight = {pool.submit(fetch_batch, b, params, interval): b
                        for b in islice(pending, window)}
            while inflight:
                done, _ = wait(inflight, return_when=FIRST_COMPLETED)
                for fut in done:
                    batch = inflight.pop(fut)
                    done_n += 1
                    try:
                        records = fut.result()
                        if any(rec["pmid"] not in batch for rec in records):
                            raise ValueError("Unexpected PMID")
                        for rec in records:
                            upsert(conn, rec, now)
                        conn.commit()
                        fetched.update(rec["pmid"] for rec in records)
                    except Exception as e:  # noqa: BLE001 — degrade this batch, keep going
                        conn.rollback()
                        failed_batches += 1
                        print(f"WARNING: efetch batch failed ({len(batch)} PMIDs): {e}",
                              file=sys.stderr)
                    if done_n % 20 == 0 or done_n == n_batches:
                        print(f"  {done_n}/{n_batches} batches, {len(fetched)} records",
                              file=sys.stderr)
                    nb = next(pending, None)
                    if nb is not None:
                        inflight[pool.submit(fetch_batch, nb, params, interval)] = nb

        missing = [p for p in pmids if p not in fetched]
        conn.executemany("INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)", [
            ("updated_utc", now), ("efetch_db", "pubmed"), ("tool", "pmid_metadata"),
            ("last_requested", str(len(pmids))), ("last_fetched", str(len(fetched))),
            ("last_missing", str(len(missing))),
        ])
        conn.commit()
        # Rebuild the FTS5 indexes over the (now-current) corpus so a fresh ingest
        # stays searchable by relevance (relevance-ranking spec §4) and by MeSH tag
        # (mesh-enrichment spec) without a manual step. mesh_fts is built alongside
        # articles_fts so the keyword/MeSH surface is symmetric on every upload.
        if fetched:
            try:
                import build_search_index
                n_idx = build_search_index.build_articles_fts(conn)
                n_mesh = build_search_index.build_mesh_fts(conn)
                conn.commit()
                print(f"  articles_fts: indexed {n_idx} articles", file=sys.stderr)
                if n_mesh:
                    print(f"  mesh_fts: indexed {n_mesh} MeSH rows", file=sys.stderr)
            except Exception as e:  # noqa: BLE001 — indexes optional (LIKE fallback)
                print(f"WARNING: could not build search indexes: {e}",
                      file=sys.stderr)
    finally:
        conn.close()

    print(f"Done: {len(fetched)}/{len(pmids)} PMID(s) fetched into {args.output}; "
          f"{len(missing)} missing, {failed_batches} batch(es) failed.",
          file=sys.stderr)
    if missing:
        preview = ", ".join(missing[:20]) + (" ..." if len(missing) > 20 else "")
        print(f"WARNING: no PubMed record returned for: {preview}", file=sys.stderr)

    # An omitted record is not proof of unavailability. Without an explicit
    # negative response we cannot tell an incomplete batch from a deleted ID.
    Counts(len(pmids), len(fetched), 0, len(missing)).write(args.report)
    # Fail loud only if nothing at all was fetched.
    if not fetched:
        print("ERROR: no records fetched.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
