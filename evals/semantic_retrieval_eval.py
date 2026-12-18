#!/usr/bin/env python3
"""Gate eval for [[semantic-retrieval]] (specs/backlog/semantic-retrieval.spec.md §Gate).

Question the gate asks: does the SHIPPED lexical + MeSH retrieval actually miss
in-mirror papers on vocabulary-mismatch queries at a rate worth adding a vector store
+ external embedding API? And — if it misses — is the gap closable cheaply by
reformulating to the formal term (which the model in the loop can do, and a local
MeSH entry-term map could do), rather than by dense embeddings?

Method (MeSH descriptor = relevance oracle, no human labels):
  For each (lay synonym query, formal MeSH descriptor):
    relevant      = papers in the mirror tagged with that descriptor
    recall_lexical = relevant reachable by a substring match of the SYNONYM
                     (what search_literature's text leg does)
    recall_current = relevant reachable by text OR the MeSH leg on the SYNONYM
                     (the SHIPPED _search_literature candidate set)
    recall_reform  = relevant reachable by the MeSH leg on the FORMAL term
                     (what one reformulation recovers via the EXISTING MeSH index —
                      the cheap, local alternative to dense retrieval)

By default retrieval is measured at the candidate level over the whole `articles` corpus
(the full-text-cache restriction + top-k paging of the tool are bypassed, so this is
pure recall, not ranking or cache coverage). Reuses mcp_server.retrieval.fts_query so the
MeSH/text legs behave exactly as shipped.

    .venv/bin/python evals/semantic_retrieval_eval.py [data/pubmed.sqlite]

The ranked, cache-restricted gate runs offline.
    python -m evals.semantic_retrieval_eval --frozen
"""
from __future__ import annotations

import asyncio
import csv
import hashlib
import json
import os
import sqlite3
import sys
import tempfile
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from mcp_server.retrieval import fts_query  # noqa: E402

# (lay/synonym query a user might type, formal MeSH descriptor for the same concept).
# Chosen so the query vocabulary differs from the MeSH descriptor text — the exact
# synonymy/paraphrase case dense retrieval targets.
PAIRS = [
    ("heart attack", "Myocardial Infarction"),
    ("high blood pressure", "Hypertension"),
    ("breast cancer", "Breast Neoplasms"),
    ("colon cancer", "Colorectal Neoplasms"),
    ("prostate cancer", "Prostatic Neoplasms"),
    ("lung cancer", "Lung Neoplasms"),
    ("hardening of the arteries", "Atherosclerosis"),
    ("lou gehrig's disease", "Amyotrophic Lateral Sclerosis"),
    ("sugar diabetes", "Diabetes Mellitus, Type 2"),
    ("memory loss", "Memory Disorders"),
    ("kidney failure", "Renal Insufficiency, Chronic"),
    ("longevity", "Longevity"),
    ("aerobic capacity", "Oxygen Consumption"),
    ("blood clot", "Thrombosis"),
    ("liver scarring", "Liver Cirrhosis"),
]


def _match_pmids(c, fts_table, query):
    """PMIDs whose `fts_table` matches `query` via fts_query (None-safe)."""
    m = fts_query(query)
    if not m:
        return set()
    try:
        return {r[0] for r in c.execute(
            f"SELECT pmid FROM {fts_table} WHERE {fts_table} MATCH ?", (m,))}
    except sqlite3.OperationalError:
        return set()


# These PMIDs and relevance judgments are fixed before ranking. No term in
# "Myocardial Infarction" occurs in the text of either designated MeSH hit.
FROZEN = Path(__file__).resolve().parents[1] / "tests" / "data" / "evidence"
PAGES = [str(n) for n in range(91000001, 91000011)]
REQUIRED = {
    "oxytocin": PAGES,
    "empathy": ["91000001"],
    "heart attack": ["91000013"],
    "Myocardial Infarction": ["91000012", "91000013"],
}


def _frozen_mirror(root):
    """Build both FTS indexes and the cache manifest from one reviewable TSV."""
    from build_search_index import build_pubmed_index
    from pmid_metadata import DDL

    path = FROZEN / "literature.tsv"
    expected = json.loads((FROZEN / "manifest.json").read_text())["sha256"][path.name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"{path.name} checksum mismatch")
    pubmed, cache = root / "pubmed.sqlite", root / "manifest.sqlite"
    with closing(sqlite3.connect(pubmed)) as db, db, path.open() as corpus:
        db.executescript(DDL)
        db.execute("ATTACH ? AS cache", (str(cache),))
        db.execute("CREATE TABLE cache.fulltext(pmid TEXT PRIMARY KEY, pmcid TEXT, status TEXT)")
        for paper in csv.DictReader(corpus, delimiter="\t"):
            db.execute("INSERT INTO articles(pmid,title,abstract,year,pmcid) "
                       "VALUES (:pmid,:title,:abstract,:year,'PMC'||:pmid)", paper)
            db.execute("INSERT INTO mesh(pmid,descriptor) VALUES (:pmid,:mesh)", paper)
            db.execute("INSERT INTO cache.fulltext VALUES (:pmid,'PMC'||:pmid,:status)", paper)
    if build_pubmed_index(pubmed) != (13, 13):
        raise ValueError("expected 13 text records and 13 MeSH descriptors")
    return {"PUBMED_DB": str(pubmed), "FULLTEXT_MANIFEST": str(cache),
            "GENOSCOPE_USAGE_LOG": "off"}


async def frozen_eval():
    """Fail on missed top-ten hits, extra hits, fallback to LIKE or unstable paging."""
    from mcp_server.schemas import LiteratureOut
    from mcp_server.tools import search_literature

    async def page(query, size=10, offset=0):
        out = await search_literature(query=query, max_results=size, offset=offset,
                                      include_abstract=False)
        if not isinstance(out, LiteratureOut):
            raise AssertionError(f"{query!r}: {out}")
        want = REQUIRED[query]
        if (out.truncated or out.total_matches != len(want)
                or out.returned != len(out.articles)
                or any(a.abstract is not None for a in out.articles)):
            raise AssertionError(f"{query!r} offset {offset}: invalid page {out}")
        ids = [a.pmid for a in out.articles]
        if "91000011" in ids:
            raise AssertionError(f"{query!r}: full text was never cached for 91000011")
        expected = want[offset:offset + size]
        if ids != expected:
            raise AssertionError(f"{query!r} offset {offset}: expected {expected}, got {ids}")
        mesh_only = query in ("empathy", "Myocardial Infarction")
        if any((a.score is None) != mesh_only for a in out.articles):
            raise AssertionError(f"{query!r}: unexpected retrieval path")
        return out.articles

    with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, _frozen_mirror(Path(tmp))):
        for query in REQUIRED:
            hits = await page(query)
            if query == "oxytocin":
                halves = await page(query, 5) + await page(query, 5, 5)
                if (halves != hits or len({a.pmid for a in halves}) != 10
                        or hits[4].score != hits[5].score or hits[4].year != hits[5].year):
                    raise AssertionError("two five-hit pages must preserve all ten tied hits")
            print(f"{query!r} matches={len(hits)}/{len(REQUIRED[query])} "
                  "mismatches=0 abstentions=0")


def main(argv=None) -> int:
    if (sys.argv[1:] if argv is None else argv) == ["--frozen"]:
        asyncio.run(frozen_eval())
        return 0
    path = (argv or sys.argv[1:] or ["data/pubmed.sqlite"])[0]
    c = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    have_mesh_fts = c.execute(
        "SELECT 1 FROM sqlite_master WHERE name='mesh_fts'").fetchone()
    have_art_fts = c.execute(
        "SELECT 1 FROM sqlite_master WHERE name='articles_fts'").fetchone()
    if not (have_mesh_fts and have_art_fts):
        print("ERROR: mesh_fts/articles_fts not built — run build_search_index.py",
              file=sys.stderr)
        return 1

    print(f"corpus: {path}\n")
    hdr = f"{'query':26}{'descr-tagged':>13}{'lexical':>9}{'+MeSH':>8}{'reform':>8}"
    print(hdr); print("-" * len(hdr))
    rows = []
    for syn, descr in PAIRS:
        relevant = {r[0] for r in c.execute(
            "SELECT DISTINCT pmid FROM mesh WHERE descriptor=? COLLATE NOCASE",
            (descr,))}
        if not relevant:
            print(f"{syn:26}{'(descriptor not in mirror)':>38}")
            continue
        like = f"%{syn}%"
        lexical = {r[0] for r in c.execute(
            "SELECT pmid FROM articles WHERE title LIKE ? OR abstract LIKE ?",
            (like, like))}
        mesh_syn = _match_pmids(c, "mesh_fts", syn)
        current = lexical | mesh_syn
        reform = _match_pmids(c, "mesh_fts", descr)   # MeSH leg on the FORMAL term
        n = len(relevant)
        r_lex = len(relevant & lexical) / n
        r_cur = len(relevant & current) / n
        r_ref = len(relevant & reform) / n
        rows.append((r_lex, r_cur, r_ref))
        print(f"{syn:26}{n:>13}{r_lex:>9.0%}{r_cur:>8.0%}{r_ref:>8.0%}")

    if rows:
        n = len(rows)
        avg = lambda i: sum(r[i] for r in rows) / n
        print("-" * len(hdr))
        print(f"{'MEAN recall (n=%d)' % n:26}{'':>13}"
              f"{avg(0):>9.0%}{avg(1):>8.0%}{avg(2):>8.0%}")
        print("\nlexical = substring match of the synonym; +MeSH = shipped lexical OR "
              "MeSH-leg on the synonym;\nreform = MeSH-leg on the formal descriptor "
              "(what one reformulation recovers, no dense retrieval).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
