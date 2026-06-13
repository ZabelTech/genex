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

Retrieval is measured at the candidate level over the whole `articles` corpus
(the full-text-cache restriction + top-k paging of the tool are bypassed, so this is
pure recall, not ranking or cache coverage). Reuses mcp_server.tools._fts_query so the
MeSH/text legs behave exactly as shipped.

    .venv/bin/python evals/semantic_retrieval_eval.py [data/pubmed.sqlite]
"""
from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from mcp_server.tools import _fts_query  # noqa: E402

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
    """PMIDs whose `fts_table` matches `query` via _fts_query (None-safe)."""
    m = _fts_query(query)
    if not m:
        return set()
    try:
        return {r[0] for r in c.execute(
            f"SELECT pmid FROM {fts_table} WHERE {fts_table} MATCH ?", (m,))}
    except sqlite3.OperationalError:
        return set()


def main(argv=None) -> int:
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
