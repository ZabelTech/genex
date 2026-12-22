"""Local PubMed article lookup, ranked search and literature follow-up hints."""

from __future__ import annotations

import asyncio
import os
import sqlite3
from pathlib import Path

from . import availability, config, retrieval
from .errors import GenoscopeError, NotFound
from .schemas import Article, LiteratureOut
from .sqlite_checks import has_table


_LIT_ORDER = ("relevance", "year", "evidence")
_NO_FULLTEXT = ("No full text is cached for this genome, so a keyword search has no paper to "
                "search. This says nothing about the literature. Use query_findings(keyword=...) "
                "for the abstracts its variants cite, or fetch one paper with pmid=.")


async def search_literature(query: list[str] | str | None = None,
                            max_results: int = 10,
                            include_abstract: bool = True, pmid: str | None = None,
                            offset: int = 0,
                            include_retracted: bool = True,
                            order_by: str = "relevance") -> LiteratureOut:
    if pmid is not None:
        p = retrieval.norm_pmid(pmid)
        if not p:
            raise GenoscopeError(f"invalid pmid {pmid!r}",
                                 suggestion="e.g. pmid='22499569'")
        return await asyncio.to_thread(_fetch_article, p, include_abstract, include_retracted)
    if not retrieval.terms(query):
        raise GenoscopeError("provide query or pmid")
    if order_by not in _LIT_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_LIT_ORDER)}")
    max_results = max(1, min(int(max_results), 50))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(_search_literature, query,
                                  max_results, offset, include_abstract,
                                  order_by, include_retracted)
    if out.total_matches == 0 and out.suggestion is None:
        out.suggestion = retrieval.reformulate_suggestion(query)
    return out


_ART_COLS = "pmid,title,abstract,journal,year,doi,pmcid,evidence_tier,retracted"


def _article_from_row(
    pm: sqlite3.Connection, r: sqlite3.Row, include_abstract: bool, score: float | None = None,
) -> Article:
    """A PMCID identifies an article even when its full text is unavailable.
    A BM25 score is present only for keyword hits in the text index."""
    evidence_tier = r["evidence_tier"]
    authors = [f"{a['last_name']} {a['initials'] or ''}".strip()
               for a in pm.execute(
                   "SELECT last_name,initials FROM authors WHERE pmid=? "
                   "ORDER BY ord LIMIT 20", (r["pmid"],)) if a["last_name"]]
    return Article(
        pmid=r["pmid"], title=r["title"], journal=r["journal"],
        year=r["year"], authors=authors, doi=r["doi"], pmcid=r["pmcid"],
        has_fulltext=bool(r["pmcid"]),
        abstract=r["abstract"] if include_abstract else None,
        score=score, evidence_tier=evidence_tier,
        evidence_label=retrieval.tier_label(evidence_tier),
        retracted=retrieval.row_retracted(r))


def _fetch_article(
    pmid: str, include_abstract: bool, include_retracted: bool = True,
) -> LiteratureOut:
    """Exact fetch of one article by PMID — the addressable counterpart to the
    keyword search. NotFound when the PMID isn't in the local mirror (a curated
    subset, not all of PubMed)."""
    with retrieval.pubmed() as pm:
        r = pm.execute(f"SELECT {_ART_COLS} FROM articles WHERE pmid=?",
                       (pmid,)).fetchone()
        if not r:
            raise NotFound(f"PMID {pmid} not in the local PubMed mirror",
                           entity="article", suggestion="the mirror is a curated "
                           "subset; use search_literature(query=...) to find PMIDs")
        if not include_retracted and retrieval.row_retracted(r):
            return LiteratureOut(query=f"pmid:{pmid}", total_matches=0, returned=0,
                                 articles=[], retracted_excluded=1)
        art = _article_from_row(pm, r, include_abstract)
    out = LiteratureOut(query=f"pmid:{pmid}", total_matches=1, returned=1,
                        articles=[art])
    # Exact by-PMID fetch: the caller asked for this one record in full, so it's
    # the uncapped escape hatch — never trimmed by the response-size cap.
    out._cap_exempt = True
    return out


def _search_literature(
    query: list[str] | str | None, max_results: int, offset: int, include_abstract: bool,
    order_by: str = "relevance", include_retracted: bool = True,
) -> LiteratureOut:
    with retrieval.pubmed() as pm:
        # Restrict to papers whose full text is actually CACHED (manifest
        # status='downloaded'). Without a reachable manifest, no paper qualifies as
        # full-text, so the search returns nothing rather than silently widening.
        man = config.manifest_db_path()
        cached = None
        if man and os.path.exists(man):
            try:
                pm.execute("ATTACH ? AS man", (Path(man).resolve().as_uri() + "?mode=ro",))
                cached = pm.execute("SELECT 1 FROM man.fulltext WHERE status='downloaded' "
                                    "LIMIT 1").fetchone()
            except sqlite3.Error as exc:
                raise GenoscopeError("Full-text manifest unavailable", entity="pubmed") from exc
        if cached is None:
            return LiteratureOut(query=retrieval.qdisplay(query), total_matches=0, returned=0,
                                 articles=[], suggestion=_NO_FULLTEXT)
        ft = " AND a.pmid IN (SELECT pmid FROM man.fulltext WHERE status='downloaded')"
        ret = "" if include_retracted else " AND COALESCE(a.retracted,0)=0"
        if has_table(pm, "articles_fts"):
            out = _search_literature_fts(pm, query, max_results, offset,
                                         include_abstract, order_by, ft, ret)
            if out is not None:
                out.next = _literature_next(out, query, include_abstract)
                return out
        # Fallback: no FTS index -> the original LIKE scan, newest-first. No
        # relevance/evidence signal is available, so those modes degrade to this
        # ordering rather than claim a ranking they can't produce. Terms OR'd,
        # substring per item; MeSH is not matched here (it needs mesh_fts).
        terms = retrieval.terms(query)
        like_clause, like_params = retrieval.like_or(terms, "a.title", "a.abstract")
        # `ft`/`ret` reference `a.*`; the LIKE scan aliases articles AS a too.
        base = f"FROM articles a WHERE {like_clause}{ft}"
        total = pm.execute(f"SELECT count(*) {base}{ret}", like_params).fetchone()[0]
        retracted_excluded = 0
        if ret:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {base} AND a.retracted=1", like_params).fetchone()[0]
        # `pmid` as a tiebreaker makes the year-desc order TOTAL -> stable paging.
        rows = pm.execute(
            f"SELECT {_ART_COLS} {base}{ret} "
            "ORDER BY a.year DESC NULLS LAST, a.pmid LIMIT ? OFFSET ?",
            [*like_params, max_results, offset]).fetchall()
        arts = [_article_from_row(pm, r, include_abstract) for r in rows]
    out = LiteratureOut(query=retrieval.qdisplay(query), total_matches=total,
                        returned=len(arts), articles=arts,
                        retracted_excluded=retracted_excluded)
    out.next = _literature_next(out, query, include_abstract)
    return out


def _search_literature_fts(
    pm: sqlite3.Connection, query: list[str] | str | None, max_results: int, offset: int,
    include_abstract: bool, order_by: str, ft: str, ret: str,
) -> LiteratureOut | None:
    """FTS5/BM25 keyword search over `articles_fts`, widened by MeSH-tag recall
    (mesh-enrichment spec). A paper matches when its title/abstract match the query
    (scored by bm25, title ×10 > abstract ×1) OR — when `mesh_fts` is built — when a
    MeSH descriptor matches the same keyword (curated-vocabulary recall, no extra
    parameter). The bm25 score rides a LEFT JOIN so text hits keep their score and
    rank first; MeSH-only hits have score=null and sort after (by year). Joins back
    to `articles` for the surfaced columns + the full-text restriction (`ft`) + the
    optional retraction filter (`ret`). The caller can sort by evidence tier
    and see how many retracted papers were excluded.
    Returns None on a malformed MATCH so the caller falls back to LIKE (no FTS5
    syntax error escapes)."""
    match = retrieval.fts_query(query)
    if match is None:
        return LiteratureOut(query=retrieval.qdisplay(query), total_matches=0, returned=0,
                             articles=[])
    mesh_on = has_table(pm, "mesh_fts")
    # Candidate = text hit (LEFT JOIN matched -> t.rowid not null) OR MeSH hit.
    cand = "t.rowid IS NOT NULL"
    mesh_p = []
    if mesh_on:
        cand += " OR a.pmid IN (SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?)"
        mesh_p = [match]
    # `t.score IS NULL` == MeSH-only hit -> always ranked after scored text hits.
    if order_by == "year":
        order = "a.year DESC NULLS LAST, (t.score IS NULL), t.score, a.pmid"
    elif order_by == "evidence":
        order = ("a.evidence_tier DESC NULLS LAST, (t.score IS NULL), t.score, "
                 "a.year DESC NULLS LAST, a.pmid")
    else:  # relevance (default)
        order = "(t.score IS NULL), t.score, a.year DESC NULLS LAST, a.pmid"
    cnt_join = ("LEFT JOIN (SELECT rowid FROM articles_fts WHERE articles_fts MATCH ?) "
                "t ON t.rowid = a.rowid")
    sel_join = ("LEFT JOIN (SELECT rowid, bm25(articles_fts, ?, ?) AS score "
                "FROM articles_fts WHERE articles_fts MATCH ?) t ON t.rowid = a.rowid")
    try:
        cbase = f"FROM articles a {cnt_join} WHERE ({cand}){ft}"
        total = pm.execute(f"SELECT count(*) {cbase}{ret}",
                           [match, *mesh_p]).fetchone()[0]
        retracted_excluded = 0
        if ret:
            retracted_excluded = pm.execute(
                f"SELECT count(*) {cbase} AND a.retracted=1",
                [match, *mesh_p]).fetchone()[0]
        rows = pm.execute(
            f"SELECT {', '.join('a.' + c for c in _ART_COLS.split(','))}, "
            f"t.score AS score FROM articles a {sel_join} "
            f"WHERE ({cand}){ft}{ret} ORDER BY {order} LIMIT ? OFFSET ?",
            [retrieval.BM25_TITLE_W, retrieval.BM25_ABSTRACT_W, match, *mesh_p,
             max_results, offset]).fetchall()
    except sqlite3.OperationalError:
        return None  # malformed MATCH -> caller's LIKE fallback (no syntax error out)
    arts = [_article_from_row(pm, r, include_abstract, score=r["score"]) for r in rows]
    return LiteratureOut(query=retrieval.qdisplay(query), total_matches=total,
                         returned=len(arts), articles=arts,
                         retracted_excluded=retracted_excluded)


def _literature_next(
    out: LiteratureOut, query: list[str] | str | None, include_abstract: bool,
) -> list[str]:
    if not out.articles:
        return []
    nxt = []
    if not include_abstract:
        nxt.append(f"search_literature(pmid={out.articles[0].pmid!r})")
    if availability.has_genotype_attrs():
        nxt.append(f"query_findings(keyword={query!r})")
    return nxt
