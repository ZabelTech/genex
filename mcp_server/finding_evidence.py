"""Keyword matching and paper-type evidence for SNPedia findings."""

from __future__ import annotations

import re
import sqlite3
from collections.abc import Collection, Iterable, Iterator, Mapping, Sequence
from contextlib import closing
from dataclasses import dataclass

from . import config, coordinates, retrieval, trait_rules
from .errors import NotFound
from .schemas import Evidence, Finding
from .sqlite_checks import has_table

type Keyword = str | list[str] | None
type PaperTier = tuple[int, bool]


def meets_minimum_grade(grade: str, minimum: str) -> bool:
    """Compare two known grades using the discovery evidence floor."""
    return trait_rules.GRADE_ORDER[grade] <= trait_rules.GRADE_ORDER[minimum]


def annotation_key(f: Finding) -> tuple:
    """Distinguish annotations sharing a variant, even when both match its call."""
    return (f.type, f.id, f.genotype or "", f.magnitude is None, f.magnitude or 0.0,
            f.repute is None, f.repute or "", f.summary is None, f.summary or "",
            f.gene is None, f.gene or "", f.variant_id or "")


def findings_pmids(sn: sqlite3.Connection, rsids: Iterable[str]) -> dict[str, list[str]]:
    """rsid -> sorted distinct SNPedia-cited PMIDs, for the given rsIDs (mcp.spec.md
    §8). Joins each rsID's SNPedia page (title 'Rs<digits>') to
    `snpedia_references`, so a finding ships with its evidence
    handles. {} if the citation tables aren't present."""
    if not (has_table(sn, "snpedia_references") and has_table(sn, "snpedia_pages")):
        return {}
    title_to_rsid = {f"Rs{r[2:]}": r for r in rsids}
    titles = list(title_to_rsid)
    out: dict[str, set[str]] = {}
    for i in range(0, len(titles), 900):
        chunk = titles[i:i + 900]
        ph = ",".join("?" * len(chunk))
        for row in sn.execute(
                f"SELECT p.title AS title, r.pmid AS pmid FROM snpedia_pages p "
                "JOIN snpedia_references r ON r.page_id=p.page_id "
                f"WHERE p.title IN ({ph}) AND r.pmid IS NOT NULL AND r.pmid<>''",
                chunk):
            rs = title_to_rsid.get(row["title"])
            if rs:
                out.setdefault(rs, set()).add(str(row["pmid"]))
    return {k: sorted(v) for k, v in out.items()}


def snpedia_keyword_rsids(sn: sqlite3.Connection, keyword: Keyword) -> set[str]:
    """rsIDs whose SNPedia annotation matches `keyword` — its genotype `summary`
    OR its page (matched over the EXTRACTED wikitext via `snpedia_fts`, not
    raw_json; relevance-ranking spec §5). Membership only — order is irrelevant
    here (query_findings keeps its own order_by). Routing the page leg through
    the FTS index matches real prose (porter-stemmed) instead of raw_json keys/
    markup: better recall, fewer false positives. Falls back to the raw_json LIKE
    scan when `snpedia_fts` is absent. The abstract layer is handled separately
    (a cited paper whose abstract matches becomes its own type='pmid' finding).
    `keyword` is str | list[str]: list items are OR'd, whitespace within an item is
    AND (the page leg) / a substring (the summary leg) — see `retrieval.fts_query`/`retrieval.like_or`."""
    terms = retrieval.terms(keyword)
    if not terms:
        return set()
    rsids: set[str] = set()
    sclause, sparams = retrieval.like_or(terms, "summary")
    for (r,) in sn.execute(
            f"SELECT DISTINCT rsid FROM genotype_attrs WHERE {sclause}", sparams):
        if r:
            rsids.add(r)
    if has_table(sn, "snpedia_fts"):
        match = retrieval.fts_query(keyword)
        if match:
            try:
                for (rsid,) in sn.execute(
                        "SELECT rsid FROM snpedia_fts WHERE snpedia_fts MATCH ?",
                        (match,)):
                    rr = coordinates.exact_rsid(rsid)
                    if rr:
                        rsids.add(rr)
            except sqlite3.OperationalError:
                pass  # malformed MATCH -> no page-text matches (summary leg stands)
    elif has_table(sn, "snpedia_pages"):
        pclause, pparams = retrieval.like_or(terms, "title", "raw_json")
        for (title,) in sn.execute(
                f"SELECT title FROM snpedia_pages WHERE {pclause}", pparams):
            rr = coordinates.exact_rsid(title)
            if rr:
                rsids.add(rr)
    return rsids


def _mesh_match_pmids(pm: sqlite3.Connection, keyword: Keyword) -> set[str] | None:
    """PMIDs whose MeSH descriptors match `keyword` — curated-vocabulary recall
    (mesh-enrichment spec, Consumer A: tag match, not thesaurus expansion). Prefers
    the `mesh_fts` index (porter-stemmed, AND-tokenized via `retrieval.fts_query`, same
    surface as the title/abstract search); falls back to a token-AND LIKE over the
    `mesh` table when the index isn't built. Returns the matching PMID set, an empty
    set when the keyword has no usable tokens, or None when the corpus carries no
    MeSH data at all (so the caller skips the MeSH leg rather than claiming a miss)."""
    if has_table(pm, "mesh_fts"):
        m = retrieval.fts_query(keyword)
        if not m:
            return set()
        try:
            return {r[0] for r in pm.execute(
                "SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?", (m,))}
        except sqlite3.OperationalError:
            pass  # malformed MATCH -> fall through to the LIKE scan
    if has_table(pm, "mesh"):
        # per item: token-AND over descriptor; items OR'd (mirrors retrieval.fts_query).
        groups, params = [], []
        for item in retrieval.terms(keyword):
            toks = [t for t in re.split(r"\s+", item) if t]
            if not toks:
                continue
            groups.append("(" + " AND ".join(["descriptor LIKE ?"] * len(toks)) + ")")
            params += [f"%{t}%" for t in toks]
        if not groups:
            return set()
        return {r[0] for r in pm.execute(
            f"SELECT DISTINCT pmid FROM mesh WHERE {' OR '.join(groups)}", params)}
    return None


def _citing_rsids(rsids: Iterable[str]) -> dict[str, set[str]]:
    """Only citations on a carried variant's SNPedia page can support a finding."""
    titles = {f"Rs{r[2:]}": r for r in rsids}
    cited: dict[str, set[str]] = {}  # carried rsIDs citing each PMID
    with closing(config.connect_ro("snpedia")) as sn:
        if not (has_table(sn, "snpedia_pages")
                and has_table(sn, "snpedia_references")):
            return {}
        page_rsid: dict[int, str] = {}
        tl = list(titles)
        for i in range(0, len(tl), 900):
            ch = tl[i:i + 900]
            ph = ",".join("?" * len(ch))
            for row in sn.execute(f"SELECT page_id,title FROM snpedia_pages "
                                  f"WHERE title IN ({ph})", ch):
                rr = titles.get(row["title"])
                if rr:
                    page_rsid[row["page_id"]] = rr
        pids = list(page_rsid)
        for i in range(0, len(pids), 900):
            page_ids = pids[i:i + 900]
            ph = ",".join("?" * len(page_ids))
            for row in sn.execute("SELECT page_id,pmid FROM snpedia_references "
                                  f"WHERE page_id IN ({ph}) AND pmid IS NOT NULL "
                                  "AND pmid<>''", page_ids):
                rr = page_rsid.get(row["page_id"])
                if rr:
                    cited.setdefault(str(row["pmid"]), set()).add(rr)
    return cited


@dataclass(frozen=True, slots=True)
class _Article:
    pmid: str
    title: str | None
    abstract: str | None
    year: int | None
    journal: str | None
    tier: int | None
    retracted: bool | None


def _matching_articles(
    pm: sqlite3.Connection, cited: Collection[str], keyword: Keyword, terms: Sequence[str],
) -> Iterator[_Article]:
    allp = sorted(cited)
    # MeSH-tag recall: cited papers whose descriptors match the keyword, even
    # when the title/abstract don't (mesh-enrichment spec). Scoped to the
    # cited set so the per-batch predicate stays bounded.
    mesh_hit = _mesh_match_pmids(pm, keyword)
    mesh_hit = (mesh_hit & set(cited)) if mesh_hit else set()
    like_clause, like_params = retrieval.like_or(terms, "abstract", "title")
    for i in range(0, len(allp), 900):
        ch = allp[i:i + 900]
        ph = ",".join("?" * len(ch))
        mh = [p for p in ch if p in mesh_hit]
        cond = like_clause
        params = [*ch, *like_params]
        if mh:
            cond += f" OR pmid IN ({','.join('?' * len(mh))})"
            params += mh
        for r in pm.execute(
                "SELECT pmid,title,abstract,year,journal,evidence_tier,retracted FROM articles "
                f"WHERE pmid IN ({ph}) AND ({cond})", params):
            yield _Article(str(r["pmid"]), r["title"], r["abstract"], r["year"],
                           r["journal"], r["evidence_tier"], retrieval.row_retracted(r))


def _filter_articles(
    articles: Iterable[_Article], include_retracted: bool,
) -> tuple[dict[str, _Article], int]:
    """A missing tier has no bearing on the retraction flag."""
    kept = {}
    excluded = 0
    for paper in articles:
        retracted = paper.retracted
        if retracted and not include_retracted:
            excluded += 1
            continue
        kept[paper.pmid] = paper
    return kept, excluded


def _publication_types(pm: sqlite3.Connection, pmids: Collection[str]) -> dict[str, list[str]]:
    ptypes: dict[str, list[str]] = {}
    if pmids and has_table(pm, "pub_types"):
        matched = sorted(pmids)
        for i in range(0, len(matched), 900):
            ch = matched[i:i + 900]
            ph = ",".join("?" * len(ch))
            for r in pm.execute("SELECT pmid,pub_type FROM pub_types "
                                f"WHERE pmid IN ({ph}) ORDER BY pmid,pub_type", ch):
                ptypes.setdefault(str(r["pmid"]), []).append(r["pub_type"])
    return ptypes


def pmid_findings(
    carried: Sequence[Finding], keyword: Keyword, include_retracted: bool = True,
) -> tuple[list[Finding], int]:
    """type='pmid' findings: papers cited by the user's carried variants whose title
    or abstract matches `keyword` — OR whose MeSH descriptors match it (curated-
    vocabulary recall, mesh-enrichment spec; `_mesh_match_pmids`). Each is anchored
    to a carried variant (variant_id, the highest-magnitude one citing it); content =
    the abstract; year/journal/
    pub_types/evidence_tier carry the evidence signal. `pmids` (this paper's own
    reference list) is deferred until reference extraction (mcp.spec.md §8) — null
    for now. Retracted papers are returned by default and flagged `retracted`
    (include_retracted=False drops them and counts them instead). `keyword` is
    str | list[str]: list items OR'd, whitespace within an item
    AND (MeSH) / a substring (title/abstract). Returns (findings, retracted_excluded)."""
    terms = retrieval.terms(keyword)
    if not carried or not terms:
        return [], 0
    anchor: dict[str, Finding] = {}  # highest-magnitude finding for each rsID
    for f in carried:
        cur = anchor.get(f.id)
        if cur is None or (-(f.magnitude or 0.0), annotation_key(f)) < (
                -(cur.magnitude or 0.0), annotation_key(cur)):
            anchor[f.id] = f
    cited = _citing_rsids(anchor)
    if not cited:
        return [], 0
    try:
        with retrieval.pubmed() as pm:
            articles = _matching_articles(pm, cited, keyword, terms)
            meta, retracted_excluded = _filter_articles(articles, include_retracted)
            ptypes = _publication_types(pm, meta)
    except NotFound:
        return [], 0
    out = []
    for pmid in sorted(meta):
        paper = meta[pmid]
        a = min((anchor[r] for r in cited[pmid]),
                key=lambda f: (-(f.magnitude or 0.0), f.id))
        out.append(Finding(
            type="pmid", id=pmid, variant_id=a.id, summary=paper.title, content=paper.abstract,
            pmids=None, gene=a.gene, chrom=a.chrom, pos=a.pos, genotype=a.genotype,
            year=paper.year, journal=paper.journal, pub_types=ptypes.get(pmid) or None,
            evidence_tier=paper.tier, evidence_label=retrieval.tier_label(paper.tier),
            retracted=paper.retracted))
    return out, retracted_excluded


def _grade_from_tiers(usable_tiers: Sequence[int]) -> str:
    """A/B/C/D from the tiers of the non-retracted, in-corpus cited papers."""
    if not usable_tiers:
        return "D"
    t = max(usable_tiers)
    return "A" if t >= 4 else "B" if t == 3 else "C"


def _snpedia_basis(n: int, m: int, r: int, best_tier: int | None) -> str:
    """The exact genotype/genoset evidence basis string (spec §4). n = distinct cited
    PMIDs, m = those in the corpus (retracted included), r = retracted among m,
    best_tier = max tier over the usable (m - r) papers or None."""
    if n == 0:
        return "cites no papers"
    head = f"cites {n} {'paper' if n == 1 else 'papers'}"
    if m == 0:
        return f"{head}; none in local corpus"
    out = f"{head}; {m} in local corpus"
    if r > 0:
        out += f" ({r} retracted, excluded)"
    if m - r <= 0 or best_tier is None:
        return out + ", none usable"
    return out + f", best is {retrieval.TIER_LABEL[best_tier]} (tier {best_tier})"


def _pmid_sort(pmid: str) -> int:
    return int(pmid) if str(pmid).isdigit() else 10 ** 18


def pubmed_tier_map(pmids: Iterable[str]) -> dict[str, PaperTier] | None:
    """pmid -> (tier, retracted) for local articles, or None without a corpus."""
    try:
        with retrieval.pubmed() as pm:
            out: dict[str, PaperTier] = {}
            allp = sorted(pmids)
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]
                ph = ",".join("?" * len(ch))
                for r in pm.execute("SELECT pmid,evidence_tier,retracted FROM articles "
                                    f"WHERE pmid IN ({ph})", ch):
                    t = r["evidence_tier"]
                    out[str(r["pmid"])] = (int(t) if t is not None else 1,
                                           bool(r["retracted"]))
            return out
    except NotFound:
        return None


def grade_citations(cited: Sequence[str], tiers: Mapping[str, PaperTier]) -> Evidence:
    """Evidence for one genotype/genoset from its cited PMIDs and the tier map."""
    found = {p: tiers[p] for p in cited if p in tiers}
    usable = {p: t for p, (t, ret) in found.items() if not ret}
    r = len(found) - len(usable)
    best = max(usable.values()) if usable else None
    pmids = sorted(usable, key=lambda p: (-usable[p], _pmid_sort(p)))
    return Evidence(grade=_grade_from_tiers(list(usable.values())),
                    basis=_snpedia_basis(len(cited), len(found), r, best), pmids=pmids)
