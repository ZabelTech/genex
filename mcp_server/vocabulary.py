"""list_vocabulary: the polygenic topics and MeSH descriptors that the resources
`genome://prs/topics` and `genome://mesh` expose, searchable and paged, for clients whose
model cannot read resources (api-upgrades spec Part 2). The resources stay unchanged; this
module has its own queries because the resource helpers cap before returning, and a test
asserts the full lists are equal so the two cannot drift."""

from __future__ import annotations

import asyncio
from contextlib import closing
from typing import ClassVar

from pydantic import BaseModel, PrivateAttr

from . import config
from .app import mcp
from .errors import GenoscopeError
from .schemas import Capped, ErrorOut
from .tools import _has_columns, _has_table, tool_guard

KINDS = ("prs_topics", "mesh")
_DEFAULT_LIMIT = 50
_MAX_LIMIT = 200
NOTE_NO_PRS = "no PRS source built (run build_prs_models.py)"
NOTE_NO_MESH = "this corpus carries no MeSH data"


class VocabularyEntry(BaseModel):
    """One vocabulary term. `prs_topics` fills name/score_count/traits; `mesh` fills
    name/ui/n/major_n; fields that do not apply to the kind are null."""
    name: str
    score_count: int | None = None
    traits: list[str] | None = None
    ui: str | None = None
    n: int | None = None
    major_n: int | None = None


def _hooks(kind, contains, limit, offset, total, entries) -> list[str]:
    nxt = []
    kept = offset + len(entries)
    if kept < total and entries:
        args = [f"kind={kind!r}"]
        if contains is not None:
            args.append(f"contains={contains!r}")
        if limit != _DEFAULT_LIMIT:
            args.append(f"limit={limit}")
        args.append(f"offset={kept}")
        nxt.append(f"list_vocabulary({', '.join(args)})")
    if kind == "prs_topics" and entries:
        nxt.append(f"polygenic_scores(topics=[{entries[0].name!r}])")
    return nxt


class VocabularyOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "entries"
    kind: str
    total_matches: int                 # after `contains`, before paging
    entries: list[VocabularyEntry]
    notes: list[str] = []
    next: list[str] = []
    _page: tuple = PrivateAttr(None)   # (contains, limit, offset) for rebuilding `next`

    def cap(self, budget: int, offset: int = 0):
        """As Capped.cap, but `next` is handled so it fits and resumes correctly: while
        measuring, `next` carries the longest hooks a truncated page can have (a paging
        hook is certain once entries are shed); afterwards it is rebuilt to resume right
        after the entries actually kept (a stale hook would skip the dropped ones)."""
        if self._page is None:
            return super().cap(budget, offset)
        contains, limit, off = self._page
        original = self.next
        self.next = _hooks(self.kind, contains, limit, off, 10 ** 9, self.entries)
        res = super().cap(budget, offset)
        if res is None and self.truncated:
            self.next = _hooks(self.kind, contains, limit, off, self.total_matches,
                               self.entries)
        else:
            self.next = original
        return res


def _prs_topics(contains) -> tuple[list[VocabularyEntry], list[str]]:
    with closing(config.connect_ro("prs")) as prs:
        if not _has_table(prs, "prs_score_topics"):
            return [], [NOTE_NO_PRS]
        rows = prs.execute(
            "SELECT topic, count(DISTINCT score_id) AS score_count "
            "FROM prs_score_topics GROUP BY topic "
            "ORDER BY score_count DESC, topic").fetchall()
        out = []
        for r in rows:
            tr = prs.execute(
                "SELECT DISTINCT s.trait_reported FROM prs_score_topics t "
                "JOIN prs_scores s ON s.score_id=t.score_id "
                "WHERE t.topic=? AND s.trait_reported IS NOT NULL "
                "ORDER BY s.trait_reported", (r["topic"],)).fetchall()
            traits = [e["trait_reported"] for e in tr]
            if contains and not (contains in r["topic"].lower()
                                 or any(contains in t.lower() for t in traits)):
                continue
            out.append(VocabularyEntry(name=r["topic"], score_count=r["score_count"],
                                       traits=traits))
        return out, []


def _mesh(contains) -> tuple[list[VocabularyEntry], list[str]]:
    with closing(config.connect_ro("pubmed")) as pm:
        if not _has_table(pm, "mesh"):
            return [], [NOTE_NO_MESH]
        # A corpus built before build_mesh.py has no `ui` column; its terms still list.
        ui = "MAX(ui)" if _has_columns(pm, "mesh", "ui") else "NULL"
        rows = pm.execute(
            f"SELECT descriptor, {ui} AS ui, count(*) AS n, "
            "COALESCE(sum(major),0) AS major_n FROM mesh "
            "GROUP BY descriptor ORDER BY n DESC, descriptor").fetchall()
    return [VocabularyEntry(name=r["descriptor"], ui=r["ui"], n=r["n"], major_n=r["major_n"])
            for r in rows if not contains or contains in (r["descriptor"] or "").lower()], []


def _list_vocabulary(kind, contains, limit, offset) -> VocabularyOut:
    entries, notes = (_prs_topics if kind == "prs_topics" else _mesh)(
        contains.lower() if contains else None)
    total = len(entries)
    page = entries[offset:offset + limit]
    out = VocabularyOut(kind=kind, total_matches=total, entries=page, notes=notes,
                        next=_hooks(kind, contains, limit, offset, total, page))
    out._page = (contains, limit, offset)
    return out


@mcp.tool()
@tool_guard
async def list_vocabulary(kind: str, contains: str | None = None, limit: int = 50,
                          offset: int = 0) -> VocabularyOut | ErrorOut:
    """Use when you cannot read the resources `genome://prs/topics` or `genome://mesh`
    (your client does not expose resources) and need the exact vocabulary words: the
    polygenic topics that `polygenic_scores(topics=...)` accepts, or the MeSH descriptors
    that `query_findings(keyword=...)` and `search_literature` match. Milliseconds; the
    same data as the resources, not a new list.
    Returns `entries`, `total_matches` (the filtered count) and `next`: the call for the
    next page, plus a ready `polygenic_scores` call for the first topic.
    Parameters: `kind` is required and is 'prs_topics' (entries carry `score_count` and
    `traits`, most scores first) or 'mesh' (entries carry `ui`, `n` documents and
    `major_n`, most frequent first). `contains` (default none) is a case-insensitive
    substring filter; for topics it also matches the trait labels. `limit` 50 (clamped
    1-200) with `offset` 0 page the filtered list; `more_results` gives the next call.
    Failures: a missing `kind`, or any value but those two, is a structured error listing
    the choices; a database file that was never built is a `not_found` error, while a
    built file with no table is an empty result plus a note."""
    if kind not in KINDS:
        raise GenoscopeError(f"invalid kind {kind!r}; choose one of {list(KINDS)}",
                             entity="kind")
    contains = (contains or "").strip() or None
    limit = max(1, min(int(limit), _MAX_LIMIT))
    offset = max(0, int(offset))
    return await asyncio.to_thread(_list_vocabulary, kind, contains, limit, offset)
