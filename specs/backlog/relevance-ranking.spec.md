# Spec: Relevance ranking for search_literature & search_snpedia

Status: **proposed (backlog).** Touches `mcp_server/tools.py`
(`_search_literature`, `_search_snpedia`), the corpus build steps
(`pmid_metadata.py`, `build_snpedia_db.py`), and `tests/test_tools.py`. Relates to
[[literature-fallback]] (the other `search_literature` gap).

## Motivation

Both keyword searches **match the right record but fail to return it** — a matching
row is silently dropped by a cap + a non-relevance sort. Two confirmed cases:

1. **`search_literature(query="power")`** — PMID **19701646**, *"The −786 T/C
   polymorphism of the NOS3 gene is associated with elite performance in **power**
   sports"* (2009), has "power" in its **title**, and is in the mirror. Yet it is
   never returned: **5,139** papers match "power", the query sorts **`year DESC`**
   and caps at **≤50**, so the top results are all 2026 and a 2009 title match sits
   thousands of rows down. The single most on-point paper is unreachable.
2. **`search_snpedia(keyword="power")`** — **119** SNPedia pages contain "power";
   the tool returns the first **20** in arbitrary (rowid) order with **no ranking**.
   The `rs2070744` (NOS3) page matches but falls outside the first 20, so a carried,
   directly-relevant variant is invisible.

In both, the data connects the query to the record; the **search surface** doesn't.
Newest-first / arbitrary order is actively wrong for a topical search.

## Current behaviour (grounded)

- `_search_literature` (`mcp_server/tools.py`): `WHERE title LIKE ? OR abstract
  LIKE ?` then `ORDER BY year DESC NULLS LAST LIMIT ?` over `data/pubmed.sqlite`
  `articles`. No relevance signal — purely recency + a hard cap.
- `_search_snpedia` keyword branch: `SELECT title,raw_json FROM snpedia_pages
  WHERE raw_json LIKE ? LIMIT 20` over `data/snpedia.db`. Unranked, capped at 20,
  and matches against raw JSON (so JSON keys/markup can match, not just prose).

## Design — SQLite FTS5 + BM25

Replace the `LIKE` scans with an **FTS5** full-text index ranked by **BM25**, with
the **title weighted above the body** so a title hit outranks an incidental
body/abstract mention. FTS5 ships in the bundled `sqlite3` (Python 3.12); when the
FTS table is absent, **fall back to the current `LIKE` behaviour** (graceful
degrade, mcp.spec.md D4) so dev/tests without the index still work.

1. **Literature index.** Build a contentless/external-content FTS5 table over
   `articles(title, abstract)` (optionally `journal`) in `data/pubmed.sqlite`:

   ```sql
   CREATE VIRTUAL TABLE articles_fts USING fts5(
     title, abstract, content='articles', content_rowid='rowid',
     tokenize='porter unicode61');   -- porter: 'power' also matches 'powered'
   ```

   `_search_literature` queries `articles_fts MATCH ?` and orders by
   `bm25(articles_fts, 10.0, 1.0)` (title ×10). `year DESC` becomes a **tiebreaker**,
   not the primary sort, and is still available as an explicit `order_by="year"`.

2. **SNPedia index.** Build an FTS5 table over the **extracted wikitext** (via the
   existing `_wikitext()`), not `raw_json`, keyed by rsID/title:

   ```sql
   CREATE VIRTUAL TABLE snpedia_fts USING fts5(rsid, title, body,
     tokenize='porter unicode61');
   ```

   `_search_snpedia` keyword branch queries `MATCH`, orders by `bm25(snpedia_fts,
   5.0, 5.0, 1.0)`, and **paginates** (`limit`/`offset`) instead of a blind
   `LIMIT 20` — so all 119 "power" pages are reachable, best first.

3. **Sanitize the MATCH query.** Raw user input can break FTS5 syntax (`T/C`,
   `-786`, quotes). Wrap each term as a quoted phrase / escape `"` (e.g. tokenize on
   whitespace and re-quote), so `"−786 T/C"` is a safe phrase query rather than a
   syntax error. Preserve the current "no results" semantics on no match.

4. **Build step.** Populate the FTS index where each corpus is written:
   `pmid_metadata.py` after the `articles` upsert; `build_snpedia_db.py` after
   `genotype_attrs`/pages. Both are idempotent rebuilds (`INSERT INTO …_fts(…_fts)
   VALUES('rebuild')` for external-content tables). A standalone
   `build_search_index.py` is the alternative if we don't want to touch the corpus
   builders.

## Schema / API changes

- New FTS5 tables `articles_fts` (in `pubmed.sqlite`) and `snpedia_fts` (in
  `snpedia.db`); no change to the base tables.
- `search_literature`: results ranked by relevance by default; add
  `order_by: "relevance" | "year"` (default `relevance`). Optionally surface a
  `score`. `SnpediaSearchOut`/`LiteratureOut` shapes otherwise unchanged.
- `search_snpedia`: keyword branch ranked + `limit`/`offset` (raise the de-facto
  cap); optional `score` on `SnpediaMatch`.

## Files in play

- `mcp_server/tools.py` — `_search_literature`, `_search_snpedia` (MATCH + bm25 +
  sanitize + LIKE fallback).
- `pmid_metadata.py`, `build_snpedia_db.py` (or new `build_search_index.py`) — build
  the FTS5 tables.
- `mcp_server/schemas.py` — optional `score` fields / `order_by`.
- `tests/test_tools.py` — fixtures with an FTS index.
- `specs/mcp.spec.md` §8 — note ranking once implemented.

## Verification

- Literature: with the FTS index, `search_literature(query="power")` returns the
  title match (PMID 19701646) **near the top**, ahead of newer body-only matches —
  the exact regression the year-desc sort caused.
- SNPedia: `search_snpedia(keyword="power")` returns the `rs2070744` page within a
  ranked, paginated result set (not truncated out of an unranked 20).
- Sanitization: a query with FTS metacharacters (`-786 T/C`) returns results, not an
  error.
- Fallback: with the FTS table absent, both tools still return the current `LIKE`
  results (no crash) — and say nothing falsely about ranking.

## Caveats / non-goals

- Requires SQLite **FTS5** (present in the bundled `sqlite3`); the `LIKE` fallback
  covers the rare build without it.
- BM25 weights (title ×10) are heuristics — expose/tune, don't hardcode silently.
- Ranking improves *ordering*, not *coverage*: a paper absent from the mirror still
  won't appear (that's [[literature-fallback]]); a SNPedia page whose prose never
  uses the term still won't match (cf. `query_findings` keyword searching only the
  short genotype `summary`, not page text — a separate, related gap worth noting).
- Porter stemming is English-only; fine for this corpus, not a general NLP stance.
