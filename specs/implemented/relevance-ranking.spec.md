# Spec: Relevance ranking for search_literature & search_snpedia

Status: **implemented.** Touches `mcp_server/tools.py`
(`_search_literature`, `_search_snpedia`, `_snpedia_keyword_rsids`), the corpus build
steps (`pmid_metadata.py`, `build_snpedia_db.py`), and `tests/test_tools.py`. Relates
to [[literature-fallback]] (the other `search_literature` gap).

> **Post-implementation update — `search_snpedia` removed.** The `search_snpedia`
> tool (and `_search_snpedia`, `SnpediaMatch`/`SnpediaPageOut`/`SnpediaSearchOut`,
> the `BM25_SNP_*` weights) was later removed as redundant with `query_findings`
> (see `mcp.spec.md` §1, §8). **What survives from this spec:** the `articles_fts`
> literature index + `search_literature` BM25 ranking; the `snpedia_fts` index and
> its BM25 weights *as built by* `build_search_index.py`; and **Design item 5** —
> `_snpedia_keyword_rsids` matching `query_findings`' keyword leg over `snpedia_fts`
> prose. **What's gone:** the `_search_snpedia` keyword branch and its ranked,
> paginated whole-SNPedia keyword search (`search_snpedia(keyword=…)`) — that tool
> no longer exists, so its eval cases (`search_snpedia(keyword="power")`, etc.)
> below are historical only. The `snpedia_fts` table itself is still built and used
> (by `query_findings`), so its `bm25(snpedia_fts, …)` ranking SQL is *built* but no
> longer *queried for ordering* (`query_findings` keeps its own `order_by`).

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
- `_snpedia_keyword_rsids` (backs `query_findings`'s keyword filter): unions
  `genotype_attrs.summary LIKE` with `snpedia_pages.title/raw_json LIKE`. It **does**
  reach page text — but over **raw JSON** (escaped markup and JSON keys match, not
  just prose) and unranked. The earlier "only searches the short `summary`" framing
  was wrong; the real gap is *raw-JSON noise*, the same one `_search_snpedia` has.

## Design — SQLite FTS5 + BM25

Replace the `LIKE` scans with an **FTS5** full-text index ranked by **BM25**, with
the **title weighted above the body** so a title hit outranks an incidental
body/abstract mention. FTS5 ships in the bundled `sqlite3` (Python 3.12); when the
FTS table is absent, **fall back to the current `LIKE` behaviour** (graceful
degrade, mcp.spec.md D4) so dev/tests without the index still work.

1. **Literature index.** Build an external-content FTS5 table over
   `articles(title, abstract)` in `data/pubmed.sqlite`. **`journal` is deliberately
   not indexed** — journal names (`Nature`, `Cell`) match everywhere and add noise.

   ```sql
   CREATE VIRTUAL TABLE articles_fts USING fts5(
     title, abstract, content='articles', content_rowid='rowid',
     tokenize='porter unicode61');   -- porter: 'power' also matches 'powered'
   ```

   `_search_literature` queries `articles_fts MATCH ?` and orders by
   `bm25(articles_fts, BM25_TITLE_W, BM25_ABSTRACT_W)`. Committed defaults
   `BM25_TITLE_W=10.0`, `BM25_ABSTRACT_W=1.0` (title ×10 ensures a title hit outranks
   a body-only hit) — **named constants, tune against the eval, not magic numbers**.
   `year DESC` becomes a **tiebreaker**, not the primary sort, and is still available
   as an explicit `order_by="year"`.

2. **SNPedia index.** Build an FTS5 table over the **extracted wikitext** (via the
   existing `_wikitext()`), not `raw_json`, keyed by rsID/title:

   ```sql
   CREATE VIRTUAL TABLE snpedia_fts USING fts5(rsid, title, body,
     tokenize='porter unicode61');
   ```

   `_search_snpedia` keyword branch queries `MATCH`, orders by `bm25(snpedia_fts,
   10.0, 5.0, 1.0)` — **rsid ×10 > title ×5 > body ×1** (an rsid token is a
   near-identifier match, so it outranks a title mention; named constants, tunable),
   and **paginates** with `limit`/`offset`, **default `limit=20`** (the existing page
   size — the bug was the missing offset + no ranking, not the page size) instead of a
   blind `LIMIT 20` — so all **118** "power" pages (those whose *wikitext*, not just
   `raw_json`, uses the term) are reachable, best first. (The 119th matched only a
   `raw_json` key/markup token — correctly excluded by indexing prose.)

3. **Sanitize the MATCH query + pin multi-term semantics.** Raw user input can break
   FTS5 syntax (`T/C`, `-786`, quotes). Tokenize on whitespace, escape `"`, and
   re-quote each token as a phrase, so `−786 T/C` is a safe query rather than a syntax
   error. **Terms combine with AND** (FTS5's implicit conjunction of the quoted
   tokens): `power sports` requires *both* terms present — which is higher-precision
   and actually *looser* than today's `LIKE '%power sports%'` (that required adjacency),
   so no recall regression. (**Later — list keywords.** `_fts_query` accepts
   `str | list[str]`: each list item is its own AND-group and the groups combine with
   **OR**, e.g. `["resistance training", "hypertension"]` →
   `("resistance" "training") OR ("hypertension")`. `query_findings(keyword=…)` and
   `search_literature(query=…)` take the list form; a bare string is one item, so
   string callers are unchanged.) Explicit quotes in user input are preserved as an exact
   phrase. Preserve the current "no results" semantics on no match.

4. **Build step — one function, two callers** (not an either/or). The index-population
   logic is one shared function, invoked **standalone** by `build_search_index.py` (to
   build/rebuild over the existing corpora without re-running ingest) *and* called at
   the end of each corpus builder — `pmid_metadata.py` after the `articles` upsert,
   `build_snpedia_db.py` after `genotype_attrs`/pages — so fresh ingests stay current.
   Idempotent rebuilds (`INSERT INTO …_fts(…_fts) VALUES('rebuild')` for
   external-content tables).

5. **`query_findings` keyword filter (reuse the SNPedia index).** Route
   `_snpedia_keyword_rsids`'s page-text leg through the *same* `snpedia_fts`
   (extracted wikitext): `SELECT rsid FROM snpedia_fts WHERE snpedia_fts MATCH ?`,
   replacing the `snpedia_pages.title/raw_json LIKE` scan. Keep the short
   `genotype_attrs.summary LIKE` (precise, genotype-level, not in the page index) —
   union the two as today. Here the index is used for **membership/recall**, not
   order: `query_findings` keeps its own magnitude/repute `order_by`, so BM25 *score*
   is incidental. The win is matching real prose (and porter-stemmed morphology)
   instead of raw-JSON keys/markup — fewer false positives, better recall — with the
   same `LIKE` fallback when `snpedia_fts` is absent.

## Schema / API changes

- New FTS5 tables `articles_fts` (in `pubmed.sqlite`) and `snpedia_fts` (in
  `snpedia.db`); no change to the base tables.
- `search_literature`: results ranked by relevance by default; add
  `order_by: "relevance" | "year" | "evidence"` (default `relevance`). The `score`
  (BM25) is **surfaced**, not optional — it lets the model gauge relevance strength
  and aids debugging. `LiteratureOut` otherwise unchanged.
- **`evidence_tier` consumption ([[evidence-tier]]).** `evidence_tier` rides along as
  a **returned field**; the default sort stays pure relevance (no hidden blend —
  Rule 6). `order_by="evidence"` sorts tier-desc then BM25, for explicit quality-first
  intent — which also fixes the burial case (a tier-4 paper stuck on page 2 under pure
  relevance). Retraction is hard-filtered upstream by that spec.
- `search_snpedia`: keyword branch ranked + `limit`/`offset` (**default `limit=20`**);
  `score` surfaced on `SnpediaMatch`.
- `query_findings`: **no signature change.** Its keyword filter trades `raw_json`
  LIKE for prose-level matching on `snpedia_fts` (item 5) — same results contract,
  better recall/precision.

## Files in play

- `mcp_server/tools.py` — `_search_literature`, `_search_snpedia` (MATCH + bm25 +
  sanitize + LIKE fallback); `_snpedia_keyword_rsids` (MATCH over `snpedia_fts` for
  the `query_findings` keyword filter + LIKE fallback).
- `build_search_index.py` (new, standalone) + `pmid_metadata.py` / `build_snpedia_db.py`
  (in-builder calls) — the shared index-population function, both callers (Design
  item 4), build the FTS5 tables.
- `mcp_server/schemas.py` — `score` + `evidence_tier` fields, `order_by` enum
  (`relevance | year | evidence`).
- `tests/test_tools.py` — fixtures with an FTS index.
- `specs/mcp.spec.md` §8 — note ranking once implemented.

## Verification

- Literature: `search_literature(query="power")` returns the title match (PMID
  19701646, confirmed in-mirror, "power" in title) on the **first page and above
  every body-only match** — the regression the year-desc sort caused. Falsifiable
  claim is *title-hits outrank body-only hits* (title ×10 guarantees this), **not** a
  specific top-N rank: **274** papers carry "power" in the title (many "statistical
  power" / "power calculation"), so 19701646 need not be top-5, only above all
  body-only hits.
- SNPedia: `search_snpedia(keyword="power")` returns the `rs2070744` page within a
  ranked, paginated set (not truncated out of an unranked 20). **118** pages have
  "power" in extracted wikitext (of 119 with it anywhere in `raw_json`); the **1**
  page matching only a `raw_json` key/markup token is correctly **absent** — a
  precision gain, not a coverage loss.
- `query_findings(keyword="power")`: membership matches the wikitext index — of the
  119 `raw_json`-"power" pages, the **118** with the term in prose are retained and
  the **1** raw_json-only page is dropped (the concrete false positive the switch
  removes); `genotype_attrs.summary` matches still count.
- Sanitization: a query with FTS metacharacters (`-786 T/C`) returns **without an
  FTS5 syntax error** — an *empty* result set is acceptable; a raised `fts5: syntax
  error` is a failure. (Do not assert non-empty: the corpus may hold no such phrase.)
- Regression: `order_by="year"` still returns newest-first (old behaviour preserved),
  and the **default** with no `order_by` is now relevance, not year.
- Evidence sort ([[evidence-tier]]): `order_by="evidence"` returns a tier-4
  meta-analysis above an equally-or-more-relevant tier-1 paper on the same topic,
  while `order_by="relevance"` (default) does **not** reorder by tier — proving the
  signal rides as a field and only the explicit mode sorts by it (no hidden blend).
- Fallback: with the FTS table absent, all three paths still return the current `LIKE`
  results (no crash) — and say nothing falsely about ranking.

## Caveats / non-goals

- Requires SQLite **FTS5** (present in the bundled `sqlite3`); the `LIKE` fallback
  covers the rare build without it.
- BM25 weights are committed defaults exposed as **named constants** (`BM25_TITLE_W`
  etc.), not hardcoded magic numbers — tune against the eval set, don't silently
  re-pick.
- Ranking improves *ordering*, not *coverage*: a paper absent from the mirror still
  won't appear (that's [[literature-fallback]]); a SNPedia page whose prose never
  uses the term still won't match. (`query_findings`'s keyword filter is folded in
  here — Design item 5 — moving it off `raw_json` LIKE onto the extracted-wikitext
  index, which sharpens recall/precision but is still lexical, not semantic — that's
  [[semantic-retrieval]].) A page that uses a *different word* for the concept needs
  either curated synonymy ([[mesh-enrichment]]) or embeddings ([[semantic-retrieval]]).
- Porter stemming is English-only; fine for this corpus, not a general NLP stance.
