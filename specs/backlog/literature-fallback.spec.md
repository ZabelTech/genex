# Spec: Literature mirror gap — transparent coverage + SNPedia-cited fallback

Status: **proposed.** Source: `improvements.spec.md` A-P2. Touches
`mcp_server/tools.py` (`search_literature`) and `mcp_server/schemas.py`. Stays
**fully local** (v1 constraint; no external PubMed call — that's `pubmed_search`,
out of scope §17).

## Motivation

`search_literature` queries `data/pubmed.sqlite`, which is a **curated subset**,
not all of PubMed. The session repeatedly got `total_matches=0` for papers that
genuinely exist — and the zero is **silent**: the model can't tell "no such paper"
from "real paper, not in our mirror." So it under-reports the evidence base for
load-bearing claims without knowing it's doing so.

## Current behavior (grounded)

`_search_literature` (`mcp_server/tools.py:340-363`) `LIKE`-matches `title` /
`abstract` in the local `articles` table and returns `total_matches` /`returned`.
There's no statement that the corpus is partial, and no path to the wider evidence
base. Meanwhile SNPedia pages **do** cite PMIDs, already extracted into
`snpedia_references(page_id, pmid)` and surfaced on `query_findings` snpedia
findings via `_findings_pmids` (the former `search_snpedia` tool that also exposed
them has been removed — see `mcp.spec.md` §1).

## Design

Two changes, both local and honest:

1. **Always declare the corpus is curated.** Add a `corpus` note to
   `LiteratureOut` — the mirror's total article count and an explicit
   "this is a curated subset of PubMed, not exhaustive" flag — so a low/zero result
   is never read as authoritative absence. Cheap: one `SELECT count(*) FROM
   articles` (or a cached constant).

2. **rsID-aware fallback to SNPedia-cited PMIDs.** Add an optional `rsid` parameter
   to `search_literature`. When given (or when a text query returns few hits and
   the caller passes an rsID), pull that rsID's cited PMIDs from
   `snpedia_references` (join `snpedia_pages.title = 'Rs'+digits` → `page_id` →
   PMIDs, mirroring `_findings_pmids`'s rsID→PMID join) and, for each:
   - if the PMID **is** in the local `articles` table → return the full `Article`
     (title/abstract/etc.), as today;
   - if it **is not** → return a stub `Article` flagged `in_mirror=False` with just
     the PMID, marked "cited by SNPedia, not in local mirror."

   So the model always sees the *full set* of SNPedia-cited evidence for a variant,
   with each item labelled mirrored vs. not — instead of silently missing the
   un-mirrored ones.

3. **No external fetch.** Retrieving the un-mirrored abstracts requires the
   external `pubmed_search` (§17 A, out of scope). This spec stops at **surfacing
   the PMIDs**; fetching them is a clean follow-on once the external tools land.

## Schema / API changes

- `LiteratureOut`: add `corpus: { total_articles: int, curated_subset: bool }` and
  keep `total_matches`/`returned`.
- `Article`: add `in_mirror: bool` (default `True`); allow title/abstract/etc. to be
  `None` for un-mirrored stubs.
- `search_literature(query, ..., rsid: str | None = None)` — `query` becomes
  optional when `rsid` is supplied.

## Files in play

- `mcp_server/tools.py` — `corpus` count; rsID→PMID fallback in
  `_search_literature` (reuse the `Rs<digits>` normalization + `snpedia_references`
  join from `_findings_pmids`).
- `mcp_server/schemas.py` — `LiteratureOut.corpus`, `Article.in_mirror`.
- `tests/test_tools.py` — fixtures for a cited-but-un-mirrored PMID.

## Verification

- Query with zero local hits → response still states `corpus.curated_subset=True`
  and the mirror size (no bare `total_matches=0`).
- `search_literature(rsid="rs1815739")` → returns the SNPedia-cited PMIDs; those in
  `articles` come back full (`in_mirror=True`), the rest as flagged stubs
  (`in_mirror=False`), so none are silently dropped.
- An rsID with no SNPedia page → structured empty result, clearly labelled.

## Caveats / non-goals

- Stays local: un-mirrored PMIDs are **named, not fetched** (Rule 11 — surface the
  gap, don't paper over it). Full retrieval waits on the external `pubmed_search`.
- SNPedia's citations are themselves a curated view (`improvements.spec.md` C) —
  "cited by SNPedia" ≠ "complete literature." The `corpus`/`in_mirror` flags make
  that boundary visible rather than pretending completeness.
