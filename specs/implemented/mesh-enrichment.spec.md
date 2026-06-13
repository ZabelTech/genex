# Spec: MeSH enrichment — curated-vocabulary recall (keyword match + UI backfill)

Status: **implemented.** Local, no network. The MeSH terms `pmid_metadata.py`
already persists are made *searchable*: the existing keyword/query of
`query_findings` and `search_literature` now matches MeSH descriptors too — **no new
parameter** — and the full controlled vocabulary is exposed as a resource. Touches
`pmid_metadata.py`, `build_mesh.py` (new), `build_search_index.py`,
`mcp_server/tools.py`, `mcp_server/resources.py`, `data/pubmed.sqlite`. The local,
curated sibling of [[semantic-retrieval]] — same target, different mechanism.

## Motivation

Lexical search ([[relevance-ranking]]) matches the words an author used; MeSH matches
the *concepts an NLM indexer assigned*. The gap is concrete — PMID `19701646`
("…elite performance in **power sports**") is tagged `Athletic Performance`,
`Resistance Training`, `Polymorphism, Single Nucleotide`, … so a search for
`"strength training"` lexically misses it but its MeSH tags catch it. MeSH is
**human-curated synonymy** (`"heart attack"` → `Myocardial Infarction`) — a free,
local, deterministic recall bridge.

## What was already in place (corrected from the original proposal)

The original draft assumed MeSH was *parsed-and-discarded* and proposed a new table.
That was stale: `pmid_metadata.py` **already** parses MeSH with its major-topic flag
(`_mesh`, `.//MeshHeadingList/MeshHeading/DescriptorName`) and persists it to
`mesh(pmid, descriptor, major)`, populated idempotently per-pmid on every upsert.
Verified against the live corpus: **1,723,257** rows over **125,163 / 156,993 =
79.7%** of articles (the ~20% gap is MEDLINE indexing lag), **16,864** distinct
descriptors. So "materialize once" was done; the real work was making it *matchable*
and adding the descriptor UI it didn't capture.

The top descriptors confirm the design's noise/temper assumptions: `Humans` tags
122,261 papers (always `major=0`) — useless as a filter; but `Polymorphism, Single
Nucleotide` is `major` on 22,130 of 61,545 — the major flag genuinely discriminates.

## Design (as built)

1. **UI backfill + descriptor index** (`build_mesh.py`, new). `pmid_metadata._mesh`
   now also captures the `UI` attribute (e.g. `D055070`); the schema gains a `mesh.ui`
   column and `idx_mesh_descriptor`. `build_mesh.py` re-derives every article's MeSH
   rows from the stored `articles.raw_xml` — adding `ui` to the already-populated
   corpus **without re-downloading** — reusing the one `_mesh` parser. Idempotent;
   `pmid_metadata.py` migrates the `ui` column on older DBs so re-ingest stays valid.

2. **`mesh_fts` index** (`build_search_index.py`). A new FTS5 table
   `mesh_fts(pmid UNINDEXED, descriptor)` over the `mesh` table (porter-stemmed, the
   same tokenizer/`_fts_query` sanitization as the title/abstract search), built
   alongside `articles_fts`. Built only when a `mesh` table exists; absent → the query
   side degrades to a token-AND `LIKE` over `mesh`.

3. **Consumer A — keyword matches MeSH, no new parameter** (`mcp_server/tools.py`).
   The existing `keyword`/`query` is matched against MeSH descriptors via
   `_mesh_match_pmids` (mesh_fts MATCH, LIKE fallback):
   - **`query_findings`** (`_pmid_findings`): a cited paper becomes a `type="pmid"`
     finding when its title/abstract **OR** its MeSH descriptors match the keyword.
     Scoped to the cited set so the per-batch predicate stays bounded.
   - **`search_literature`** (`_search_literature_fts`): the candidate set is widened
     to *text-hit OR MeSH-hit*. The bm25 score rides a LEFT JOIN, so text hits keep
     their score and rank first; **MeSH-only hits carry `score=null` and sort after**
     (by year). Full-text restriction + retraction filter + pagination/`total_matches`
     all still apply. (The no-FTS `LIKE` fallback path stays text-only.)

   The SNPedia leg of `query_findings` is unchanged — SNPedia pages aren't MeSH-tagged
   (MeSH is a PubMed concept), so MeSH recall applies to the PMID/literature side only.

4. **Vocabulary resource** (`mcp_server/resources.py`). `genome://mesh` returns the
   full controlled vocabulary — every descriptor with `ui`, document frequency `n`,
   and `major_n` — most frequent first. This is what makes Consumer A usable without
   thesaurus expansion: a caller (or model) reads the vocabulary and picks a precise
   descriptor to use as the keyword. It honours the response-size cap via a shared
   `_cap_list` shed (most-frequent kept, `truncated`/`truncation` set — never a silent
   cut; `total_descriptors` stays the true count); raise
   `GENOSCOPE_MAX_RESPONSE_CHARS` for the whole ~17k-term dump.

## Schema / API changes

- `mesh` gains a `ui` column + `idx_mesh_descriptor` (back-compatible; migrated).
- New `mesh_fts(pmid, descriptor)` FTS5 table in `data/pubmed.sqlite`.
- **No dedicated MeSH parameter.** `query_findings`/`search_literature` match MeSH
  through the existing keyword/query — a deliberate choice over a `mesh=` parameter, so
  MeSH recall is automatic and the model needn't know a separate knob. (The keyword/
  query args were later broadened to `list[str] | str` for OR-of-items — see
  [[relevance-ranking]] §3 — which the MeSH leg inherits via `_fts_query`; a bare
  string is unchanged.)
- New resource `genome://mesh`.

## Files in play

- `pmid_metadata.py` — `_mesh` captures `ui`; `mesh` DDL + insert carry `ui`;
  `idx_mesh_descriptor`; `ui`-column migration.
- `build_mesh.py` (new) — `raw_xml` → `mesh` re-derivation with `ui` (the backfill).
- `build_search_index.py` — `build_mesh_fts`; built within `build_pubmed_index`.
- `mcp_server/tools.py` — `_mesh_match_pmids`; MeSH leg in `_pmid_findings` and
  `_search_literature_fts`; updated tool docstrings.
- `mcp_server/resources.py` — `genome://mesh` + `_mesh_vocabulary` + generic `_cap_list`.
- `tests/test_tools.py` — MeSH fixtures + recall/ordering/resource/fallback tests.

## Verification

- `query_findings(keyword="Social Behavior")` surfaces cited PMID 20724662 (tagged
  that descriptor, words absent from its title/abstract), anchored to carried rs53576.
- `search_literature(query="Hypertension")` returns the full-text-cached PMID 125
  (MeSH-tagged), with `score=null` (matched on MeSH, not text).
- `search_literature(query="empathy")` returns the text hit (123, scored) **above**
  the MeSH-only hit (300, `score=null`).
- `genome://mesh` lists descriptors most-frequent-first with `ui`/`n`/`major_n`, and
  sheds to the response cap (`truncated=True`, `total_descriptors` unchanged) under a
  tight budget — never a silent cut.
- The MeSH leg still works without `mesh_fts` (token-AND `LIKE` fallback over `mesh`).
- Real corpus: `build_mesh.py` reports 79.7% MeSH coverage and the UI-row count;
  `build_search_index.py --pubmed` reports the `mesh_fts` row count.

## Relationship to other specs

- **[[semantic-retrieval]]** — same vocabulary-mismatch target, opposite mechanism
  (curated/local/deterministic vs learned/external/fuzzy). MeSH is tried first (local,
  free); the two compose — MeSH as an extra sparse signal alongside a future dense leg,
  and embeddings still help where MeSH lacks a descriptor or coverage (the ~20%).
- **[[evidence-tier]]** — shares the persist-from-`raw_xml` mechanism; both derive a
  field once from the stored XML.
- **[[relevance-ranking]]** — the lexical baseline this widens; MeSH rides the same
  `_fts_query` sanitization and (for literature) the same bm25-ranked surface.

## Caveats / non-goals

- **Tag match, not thesaurus expansion (Consumer B deferred).** The keyword matches
  descriptor *text*: `"hypertension"` → `Hypertension`, but `"heart attack"` does **not**
  reach `Myocardial Infarction`. True free-text → descriptor expansion needs the NLM
  MeSH entry-term vocabulary loaded once (still local, no per-query network) — deferred.
  The `genome://mesh` resource is the interim bridge: read the vocabulary, pick the
  descriptor. The captured `ui` is the stable key Consumer B will join on.
- **Indexing lag.** ~20% of articles (new/ahead-of-print) carry no MeSH yet; MeSH is
  *additive* recall, never a replacement for lexical/semantic matching.
- **Check-tag noise.** Ubiquitous descriptors (`Humans`, `Male`, `Female`) match
  almost everything; a bare keyword equal to one is low-precision by design. The
  `major_n`/`n` in the vocabulary resource let a caller avoid them.
- **`search_literature`'s no-FTS `LIKE` fallback stays text-only** (MeSH there needs
  `mesh_fts`); `query_findings`' MeSH leg works either way (its scope is small).
- **Not a quality signal.** MeSH is topical — orthogonal to study design
  ([[evidence-tier]]); it finds candidates, it does not rank trustworthiness.
