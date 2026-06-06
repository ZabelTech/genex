# Spec: MeSH enrichment — curated-vocabulary recall (expansion + filter)

Status: **proposed (backlog).** Local, no network for the first cut. Persists the
curated MeSH terms `pmid_metadata.py` already parses-and-discards, then uses them to
close *vocabulary-mismatch* recall gaps **without embeddings**. Touches
`pmid_metadata.py`, a new `build_mesh.py`, `data/pubmed.sqlite`, and
`mcp_server/tools.py` (`_search_literature`). The **local, curated sibling** of
[[semantic-retrieval]] — same target, different mechanism (see Relationship).

## Motivation

Lexical search ([[relevance-ranking]]) matches the words an author used; MeSH matches
the *concepts an NLM indexer assigned*. The gap is concrete — PMID `19701646`:

- **Title:** "…elite performance in **power sports**".
- **MeSH descriptors:** `Athletic Performance`, `Resistance Training`, `Sports`,
  `Athletes`, `Nitric Oxide Synthase Type III`, `Polymorphism, Single Nucleotide`, …
- **Major topics** (`MajorTopicYN='Y'`): `Athletic Performance`,
  `Polymorphism, Single Nucleotide`, `Resistance Training`.

A search for `"strength training"` or `"exercise capacity"` lexically *misses* this
paper, but its MeSH `Resistance Training` / `Athletic Performance` catch it. MeSH is
**human-curated synonymy** (`"heart attack"` → `Myocardial Infarction`,
`"high blood pressure"` → `Hypertension`) — a free, local, deterministic way to bridge
vocabulary mismatch.

## Current behaviour (grounded)

- `pmid_metadata.py` **already parses** MeSH at
  `.//MeshHeadingList/MeshHeading/DescriptorName` (line 176, incl. the
  `MajorTopicYN` attribute) — then the `articles` schema/INSERT **discard it**, exactly
  like `pub_types` ([[evidence-tier]]). No re-download needed; `raw_xml` backfills.
- MeSH coverage over the corpus: **125,163 / 156,993 = 79.7%** carry ≥1
  `<MeshHeading>`. The ~20% gap is MEDLINE **indexing lag** — new / ahead-of-print
  articles aren't indexed yet (an honest, surfaced gap, not an error).
- No tool uses MeSH today; recall depends entirely on the author's wording.

## Design

1. **Materialize once** (mirrors [[evidence-tier]]'s parse-and-persist). A new
   `build_mesh.py` scans `articles.raw_xml`, reusing the existing line-176 parse, into
   a side table:

   ```sql
   CREATE TABLE article_mesh (
     pmid       TEXT NOT NULL,
     descriptor TEXT NOT NULL,   -- e.g. "Resistance Training"
     ui         TEXT,            -- MeSH descriptor UI, e.g. D055070
     major      INTEGER NOT NULL,-- 1 if MajorTopicYN='Y', else 0
     PRIMARY KEY (pmid, descriptor)
   );
   CREATE INDEX ix_mesh_descriptor ON article_mesh(descriptor);
   ```

   One function, two callers (as in [[evidence-tier]] / [[relevance-ranking]]):
   standalone `build_mesh.py` to backfill the existing 156,993 rows, plus a call from
   `pmid_metadata.py` so fresh ingests stay current. Idempotent.

2. **Consumer A — tag filter + major-topic boost (local, no extra vocab).** Works with
   only the per-article tags above:
   - `search_literature(mesh="Resistance Training")` → restrict/boost to papers tagged
     with that descriptor;
   - boost papers where the matched concept is a **major** topic over an incidental
     mention (the `major` flag) — "centrally about NOS3 polymorphism," not name-drop.

3. **Consumer B — query expansion (needs the MeSH thesaurus, follow-on).** Map a
   free-text query → descriptor via MeSH **entry terms** (synonyms), then retrieve by
   tag: `"heart attack"` → `Myocardial Infarction` → all papers tagged with it. This
   needs the NLM MeSH descriptor/entry-term vocabulary loaded once (a local file, still
   no per-query network). **Out of scope for the first cut** — ships after Consumer A
   proves the tags are worth expanding against.

## Relationship to other specs

- **[[semantic-retrieval]]** — the *same* vocabulary-mismatch target, the opposite
  mechanism: MeSH is **curated, local, deterministic** synonymy; embeddings are
  **learned, external, fuzzy** similarity. MeSH should be tried **first** — it's local
  and free, with no API or vector infra — and the two **compose** (MeSH tags as an
  extra sparse signal alongside the dense leg). Where MeSH has no descriptor for a
  concept, or coverage is missing (the ~20% un-indexed), embeddings still help.
- **[[evidence-tier]]** — shares the mechanism exactly: both persist a field
  `pmid_metadata.py:176`/`:144` already parses from `raw_xml` and discards. One build
  pass could persist pub-types *and* MeSH together; keep the tables separate
  (`article_mesh` is multi-valued, the tier columns are scalar).
- **[[relevance-ranking]]** — the lexical baseline this widens; `search_literature`
  gains the optional `mesh=` filter/boost.

## Schema / API changes

- New `article_mesh(pmid, descriptor, ui, major)` table in `data/pubmed.sqlite`.
- `search_literature`: optional `mesh: str | None` filter (and/or a major-topic boost
  on the existing relevance sort). No breaking change; absent → current behaviour.
- (Consumer B later) a loaded MeSH entry-term map; no per-query network.

## Files in play

- `build_mesh.py` (new) — `raw_xml` `<MeshHeadingList>` → `article_mesh`. Reuse
  `pmid_metadata.py:176`.
- `pmid_metadata.py` — persist the MeSH it already parses, so fresh downloads populate
  the table.
- `mcp_server/tools.py` — `_search_literature` gains the `mesh` filter/boost.
- `data/pubmed.sqlite` — gains `article_mesh`; rebuild.

## Verification

- PMID `19701646` is retrievable via `search_literature(mesh="Resistance Training")`
  and `mesh="Athletic Performance"` — concepts **not** in a `"power sports"` lexical
  query — demonstrating the recall bridge.
- Its `major` flag is set for `Athletic Performance`, `Polymorphism, Single
  Nucleotide`, `Resistance Training` and unset for incidental descriptors (e.g.
  `Humans`, `Male`) — so the major-topic boost distinguishes central from incidental.
- `build_mesh.py` reports coverage (**125,163 / 156,993 = 79.7%** with ≥1 descriptor)
  so the un-indexed ~20% is visible, not silently treated as "no topic".
- A descriptor with thousands of papers (`Humans`) is *not* useful as a filter — the
  spec does not claim every descriptor discriminates (see Caveats).

## Caveats / non-goals

- **Indexing lag.** ~20% of articles (new / ahead-of-print) have no MeSH yet; a
  `mesh=` filter silently excludes them. Surface this, and don't let MeSH *replace*
  lexical/semantic recall — it's additive.
- **Check-tag noise.** Ubiquitous descriptors (`Humans`, `Animals`, `Male`, `Female`,
  `Adult`) tag most papers and don't discriminate. The major-topic flag and
  descriptor-frequency should temper them; a raw `mesh=Humans` filter is near-useless
  by design, not a bug.
- **First cut is tag-based only.** True free-text → descriptor expansion (Consumer B)
  needs the MeSH thesaurus; deferred until the tags prove their worth.
- **Not a quality signal.** MeSH is *topical*, orthogonal to study design
  ([[evidence-tier]]) and citation impact ([[citation-impact]]) — it finds candidates,
  it does not rank their trustworthiness.
- Stays **local** — `raw_xml` (and, for Consumer B, a one-time local vocabulary file);
  no per-query NCBI calls.
