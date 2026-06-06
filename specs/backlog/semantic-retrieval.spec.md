# Spec: Semantic retrieval — dense embeddings + RRF hybrid (deferred)

Status: **proposed (backlog), external + new infra. Gated.** The *dense leg* of the
RAG plan's hybrid retrieval (`specs/plans/RAG_SETUP_PLAN.md` §0.1–0.2, §1.2–1.3,
§2.1–2.2), to be added **on top of** the lexical [[relevance-ranking]] via Reciprocal
Rank Fusion. Calls an external embedding API (OpenAI) and adds a vector store
(sqlite-vec) → doubly-deferred under mcp.spec.md §17.A. **Do not build until evidence
shows model-driven query reformulation is not closing the recall gap** (see Gate).

## Motivation

Lexical search ([[relevance-ranking]]: FTS5 + BM25 + porter) matches *tokens*. Porter
stemming bridges morphology (`power`→`powered`) but **not synonymy/paraphrase**:

- query `"aerobic capacity"` vs. abstract saying `"VO2max"`
- query `"heart attack"` vs. `"myocardial infarction"`
- query `"longevity"` vs. `"lifespan"` / `"exceptional survival"`

Dense retrieval (embed query + corpus into the same vector space, rank by cosine
distance) closes these in a single pass — the half the plan's hybrid existed for.

**Why it is deferred, not v1.** The plan needed dense retrieval because its
`retrieve()` was a *one-shot, non-interactive* call feeding synthesis — one miss,
no recovery. The MCP design has the **model in the loop**: it can reformulate and
re-query (`"VO2max"`, then `"aerobic capacity"`, then `"cardiorespiratory fitness"`)
— model-driven query expansion (CLAUDE.md Rule 5: model for the judgment, code for
the BM25). That cheap substitute covers most vocabulary mismatch with zero infra. This
spec exists for when it measurably **doesn't**.

## Gate (build only if all hold)

1. [[relevance-ranking]] has shipped (its `articles_fts` is the sparse leg this
   fuses with — hard dependency).
2. **[[mesh-enrichment]] has been tried first.** MeSH is the *curated, local, free*
   way to bridge vocabulary mismatch (same target as this spec) — no API, no vector
   store. Reach for embeddings only for the residue MeSH can't cover: concepts with no
   descriptor, or the ~20% of articles MEDLINE hasn't indexed.
3. An eval set of real queries shows lexical + MeSH + model re-querying still
   **misses in-mirror papers** on vocabulary mismatch at a rate worth the infra.
4. The external-API + new-dependency cost is accepted (mcp.spec.md §17.A boundary
   is being crossed deliberately).

Absent (2), this stays unbuilt — the eval is the trigger, not a hunch.

## Current behaviour (grounded)

- No vector store, no embeddings. `requirements.txt` has no `sqlite-vec` / `openai` /
  `tiktoken`. `data/pubmed.sqlite` `articles` (156,993 rows) has text, no vectors.
- The current mitigation for vocabulary mismatch is the model re-querying with
  synonyms — works, but costs extra tool round-trips and depends on the model
  guessing the corpus's vocabulary.

## Design (from the plan)

1. **Vector store — sqlite-vec.** Lives inside `data/pubmed.sqlite` (no new infra
   process; plan §0.1):

   ```sql
   CREATE VIRTUAL TABLE pubmed_embeddings USING vec0(
     pmid TEXT PRIMARY KEY, embedding float[1536]);
   CREATE TABLE pubmed_embed_meta(
     pmid TEXT PRIMARY KEY, model TEXT NOT NULL,
     input_text_sha256 TEXT NOT NULL, created_at TEXT NOT NULL);
   ```

2. **Embedding pipeline** (`embed_pubmed_abstracts.py`, new; plan §1.3). Per batch of
   ~100 un-embedded PMIDs: `input = f"{title}\n\n{mesh}\n\n{abstract[:2000]}"`,
   `sha = sha256(input)`, call `text-embedding-3-small` (1536-dim), upsert into both
   tables. The `input_text_sha256` makes re-embed **idempotent** and gates
   re-embedding only when the source text or model changes. ~157k abstracts ≈ **$0.5**
   one-time, ~15 min batched.

3. **Hybrid retrieval + RRF** (plan §2.1–2.2). In `_search_literature`, when
   `order_by="hybrid"`:
   - dense: embed the query, `vec_distance` top-k over `pubmed_embeddings`;
   - sparse: the **existing** `articles_fts` BM25 top-k ([[relevance-ranking]]);
   - fuse by Reciprocal Rank Fusion (`score = Σ 1/(k + rank_i)`, k=60).

   RRF keeps BM25's **exact-term precision** while adding dense **recall** — neither
   leg alone; that is the whole point of fusing rather than replacing.

4. **SNPedia (optional extension).** A parallel `snpedia_embeddings` over extracted
   wikitext would give `search_snpedia` / `query_findings` the same semantic recall.
   Out of scope for the first cut (literature is where vocabulary mismatch bites
   most); note it, don't build it preemptively.

## Schema / API changes

- New `pubmed_embeddings` (vec0) + `pubmed_embed_meta` in `data/pubmed.sqlite`.
- `search_literature`: `order_by` gains `"hybrid"` (default stays `"relevance"` =
  lexical, so the external embed call is **opt-in per query**, not on every search).
  Per-query embedding cost ≈ $0.00002 + one network round-trip of latency.
- `requirements.txt`: `sqlite-vec`, `openai`, `tiktoken`.
- Crosses mcp.spec.md §17.A (external API) — note there once shipped.

## Files in play

- `embed_pubmed_abstracts.py` (new) — batched embed pipeline; idempotent via
  `input_text_sha256`. Follows `download_pubmed_abstracts.py` / `pmid_metadata.py`
  conventions.
- `mcp_server/tools.py` — `_search_literature` hybrid branch + an
  `reciprocal_rank_fusion()` helper; reuse [[relevance-ranking]]'s `articles_fts` as
  the sparse leg.
- `mcp_server/config.py` — embedding model + API key wiring (reuse §11 cache/throttle,
  §7.3 `httpx`/OpenAI client).
- `requirements.txt`, `data/pubmed.sqlite`.

## Verification

- A vocabulary-mismatch query (`"aerobic capacity"`) surfaces a `VO2max` paper that
  BM25 alone misses — and an exact-term query (`"power"`, PMID 19701646) still ranks
  the title match top (RRF didn't trade away the BM25 precision
  [[relevance-ranking]] bought).
- Re-running `embed_pubmed_abstracts.py` re-embeds **nothing** unchanged
  (`input_text_sha256` match); changing the model re-embeds all.
- `order_by="relevance"` issues **no** embedding call (cost stays opt-in).

## Caveats / non-goals

- **Fuse, don't replace.** Dense-only loses exact-term precision (a `rs1815739`
  literal, a gene symbol). RRF over the BM25 leg is mandatory, not optional.
- **External dependency + per-query latency/cost.** The MCP server is currently
  local and dependency-light; this adds OpenAI to the request path. The
  default-lexical `order_by` keeps it opt-in, but the dependency is real.
- **Local-model fork.** `NeuML/pubmedbert-base-embeddings` (plan §0.2) avoids the API
  entirely and is BioMed-tuned — at the cost of bundling a model + inference. If the
  external dependency is the blocker (rather than quality), take this fork instead of
  `text-embedding-3-small`. Decide at build time on the eval.
- **Embedding-model quality.** Default `text-embedding-3-small`; upgrade to `-large`
  or PubMedBERT only if the eval shows domain recall is short (plan §0.2).
- **sqlite-vec at scale.** Plan flagged a fallback to pgvector if queries exceed
  ~100ms on the full corpus (plan Risks). Measure before assuming it holds at 157k+.
- **Staleness.** New abstracts need embedding on ingest; wire the embed step into the
  download/metadata pipeline so the vector table doesn't silently lag `articles`.
- **Not the quality axes.** This is *query relevance* only. Evidence quality
  ([[evidence-tier]], [[citation-impact]]) stays orthogonal — semantic recall finds
  candidates; it does not judge them.
