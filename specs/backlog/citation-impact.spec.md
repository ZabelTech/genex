# Spec: Citation impact — iCite RCR / clinical-citation enrichment

Status: **proposed (backlog), external.** The *extrinsic* half of evidence-quality
scoring — how much a paper was used, not how it was designed (that's the local
[[evidence-tier]]). **Calls an external API**, so it is doubly-deferred under
mcp.spec.md §17.A (no network tools in v1). Touches a new `enrich_icite.py`,
`data/pubmed.sqlite` (`articles`), and `mcp_server/tools.py`. Consumed by
[[relevance-ranking]]. Shares an endpoint with [[references-extraction]]'s external
follow-on.

## Motivation

Publication type ([[evidence-tier]]) says a paper *was* a meta-analysis; it says
nothing about whether the field — or the *clinic* — actually used it. NIH iCite adds
that reception signal, free, from one endpoint:

- **`relative_citation_ratio` (RCR)** — citations **field- and age-normalized**
  (1.0 = NIH-average for its field/year), so it doesn't merely reward big fields.
- **`nih_percentile`** — the paper's percentile rank among co-cited work.
- **`cited_by_clin`** — count of **clinical** articles/guidelines citing it. This is
  the uniquely valuable signal: *has this finding reached clinical practice* — which
  no local data ([[evidence-tier]], MeSH, magnitude) can produce.

## Current behaviour (grounded)

- `articles` (`data/pubmed.sqlite`, 156,993 rows) has no citation/impact column. There
  is no network path in v1 (mcp.spec.md §17.A; §11's cache+throttle and §7.3's `httpx`
  exist precisely so this drops in later without rework).
- All ranking is recency / keyword / (with [[evidence-tier]]) study-type — never
  reception.

## Design

1. **Enrich once, refresh periodically.** A new `enrich_icite.py` batches PMIDs to

   ```
   GET https://icite.od.nih.gov/api/pubs
       ?pmids=<≤200 comma-list>
       &fl=pmid,relative_citation_ratio,nih_percentile,cited_by_clin
   ```

   and writes:

   ```sql
   ALTER TABLE articles ADD COLUMN rcr            REAL;
   ALTER TABLE articles ADD COLUMN nih_percentile REAL;
   ALTER TABLE articles ADD COLUMN cited_by_clin  INTEGER;
   ALTER TABLE articles ADD COLUMN icite_utc      TEXT;  -- staleness / refresh marker
   ```

   ~157k PMIDs, free, ~10 min batched at 200/call. Honours §11 cache+throttle.
   Idempotent; `icite_utc` records when each row was last fetched so refreshes can
   target the stalest rows.

2. **Expose as its own fields — never blended.** `query_findings` / `search_literature`
   carry `rcr` and `cited_by_clin` alongside (not multiplied into) `evidence_tier`.
   The MCP design surfaces orthogonal signals and lets the model weigh them per
   question; collapsing design × reception into one float destroys the distinction a
   genome interpreter needs (CLAUDE.md Rule 6).

3. **Guard the recency bias (see Caveats).** Any consumer that sorts by RCR must not
   bury new papers; prefer using impact as a *tiebreaker among comparable-age papers*
   or a display field, not a primary sort. That policy lives in [[relevance-ranking]].

## Relationship to other specs

- **[[evidence-tier]]** — the *intrinsic / local / 100%-coverage* counterpart. Same
  goal (trust), opposite source (study design vs. reception). Two fields, never one
  product.
- **[[references-extraction]]** §"External enrichment" — the **same iCite endpoint**.
  That spec consumes the `references` / `cited_by` edge fields (citation graph); this
  one consumes the `relative_citation_ratio` / `nih_percentile` / `cited_by_clin`
  metric fields. **One fetch pass can serve both** (`fl=` lists all needed fields) —
  if both land, share `enrich_icite.py` rather than calling iCite twice.
- **[[relevance-ranking]]** — owns whether/how impact enters the sort.

## Schema / API changes

- `articles` gains `rcr REAL`, `nih_percentile REAL`, `cited_by_clin INTEGER`,
  `icite_utc TEXT`; rebuild/refresh needed.
- pmid findings + `search_literature` articles gain `rcr` / `cited_by_clin` fields.
  No tool-signature change.
- Flips one bullet of mcp.spec.md §17.A (an external tool/enrichment shipping).

## Files in play

- `enrich_icite.py` (new) — batched iCite fetch → impact columns; `icite_utc` for
  refresh. Reuse §11 cache+throttle and §7.3 `httpx`.
- `mcp_server/tools.py` — `_pmid_findings`/`_search_literature` expose `rcr` /
  `cited_by_clin`.
- `data/pubmed.sqlite` — `articles` gains four columns; periodic refresh.
- `mcp.spec.md` §17 — note the external enrichment once shipped.

## Verification

- A known high-impact paper resolves to RCR ≫ 1.0 and a non-null `nih_percentile`;
  an obscure paper to RCR < 1.0.
- A paper cited by a clinical guideline has `cited_by_clin > 0`.
- A 2025 paper correctly shows low/near-zero RCR **and is not buried** by any
  consumer sort (recency-bias guard — verify in [[relevance-ranking]]).
- `enrich_icite.py` reports coverage + how many rows are null (un-enrichable / new).
- `icite_utc` lets a refresh re-fetch only stale rows.

## Caveats / non-goals

- **Reception, not rigor or design.** A popular-but-wrong paper scores high; a sound
  new finding scores ~0. Impact is a *complement* to [[evidence-tier]], never a
  replacement — and never a retraction substitute.
- **Recency bias is structural.** Citations take years to accrue; RCR/percentile are
  near-meaningless for papers < ~2 years old. Must not let impact suppress fresh
  findings — the freshest meta-analysis on a variant can have RCR ≈ 0.
- **Staleness.** Citation counts grow; this data drifts. `icite_utc` + a periodic
  refresh job is required; a one-shot import silently rots.
- **External.** Network call → out of scope for v1 per mcp.spec.md §17.A. Ship
  [[evidence-tier]] (local, 100% coverage) first; this is the later, optional add.
- **`cited_by_clin` is the high-value column.** If scope is cut, keep clinical-citation
  count over raw RCR — it answers "did this reach the clinic", which nothing else can.
