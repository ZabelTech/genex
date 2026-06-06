# Spec: Reference extraction — populate pmid findings' `pmids`

Status: **proposed (backlog).** The deferred half of the generic `Finding` model
(mcp.spec.md §8): a `type="pmid"` finding's `pmids` is meant to be **the papers that
paper cites** (its reference list) but is currently always **null**. Touches a new
`build_references.py`, `data/pubmed.sqlite`, and `mcp_server/tools.py`
(`_pmid_findings`).

## Motivation

The generic finding model gives `pmids` one consistent meaning — *"the papers cited
by this finding's source"*:

- `type="snpedia"`: papers the SNPedia **page** cites → from `snpedia_references`
  (implemented).
- `type="pmid"`: papers **this paper** cites — its reference list → **not yet
  extracted**, so `_pmid_findings` sets `pmids=None`.

Without it, a pmid finding is a dead end for citation-chasing: you get the paper's
own abstract but no handle on what it builds on. Filling `pmids` lets the model walk
the citation graph (a cited paper that's itself in the genome's corpus is one
`search_literature(pmid=…)` / `genome://literature/{pmid}` away).

## Current behaviour (grounded)

`_pmid_findings` (`mcp_server/tools.py`) builds each pmid finding with
`pmids=None` and a comment pointing here. Nothing extracts reference lists today.

## Data sources (local, ranked by completeness)

1. **PMC full-text JATS XML — the primary source.** The ~104k `status='downloaded'`
   papers under `uploads/<job_id>/fulltext/PMC*.xml` carry a structured
   `<ref-list>`; each `<ref>`'s cited PMID is in
   `<pub-id pub-id-type="pmid">` (inside `element-citation`/`mixed-citation`). This
   is the richest local source. (`pmc_fulltext.py` already parses this JATS with
   unprefixed tags — reuse that idiom.) The `fulltext/manifest.sqlite` gives the
   `pmid → pmcid → path` map.
2. **PubMed `raw_xml` — the fallback.** `data/pubmed.sqlite` `articles.raw_xml`
   stores the full `<PubmedArticle>`, which *may* include
   `<PubmedData>/<ReferenceList>/<Reference>/<ArticleIdList>/<ArticleId
   IdType="pubmed">`. Present **inconsistently** (many MEDLINE records carry no
   reference list), but it covers some papers that have no cached full text.
3. *(Out of scope — external)* NCBI `elink pubmed_pubmed_refs` / iCite would fill
   the gaps, but that's a network call (cf. §17); this spec stays **local**. Folded
   in as a deferred follow-on below (*External enrichment*).

## Design

1. **Extract once into a table.** A new `build_references.py` scans (a) every
   downloaded PMC XML and (b) each `articles.raw_xml`, and writes

   ```sql
   CREATE TABLE references_ (
     pmid       TEXT,          -- the citing paper
     cited_pmid TEXT,          -- a paper it cites (PMID-resolvable refs only)
     source     TEXT,          -- 'pmc' | 'pubmed'
     PRIMARY KEY (pmid, cited_pmid)
   );
   CREATE INDEX ix_ref_pmid ON references_(pmid);
   ```

   into `data/pubmed.sqlite` (alongside `articles`). PMC and PubMed sources are
   unioned (PK dedups); `source` records provenance. Idempotent rebuild. (Name avoids
   the SQL keyword `references`.)

2. **Wire into `_pmid_findings`.** After building the pmid findings, batch-look-up
   `references_` by the findings' PMIDs and set `pmids = sorted(cited_pmid …)` (null
   when the paper has no extractable reference list). Same shape/contract as the
   snpedia side's `_findings_pmids`.

3. **Coverage transparency.** Reference lists are **sparse** — a pmid finding's
   `pmids` will legitimately be null for closed-access papers with no `<ref-list>`
   and no PubMed `ReferenceList`. Report extraction coverage in `build_references.py`
   (papers with ≥1 reference / total) so the gap is visible, not silent.

## Schema / API changes

- New `references_(pmid, cited_pmid, source)` table in `data/pubmed.sqlite`.
- No `Finding` shape change — `pmids` already exists; this just populates it for
  `type="pmid"`. No tool-signature change.

## Files in play

- `build_references.py` (new) — JATS `<ref-list>` + PubMed `ReferenceList` →
  `references_`. Reuse `pmc_fulltext.py`'s JATS parsing; read the fulltext manifest
  for paths.
- `mcp_server/tools.py` — `_pmid_findings` fills `pmids` from `references_`
  (graceful: null when absent, mirroring `_findings_pmids`).
- `data/pubmed.sqlite` — gains `references_`; rebuild needed.
- `mcp.spec.md` §8 — drop the "deferred" note on pmid `pmids` once shipped.

## Verification

- A pmid finding for a paper with a known PMC `<ref-list>` returns its cited PMIDs
  in `pmids`; a closed-access paper with no reference list returns `pmids=null`
  (honest, not an error).
- A cited PMID that is itself in the local mirror round-trips:
  `search_literature(pmid=<cited>)` / `genome://literature/{cited}` resolves it.
- `build_references.py` reports coverage (e.g. "N/M papers had ≥1 PMID reference").

## External enrichment (follow-on, §17) — NIH iCite

*Deferred and explicitly external — the local `references_` table above stays the
v1 deliverable. This folds in the reusable half of the dropped RAG plan's Phase 5
(`specs/plans/RAG_SETUP_PLAN.md` §5.2), which is the natural completion of the
citation graph rather than a new concern.*

Local extraction is **sparse by nature** (see Caveats): closed-access papers and
older MEDLINE records yield no `<ref-list>` / `ReferenceList`. One free NCBI call
closes that gap and carries citation-impact signals in the same response:

```
GET https://icite.od.nih.gov/api/pubs
    ?pmids=<comma-list>
    &fl=pmid,references,cited_by,relative_citation_ratio,nih_percentile,cited_by_clin
```

returns, per PMID:

- `references` — outgoing PMIDs, **same shape as `references_`** → fills rows the
  local scan missed; union in with `source='icite'` (PK dedups against `pmc`/`pubmed`).
- `cited_by` — incoming PMIDs → the **"cited-by" direction the Caveats currently
  exclude**. A *separate* edge set; do not mix into `references_` (its rows mean
  "cites", not "cited-by"). Park in a sibling table only if a use case appears.
- `relative_citation_ratio` (RCR), `nih_percentile`, `cited_by_clin` — per-paper
  **impact signals**. Out of scope for *this* spec's contract (which is just
  populating `pmids`); they are owned by [[citation-impact]], which calls the **same
  iCite endpoint** — one fetch pass (`fl=` listing both edge and metric fields) can
  serve both specs rather than hitting iCite twice.

Cost/scale: ~33k–104k PMIDs, free, ~10 min batched (≤200 PMIDs/call). Honours §11's
cache + throttle; idempotent re-run.

**Deliberately *not* folded in here:** RAG-plan §5.1 (structured
effect-size/direction triple extraction) and §5.3 (study-population extraction) are
about *finding content*, not the citation graph — they belong in a findings/scoring
spec, not this one. §5.4 (DSPy prompt-tuning) is unrelated to extraction.

## Caveats / non-goals

- **Direction is "cites", not "cited-by".** This is the paper's outgoing references
  (its bibliography), not who cites it (that needs iCite/elink — external, §17).
- **Sparse by nature.** Only PMID-resolvable references are captured; book chapters,
  URLs, and references without a PMID are dropped. Many papers (closed-access, older
  MEDLINE) will have empty `pmids` — surfaced as null, never faked.
- **Cited PMIDs need not be in the mirror.** `pmids` lists the references regardless;
  whether each is locally retrievable is the existing curated-subset gap
  ([[literature-fallback]]). A flag for "in mirror" could be added later if useful.
- Stays **local** — no NCBI calls (external reference resolution is §17).
