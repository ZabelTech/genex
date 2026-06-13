# Spec: MeSH entry-term expansion — synonym → descriptor query expansion

Status: **deferred — fallback to client steering.** Decision (2026-06-13): rather than
build this synonym map, we **steer the client model to reformulate** lay terms to the
formal MeSH descriptor (it does so trivially and for free, and is already in the loop).
Shipped instead: the reformulation rule in the `query_findings`/`search_literature`
docstrings + server `instructions` + `GoodBasePrompt`, and an in-band `suggestion` on a
zero-result keyword search pointing at the formal vocabulary (`genome://mesh`). **Build
this map only if a measured re-run of the gate eval against real transcripts shows the
steered client still missing in-mirror papers** — same gate discipline as
[[semantic-retrieval]]. The rest of this spec is the design to use if/when that happens.

The deferred *Consumer B* of [[mesh-enrichment]]
and the **local, evidence-backed alternative** to [[semantic-retrieval]] (its gate eval
showed the recall gap is closable by reformulating a lay synonym to the formal MeSH
descriptor — this automates that reformulation, deterministically, with no external
runtime API). Touches a new `build_mesh_entry.py`, `data/snpedia.db`/`data/pubmed.sqlite`
(`mesh_entry` table — see judgement call J1 on which DB), and `mcp_server/tools.py`
(`_mesh_match_pmids`).

## Motivation

A user types a **lay synonym**; the corpus uses the **formal MeSH descriptor**:
"heart attack" vs `Myocardial Infarction`, "breast cancer" vs `Breast Neoplasms`. The
shipped keyword/MeSH leg matches descriptor *text*, so the synonym misses.

The [[semantic-retrieval]] gate eval (`evals/semantic_retrieval_eval.py`) quantified
it on the real mirror: shipped lexical+MeSH recall on lay-synonym queries averaged
**28%** (0% for "heart attack", "sugar diabetes"), but reformulating to the formal
descriptor recovered **100%** via the *existing* MeSH index. The missing piece is the
**synonym → descriptor map**. MeSH already curates it: descriptor `D009203`
(Myocardial Infarction) lists entry terms **"Heart Attack"**, "Cardiovascular Stroke",
…; `D001943` (Breast Neoplasms) lists **"Breast Cancer"**, "Cancer of the Breast", ….
We just don't store it.

## Current behaviour (grounded)

- `mesh(pmid, descriptor, major, ui)` holds each paper's MeSH **descriptor + UI** (UI
  populated on 100% of 1.72M rows; ~16,864 distinct descriptors). The **UI is the
  precise join key.**
- `mesh_fts(pmid, descriptor)` matches the descriptor **text** of a keyword
  (mesh-enrichment). It does NOT know synonyms: `mesh_fts MATCH "heart attack"` ≈ ∅.
- No synonym/entry-term thesaurus exists anywhere in the mirror — the article tags
  give only the preferred term, never its synonyms.

## Design

### A. Build the synonym index (one-time, local)

`build_mesh_entry.py` reads the NLM MeSH **descriptor vocabulary** and, for each
descriptor, records its preferred term + all **entry terms** (synonyms), keyed by UI.
Restricted to the UIs present in our `mesh` table (only those can have tagged papers),
so the table is small (~16.9k descriptors × ~3–10 terms ≈ ~100k rows).

```sql
CREATE TABLE mesh_entry (
  term_key TEXT,   -- token-set-normalized synonym (see matching)
  ui       TEXT,   -- the descriptor UI it is a synonym of
  descriptor TEXT, -- the preferred descriptor name (for display)
  PRIMARY KEY (term_key, ui)
);
CREATE INDEX idx_mesh_entry_term ON mesh_entry(term_key);
-- ("blood pressure high", "D006973", "Hypertension")
-- ("heart attack",        "D009203", "Myocardial Infarction")
```

The resolution's second hop is `SELECT pmid FROM mesh WHERE ui IN (…)`, but `mesh`
is indexed only on `pmid`/`descriptor` — so this build must also add
`CREATE INDEX idx_mesh_ui ON mesh(ui)`, or every expanded query full-scans 1.72M
rows. The builder is idempotent (DROP/recreate `mesh_entry`) and filtered to the UIs
in `mesh`.

The authoritative source is the descriptor record's **preferred concept** terms (the
RDF `meshv:preferredConcept`/`preferredTerm` path — the naive `efetch`-text /
`meshv:concept`-only paths return wrong/incomplete lists; the build must mirror the
corrected query).

### B. Token-set normalization (essential)

MeSH stores many synonyms **inverted**: `"Blood Pressure, High"`, `"Cancer of the
Breast"`, `"Infarction, Myocardial"`. Exact-string matching would miss them. So both
the stored `term_key` and the query are normalized to a **sorted token set**:
lowercase → strip punctuation/possessives → split on whitespace → drop stopwords
(`of`, `the`, `and`…) → sort unique tokens → join. Then `"high blood pressure"` and
`"Blood Pressure, High"` both → `"blood high pressure"` and match.

### C. Resolve at query time (the expansion)

In `_mesh_match_pmids` (the MeSH leg of `query_findings` + `search_literature`), for
each keyword item, in addition to the current `mesh_fts` text match:

1. normalize the item to its `term_key`;
2. `SELECT ui FROM mesh_entry WHERE term_key = ?` → descriptor UI(s);
3. `SELECT pmid FROM mesh WHERE ui IN (…)` → tagged papers;
4. **union** with the existing text + `mesh_fts` legs (additive — BM25 exact-term
   precision untouched).

Downstream scoping is unchanged: `query_findings` still intersects the result with
the carried variants' cited papers, and `search_literature` with the full-text-cached
set — expansion only widens the *candidate* pool. Works without `mesh_fts` (a plain
table lookup + UI join), so it's available on both the FTS and LIKE paths. Composes
with the list-keyword OR (each item resolved independently, items OR'd).

## Schema / API changes

- New `mesh_entry` table; new `build_mesh_entry.py`; wired into `build_snpedia_db.py`
  (or `pmid_metadata.py` — see J1).
- **No tool signature change.** Expansion rides the existing `keyword`/`query`.
- Requires a one-time MeSH descriptor vocabulary file (a static download, NOT a runtime
  API — stays within the local-at-runtime boundary, unlike [[semantic-retrieval]]).

## Files in play

- `build_mesh_entry.py` (new) — parse MeSH vocab → `mesh_entry`, filtered to corpus UIs.
- `mcp_server/tools.py` — `_mesh_match_pmids` gains the entry-term resolution step.
- `build_snpedia_db.py` / `pmid_metadata.py` — call the builder (J1).
- `tests/` — unit (normalization, resolution) + e2e (synonym query → tagged papers).

## Verification

- `query_findings(keyword="heart attack")` returns the `Myocardial Infarction`-tagged
  cited papers it returns 0 of today (recall 0% → ~100% on the eval's covered cases).
- `"high blood pressure"` resolves to `Hypertension` despite the inverted entry term
  (proves token-set matching).
- An exact-term query (`"power"`) is unchanged (expansion is additive; no false
  positives from a non-matching term_key).
- Re-running `evals/semantic_retrieval_eval.py` with expansion enabled lifts the
  `+MeSH` column toward the `reform` column on the covered queries.

## Caveats / non-goals

- **Curated synonymy only.** Covers MeSH entry terms (Heart Attack, Breast Cancer,
  Lou Gehrig's Disease, Charcot Disease, Type 2 Diabetes…). **Pure colloquialisms not
  in MeSH** ("sugar diabetes", "hardening of the arteries", "liver scarring") are NOT
  covered — that residue stays with the model-in-the-loop (cheap reformulation), not
  dense retrieval. This narrows but does not eliminate the semantic gap.
- **Recall, not ranking.** Like mesh-enrichment, expansion widens the candidate set;
  it doesn't reorder. Expanded (synonym-only) hits have no bm25 score and sort after
  text hits, same as the existing MeSH leg.
- **Not a quality signal** — topical, orthogonal to [[evidence-tier]].

## Relationship to other specs

- **[[mesh-enrichment]]** — this is its deferred Consumer B; reuses its `mesh` table +
  the captured `ui` join key.
- **[[semantic-retrieval]]** — the gate eval recommended this over dense retrieval;
  this spec is that recommendation. Dense stays deferred for the colloquial residue.

## Open judgement calls

> Surfaced for a decision; each has a suggested resolution.

- **J1 — which DB / build wiring.** `mesh` lives in `data/pubmed.sqlite`, but
  `mesh_entry` is descriptor metadata (not per-paper). Put it in `pubmed.sqlite`
  (beside `mesh`, built by `pmid_metadata.py`) or `snpedia.db` (beside the other
  derived tables, built by `build_snpedia_db.py`)? **Suggest:** `pubmed.sqlite` beside
  `mesh`, built by a standalone `build_mesh_entry.py` invoked after ingest — keeps the
  UI join in one DB, no cross-DB ATTACH.
- **J2 — MeSH vocab acquisition.** (a) download `desc<year>.xml.gz` from NLM and parse
  offline; (b) query the MeSH RDF/SPARQL endpoint per corpus UI; (c) ship a pre-parsed
  `mesh_entry` artifact. **Suggest:** (a) — one ~xxMB static download, fully offline
  parse (iterparse), versioned to the corpus's MeSH year; (b) is ~17k requests/rate-
  limited, (c) bloats the repo with derived data.
- **J3 — matching strictness.** Exact token-**set equality** (precise) vs token-
  **subset** (looser). **Suggest:** set equality — subset makes "diabetes" match every
  `*diabetes*` descriptor (over-expansion); equality keeps it to true synonyms. Revisit
  with stemming only if recall is short. **Sub-call (J3a) — stopwords:** dropping
  `of/the/and/…` lets `"Cancer of the Breast"` ≡ `"breast cancer"`, but an aggressive
  list risks false matches. **Suggest:** a tiny, fixed connective list (`of the and in
  with`), not a general NLP stoplist.
- **J4 — synonym → multiple descriptors.** A `term_key` mapping to >1 UI: union all,
  or pick one? **Suggest:** union (recall-oriented; the additive design keeps
  precision). Log/measure how often it happens.
- **J5 — default-on vs opt-in.** Always expand, or behind a flag? **Suggest:**
  default-on — it's additive (no precision loss) and the point is automatic synonym
  handling; a per-call opt-out isn't worth the surface.
- **J6 — worth building at all, vs model-in-the-loop?** The same logic that deferred
  [[semantic-retrieval]] applies here: an LLM client already reformulates "heart attack"
  → "myocardial infarction" trivially and for free. What this *adds* over that baseline
  is: (i) **determinism / robustness** — the server is good even when the client doesn't
  reformulate (other MCP hosts, weaker models); (ii) **fewer round-trips** (no
  reformulate-then-re-query); (iii) it works inside `query_findings`' genome-scoped pmid
  leg where the model can't easily "search again." The cost is one bundled vocab file +
  a small table + ~30 lines. **Suggest:** build it — the cost is low and local and the
  robustness is real — BUT it is genuinely optional; if the only consumer is a strong
  in-loop model, the marginal value is modest. This is the call to make before J1–J5.
- **J7 — expected coverage is partial (accept it?).** From the entry-term spot-check:
  *covered* — heart attack, breast cancer, Lou Gehrig's/Charcot disease, type 2
  diabetes, high blood pressure (via token-set); *not covered* — "sugar diabetes",
  "hardening of the arteries", "liver scarring", "blood clot" (not MeSH entry terms).
  So this closes roughly the *curated-synonym* half of the eval's hard cases, not all.
  **Suggest:** accept — partial, deterministic, local recall beats none; the residue is
  the model's job. Worth a quick coverage measurement (run the eval with expansion on)
  before committing build effort.
