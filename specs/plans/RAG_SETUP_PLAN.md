# RAG Setup Plan — Genome Knowledge Base

Pragmatischer 6-Phasen-Plan, vom MVP zur produktionsreifen RAG-Pipeline auf
der bestehenden `vitalscope.db`. Erste 3 Phasen sind das funktionierende RAG
(1–2 Tage Arbeit), Rest ist iterative Optimierung.

## Ausgangslage

- `vitalscope.db` enthält bereits:
  - `genome_variants` — User-VCF-Variants (~14.812 unique rsids)
  - `snpedia_pages` — Vollständiger SNPedia-Mirror (~272k Rs-Seiten)
  - `pubmed_abstracts` — 33.051 abgerufene Abstracts mit strukturierten Feldern
    (mesh_major, mesh_qualifiers, publication_types, retracted, etc.)
  - `pubmed_rsid_mentions` — 99.931 PMID↔rsid Edges
  - `pubmed_references` — 644.941 Citation-Graph-Edges
- `genome_wiki/wiki/*.md` — vorkompilierte Wiki-Seiten (bleibt als browsable Layer 4)
- Backend: FastAPI / uvicorn, Frontend: React+Vite

---

## Phase 0 — Architektur-Entscheidungen

Vier Wahlen, die alles andere prägen.

### 0.1 Vector-Store

| Option | Pro | Contra | Wahl |
|---|---|---|---|
| **sqlite-vec** (Extension) | Lebt in bestehender `vitalscope.db`, null Infra-Wachstum, ~50ms Query auf 33k Vektoren | Newer Project | ✓ |
| pgvector | Production-grade, HNSW-Indexing | Erfordert Postgres-Migration | ✗ Zu invasiv |
| ChromaDB lokal | Einfach | Eigene Persistenz-Schicht parallel | Nur als Fallback |

**Entscheidung: sqlite-vec.**

### 0.2 Embedding-Modell

| Modell | Kosten/33k Abstracts | Eignung |
|---|---|---|
| `text-embedding-3-small` (OpenAI, 1536-dim) | ~$0.40 | gut, Default |
| `text-embedding-3-large` (OpenAI, 3072-dim) | ~$2.50 | besser, 2× Storage |
| `NeuML/pubmedbert-base-embeddings` lokal | $0 | BioMed-spezialisiert |

**Entscheidung: `text-embedding-3-small` als Default**, Upgrade auf PubMedBERT
falls Domain-Qualität nicht reicht.

### 0.3 Synthese-LLM

OpenRouter ist bereits konfiguriert.

**Entscheidung**: `anthropic/claude-sonnet-4-6` als Default,
Fallback-Switch zu `openai/gpt-oss-20b` als Sparmodus.

### 0.4 Re-Ranking

**Entscheidung**: initial **NEIN**. Wenn Default-Qualität sinkt, später Cohere
Rerank API ($0.0001/Query) oder lokal `BAAI/bge-reranker-large`.

---

## Phase 1 — Embedding-Pipeline

Ziel: jeder Abstract in `pubmed_abstracts` hat einen 1536-dim-Vector und ist
über BM25 (FTS5) sowie semantisch (sqlite-vec) abfragbar.

### 1.1 Dependencies

```bash
cd /home/robert/vitalscope && source venv/bin/activate
pip install sqlite-vec openai tiktoken
```

### 1.2 Schema in `backend/app.py`

Neue Migrations-Funktion (analog zu `ensure_daily_landing_tables`):

```python
def ensure_rag_tables(conn):
    import sqlite_vec
    conn.enable_load_extension(True)
    sqlite_vec.load(conn)
    conn.execute("""
        CREATE VIRTUAL TABLE IF NOT EXISTS pubmed_embeddings USING vec0(
            pmid TEXT PRIMARY KEY,
            embedding float[1536]
        )
    """)
    conn.execute("""
        CREATE TABLE IF NOT EXISTS pubmed_embed_meta (
            pmid TEXT PRIMARY KEY,
            model TEXT NOT NULL,
            input_text_sha256 TEXT NOT NULL,
            created_at TEXT NOT NULL
        )
    """)
    conn.execute("""
        CREATE VIRTUAL TABLE IF NOT EXISTS pubmed_fts USING fts5(
            pmid UNINDEXED,
            title,
            abstract,
            mesh_terms,
            content='pubmed_abstracts',
            content_rowid='rowid'
        )
    """)
    conn.commit()
```

### 1.3 Embedding-Generator

**Neues File**: `embed_pubmed_abstracts.py` (folgt der Convention von
`download_pubmed_abstracts.py`).

Pseudo-Logik:

```python
# for batch of 100 unembedded PMIDs:
#   input_text = f"{title}\n\nKeywords: {mesh_major}\n\n{abstract[:2000]}"
#   sha = sha256(input_text)
#   embeddings = openai.embeddings.create(model="text-embedding-3-small", input=batch_texts)
#   INSERT INTO pubmed_embeddings (pmid, embedding)
#   INSERT INTO pubmed_embed_meta (pmid, model, input_text_sha256, created_at)
```

- **Kosten**: 33k × ~700 Tokens = 23M Tokens × $0.02/M = **~$0.50**
- **Dauer**: ~15 Min mit Batching à 100

### 1.4 FTS5-Population (einmalig)

```sql
INSERT INTO pubmed_fts(rowid, pmid, title, abstract, mesh_terms)
SELECT rowid, pmid, title, abstract, mesh_terms FROM pubmed_abstracts;
```

Dauer: ~30 Sek für 33k Rows.

### 1.5 Acceptance-Test

Nach Phase 1 muss funktionieren:

```python
# Top-5 ähnlichste Abstracts zu einer Test-Query
SELECT a.pmid, a.title, vec_distance(e.embedding, ?) AS dist
FROM pubmed_embeddings e
JOIN pubmed_abstracts a ON a.pmid = e.pmid
ORDER BY dist LIMIT 5
```

---

## Phase 2 — Retrieval-Layer

**Neues Modul**: `backend/rag.py` (separates File, weil die Logik >50 Zeilen
und nicht in das single-file `app.py`-Idiom passt).

### 2.1 Hybrid-Retrieval-Pipeline

```python
async def retrieve(
    conn: sqlite3.Connection,
    query: str,
    *,
    user_rsids: Optional[set[str]] = None,
    top_k_vector: int = 50,
    top_k_bm25: int = 50,
    final_k: int = 15,
    pub_type_boost: bool = True,
    exclude_retracted: bool = True,
) -> list[dict]:
    """Hybrid retrieval: dense (vector) + sparse (BM25) + structured filter + RRF fusion."""

    # 1. Dense retrieval (semantic)
    query_emb = embed(query)
    dense_hits = vec_search(conn, query_emb, top_k_vector)

    # 2. Sparse retrieval (BM25 via FTS5)
    bm25_hits = fts_search(conn, query, top_k_bm25)

    # 3. Optional: filter zu user-relevant rsids
    if user_rsids:
        candidate_pmids = set(_pmids_for_rsids(conn, user_rsids))
        dense_hits = [h for h in dense_hits if h["pmid"] in candidate_pmids]
        bm25_hits  = [h for h in bm25_hits  if h["pmid"] in candidate_pmids]

    # 4. Reciprocal Rank Fusion (k=60)
    fused = reciprocal_rank_fusion([dense_hits, bm25_hits])

    # 5. Hydrate mit Metadaten + Retraction-Filter
    pmids = [h["pmid"] for h in fused]
    rows = _fetch_abstracts(conn, pmids, exclude_retracted=exclude_retracted)

    # 6. Publication-Type-Boost
    if pub_type_boost:
        for r in rows:
            r["score"] = fused_score(r) * pub_type_multiplier(r["publication_types"])

    rows.sort(key=lambda r: -r["score"])
    return rows[:final_k]
```

### 2.2 Helper-Funktionen

- `_pmids_for_rsids(conn, rsids)`:
  `SELECT pmid FROM pubmed_rsid_mentions WHERE rsid IN (...)`
- `pub_type_multiplier(types)`:
  - Meta-Analysis / Systematic Review → ×2.0
  - Randomized Controlled Trial → ×1.5
  - Review → ×1.2
  - else → ×1.0
- `reciprocal_rank_fusion(lists, k=60)`: klassische RRF-Formel
  `score = Σ 1/(k + rank_i)`

### 2.3 Acceptance-Test

Test-Suite mit 10 Beispielfragen + erwarteten Top-3-PMIDs (manuell verifiziert).
Mindestens 7/10 müssen den erwarteten PMID in den Top-15 finden.

---

## Phase 3 — Synthese-Endpoint

### 3.1 Endpoint in `backend/app.py`

Unter `# --- Genome Wiki ---` Section, nach `recompile_genome_wiki_systems`:

```python
class GenomeAskBody(BaseModel):
    question: str
    user_specific: bool = True
    top_k: int = 15
    model: Optional[str] = None  # override AI_MODEL für diesen Call


@app.post("/api/genome-wiki/ask")
async def ask_genome(body: GenomeAskBody, request: Request):
    if not _is_authenticated(request):
        raise HTTPException(status_code=401)

    conn = get_db()
    try:
        explicit_rsids = set(rs.lower() for rs in re.findall(r"rs\d+", body.question, re.IGNORECASE))

        user_rsids: Optional[set[str]] = None
        if body.user_specific:
            user_rsids = {r[0].lower() for r in conn.execute(
                "SELECT DISTINCT LOWER(rs_id) FROM genome_variants WHERE rs_id IS NOT NULL"
            ).fetchall()}

        from backend.rag import retrieve, synthesize_stream
        hits = await retrieve(
            conn,
            body.question,
            user_rsids=(user_rsids | explicit_rsids) if user_rsids else (explicit_rsids or None),
        )

        return StreamingResponse(
            synthesize_stream(body.question, hits, model=body.model),
            media_type="text/event-stream",
        )
    finally:
        conn.close()
```

### 3.2 Synthese-Prompt

```
SYSTEM:
You are a personal genome interpreter. Given the user's question and retrieved
PubMed studies, synthesize an evidence-based answer.

RULES:
- Every clinical claim MUST cite a PMID from the provided context, as [PMID:12345]
- If evidence is contradictory, say so explicitly
- Distinguish: Meta-Analysis > RCT > Cohort > Single Study > Case Report
- If a finding is from a specific population, flag whether it generalizes
- If the user's specific genotype isn't directly studied, say so
- Never invent PMIDs or effect sizes — only use what's in the context

OUTPUT FORMAT:
1. Direct answer (2-3 sentences)
2. Supporting evidence (bullet points with [PMID:X] citations)
3. Caveats / contradictions (if any)
4. What we don't know

USER:
Question: {question}

Retrieved evidence ({n} studies):
{for each hit:}
  --- PMID:{pmid} ({year}, {publication_types}) ---
  Title: {title}
  Journal: {journal_iso}
  MeSH: {mesh_major}
  Abstract: {abstract}
  ---
```

### 3.3 Streaming-Response

OpenRouter-SDK über bestehenden `OpenAIProvider` mit `stream=True`. SSE-Format
für Frontend-Konsum.

### 3.4 Acceptance-Test

5 manuelle Test-Queries:
1. "What does the wiki say about my COMT variants?"
2. "Welche Studien zu rs189037 und Longevity?"
3. "Sind meine 9p21-Befunde durch Meta-Analysen gestützt?"
4. "Gibt es Studien die meinem CETP-Befund widersprechen?"
5. "Welche Pharmakogenetik betrifft mich?"

Erwartung: jede Antwort enthält ≥3 PMIDs, keine erfundenen Zitate.
Post-Hoc-Validator (siehe Risiken): jede zitierte PMID muss in
`pubmed_abstracts` existieren.

---

## Phase 4 — Frontend-Integration

### 4.1 React-Komponente

**Neues File**: `frontend/src/components/GenomeAsk.tsx`

Verhalten:
- Textarea für Frage
- Button "Frage stellen"
- Streaming-Response-Display mit Citation-Links
- Toggle "Nur meine Variants" (default: an)
- Model-Dropdown (sonnet | gpt-oss-20b)
- Citation-Hover zeigt Title + Journal + Year
- Citation-Click → falls Wiki-Page existiert → in-app navigation,
  sonst → PubMed-URL `https://pubmed.ncbi.nlm.nih.gov/{pmid}`

### 4.2 OodaPage-Integration

In `frontend/src/components/DecidePage.tsx` als neue Section:

```typescript
{ id: "ask", label: "Genom-Fragen", content: <GenomeAsk /> }
```

### 4.3 Card-Visibility

Entry in `frontend/src/cardInfo.ts`:

```typescript
"decide.genome-ask": {
  label: "Genom-Fragen (RAG)",
  description: "Frage dein Genom in natürlicher Sprache — RAG über PubMed-Korpus",
}
```

---

**Nach Phase 4: MVP fertig. Du kannst Fragen stellen, kriegst zitierte
Antworten in 3–8s. Total bisher: 2–3 Arbeitstage.**

---

## Phase 5 — Qualitäts-Improvements

### 5.1 Strukturierte Triple-Extraction (1 Tag)

Pre-Compute pro Abstract:

```sql
CREATE TABLE pubmed_findings (
    pmid TEXT NOT NULL,
    rsid TEXT,
    phenotype TEXT,
    direction TEXT,         -- "increases", "decreases", "no-effect", "mixed"
    effect_size REAL,
    effect_unit TEXT,       -- "OR", "HR", "beta", "RR"
    ci_lower REAL,
    ci_upper REAL,
    p_value REAL,
    sample_size INTEGER,
    population TEXT,
    PRIMARY KEY (pmid, rsid, phenotype)
);
```

Script `extract_pubmed_findings.py`: pro Abstract → gpt-oss-20b mit Tool-Use
für Triple-Extraction. ~$1 für alle 33k.

Neue Queries dadurch möglich:

```sql
-- "Wie viele Studien fanden für rs1815739 einen positiven Effekt?"
SELECT direction, COUNT(*) FROM pubmed_findings
WHERE rsid = 'rs1815739' GROUP BY direction;
```

### 5.2 NIH iCite Enrichment (~2 Stunden)

```sql
ALTER TABLE pubmed_abstracts ADD COLUMN rcr REAL;
ALTER TABLE pubmed_abstracts ADD COLUMN nih_percentile REAL;
ALTER TABLE pubmed_abstracts ADD COLUMN cited_by_clin INTEGER;
```

Script `enrich_icite.py`:
`https://icite.od.nih.gov/api/pubs?pmids=...&fl=relative_citation_ratio,nih_percentile,cited_by_clin`

33k PMIDs in ~10 Min, gratis. RCR als zusätzlicher Ranking-Multiplikator.

### 5.3 Population-Extraction (~4 Stunden)

Pattern-basiert oder LLM-basiert in
`pubmed_abstracts.study_population` speichern. Erlaubt Population-Filter
für Mendelian-Randomization-Validität.

### 5.4 DSPy-Prompt-Optimization (1 Tag)

100 manuell-verifizierte QA-Paare als Training-Set. DSPy optimiert Few-Shot-
Beispiele und System-Prompt automatisch. Erwarteter Qualitäts-Gewinn: 15–25%.

---

## Phase 6 — Coverage-Expansion

### 6.1 ESearch-Expansion

Für deine 14.812 user-rsids: direkter PubMed-Search.
Erwarteter Korpus-Zuwachs: 3–8× (von 33k auf 100k–250k unique PMIDs).

Script `expand_via_esearch.py`:
1. Pro rsid → `ESearch(rsid)` → PMID-Liste
2. Diff gegen `pubmed_abstracts.pmid` → neue PMIDs
3. Neue PMIDs → `download_pubmed_abstracts.py` mit explizitem PMID-Set
4. Neue Embeddings → `embed_pubmed_abstracts.py`

**Dauer**: ~25 Min mit NCBI-API-Key, ~80 Min ohne.

### 6.2 Full-Text-Drill-Down (on-demand)

Für die 14.644 PMIDs mit `pmcid`: optional Volltext via PMC OAI-PMH.

Trigger: nur **on-demand** wenn LLM-Synthese-Konfidenz < 0.7.

```sql
CREATE TABLE pubmed_fulltext (
    pmcid TEXT PRIMARY KEY,
    pmid TEXT,
    body_xml TEXT,
    body_text TEXT,
    fetched_at TEXT
);
```

Im Synthese-Endpoint: nach erstem Pass, wenn Konfidenz niedrig oder
"needs detail" im Output, Top-3 PMIDs via PMC-Fetch nachladen und zweiter
Pass mit Volltext-Kontext.

---

## Phase 7 — Polish (laufend)

- **Query-Cache**: häufige Queries cachen (key = sha256(question + user_rsids))
  → ~50ms statt 5s bei Hit. Tabelle `genome_ask_cache(key, response, created_at)`.
- **Cost-Tracking**:
  ```sql
  CREATE TABLE genome_ai_usage (
      date TEXT, model TEXT,
      tokens_in INTEGER, tokens_out INTEGER, cost_eur REAL
  );
  ```
- **Eval-Suite**: Sammlung verifizierter QA-Paare als Regression-Test bei
  Modell/Prompt-Änderungen.
- **A/B-Vergleich**: gleiche Frage gegen Sonnet + gpt-oss-20b laufen lassen,
  Antworten side-by-side für menschliche Bewertung.

---

## Gesamt-Zeitplan + Kosten

| Phase | Dauer | Einmal-Kosten | Pro-Frage-Kosten |
|---|---|---|---|
| 0–3 (MVP) | 2–3 Tage | $0.50 (Embeddings) | $0.005–0.02 |
| 5 (Qualität) | 1 Woche | $1 (Triples) + $0 (iCite) | gleich |
| 6 (Coverage) | 3–8h | $0–0.50 (mehr Embeddings) | gleich |
| 7 (Polish) | laufend | — | reduziert via Cache |

**Gesamt für produktionsreifes RAG: ~5 Tage Arbeit, ~$2 Cloud-Kosten**.

Vergleich zum bisherigen Wiki-Pre-Compile: $1100 + 36h Compute, weniger
flexibel, mehr Halluzinationen, keine Citations.

---

## Risiken & Mitigations

| Risiko | Wahrscheinlichkeit | Mitigation |
|---|---|---|
| sqlite-vec Performance bei skalierten Queries | mittel | Fallback auf pgvector wenn >100ms |
| Embedding-Modell zu generisch für BioMed | niedrig | Switch zu PubMedBERT in Phase 5 |
| LLM halluziniert PMIDs trotz RAG | niedrig | Post-Hoc-Validator: jede zitierte PMID gegen `pubmed_abstracts` prüfen |
| Frontend-Latenz subjektiv zu langsam | mittel | Streaming + Skeleton-UI + Citations-First-Render |
| Coverage-Lücken bei seltenen Phänotypen | mittel | Phase 6 ESearch-Expansion |
| Retraktierte Papers werden zitiert | niedrig | `WHERE retracted = 0` als hartes Filter im Retrieval |

---

## Empfohlene Reihenfolge

**Diese Woche**: Phasen 0–4 → funktionierendes RAG.
**Nächste Woche**: 5.1 (Triple-Extraction) + 5.2 (iCite) → strukturierte Antworten.
**Übernächste Woche**: 6.1 ESearch-Expansion → Coverage 3–8×.
**Danach**: nach Bedarf — Volltext, DSPy, Polish.

## Was NICHT machen

- Keine separate Vector-DB-Infrastruktur (sqlite-vec reicht)
- Kein eigenes Fine-Tuning des Synthese-LLMs (~$200+, schlechter ROI)
- Keine eigene Embedding-Pipeline ohne harte Notwendigkeit
- Kein Full-Text-Download für alle 14k OA-Papers (nur on-demand)
- Kein Pre-Compile-Wiki-Stil für neue Inhalte (das war der teure Fehler)

---

## Konkreter nächster Schritt

`embed_pubmed_abstracts.py` schreiben und einmal laufen lassen. Das ist der
Phase-1-Eintrittspunkt und macht den Vector-Search möglich. Alles andere
folgt aus der existierenden DB.
