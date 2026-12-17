# Spec: Evidence tier — publication-type ranking + retraction filter

Status: **implemented.** Local, no network. The cheap, 100%-coverage half of
evidence-quality scoring (the other half is external — [[citation-impact]]). Touches a
new `build_pubtypes.py`, `data/pubmed.sqlite` (`articles`), `pmid_metadata.py`, and
`mcp_server/tools.py` (`_pmid_findings`, `_search_literature`). Consumed by
[[relevance-ranking]].

## Motivation

A genome interpreter must distinguish *study design* — a meta-analysis and a case
report are not equal evidence. Today nothing in the corpus encodes this: literature
and pmid findings come back with no quality signal, so a single underpowered study
ranks alongside a meta-analysis on the same variant.

Two derived signals close that, both from data already in the DB:

- **`evidence_tier`** — an ordinal of intrinsic evidence strength from the paper's
  `<PublicationType>` list (RAG plan §2.2's `pub_type_multiplier`, recast as a
  *field* not a baked-in multiplier — see Design).
- **`retracted`** — a hard exclusion flag (`Retracted Publication`), surfaced from the
  same parse. Retraction is a **filter, not a low score**.

This is the *intrinsic / a-priori* quality axis. It is deliberately blind to
reception (citations) — that orthogonal *extrinsic* axis is [[citation-impact]] and
must stay a separate field, never multiplied in (CLAUDE.md Rule 6).

## Corpus requirements

A fresh upload stores both `articles.evidence_tier` and `articles.retracted`.
When a corpus is present but either column is missing, the evidence tools
return a structured PubMed error. Rebuild that corpus in a fresh database.
An absent optional corpus and an unknown value on one article are distinct
from an incompatible schema.

## Why a parse, not a `LIKE`

Substring matching is unusable here. In a 2,000-row sample, `raw_xml LIKE
'%Meta-Analysis%'` matched **1,115** rows but the true `<PublicationType>` closing tag
matched only **163** — a **~7× overcount** from the MeSH descriptor *"Meta-Analysis as
Topic"* and abstract prose. The signal only exists if parsed from
`<PublicationTypeList>` specifically (closing-tag or MeSH `UI`).

True per-type counts over the **full 156,993-row corpus** (closing-tag match —
authoritative, these are the `build_pubtypes.py` acceptance targets):

| Publication type | UI | corpus count |
|---|---|---|
| Meta-Analysis | D017418 | **8,158** |
| Systematic Review | D000078182 | **2,351** |
| Randomized Controlled Trial | D016449 | **2,085** |
| Review | D016454 | **20,653** |
| Retracted Publication | D016441 | **195** |
| *(no `<PublicationType>` at all)* | — | **0** |

(The 195 retracted papers are exactly what the hard filter is for. An earlier draft
estimated these from the first 2,000 rows and was off by ±40–60% — the leading rows
are a biased subset; the full-corpus counts above supersede that estimate.)

## Design

1. **Materialize once.** `pmid_metadata.py` creates the two integer columns
   and writes them on each upsert. `build_pubtypes.py` can recompute their
   values from `articles.raw_xml` without network access. Both paths use
   `tier_and_retracted`. Neither path upgrades a previous schema.

2. **Tier mapping** (a paper may carry several types → take the **max** tier). The
   vocabulary and corpus counts below are verified against `articles.raw_xml`:

   | tier | publication types | ~corpus |
   |---|---|---|
   | **4** synthesized / actionable | Meta-Analysis (8,158), Systematic Review (2,351), Practice Guideline (33) | ~10.5k |
   | **3** primary controlled / comparative | RCT (2,085), Controlled Clinical Trial (162), Clinical Trial incl. Phase I–IV (1,653), Multicenter Study (3,251), Observational Study (1,204), Comparative Study (4,351), Validation Study (369) | ~13k¹ |
   | **2** expert synthesis (non-systematic) | Review / narrative (20,653), Guideline (2), Consensus Development Conference (0) | ~20.7k |
   | **1** everything else | Case Reports (2,485), Editorial, Letter, Comment, News, untyped "Journal Article" | bulk |

   ¹ counts overlap (a paper is often Multicenter + Comparative + Clinical Trial); the
   per-tier total after max-dedup is smaller.

   The build maps a fixed **{PublicationType string → tier} dictionary** — including
   the `Clinical Trial, Phase I–IV` and `Controlled Clinical Trial` variants by exact
   string. Types carrying no design signal (`Journal Article`, the `Research Support, …`
   family, `English Abstract`, `Comment`) are simply unlisted and fall to **tier 1** —
   which is also the default for a paper with no `<PublicationType>` at all (NULL is
   never written; tier 1 = "no qualifying signal").

   `retracted` is **orthogonal** to the tier: a retracted meta-analysis is `tier=4,
   retracted=1` and is excluded by the filter, not demoted to tier 1.

   **Design rationale + the one open call.** This fixes two defects of a naïve scheme:
   primary studies (Phase III, Observational, Comparative) land in **tier 3** instead
   of falling through to tier 1; and narrative `Review` sits in **tier 2 — below**
   primary studies (tier 3), not above them. Formal guidelines are near-absent in this
   corpus (~35 total), so `Practice Guideline` folds into tier 4 rather than getting a
   near-empty band of its own. **Decided:** narrative `Review` (tier 2) ranks *above*
   `Case Reports` (tier 1) — a review synthesizes multiple sources vs. n=1. (Some EBM
   pyramids floor both together; that alternative was considered and rejected — the
   20,653 reviews keep their own band rather than collapsing into an undifferentiated
   tier 1.)

3. **Wire into the tools.**
   - `_pmid_findings` / `_search_literature` carry `evidence_tier` on each returned
     paper (a field the model weighs — *not* a hidden multiplier; the MCP design
     surfaces signals, it does not pre-blend them).
   - The owner decision of 2026-12-14 sets `include_retracted=True` by default.
     Each paper carries its own retraction flag. A NULL value means the status
     is unknown. Both tools count excluded papers when the caller sets
     `include_retracted=False`.

## Relationship to other specs

- **[[relevance-ranking]]** owns the *sort* and **consumes `evidence_tier`** as a
  decided contract: it is a **returned field** (default sort stays pure relevance — no
  hidden blend, Rule 6) plus an explicit `order_by="evidence"` opt-in for quality-first
  intent. This spec guarantees the signal exists and is honest; that spec guarantees it
  reaches the caller without being silently baked into BM25.
- **[[citation-impact]]** is the *extrinsic* counterpart (iCite RCR / clinical
  citations). Same goal (quality), opposite source (reception vs. design). Kept
  separate on purpose — they answer different questions and must not be collapsed.

## Schema and API

- `articles` requires `evidence_tier INTEGER` and `retracted INTEGER`.
- `search_literature` articles and PMID findings from `query_findings` expose
  both fields. The response includes `retracted_excluded`, even when zero.

## Verification

Concrete fixtures — real PMIDs in `data/pubmed.sqlite` (confirm exact tier at impl;
each was selected by its closing-tag type):

- **Meta-analysis** PMID `21998595` → `evidence_tier=4`.
- **RCT** PMID `35217772` → `evidence_tier=3`.
- **Retracted** PMID `36275900` carries `retracted=1` by default.
  `include_retracted=False` excludes it from both paper-returning tools.
- A **synthetic** `raw_xml` carrying *both* `Randomized Controlled Trial` and `Review`
  resolves to `evidence_tier=3` — the **max**, not last-seen or lower.
- A `pmid` finding from **`query_findings`** carries `evidence_tier` (not only
  `search_literature` results) — both consumer paths populate the field.
- `build_pubtypes.py`'s per-type counts **match the full-corpus table** exactly
  (8,158 / 2,351 / 2,085 / 20,653 / 195; **0** rows with no `<PublicationType>`) —
  the hard acceptance target, not an estimate.
- The response reports `retracted_excluded` even if zero.
- `LIKE`-based *counting/tiering* is not used anywhere (parse-only — guards the ~7×
  overcount).

## Caveats / non-goals

- **Design, not quality-of-conduct.** A poorly-run meta-analysis still scores tier 4
  — publication type is self-declared and coarse. This signal ranks *study type*, not
  *study rigor*; pair with [[citation-impact]] for reception, never as a substitute.
- **No reception/impact here.** Citations, RCR, clinical-citation counts are
  [[citation-impact]] — external, separate field.
- **Tier is ordinal, not a multiplier.** The RAG plan's ×2.0/×1.5/×1.2 weights are a
  *consumer* choice ([[relevance-ranking]]); this spec deliberately stops at the
  ordinal so the blend is explicit and overridable, not baked into the corpus.
- Stays **local** — `raw_xml` only, no NCBI calls.
