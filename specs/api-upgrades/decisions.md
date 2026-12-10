# Decisions: api-upgrades (binding)

Taken by the orchestrator on the research's judgement calls (research.md §9).

- **D1 (J1). The performance data lives in its own file** `data/prs_performance.db`
  (env override `PRS_PERF_DB`), never in `prs.db`. Reason: any write to `prs.db`
  changes `catalog_sig` and invalidates every genome's precompute. Absent file →
  `validation: null`, a `notes` line once, grades unchanged.
- **D2 (J2). `best_per_trait` defaults to False.** `discover`'s drill-down hook
  `polygenic_scores(trait=...)` keeps meaning "all scores for the trait".
- **D3 (J3). One tie-break** for both tools: discover's existing key.
- **D4 (J4). Grade rule.** When performance data is present and the person's
  superpopulation is known: grade B additionally requires at least one published
  evaluation in that superpopulation (from any publication); otherwise the score is
  at most C, with a caveat token naming the reason (add it to `_PRS_KNOWN_CAVEATS`).
  A score with no evaluation at all is at most C. Unknown population or absent
  performance file → no downgrade. Metric values never affect the grade.
- **D5 (J5). One headline evaluation** per score (matching ancestry, then by a
  different publication, then largest sample, then id), plus counts and the list of
  ancestries evaluated. Metric labels are shown verbatim; no cross-score comparison.
- **D6 (J6). Conservative ancestry mapping**: only unambiguous PGS Catalog
  categories map to AFR/AMR/EAS/EUR/SAS; everything else is shown verbatim and
  counts as "not the person's ancestry".
- **D7 (J7). One tool** `list_vocabulary(kind ∈ {prs_topics, mesh}, contains, limit,
  offset)` in `mcp_server/vocabulary.py`, returning a `Capped` model; paging runs on
  the full list before capping.
- **D8 (J8). Part 3 adds a nested `call: CallQuality | None` only.** No filter
  parameters, thresholds stay the existing constants.
- **D9. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D10. Zero-evaluation scores are at most C regardless of the person's
  population.** Having no published evaluation is a fact about the score, not the
  person. (Settles the spec reviewer's escalation on D4.) With the performance file
  absent, nothing is downgraded.
