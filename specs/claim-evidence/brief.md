# Brief: claim-level evidence, actionability, sensitivity, `highlights` and `actionable`

Stream S7 of `specs/plans/insight-surface-v2.plan.md`. Research with measured numbers and
code references: `research.md` in this directory (read it first). Binding decisions:
`decisions.md` (they override this brief and the research where they differ).

## Why
`discover` grades most insights by the *type of paper* that mentions the variant (a
proxy). The owner wants facts that are "entertaining, interesting, and proven in science":
the grade should rest on the claim itself where a source grades the claim, every insight
should say whether anything can be done about it and how heavy it is, and the default
call should return a varied, light deck rather than one lens.

## What to build
1. **GWAS Catalog mirror.** `build_gwas.py` builds `data/gwas.db` (env `GWAS_DB`, a
   `config.gwas_db_path()` like the other catalogs) from the GWAS Catalog associations
   download: replicated (rsID, mapped trait) pairs only, under the replication rule in
   `decisions.md`. Stdlib only, fail loud, atomic replace, release date stored and shown.
   Missing or unreadable file: `discover` works as today and says so in `notes`.
2. **GWAS statement on SNPedia insights.** When the rsID of a SNPedia-sourced insight has
   replicated associations, the insight's evidence gains a separate, clearly labelled
   statement (trait, number of publications, best p, grade B). The SNPedia sentence keeps
   its own grade; the two are never merged.
3. **`basis` says which kind of grade it is**: it starts with `claim-level:` or
   `paper-type proxy:` on every insight from every lens.
4. **`actionability`** (`none` | `lifestyle` | `discuss_with_clinician`) and
   **`sensitivity`** (`light` | `health` | `serious`) on every insight, by the
   deterministic rules of research §7 as amended in `decisions.md`.
5. **Pharmacogenomics as a `discover` source.** A gene result from the `pharmacogenomics`
   module with a non-normal, determined phenotype and at least one CPIC level A or B drug
   pair becomes an insight (grade from the CPIC level; call confidence in `caveats`;
   `next` points to `pharmacogenomics(gene=…)`).
6. **`lens='actionable'`**: only `discuss_with_clinician` and `lifestyle` items.
7. **`lens='highlights'`, the new default of `discover()`**: the round-robin mixed deck of
   research §8 (sources in fixed order, own ranking kept, deduplicated, `serious` items
   left out and counted, default size 8, a failing source becomes a note).
   `surprising` stays available by name.
8. **`clinical_variants` findings gain a claim-level grade** from the review stars (see
   `decisions.md`); nothing else about that tool changes.
9. `genome_summary` offers `discover()` whenever any `highlights` source works.
10. `specs/mcp.spec.md` updated; tests updated where they pinned the old default lens
    (research §9 lists them) — each change justified, none weakened.

## Not in scope
- Server `INSTRUCTIONS`, `mcp_server/prompts.py`, `skills/` (stream S8 rewrites them; the
  docstrings of the tools you change are yours).
- Any ClinVar-derived content inside `discover` (see `decisions.md` D3).
- Matching SNPedia free text to GWAS traits; regrading SNPedia claims.
- New lenses beyond `highlights` and `actionable`; cross-source scores.

## Constraints
- `discover` must stay fast: the added work per call is indexed lookups only; the
  `highlights` deck reuses the lens functions and may run them concurrently or in
  sequence, but must not multiply the polygenic work (one read of the precompute).
- Response cap: everything added is measured by `cap()`; assert
  `len(out.model_dump_json()) <= budget` in tests that exercise it.
- Outputs carrying `ErrorOut` are annotated `-> X | ErrorOut` and tested via
  `mcp.call_tool`.
- Hermetic tests (tiny synthetic catalogs); the real build is run once and its counts
  compared with research §3.
