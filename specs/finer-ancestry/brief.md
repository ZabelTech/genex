# Brief: finer ancestry (stream S4b)

Stream S4b of `specs/plans/insight-surface-v2.plan.md`. The measured feasibility study is
`research.md` in this directory (read it first, with `prototype_panel.py`, `study.py` and
`results.json`); verified literature context is `literature-addendum.md`. Binding
decisions: `decisions.md` (they override this brief and the research where they differ).

## Why
`infer_ancestry` resolves five continental groups. The `lineage()` tool has a
`finer_ancestry` section that currently reports `available: false`, because the lineage
research found no published panel that resolves below continents. The study measured one:
on 2,504 held-out 1000 Genomes samples, 13 merged groups are called with 97.6% top-1
accuracy (every group >= 93.0%) from 20,000 markers, in 0.81 s, from a 3.92 MB file.

The study also measured the limit that decides the wording: when a population is removed
from the reference and its members are scored against the rest, a held-out Japanese genome
is called Han Chinese 101 times out of 104 (median posterior 0.80) and is never flagged as
between or outside the reference groups. 1000 Genomes has no samples from the Middle East,
Central Asia, Oceania, North or East Africa, eastern Europe, or Scandinavia outside
Finland. No statistic inside the panel detects this; only the wording can be honest about
it.

## What to build
1. **`build_finer_ancestry.py`** -> `data/finer_ancestry.db` (env `FINER_ANCESTRY_DB`, a
   `config.finer_ancestry_db_path()` like the other catalogs): marker selection and
   per-population allele frequencies from the 1000 Genomes phase 3 genotypes plus the
   sample panel file, the group partition, the tempering factor and the thresholds.
   Deterministic, fail loud, atomic replace, provenance (source URLs, release, build date,
   marker count, the accuracy figures it was measured at) stored and shown. Promote
   `prototype_panel.py`'s `extract`/`build` into it rather than inventing a second method;
   keep `score` as the query-side implementation. Missing or unreadable file: the section
   reports `available: false` with that reason, and nothing else changes.
2. **The `finer_ancestry` section of `lineage()`**: the called group, the tempered
   confidence, the top three populations with their scores, the abstention path, the
   between/outside-reference flag, the markers used and missed, and the mandatory
   sentences of the research's wording section.
3. **Optionally re-point `infer_ancestry`** at the same panel for its five-group estimate
   (J11) if and only if that can be done without changing its output schema or its
   callers; otherwise leave it and say why in the spec.
4. `specs/mcp.spec.md` updated; `mcp_server/FINER_ANCESTRY_DATA.md` with sources, licence
   and the measured accuracy table.

## Not in scope
- Server `INSTRUCTIONS`, `mcp_server/prompts.py`, `skills/` (stream S8).
- Local ancestry, chromosome painting, admixture proportions, any percentage by region.
- Any new dependency; numpy may be used only if already a dependency and only where the
  study showed it matters.

## Constraints
- Query budget: well under 2 s, pure Python + SQLite over the genome's `variants` table by
  indexed position lookups; measured 0.81 s end-to-end in the study.
- Everything added is measured by `cap()`; assert `len(out.model_dump_json()) <= budget`.
- Hermetic tests. The accuracy claims in code, data and prose must come from the study's
  held-out measurements, never from a number anyone typed by hand.
