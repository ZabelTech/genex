# Spec: LD / clumping-aware risk aggregation

Status: **proposed.** Source: `improvements.spec.md` A-P1 (the most dangerous
*interpretation* error in the session). Touches `mcp_server/tools.py`
(`query_findings`), `mcp_server/schemas.py`, `build_gene_lookup.py`, `data/`.

## Motivation

`query_findings` returns one row per matched SNPedia genotype, each with its own
magnitude / odds ratio. When several returned variants sit in the **same locus / LD
block**, they are **not independent** — their odds ratios must **not** be
multiplied. The session's worst trap was rheumatoid arthritis: ~2.3×, ~2×, and ~4×
findings all inside the **HLA region**, which is one signal, not a 2.3·2·4 ≈ 18×
stack. Nothing in the current output warns the model that those rows are
correlated, so naive aggregation massively overstates risk.

## Current behavior (grounded)

`_query_findings` (`mcp_server/tools.py:186-278`) emits independent `Finding`
rows sorted by magnitude. Each `Finding` already carries `gene`, `chrom`, `pos`
(`tools.py:272-275`) — enough to *group* by locus, but no grouping is done and no
correlation flag exists.

## Design

The goal is a **flag, not a combined number.** We do not have per-finding effect
sizes on a common scale or independence assumptions, so we must **not** compute a
merged odds ratio — only mark which findings are correlated so they're treated as a
single signal.

1. **Assign each finding an LD block.** Load a static, ancestry-specific LD-block
   BED (e.g. Berisa–Pickrell ~1700 approximately-independent EUR blocks; ship
   per-population variants later — see [[ancestry-frequencies]]) into

   ```sql
   CREATE TABLE ld_blocks (
     chrom TEXT, start INTEGER, end INTEGER, block_id INTEGER, population TEXT,
     PRIMARY KEY (chrom, start, population)
   );
   CREATE INDEX ix_ld ON ld_blocks(chrom, start, end);
   ```

   At query time, map each finding's GRCh37 `(chrom, pos)` to its `block_id` by
   interval lookup. **Fallbacks** when no block matches: group by `gene`, else by a
   fixed window (e.g. ±250 kb) — clearly labelled as coarser than true LD.

2. **Annotate, then optionally collapse.** Add `clump_id` to every `Finding`. Add a
   `clump: bool = False` parameter to `query_findings`:
   - `clump=False` (default): every finding returned as today, **plus** `clump_id`
     and a `clump_size` so the model can see "these 3 share clump 42."
   - `clump=True`: return one **lead** finding per clump (highest |magnitude|),
     with `clump_members` listing the suppressed rsIDs, and a human-readable
     `note` ("3 correlated findings in this LD block — treat as one signal; do not
     multiply odds ratios").

3. **Never multiply.** The output deliberately exposes the grouping but **not** a
   product of magnitudes. Combining correlated ORs is statistically invalid here;
   that's the whole point of the feature.

## Schema / API changes

- `Finding`: add `clump_id: int | None`, `clump_size: int`,
  `clump_members: list[str] | None` (populated only on the lead when `clump=True`).
- `query_findings(..., clump: bool = False)`; sorting still via the `_ORDER`
  whitelist, applied **after** clumping when `clump=True`.
- `FindingsOut`: optionally add `clumped: bool` echoing the mode.

## Files in play

- `build_gene_lookup.py` (or a small new `build_ld_blocks.py`) — load the LD-block
  BED into `data/snpedia.db`; document the source + population.
- `mcp_server/tools.py` — interval lookup + clumping in `_query_findings`.
- `mcp_server/schemas.py` — `Finding` clump fields, `FindingsOut.clumped`.
- `mcp.spec.md` §7.2/§8 — note `ld_blocks` and the clumping option.

## Verification

- Seed three fixture findings in the HLA region (chr6) with magnitudes 2.0/2.3/4.0:
  `clump=False` → all three returned with the **same** `clump_id`, `clump_size=3`.
  `clump=True` → one lead (mag 4.0) with `clump_members=[other two]` and the
  "treat as one signal" note.
- Two findings in genuinely different blocks → distinct `clump_id`s, never merged.
- No `ld_blocks` table → falls back to gene/window grouping, and the response says
  so (Rule 11 — no silent downgrade).

## Caveats / non-goals

- LD blocks are **population-specific**; a EUR block map applied to a non-EUR
  genome is approximate. Tie the chosen population to inferred ancestry
  ([[ancestry-frequencies]]).
- This flags correlation; it does **not** produce a validated combined risk. Real
  multi-variant risk is [[prs-scoring]]'s job, using published per-variant weights.
- Approximately-independent blocks ≠ true pairwise r². Good enough to stop naive
  stacking; not a substitute for an LD-reference r² lookup if higher fidelity is
  later needed.
