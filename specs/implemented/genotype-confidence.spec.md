# Spec: Inline genotype confidence in findings

Status: **superseded** by `specs/api-upgrades/spec.md` Part 3; stale in 11 places per research §5. (Was: proposed; `discover` already carries the same dp/gq/filter/low_confidence
signal in its own envelope and defines `_DP_MIN`/`_GQ_MIN`/`_low_confidence` in
`tools.py`; reuse them here). Source: `improvements.spec.md` A-P2. The most surgical of the
set — the data is already read, just not surfaced. Touches `mcp_server/tools.py`
(`query_findings`) and `mcp_server/schemas.py`.

## Motivation

`query_findings` reports `magnitude` / `repute` but nothing about **call quality**.
A magnitude-4 "Bad" finding sitting on a `DP=4`, `FILTER≠PASS` call should be read
very differently from the same finding on a `DP=40 PASS` call — but today the model
can't tell without a separate `query_variant` round-trip per finding. Low-confidence
calls are therefore presented with the same authority as high-confidence ones.

## Current behavior (grounded)

`_query_findings` already pulls genome rows and **already selects `filter`**
(`tools.py:239`: `cols = "rsid,chrom,pos,ref,alt,gt,filter"`) but drops it — it's
used only implicitly, never returned. The genome `variants` table also has `dp`,
`gq`, `qual` (see the `query_variant` column list, `tools.py:129`), which are
**not** selected here. So the confidence data is one column-list edit away.

## Design

1. **Select the quality columns.** Extend the genome query in `_query_findings`
   (`tools.py:239`) to `rsid,chrom,pos,ref,alt,gt,filter,dp,gq,qual`.

2. **Surface them on each `Finding`.** Add `dp`, `gq`, `filter` to the `Finding`
   model and populate from the matched genome row (`tools.py:272-275`).

3. **Add a single derived flag.** Compute `low_confidence: bool` =
   `filter != "PASS"` **or** `dp < DP_MIN` **or** `gq < GQ_MIN` (defaults
   `DP_MIN=10`, `GQ_MIN=20`, configurable; `None` values don't trigger the flag).
   One boolean keeps the signal obvious without forcing the model to reason over raw
   metrics — but the raw metrics are still there for when it should.

4. **Optional filtering.** Add `min_dp` / `min_gq` / `pass_only` parameters to
   `query_findings` so a caller can exclude low-confidence calls for
   load-bearing questions. Default off (return everything, flagged) — surfacing
   beats silent dropping (Rule 11).

## Schema / API changes

- `Finding`: add `dp: int | None`, `gq: int | None`, `filter: str | None`,
  `low_confidence: bool`.
- `query_findings(..., min_dp: int | None = None, min_gq: int | None = None,
  pass_only: bool = False)`.
- No new tables, no new build step — pure plumbing of existing columns.

## Files in play

- `mcp_server/tools.py` — column list (`tools.py:239`), `Finding` construction
  (`tools.py:272-275`), optional filter predicates in `_query_findings`.
- `mcp_server/schemas.py` — `Finding` confidence fields.
- `tests/test_tools.py` — fixtures already carry `gt`/`filter`; extend with
  `dp`/`gq`.

## Verification

- A fixture finding on a `DP=4`, `FILTER=lowDP` call → `low_confidence=True`,
  `dp=4`, `filter="lowDP"`.
- The same finding on `DP=40 PASS GQ=99` → `low_confidence=False`.
- `pass_only=True` excludes the non-PASS finding; default returns it flagged.
- Regression: existing findings still match (strand/position logic untouched); only
  fields are added.

## Caveats / non-goals

- Thresholds are heuristics — expose them in config, don't bury them.
- This reports the **call's** confidence, not the **association's** strength
  (that's `magnitude`). Two different axes; keep them distinct in any summary.
- A `null` `dp`/`gq` (caller didn't emit them) means "unknown quality," **not**
  "high quality" — `low_confidence` stays `False` but the nulls are visible, so the
  model doesn't over-trust. Relatedly, absence of a finding altogether is the
  coverage problem (mcp.spec.md §7.2 (coverage track)), not a confidence one.
