# Spec: Cap MCP tool responses at ~50k characters

Status: **implemented.** Local, no network. A cross-cutting guard at the
tool edge. Touches `mcp_server/tools.py` (`tool_guard` — the one wrapper every tool
already passes through), `mcp_server/schemas.py` (a shared truncation marker), and
`mcp_server/resources.py` (the one resource that bypasses `tool_guard`). Relates to
the existing `limit`/`offset` pagination (mcp.spec.md §8) and to [[relevance-ranking]]
(the per-finding `content` inlining is the main offender).

> **Post-implementation update — `search_snpedia` removed.** This spec was built
> when `search_snpedia(rsid=…)` was the cap-exempt by-id escape hatch for an
> oversized SNPedia finding (it returned a non-`Capped` `SnpediaPageOut`). That tool
> has since been removed (see `mcp.spec.md` §1, §8). **The escape hatch is preserved
> by `query_findings(rsid=…)`** (no keyword): it returns the same full page
> `content` + cited `pmids` and is now tagged `_cap_exempt`, exactly as
> `search_literature(pmid=…)` is. So everywhere below reads
> `search_snpedia(rsid=…)` → now **`query_findings(rsid=…)`**, and the
> `Finding.by_id_hint()` for a snpedia finding emits `query_findings(rsid=…)`. The
> `SnpediaSearchOut`/`SnpediaPageOut`/`SnpediaMatch` models referenced below no
> longer exist; the surviving `Capped` list types are `FindingsOut`, `LiteratureOut`,
> `VariantsOut`. The contract (shed lists, hard-error the irreducible item, exempt
> by-id fetches) is otherwise unchanged.

## Motivation

Nothing currently bounds how much a tool returns. The token-hungry paths are real
and already shipping:

- `query_findings` inlines the **full SNPedia wikitext** (`tools.py:588`) / **full
  abstract** (`tools.py:566`) into every finding's `content` (`schemas.py:64`), up
  to `limit=100` findings per call. A page's wikitext is routinely multi-KB; 100 of
  them is hundreds of KB.
- `search_literature` returns up to `max_results=50` articles each carrying a full
  `abstract` (`schemas.py:141`).
- `search_snpedia(rsid=...)` returns a `SnpediaPageOut` whose `content` is one
  page's **entire wikitext** (`tools.py:749`) — a single unbounded blob.
- the `genome://region/...` resource returns up to **1000 variant rows**
  (`resources.py:75`) — capped by count, not by size.

An oversized response wastes the model's context, can blow the client's per-message
limit, and — worst — may be silently dropped or hard-truncated by the transport, so
the model reasons over a corrupted JSON tail without knowing it. We want a single,
predictable ceiling, enforced honestly.

## Current behavior (grounded)

Every tool is wrapped by `tool_guard` (`tools.py:104-114`): it catches
`GenoscopeError` → `ErrorOut` and otherwise returns the typed Pydantic model
untouched. FastMCP serializes that model to JSON as the response payload. There is
no size check anywhere.

Resources (`resources.py:16-49`) split two ways:
- `variant`/`findings`/`article` resources just `await` the matching **tool** and
  return its `.model_dump_json()` (`resources.py:20,26,34`) — so they pass through
  `tool_guard` and inherit whatever it decides.
- the `region` resource calls the plain `_region` helper (`resources.py:40,49,52-81`),
  **not** a tool, so it bypasses `tool_guard` and needs the cap applied separately.

## Design

One ceiling, one measure, **never a silent cut, never a half-sentence of prose.**
Two decisions shape it (both settled — see Decisions): the over-budget behavior is
**hybrid** (shed lists, hard-error an irreducible single item — no clamping), and
exact **by-id lookups are exempt** from the cap and serve as the full-content escape
hatch the hard error points to.

- **The measure.** `MAX_RESPONSE_CHARS = 100_000` (50_000 as shipped; raised
  2026-12-13 by owner decision), the length of the serialized
  result — `len(model.model_dump_json())` for the Out models, `len(text)` for the
  `region` JSON string. Characters of the emitted JSON (the unit the user asked for;
  ≈ 12–16k tokens). Override via `GENOSCOPE_MAX_RESPONSE_CHARS`, read once in
  `config.py`. Counting the JSON (not the Python object) is deliberate: it's what
  crosses the wire, structural overhead included.

- **Enforcement at the tool edge.** Extend `tool_guard` (already universal): after
  the inner tool returns, serialize; within budget → return unchanged (the
  overwhelmingly common case — one `model_dump_json()` + `len()`, negligible).
  Skip entirely for **cap-exempt** results (below). Otherwise reduce:

  1. **Shed trailing list items.** For the list-shaped responses
     (`FindingsOut.findings`, `LiteratureOut.articles`, `SnpediaSearchOut.matches`,
     and the `region` payload's `variants`) drop items from the end until it fits,
     leaving `total_matches` truthful, lowering `returned`/`count` to the kept tally
     and setting the truncation marker. Reuses the existing pagination contract: the
     caller replays the call in `more_results`. This is the **only** trimming lever —
     whole items in or out, never a mangled one.
  2. **Hard-error an irreducible single item.** If shedding can't make it fit because
     a *single* item's inlined free-text is itself > 50k (one finding whose `content`
     is a giant wikitext page; one article with a huge abstract), don't clamp it —
     return a structured `ErrorOut` whose `suggestion` names the **uncapped by-id
     path** to that item: `search_snpedia(rsid=...)` for the page, or
     `search_literature(pmid=...)` / `genome://literature/{pmid}` for the abstract.
     So the caller never receives partial prose — it's whole, or it's redirected.

- **By-id lookups are cap-exempt.** Exact single-record retrieval returns one
  addressable item the caller explicitly named, so it is **not** capped and is the
  escape hatch the hard error above relies on:
  - `search_literature(pmid=...)` and its mirror `genome://literature/{pmid}` — one
    `Article`;
  - `search_snpedia(rsid=...)` — one `SnpediaPageOut` (full wikitext).

  These tools also serve *capped* modes (`search_literature(query=...)`,
  `search_snpedia(keyword=...)`), so exemption is **per-call, not per-tool**: the by-id
  branch tags its result cap-exempt via a private, non-serialized marker (e.g. a
  Pydantic `PrivateAttr` `_cap_exempt = True`, or a sentinel `tool_guard` recognizes)
  that the guard checks before measuring. The other resources
  (`genome://variants/{rsid}`, `genome://findings/{rsid}`) and `region` return
  *lists*, not a single record, so they stay capped (shed-and-flag) — consistent.

- **Make the shedding polymorphic, not a type-switch.** A shared `Capped` base
  (below) declares, per response type, *which* field is the sheddable list (and the
  per-item text field whose size triggers the hard-error branch). `tool_guard` calls
  `result.trim(budget)` when `isinstance(result, Capped)` and it's over — so a future
  tool/field is a declaration on the model, not an edit to the guard. The `region`
  dict isn't a model; apply the same shed via a small `_cap_region(payload, budget)`
  helper in `resources.py` (or promote the region payload to a `Capped` model for
  uniformity — minor cleanup, noted).

- **Surface it, always (Rule 11), and make it actionable.** For the shed path, add to
  the list envelope: `truncated: bool = False` and `truncation: str | None = None`,
  with a note giving the resume offset and, for genome-dependent queries, the
  opaque `continuation`. The tool guard measures the complete serialized page
  including the call in `more_results`, the paging hook in `next` where present,
  and the truncation note. Even a shortened last page needs these fields.
  If one item with its required metadata cannot fit, the
  `ErrorOut.suggestion` carries the by-id retrieval call. Mirrors the existing
  surfaced `retracted_excluded` count — never a quiet drop.

## Decisions

1. **Over-budget = hybrid** (not clamp-and-flag, not always-hard-error). Lists trim &
   flag; a single irreducible blob hard-errors. Rationale: shedding whole items is
   safe, but clamping prose mid-sentence risks the model reading a truncated abstract
   as complete — so text is whole-or-redirected, never partial.
2. **By-id fetch is exempt** (cap the broad search/list paths only). Rationale: a
   by-id GET is an explicit "give me this whole record"; keeping it uncapped gives the
   hard error an honest target. The cost is that one record *can* exceed 50k via a
   by-id call — accepted, because that call is deliberate and bounded to a single item.

## Schema / API changes

- New shared base in `schemas.py`:
  ```python
  class Capped(BaseModel):
      truncated: bool = False
      truncation: str | None = None
      # subclasses declare: the sheddable list attr + the per-item text attr
  ```
  inherited by the **list** responses `FindingsOut`, `LiteratureOut`,
  `SnpediaSearchOut`, `VariantsOut`. **Not** `SnpediaPageOut` — it's a single-record
  by-rsID payload, hence cap-exempt and never partially returned. Defaults
  (false/null) → no change to existing well-sized responses.
- Optionally echo `offset`/`limit` on `FindingsOut`/`LiteratureOut` so the truncation
  note can name the exact next offset.
- A private `_cap_exempt` marker mechanism on the by-id branches (see Design).
- No tool **signatures** change — the cap is automatic, not a per-call knob (the user
  asked to limit responses "generally"); the by-id paths are the deliberate uncapped
  route.
- `MAX_RESPONSE_CHARS` constant + `GENOSCOPE_MAX_RESPONSE_CHARS` env override.

## Files in play

- `mcp_server/tools.py` — extend `tool_guard` with the cap-exempt skip + size check +
  `result.trim(budget)` (shed) + the hard-error-on-irreducible-item branch; tag the
  `search_literature(pmid=...)` / `search_snpedia(rsid=...)` branches cap-exempt.
- `mcp_server/schemas.py` — the `Capped` base + the two fields; per-model shed
  declarations; optional `offset`/`limit` echo.
- `mcp_server/resources.py` — `_cap_region` for the one non-tool resource; the
  tool-delegating resources inherit the tool's decision (incl. the exemption for
  `genome://literature/{pmid}`).
- `mcp_server/config.py` — read `GENOSCOPE_MAX_RESPONSE_CHARS` (default 50_000).
- `tests/test_tools.py` — fixtures that force each branch.

## Acceptance criteria

Numbered, each independently checkable (a test per item).

1. **Measure = serialized JSON, boundary inclusive.** The check is
   `len(result.model_dump_json())`, not Python object size. A response whose JSON is
   exactly N chars passes **unchanged** when the budget is N (the rule is `≤`), and is
   reduced when the budget is N−1.
2. **Shed — every list response.** For each `Capped` list type — `FindingsOut`,
   `LiteratureOut`, `SnpediaSearchOut`, `VariantsOut` — a response over budget drops
   trailing items until the JSON fits; `total_matches` stays the **true full count**;
   `truncated=True`; and the kept items are the original **prefix, byte-for-byte**
   (no item mutated).
3. **Actionable note.** `truncation` names the exact resume point — `offset = original
   offset + kept` — and any required `continuation`. Replaying the emitted call
   returns the dropped items with **no
   overlap and no gap**.
4. **Hard-error an irreducible item.** When the *first* item of a page alone exceeds
   budget, the tool returns `ErrorOut(error_type="response_too_large")` whose
   `suggestion` names the by-id retrieval (`search_snpedia(rsid=...)` /
   `search_literature(pmid=...)`); **no partial item** is returned.
5. **By-id exemption delivers.** `search_literature(pmid=...)` and
   `search_snpedia(rsid=...)` return the **full record even when it exceeds budget** —
   not truncated, not errored — proving the escape hatch criterion 4 points at works.
6. **`region` resource — same contract.** A `genome://region/...` payload over budget
   sheds trailing variants, lowers `count`, sets `truncated` — list-shed semantics for
   the one non-tool path.
7. **No regression at the default.** With no env override (50k), a normal response is
   `truncated=False`, `truncation=None`, and byte-identical to today (one extra
   `len()` on the common path).
8. **Override honored.** `GENOSCOPE_MAX_RESPONSE_CHARS=1000` caps a response at 1000
   that would pass at 50k — proving the limit isn't hard-coded at the call sites.

## Caveats / non-goals

- **Characters ≠ tokens.** 50k chars is a proxy for context cost; if a token budget is
  ever needed, swap the measure in one place — the enforcement point doesn't move.
- **The cap is a backstop, pagination is the interface.** It bounds the *response*;
  the right ergonomics for "too much matched" is still `limit`/`offset`.
- **No partial prose, ever.** Lists lose whole items (flagged); a single oversized item
  is redirected, not clamped. The only way to receive a >50k blob is to ask for it by
  id — a deliberate, single-record call.
- **The exemption is a deliberate hole in "limit everything".** A by-id fetch can
  exceed 50k. That's the accepted cost of having an honest full-content path; if even
  by-id must be bounded, that's the "paged blob access" option we deferred — its own
  spec.
- Re-serializing to measure is cheap relative to the SQLite work already done; the shed
  path (only on over-budget list responses) re-checks while dropping — acceptable for
  the rare case. If it ever shows up, shed by estimated bytes-per-item instead of
  re-serializing per drop.
- 50k is the requested starting value, not a derived constant; the env override is the
  knob to revisit once real client limits are known.
