# Spec: Usage logging — capture MCP tool calls to identify common usage patterns

Status: **proposed.** Local, no network, no new dependencies (stdlib `logging` only).
A cross-cutting instrument at the one tool edge every call already passes through
(`mcp_server/tools.py` `tool_guard`, `tools.py:99-111`), plus the one resource that
bypasses it (`mcp_server/resources.py` `_region`). Adds `mcp_server/usage.py`, two
`config.py` accessors, and an optional per-model `usage_summary()` hook on the
`Capped` Out models (`schemas.py`). Relates to [[response-size-limit]] (same edge,
same "polymorphic not a type-switch" treatment) and to `mcp.spec.md` §16 (privacy:
"No request logging by default" — this spec is the deliberate, gated opt-in).

## Motivation

We ship three local tools (`query_variant`, `query_findings`, `search_literature`,
`mcp.spec.md` §8) and a backlog of deferred work — seven external-API tools (§17.A)
and the `specs/backlog/*` features. We have **no data on how the tools are actually
used**: which dominate, which parameter combinations recur, how deep callers page,
which queries error, how often a response hits the size cap. Today nothing records a
single tool call — the only loggers in the codebase are `genoscope.auth` /
`genoscope.auth_server` (`auth.py:28`, `auth_server.py:47`), neither of which sees a
tool invocation.

The goal is **not** request tracing or audit — it is to learn the *shape* of real
usage so it can steer the roadmap: if `query_findings(keyword=…)` dominates, the
literature path deserves investment; if callers routinely page past the first
`limit`, the default page is too small; if a particular `error_type` recurs, that gap
is the next backlog item. The framework exists to be turned on, gather a representative
window, analysed offline, and turned off — not to run forever by default.

## What "usage pattern" means here (and the privacy line)

A *pattern* is the **shape** of a call, not its sensitive payload: which tool, which
**parameters were supplied**, the low-cardinality knobs (`order_by`, `build`, `clump`,
`type`), pagination depth (`offset`/`limit`), outcome (success vs `error_type`),
result size (`total_matches`, `returned`, `truncated`), and latency. None of that
requires the *values* of `rsid` / `chrom` / `pos` / `gene` / `keyword` / `query`.

Those values are exactly what `mcp.spec.md` §16 flags: this server answers **one
person's genome**, and an rsID/gene/keyword a caller asks about is a health-relevant
query about that person. So the default is **shape-only**: record *which* sensitive
parameters were present, never their literal values. Raw values are a separate,
explicit opt-in (`GENOSCOPE_USAGE_LOG_RAW_ARGS`) for a trusted operator debugging
their own server — never the default. (Rule 6: the two readings — "I need analytics"
vs "I need full request bodies" — don't get averaged; analytics wins by default,
full bodies are a named, off-by-default switch.)

## Current behavior (grounded)

- Every tool is wrapped by `tool_guard` (`tools.py:99-111`): `@mcp.tool()` sits
  **over** `@tool_guard` (`tools.py:138-139,390-391,443-444,1194-1195`), so FastMCP
  registers the guarded wrapper and **every** tool call flows through one `async def
  wrapper(*a, **k)`. It already holds the call's keyword arguments (`k`) and the
  returned model. It does **not** time the call or record anything.
- The `region` resource calls the plain `_region` helper and **bypasses** `tool_guard`
  (`resources.py`, per [[response-size-limit]] "Current behavior"); the other resources
  delegate to a tool and inherit its edge.
- No `logging` config exists for tools; `config.py` has no logging knob. MCP tools and
  the webapp emit nothing per request. uvicorn's own access log is the only request
  trace, and it sees only `POST /mcp` — not which tool or with what shape.
- MCP tools share the webapp's event loop (`mcp.spec.md` §12, D2/D7): a blocking call
  in the wrapper stalls VCF uploads too, so the instrument must not do blocking file
  I/O on the loop thread.

## Design

One event per tool call, emitted at the universal edge, **shape-only by default**,
written as JSON Lines, **off unless an operator turns it on**, and structurally unable
to break a tool call.

- **New module `mcp_server/usage.py`.** Owns: the `genoscope.usage` logger (matches the
  existing `genoscope.*` naming, `auth.py:28`), a JSON-lines formatter, the redaction
  rules, and a single `emit(event: dict)` entry point. Configured once, lazily, on
  first `emit` — no import-time side effects.

- **Enable is opt-in, default OFF (honors §16).** `config.usage_log_path()` reads
  `GENOSCOPE_USAGE_LOG`; **unset → disabled**, `emit` is a no-op (one `if path is None:
  return`, negligible on the hot path). Set → JSONL is appended to that path. There is
  no "default location" that silently starts logging health queries; an operator names
  the file to consent. When a path is given but a bare directory is wanted, default the
  filename under it; never default to world-readable `/tmp` (same reasoning as §16's
  cache-dir rule).

- **Instrument `tool_guard` (the one edge).** Wrap the existing body:

  1. `t0 = time.perf_counter()` before `await fn(*a, **k)`.
  2. After it returns (success **or** the `GenoscopeError → ErrorOut` branch, **or**
     the response-size hard-error), build the event (below) and `usage.emit(event)`.
  3. `duration_ms = round((perf_counter()-t0)*1000, 1)`.

  The `_cap_response` outcome is known here too, so `truncated` / `response_too_large`
  are captured without a second hook. No tool **signature** changes — the instrument is
  automatic, exactly as the size cap is ([[response-size-limit]] "Schema / API
  changes").

- **Argument shape, derived generically (no per-tool branch).** Bind the call once with
  `inspect.signature(fn).bind(*a, **k)` (robust whether FastMCP passed positional or
  keyword — assumption: it passes keyword, but binding covers both; Rule 1), giving a
  `name → value` map. Then:
  - `params_present`: the sorted list of parameter names whose value is not `None` —
    *this is the core pattern signal* (e.g. `["gene","keyword","offset"]`).
  - **Safe knobs, logged raw** (a single whitelist in `usage.py`): low-cardinality,
    non-identifying — `order_by`, `build`, `clump`, `type`, `limit`, `offset`,
    `max_results`. (Numbers/enums/booleans; `limit`/`offset` are pagination depth, not
    health data.)
  - **Sensitive args, logged as presence only** by default — `rsid`, `chrom`, `pos`,
    `gene`, `keyword`, `query`, `pmid`: recorded in `params_present`, **values
    withheld**. Under `GENOSCOPE_USAGE_LOG_RAW_ARGS` truthy they are added to a
    `raw_args` sub-object; off by default (`config.usage_log_raw_args()`,
    falsey-default like `require_auth`'s `_FALSEY` parsing, `config.py:92-104`).

- **Result shape, polymorphic not a type-switch.** Mirror [[response-size-limit]]'s
  `Capped` approach: from any `Capped` result read the generic `total_matches`,
  `returned`-equivalent (kept items), and `truncated`/`truncation` it already carries —
  no `isinstance` ladder. For tool-specific signal (e.g. `query_variant`'s `status` ∈
  callable/no_coverage/homozygous_reference, `query_findings`'s finding `type` mix),
  add an **optional** `usage_summary(self) -> dict` declared on the Out model; the
  wrapper calls it when present (`getattr(result, "usage_summary", None)`), so a new
  tool's signal is a declaration on its model, not an edit to the edge. `ErrorOut`
  contributes `outcome="error"` + `error_type`; success contributes
  `outcome="ok"`.

- **Cover the one non-tool path.** `_region` bypasses `tool_guard`, so add a single
  explicit `usage.emit(...)` there (small, mirrors `_cap_region` in
  [[response-size-limit]]) tagged `tool:"genome://region"`, so resource usage isn't a
  blind spot. The tool-delegating resources inherit the tool's event already.

- **Off the event loop (respects §12).** The event-loop thread must only do an
  in-memory enqueue, never a file write. Use the stdlib `logging.handlers.QueueHandler`
  on `genoscope.usage` feeding a `QueueListener` that owns the `FileHandler` on a
  background thread (started once in `usage.py`). `emit` → format dict → `log.info` →
  `QueueHandler.enqueue` (lock-free `queue.Queue.put_nowait`); the listener thread does
  the blocking append. Stdlib only, no new dependency, and the shared loop never blocks
  on disk.

- **Never break a tool, never hide that logging broke (Rule 11).** `emit` wraps its
  body in `try/except Exception`: a formatting/enqueue failure must not propagate into
  the tool result (instrumentation is not the data path). But it is **not** swallowed
  silently — on the first failure, log one `WARNING` to `genoscope.usage` (e.g.
  unwritable path) and set a module flag so subsequent calls short-circuit to no-op
  instead of re-failing per call. So a misconfigured log degrades to "off, and said
  so", never to "every query crashes" and never to "silently dropping everything".

- **Logger isolation.** `genoscope.usage.propagate = False` and its own handler, so
  usage JSONL never mixes into the app/uvicorn logs and app logs never pollute the
  JSONL (clean to parse with `jq`).

## The event (one JSON object per line)

```json
{
  "v": 1,
  "ts": "2026-06-13T11:32:18.412Z",
  "tool": "query_findings",
  "outcome": "ok",
  "error_type": null,
  "duration_ms": 8.3,
  "params_present": ["gene", "keyword", "offset"],
  "knobs": {"order_by": "magnitude_id", "clump": true, "limit": 100, "offset": 0},
  "result": {"total_matches": 240, "returned": 100, "truncated": true,
             "summary": {"types": {"snpedia": 12, "pmid": 88}}},
  "session": "a1b2c3"
}
```

- `v` — event-schema version, so offline analysis can evolve (cheap, set once).
- `ts` — UTC ISO-8601 (the formatter's, not the caller's clock).
- `tool` — function name, or `genome://region` for the resource path.
- `outcome` ∈ `ok` | `error`; `error_type` from `ErrorOut` (`not_found`,
  `response_too_large`, …) — the **error histogram is a roadmap signal**.
- `params_present` — the call's shape (sensitive values withheld here).
- `knobs` — the safe-to-log raw knobs that were set.
- `result` — generic `Capped` fields + optional per-model `summary` from
  `usage_summary()`. Absent/`null` for errors.
- `session` — **optional, best-effort**: an opaque short id from FastMCP's request
  context if reachable without touching tool signatures (lets a `query → page → page`
  sequence be reconstructed — itself a usage pattern); omitted entirely if not
  available. Never the auth `sub`, never a token.
- `raw_args` — present **only** under `GENOSCOPE_USAGE_LOG_RAW_ARGS`; the withheld
  sensitive values, for an operator debugging their own server.

## Configuration

| var | default | meaning |
|---|---|---|
| `GENOSCOPE_USAGE_LOG` | unset → **disabled** | JSONL append path; setting it consents to logging (§16) |
| `GENOSCOPE_USAGE_LOG_RAW_ARGS` | falsey | include literal `rsid`/`gene`/`keyword`/… values in `raw_args` |

Two accessors in `config.py` (`usage_log_path()`, `usage_log_raw_args()`), resolved
per call like the others (`config.py:206-215` is the pattern: int/flag parse that
degrades to the safe default rather than crashing the edge).

## What this answers (ties back to the goal)

The JSONL is analysed offline (`jq` / a few lines of pandas — no dashboard in scope):

- **Tool mix** — `jq -r .tool | sort | uniq -c`: which of the three dominate.
- **Parameter combinations** — `uniq -c` over `params_present`: e.g. is
  `query_findings` mostly bare-rsID lookups, keyword search, or gene filters?
- **Pagination depth** — distribution of `knobs.offset`: are callers paging past
  `limit`? → tune the default page.
- **Error histogram** — `outcome=="error"` by `error_type`: recurring `not_found`
  (missing data → a backlog ingester) vs `response_too_large` (→ retune the cap).
- **Cap-hit rate** — `result.truncated` frequency: how often the size cap fires in
  practice ([[response-size-limit]]'s 50k starting value).
- **Latency by tool/shape** — `duration_ms` percentiles: which patterns are slow.
- **Sequences** — group by `session`: the real query → drill-down → page flows.

## Files in play

- `mcp_server/usage.py` — **new**: `genoscope.usage` logger + `QueueHandler`/
  `QueueListener` JSONL sink, the sensitive/safe arg whitelists, `redact(bound_args)`,
  `emit(event)`, lazy one-time setup, fail-once-then-disable guard.
- `mcp_server/tools.py` — extend `tool_guard`: time the call, bind args, build + `emit`
  the event on every outcome (success / `GenoscopeError` / `response_too_large`). No
  tool signatures change.
- `mcp_server/resources.py` — one `usage.emit(...)` for the non-tool `_region` path.
- `mcp_server/schemas.py` — optional `usage_summary()` on the `Capped` Out models
  (`VariantsOut`, `FindingsOut`, `LiteratureOut`) for tool-specific signal; default
  absent → generic fields only.
- `mcp_server/config.py` — `usage_log_path()`, `usage_log_raw_args()`.
- `tests/test_tools.py` (or a new `tests/test_usage.py`) — fixtures per acceptance item.

## Acceptance criteria

Numbered, each independently checkable (a test per item).

1. **Disabled by default = zero side effects.** With `GENOSCOPE_USAGE_LOG` unset, every
   tool returns byte-identical to today and **no** file is created/written; `emit` is a
   no-op. (Honors §16 "no request logging by default".)
2. **One event per call, all outcomes.** With the log enabled, a successful
   `query_findings`, a `NotFound`-raising call, and a `response_too_large` call each
   append **exactly one** well-formed JSON line with the correct
   `outcome`/`error_type`.
3. **Shape, not values, by default.** A `query_variant(rsid="rs1815739")` event lists
   `"rsid"` in `params_present` and **does not contain the string `rs1815739`** anywhere
   in the line (and no `raw_args` key). The same call's `knobs` *does* carry
   `build`/`limit` if set.
4. **Raw-args opt-in delivers, and only then.** With `GENOSCOPE_USAGE_LOG_RAW_ARGS`
   truthy, the same event gains `raw_args.rsid == "rs1815739"`; with it unset/falsey,
   `raw_args` is absent (proves the switch is the only path to literal values).
5. **Result shape captured generically.** A `query_findings` page that sheds items
   records `result.total_matches` = true full count and `result.truncated == true`
   without any per-type branch in the wrapper; a model exposing `usage_summary()`
   contributes its `summary`, a model without one omits it (no crash).
6. **Region path covered.** A `genome://region/...` read appends an event tagged
   `tool == "genome://region"` even though it bypasses `tool_guard`.
7. **A logging failure never breaks a tool, and is surfaced.** With
   `GENOSCOPE_USAGE_LOG` pointed at an unwritable path, the tool still returns its
   normal result; a single `WARNING` is logged on `genoscope.usage`; and subsequent
   calls no-op rather than re-raising per call. (Rule 11: degrade loud, not silent.)
8. **Off the loop.** The event-loop thread does only an enqueue — assert the
   `tool_guard` path performs no file write inline (the `FileHandler` lives on the
   `QueueListener` thread), so a slow disk can't stall the shared webapp loop (§12).
9. **Latency recorded.** Each event carries a positive `duration_ms` measured around
   `await fn(...)`.

## Non-goals

- **Not audit/security logging.** Auth events already go to `genoscope.auth*`
  (`auth.py:28`); this is product analytics over the tool surface, kept separate
  (`propagate=False`). The two could later share a JSON formatter — out of scope here.
- **No log shipping, DB, or dashboard.** JSONL on local disk; analysis is offline.
  If aggregation is ever needed, the file is the ingestion source — the emit point
  doesn't move.
- **No sampling.** Single-user, low volume; every call is logged when enabled. A sample
  rate is a one-line future knob if volume ever warrants it.
- **No new dependency.** Stdlib `logging` + `queue` only.
- **The raw-args switch is a deliberate hole in "shape-only".** Enabling it writes a
  person's genome queries to disk in the clear; that is the operator's explicit,
  off-by-default choice for debugging their own server, mirrored on §16's "external
  calls leak rsIDs/genes" reasoning — not something any caller can trigger.
