# Spec: Usage logging — capture MCP tool calls to identify common usage patterns

Status: **proposed.** Local, no network, no new dependencies (stdlib `logging` only).
A cross-cutting instrument at the one tool edge every call already passes through
(`mcp_server/tools.py` `tool_guard`, `tools.py:99-111`), plus the one resource that
bypasses it (`mcp_server/resources.py` `_region`). Adds `mcp_server/usage.py`, one
`config.py` accessor, and an optional per-model `usage_summary()` hook on the `Capped`
Out models (`schemas.py`). Relates to [[response-size-limit]] (same edge, same
"polymorphic not a type-switch" treatment). `mcp.spec.md` §16 records the matching
security/privacy posture (usage logging on by default, argument values included —
acceptable for this single-user, operator-controlled server).

## Motivation

We ship three local tools (`query_variant`, `query_findings`, `search_literature`,
`mcp.spec.md` §8) and a backlog of deferred work — seven external-API tools (§17.A)
and the `specs/backlog/*` features. We have **no data on how the tools are actually
used**: which dominate, which parameter combinations recur, how deep callers page,
which queries error, how often a response hits the size cap. Today nothing records a
single tool call — the only loggers in the codebase are `genoscope.auth` /
`genoscope.auth_server` (`auth.py:28`, `auth_server.py:47`), neither of which sees a
tool invocation.

The goal is to learn the shape of real usage so it can steer the roadmap: if
`query_findings(keyword=…)` dominates, the literature path deserves investment; if
callers routinely page past the first `limit`, the default page is too small; if a
particular `error_type` recurs, that gap is the next backlog item. Because this is a
single-user server the operator controls, and **privacy is not a concern here**, the
log records the full call — tool, arguments (values included), outcome, result size,
and latency — so the patterns are read directly rather than inferred from redacted
shapes.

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
  trace, and it sees only `POST /mcp` — not which tool or with what arguments.
- MCP tools share the webapp's event loop (`mcp.spec.md` §12, D2/D7): a blocking call
  in the wrapper stalls VCF uploads too, so the instrument must not do blocking file
  I/O on the loop thread.

## Design

One event per tool call, emitted at the universal edge, **on by default**, recording
the **full call including argument values**, written as JSON Lines, and structurally
unable to break a tool call.

- **New module `mcp_server/usage.py`.** Owns: the `genoscope.usage` logger (matches the
  existing `genoscope.*` naming, `auth.py:28`), a JSON-lines formatter, and a single
  `emit(event: dict)` entry point. Configured once, lazily, on first `emit` — no
  import-time side effects.

- **On by default.** `config.usage_log_path()` reads `GENOSCOPE_USAGE_LOG`; **unset →
  the default path** `data/usage.jsonl` (under `SCRIPT_DIR`, the gitignored session-data
  dir, `mcp.spec.md` §7.1), so logging runs with no configuration. A non-empty value is
  used as the path. The opt-**out** is an explicit falsey value (`off` / `0` / `false`
  / `none` / empty) — reusing `config`'s `_FALSEY` parsing (`config.py:92-104`) — which
  makes `emit` a no-op (one `if path is None: return`, negligible on the hot path).

- **Instrument `tool_guard` (the one edge).** Wrap the existing body:

  1. `t0 = time.perf_counter()` before `await fn(*a, **k)`.
  2. After it returns (success **or** the `GenoscopeError → ErrorOut` branch, **or**
     the response-size hard-error), build the event (below) and `usage.emit(event)`.
  3. `duration_ms = round((perf_counter()-t0)*1000, 1)`.

  The `_cap_response` outcome is known here too, so `truncated` / `response_too_large`
  are captured without a second hook. No tool **signature** changes — the instrument is
  automatic, exactly as the size cap is ([[response-size-limit]] "Schema / API
  changes").

- **Arguments, recorded in full.** Bind the call once with
  `inspect.signature(fn).bind(*a, **k)` (robust whether FastMCP passed positional or
  keyword — assumption: it passes keyword, but binding covers both; Rule 1), giving a
  `name → value` map. Record `args` = that map with `None`-valued parameters dropped
  (an omitted optional is noise; a supplied one — `rsid="rs1815739"`, `gene="APOE"`,
  `keyword="power"`, `order_by`, `build`, `clump`, `limit`, `offset` — is the signal).
  No redaction, no whitelist: values go in verbatim. (Privacy not a concern here is what
  lets this stay simple — there is no shape-only mode to maintain.)

- **Result shape, polymorphic not a type-switch.** Mirror [[response-size-limit]]'s
  `Capped` approach: from any `Capped` result read the generic `total_matches`,
  `returned`-equivalent (kept items), and `truncated`/`truncation` it already carries —
  no `isinstance` ladder. For tool-specific signal (e.g. `query_variant`'s `status` ∈
  callable/no_coverage/homozygous_reference, `query_findings`'s finding `type` mix),
  add an **optional** `usage_summary(self) -> dict` declared on the Out model; the
  wrapper calls it when present (`getattr(result, "usage_summary", None)`), so a new
  tool's signal is a declaration on its model, not an edit to the edge. `ErrorOut`
  contributes `outcome="error"` + `error_type`; success contributes `outcome="ok"`.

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
  "args": {"gene": "APOE", "keyword": "alzheimer", "order_by": "magnitude_id",
           "clump": true, "limit": 100, "offset": 0},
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
- `args` — every supplied (non-`None`) parameter and its value. The argument *keys*
  give the call's shape (`jq '.args | keys'`); the values give the actual queries.
- `result` — generic `Capped` fields + optional per-model `summary` from
  `usage_summary()`. Absent/`null` for errors.
- `session` — **optional, best-effort**: an opaque short id from FastMCP's request
  context if reachable without touching tool signatures (lets a `query → page → page`
  sequence be reconstructed — itself a usage pattern); omitted entirely if not
  available.

## Configuration

| var | default | meaning |
|---|---|---|
| `GENOSCOPE_USAGE_LOG` | unset → `data/usage.jsonl` (**on**) | JSONL append path; a falsey value (`off`/`0`/`false`/`none`/empty) disables it |

One accessor in `config.py` (`usage_log_path()`), resolved per call like the others
(`config.py:206-215` is the pattern: parse that degrades to the safe default rather
than crashing the edge).

## What this answers (ties back to the goal)

The JSONL is analysed offline (`jq` / a few lines of pandas — no dashboard in scope):

- **Tool mix** — `jq -r .tool | sort | uniq -c`: which of the three dominate.
- **Parameter combinations** — `uniq -c` over `.args | keys`: e.g. is `query_findings`
  mostly bare-rsID lookups, keyword search, or gene filters?
- **Actual queries** — value frequencies over `.args.gene` / `.args.keyword` /
  `.args.rsid`: which genes, keywords, variants people actually ask about.
- **Pagination depth** — distribution of `.args.offset`: are callers paging past
  `limit`? → tune the default page.
- **Error histogram** — `outcome=="error"` by `error_type`: recurring `not_found`
  (missing data → a backlog ingester) vs `response_too_large` (→ retune the cap).
- **Cap-hit rate** — `result.truncated` frequency: how often the size cap fires in
  practice ([[response-size-limit]]'s 50k starting value).
- **Latency by tool/shape** — `duration_ms` percentiles: which patterns are slow.
- **Sequences** — group by `session`: the real query → drill-down → page flows.

## Files in play

- `mcp_server/usage.py` — **new**: `genoscope.usage` logger + `QueueHandler`/
  `QueueListener` JSONL sink, `emit(event)`, lazy one-time setup, fail-once-then-disable
  guard.
- `mcp_server/tools.py` — extend `tool_guard`: time the call, bind args, build + `emit`
  the event on every outcome (success / `GenoscopeError` / `response_too_large`). No
  tool signatures change.
- `mcp_server/resources.py` — one `usage.emit(...)` for the non-tool `_region` path.
- `mcp_server/schemas.py` — optional `usage_summary()` on the `Capped` Out models
  (`VariantsOut`, `FindingsOut`, `LiteratureOut`) for tool-specific signal; default
  absent → generic fields only.
- `mcp_server/config.py` — `usage_log_path()`.
- `tests/test_tools.py` (or a new `tests/test_usage.py`) — fixtures per acceptance item.

## Acceptance criteria

Numbered, each independently checkable (a test per item).

1. **On by default.** With `GENOSCOPE_USAGE_LOG` unset, a successful tool call appends
   one well-formed JSON line to `data/usage.jsonl` — no configuration required.
2. **One event per call, all outcomes.** A successful `query_findings`, a
   `NotFound`-raising call, and a `response_too_large` call each append **exactly one**
   line with the correct `outcome`/`error_type`.
3. **Argument values recorded.** A `query_variant(rsid="rs1815739", build="GRCh38")`
   event has `args.rsid == "rs1815739"` and `args.build == "GRCh38"`; an omitted
   optional (e.g. `chrom`) is **absent** from `args`.
4. **Disable switch.** `GENOSCOPE_USAGE_LOG=off` (or `0`/`false`/empty) makes `emit` a
   no-op — no file written, tool returns byte-identical to today.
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
- **No sampling, no rotation (yet).** Single-user, low volume; every call is logged. A
  sample rate or a `RotatingFileHandler` is a one-line future swap if volume warrants
  it — the emit point doesn't move.
- **No new dependency.** Stdlib `logging` + `queue` only.
