# Spec: Usage logging — capture MCP tool calls to identify common usage patterns

Status: **implemented.** Local, no network, no new dependencies (stdlib `logging` only).
A cross-cutting instrument at the one edge every tool call already passes through
(`mcp_server/tools.py` `tool_guard`, `tools.py:99-111`), plus an explicit `emit` at the
two non-tool resource helpers. The change is surgical: a new `mcp_server/usage.py`, one
`config.py` accessor, a few lines in `tool_guard`, and one helper in `resources.py` —
**no tool signatures change**. Relates to [[response-size-limit]] (same edge, reuses its
`Capped` base). `mcp.spec.md`
§16 records the matching security/privacy posture (usage logging on by default,
argument values included — acceptable for this single-user, operator-controlled
server).

## Motivation

We ship four local tools — `query_variant`, `query_findings`, `search_literature`
(`mcp.spec.md` §8) and `infer_ancestry` (ancestry-frequencies spec) — plus a backlog of
deferred work (seven external-API tools, §17.A, and the `specs/backlog/*` features). We
have **no data on how the tools are actually used**: which dominate, which parameter
combinations recur, how deep callers page, which queries error, how often a response
hits the size cap. Today nothing records a single tool call — the only loggers in the
codebase are `genoscope.auth` / `genoscope.auth_server` (`auth.py:28`,
`auth_server.py:47`), neither of which sees a tool invocation.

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
  registers the guarded wrapper and **all four tools** flow through one `async def
  wrapper(*a, **k)`. FastMCP introspects that wrapper (via `functools.wraps`, so it
  sees `fn`'s signature) and dispatches with **keyword** arguments, so `k` already holds
  the supplied arguments and the wrapper already holds the returned model. It does
  **not** time the call or record anything.
- Resources split two ways (`resources.py`). The three that **mirror a tool** —
  `genome://variants/{rsid}`, `genome://findings/{rsid}`, `genome://literature/{pmid}`
  — `await` the wrapped tool (`resources.py:20,26,34`), so they pass through
  `tool_guard` and are logged **for free**. The non-tool resources —
  `genome://region/...` (×2 templates, both via `_region`, `resources.py:50-62,65`) and
  `genome://mesh` (`_mesh_vocabulary`, `resources.py:37-47`) — bypass `tool_guard`, so
  they get **one explicit `emit`** at a shared resource helper (Design).
- No `logging` config exists for tools; `config.py` has no logging knob. uvicorn's own
  access log is the only request trace, and it sees only `POST /mcp` — not which tool or
  with what arguments.
- MCP tools share the webapp's event loop (`mcp.spec.md` §12, D2/D7): a blocking call in
  the wrapper stalls VCF uploads too — relevant to where the file write happens (below).

## Design

One event per tool call, emitted at the universal edge, **on by default**, recording
the **full call including argument values**, written as JSON Lines, and structurally
unable to break a tool call.

- **New module `mcp_server/usage.py`.** Owns: the `genoscope.usage` logger (matches the
  existing `genoscope.*` naming, `auth.py:28`), a JSON-lines `FileHandler`, and a single
  `emit(event: dict)` entry point. Configured once, lazily, on first `emit` — no
  import-time side effects. At setup it `os.makedirs(dirname, exist_ok=True)` so a fresh
  checkout (no `data/` yet) doesn't spuriously fail the handler.

- **On by default.** `config.usage_log_path()` reads `GENOSCOPE_USAGE_LOG`: **unset →
  the default path** `data/usage.jsonl` (under `config.SCRIPT_DIR`; `data/` is gitignored
  — `.gitignore:39`, `mcp.spec.md` §7.1), so logging runs with no configuration. The
  opt-**out** is a falsey value — empty, or one of `config._FALSEY` (`0`/`false`/`no`/
  `off`, `config.py:92`) — which returns `None`, making `emit` a no-op (one `if path is
  None: return`, negligible on the hot path). Any other value is used as the path. This
  mirrors `require_auth`'s falsey handling (`config.py:95-104`), inverted (default *on*).

- **Instrument `tool_guard` (the one edge).** Wrap the existing body — measure, run,
  record the **final** returned object (after the `GenoscopeError → ErrorOut` branch and
  after `_cap_response`, so a `response_too_large` hard-error is captured too), then emit:

  ```python
  t0 = time.perf_counter()
  try:
      result = await fn(*a, **k)
      final = _cap_response(result, k)
  except GenoscopeError as e:
      final = ErrorOut(error_type=e.error_type, message=e.message,
                       entity=e.entity, suggestion=e.suggestion)
  usage.emit(usage.event(fn.__name__, k, final,
                         (time.perf_counter() - t0) * 1000))
  return final
  ```

  No tool **signature** changes — the instrument is automatic, exactly as the size cap
  is ([[response-size-limit]] "Schema / API changes").

- **Arguments, recorded in full.** The event takes `k` (FastMCP's keyword arguments;
  assumption, Rule 1 — verified by the schema-driven dispatch over the guarded
  wrapper's signature) and records `args` = `{key: v for key, v in k.items() if v is not
  None}` — supplied parameters with their values, omitted optionals dropped as noise.
  So `query_variant(rsid="rs1815739", build="GRCh38")` → `{"rsid": "rs1815739",
  "build": "GRCh38"}`; argless `infer_ancestry()` → `{}`. No redaction, no whitelist:
  values go in verbatim (privacy not a concern here is what keeps this simple — there is
  no shape-only mode to maintain). *(Hardening, if a positional arg ever appears:
  `inspect.signature(fn).bind(*a, **k).arguments` — inside `event()`, which is inside
  the protected `emit`, so even a bind error can't reach the tool.)*

- **Result shape, generic — reuse `Capped`, no per-type code.** From the final object:
  `outcome` = `"error"` if it's an `ErrorOut` else `"ok"`; `error_type` from the
  `ErrorOut`. For a `Capped` success (`VariantsOut`/`FindingsOut`/`LiteratureOut`) read
  the shape generically off the base's `LIST_FIELD`: `returned =
  len(getattr(result, type(result).LIST_FIELD))` (the class-var access the codebase
  uses, `schemas.py:48`), `truncated = result.truncated`, and
  `total_matches = getattr(result, "total_matches", None)` (a convention on all three
  list models, read defensively — exactly as `Capped.cap()` itself does,
  `schemas.py:62`). A **non-`Capped` success** (`infer_ancestry` → `AncestryOut`) has no
  list/count, so `result` is `null` — the call itself (name + that it succeeded) is the
  signal. No `isinstance` ladder, no edit to `schemas.py`.

- **Cover the non-tool resources.** `genome://region` (×2) and `genome://mesh` bypass
  `tool_guard`, returning a plain `dict` (a payload or an `error_payload`). A small
  `_emit_resource(name, args, thunk)` helper in `resources.py` wraps each one's
  `asyncio.to_thread(...)` call (3 call sites): it times the work and emits via
  `usage.record_resource(...)`, which derives `outcome`/`result` from the dict
  (`error` key → `outcome="error"`; else pull `count`/`total_*`/`truncated`). Tagged
  `tool:"genome://region"` / `"genome://mesh"`. The three tool-mirroring resources need
  nothing — they already log via the tool.

- **Where it writes (respects §12, kept simple).** A plain `logging.FileHandler` on
  `genoscope.usage`; `emit` does one buffered line append. At single-user volume that
  inline write is sub-millisecond — well within the event-loop budget the SQLite work
  (`asyncio.to_thread`, §12) already dwarfs — so no background thread is warranted
  (Rule 2). **Upgrade path, noted not built:** if profiling ever shows the write on the
  loop thread, wrap the handler in stdlib `logging.handlers.QueueHandler` +
  `QueueListener` (the loop thread then only enqueues) — the `emit` call site doesn't
  move.

- **Never break a tool, never hide that logging broke (Rule 11).** `emit` wraps its body
  in `try/except Exception`: a formatting/serialisation/IO failure must not propagate
  into the tool result (instrumentation is not the data path). But it is **not** swallowed
  silently — on the first failure, log one `WARNING` to `genoscope.usage` (e.g. an
  unwritable path) and set a module flag so subsequent calls short-circuit to no-op
  instead of re-failing per call. A misconfigured log degrades to "off, and said so",
  never to "every query crashes" and never to "silently dropping everything".

- **Logger isolation.** `genoscope.usage.propagate = False` and its own handler, so usage
  JSONL never mixes into the app/uvicorn logs and app logs never pollute the JSONL (clean
  to parse with `jq`).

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
  "result": {"total_matches": 240, "returned": 100, "truncated": true},
  "session": "a1b2c3"
}
```

- `v` — event-schema version, so offline analysis can evolve (cheap, set once).
- `ts` — UTC ISO-8601 (the formatter's clock, not the caller's).
- `tool` — `fn.__name__` (`query_variant` | `query_findings` | `search_literature` |
  `infer_ancestry`) or a resource URI base (`genome://region` | `genome://mesh`).
- `outcome` ∈ `ok` | `error`; `error_type` from `ErrorOut` (`not_found`,
  `response_too_large`, …) — the **error histogram is a roadmap signal**.
- `args` — every supplied (non-`None`) parameter and its value; `{}` for an argless tool.
  The keys give the call's shape (`jq '.args | keys'`); the values give the actual
  queries.
- `result` — `{total_matches, returned, truncated}` for a `Capped` success (`returned` =
  items in the response, `total_matches` the true full count); **`null`** for an error or
  a non-`Capped` success (`infer_ancestry`).
- `session` — **optional, best-effort**: an opaque short id from FastMCP's request
  context **if reachable without touching tool signatures** (lets a `query → page → page`
  sequence be reconstructed — itself a usage pattern); omitted entirely if not cheaply
  available (not worth threading a `Context` param through every tool).

## Configuration

| var | default | meaning |
|---|---|---|
| `GENOSCOPE_USAGE_LOG` | unset → `data/usage.jsonl` (**on**) | JSONL append path; a falsey value (empty / `0` / `false` / `no` / `off`) disables it |

One accessor in `config.py` (`usage_log_path()`), resolved per call like the others; the
falsey handling reuses `config._FALSEY` (`config.py:92`) and mirrors `require_auth`
(`config.py:95-104`), inverted to default-on.

**Deployment note.** On the ephemeral remote/Fly container the default `data/usage.jsonl`
lives in the container filesystem and is **lost on redeploy** — fine for gathering a
usage window locally, but for durable collection point `GENOSCOPE_USAGE_LOG` at a
mounted volume.

## What this answers (ties back to the goal)

The JSONL is analysed offline (`jq` / a few lines of pandas — no dashboard in scope):

- **Tool mix** — `jq -r .tool | sort | uniq -c`: which of the four tools (and the two
  resource paths) dominate.
- **Parameter combinations** — `uniq -c` over `.args | keys`: e.g. is `query_findings`
  mostly bare-rsID lookups, keyword search, or gene filters?
- **Actual queries** — value frequencies over `.args.gene` / `.args.keyword` /
  `.args.rsid`: which genes, keywords, variants are actually asked about.
- **Pagination depth** — distribution of `.args.offset`: are callers paging past `limit`?
  → tune the default page.
- **Error histogram** — `outcome=="error"` by `error_type`: recurring `not_found`
  (missing data → a backlog ingester) vs `response_too_large` (→ retune the cap).
- **Cap-hit rate** — `result.truncated` frequency: how often the size cap fires in
  practice ([[response-size-limit]]'s 50k starting value).
- **Latency by tool/shape** — `duration_ms` percentiles: which patterns are slow.
- **Sequences** — group by `session` (when present): the real query → drill-down → page
  flows.

## Decisions

1. **Instrument every call path.** Tools are caught at the `tool_guard` edge; the three
   tool-mirroring resources are covered free (they call the wrapped tool); and the two
   non-tool resources (`genome://region` ×2, `genome://mesh`) get an explicit `emit` via
   the shared `_emit_resource` helper (Design). So nothing the model or host can invoke
   is a blind spot. The per-resource `emit` is the accepted cost of full coverage; the
   shared helper keeps it to one timing/emit site, not one per resource.
2. **No per-model `usage_summary` hook.** An earlier draft added an optional
   `usage_summary()` on the Out models for tool-specific signal (finding `type` mix,
   `query_variant` `status`). No model needs it for v1, so it's a speculative abstraction
   (Rule 2/3) and an avoidable `schemas.py` edit. Cut — the generic `Capped` fields plus
   the full `args` already answer the usage questions. Re-add per-model later only if a
   concrete question demands it.
3. **Plain `FileHandler`, not `QueueListener`.** Justified under "Where it writes" — at
   this volume the inline write is sub-millisecond; the queue is the noted upgrade, not
   v1 complexity.

## Files in play

- `mcp_server/usage.py` — **new**: `genoscope.usage` logger + JSONL `FileHandler`,
  `event(name, kwargs, final, duration_ms) -> dict`, `emit(event)`, lazy one-time setup
  (with `makedirs`), fail-once-then-disable guard.
- `mcp_server/tools.py` — extend `tool_guard`: time the call, build + `emit` the event on
  every outcome (success / `GenoscopeError` / `response_too_large`). No tool signatures
  change; ~6 lines.
- `mcp_server/resources.py` — `_emit_resource(name, args, thunk)` helper; the two region
  resources and the mesh resource route their `to_thread` call through it.
- `mcp_server/config.py` — `usage_log_path()`.
- `tests/test_usage.py` — 14 tests (`unittest`), each mapped to an acceptance criterion.
- `tests/__init__.py` + `.github/workflows/tests.yml` — default `GENOSCOPE_USAGE_LOG=off`
  for the suite so on-by-default logging doesn't write `data/usage.jsonl` as a test side
  effect (`__init__` covers package-style runs; the workflow env covers
  `unittest discover`, which imports modules top-level and skips the package init).

## Acceptance criteria

Numbered, each independently checkable (a test per item).

1. **On by default.** With `GENOSCOPE_USAGE_LOG` unset, a successful tool call appends
   exactly one well-formed JSON line to `data/usage.jsonl`, creating `data/` if absent —
   no configuration required.
2. **One event per call, every outcome.** A successful `query_findings`, a
   `NotFound`-raising call, and a `response_too_large` hard-error each append **exactly
   one** line with the correct `outcome` (`ok`/`error`) and `error_type`
   (`null`/`not_found`/`response_too_large`).
3. **Argument values recorded; omitted dropped; argless works.**
   `query_variant(rsid="rs1815739", build="GRCh38")` → `args == {"rsid":"rs1815739",
   "build":"GRCh38"}` (an unset optional like `chrom` is **absent**); `infer_ancestry()`
   → `args == {}` and still one event.
4. **Disable switch.** `GENOSCOPE_USAGE_LOG=off` (or empty / `0` / `false` / `no`) makes
   `emit` a no-op — no file written, tool returns byte-identical to today.
5. **Result shape, generic.** A `query_findings` page that sheds items records
   `result.total_matches` = true full count, `result.returned` = kept count, and
   `result.truncated == true` — computed from `Capped.LIST_FIELD` with **no per-type
   branch**. A non-`Capped` success (`infer_ancestry`) records `result == null` without
   crashing.
6. **Every resource path logs.** Reading `genome://variants/{rsid}` appends one event
   with `tool == "query_variant"` (it awaits the wrapped tool); reading
   `genome://region/...` appends one with `tool == "genome://region"` and
   `args == {chrom,start,end,build}`; `genome://mesh` appends one with
   `tool == "genome://mesh"` and `args == {}`.
7. **A logging failure never breaks a tool, and is surfaced.** With `GENOSCOPE_USAGE_LOG`
   pointed at an unwritable path, the tool still returns its normal result; a single
   `WARNING` is logged on `genoscope.usage`; subsequent calls no-op rather than re-failing
   per call. (Rule 11: degrade loud, not silent.)
8. **Latency recorded.** Each event carries a positive `duration_ms` measured around
   `await fn(...)`.
9. **Cap-exempt by-id calls still log.** A `search_literature(pmid=...)` /
   `query_findings(rsid=...)` (cap-exempt, `_cap_exempt`) appends one normal event
   (`truncated` false) — the exemption is about the *response size cap*, not about
   logging.

## Non-goals

- **Not audit/security logging.** Auth events already go to `genoscope.auth*`
  (`auth.py:28`); this is product analytics over the tool surface, kept separate
  (`propagate=False`). The two could later share a JSON formatter — out of scope here.
- **No log shipping, DB, or dashboard.** JSONL on local disk; analysis is offline. If
  aggregation is ever needed, the file is the ingestion source — the emit point doesn't
  move.
- **No sampling, no rotation (yet).** Single-user, low volume; every call is logged. A
  sample rate or a `RotatingFileHandler` is a one-line future swap if volume warrants it.
- **No new dependency.** Stdlib `logging` only.
