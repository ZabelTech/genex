# MCP usage logging

The service appends local JSON Lines events for tool calls and resource
reads. The default event reports frequency, latency, failures and result
size. Query arguments can identify a person or reveal health interests, so
retaining them requires an explicit operator choice. The log does not
provide an authentication audit trail.

## The event

A default version 2 event contains exactly these fields.

```json
{
  "v": 2,
  "ts": "2026-06-13T11:32:18.412Z",
  "tool": "query_findings",
  "outcome": "ok",
  "error_type": null,
  "duration_ms": 8.3,
  "result": {"total_matches": 240, "returned": 100, "truncated": true}
}
```

- `ts` is UTC and `duration_ms` is elapsed time rounded to tenths of a millisecond.
- `tool` is the function name or a fixed resource name such as
  `genome://region`. It excludes URI parameters.
- `outcome` is `ok` or `error`. Only a handled failure has an `error_type`.
  Messages, suggestions and entity values can repeat caller input and are omitted.
- For successful `Capped` models, `result` reports the total matches, number
  returned and truncation flag after pagination and size limits. Unavailable
  counts are null. Resource dictionaries contribute only `total_matches`,
  `total_descriptors`, `count` and `truncated` where present. Errors and
  successes without these summaries have a null result.
- Both outcomes exclude session IDs, the `continuation` argument, next calls,
  response rows and free text from responses. This applies in both modes.

## Configuration

| Variable | Unset | Override |
| --- | --- | --- |
| `GENOSCOPE_USAGE_LOG` | `data/usage.jsonl` under the application root | Empty, `0`, `false`, `no` or `off` disables logging. Any other value selects a path. |
| `GENOSCOPE_USAGE_LOG_ARGS` | Omit `args` | Only `1` after trimming whitespace enables argument values. This cannot enable a disabled log. |

Opting in adds an `args` object with the supplied non-null keyword or
resource arguments, except `continuation`. An argument-free call then has
`args: {}`. This can retain identifiers, coordinates and search text even
on failed queries. Limit collection to a specific diagnostic need. Keep
credentials out of query text.

## Upgrade and retention

Version 1 included argument values by default. Existing files are appended
to without rewriting old records. Readers must handle mixed versions and
missing `args`. Use a new path to start a separate collection. Disabling
logging stops new events and leaves prior logs intact.

The default Fly path resolves to `/data/data/usage.jsonl` on persistent
storage. There is no built-in deletion deadline or rotation. Restrict
directory and file access, set the shortest retention window needed, and
rotate with the writer stopped or restarted to reopen the new file.
Remove old files, exports and backup copies on that schedule. Treat old
v1 files as sensitive. Even metadata can expose access patterns. See
[deployment guidance](../../DEPLOY.md#usage-logs-and-retention).

## Implementation

[tool_guard](../../mcp_server/tool_guard.py) records the final model after
response capping and structured error conversion. Tool-backed resources
reuse that event. Other [resources](../../mcp_server/resources.py) use
`_emit_resource`. The two builders share one event formatter in
[usage.py](../../mcp_server/usage.py). Unexpected exceptions that escape
the tool guard have no final model to record.

The dedicated `genoscope.usage` logger has propagation disabled. It creates
the parent directory and opens a UTF-8 file lazily. A setup or event-building
exception disables subsequent writes in that process and emits a warning
without changing the tool result.

## Acceptance criteria

[Usage tests](../../tests/test_usage.py) cover the following behaviors.

1. With no overrides, append one JSON object per line and create missing directories.
2. Emit one event for each successful or handled failed call with the correct outcome.
3. Search default tool and resource events on both outcomes for synthetic
   values and continuation tokens. None may appear. Explicit opt-in can
   record non-null arguments but must still exclude continuations.
4. Disabling the log prevents file creation.
5. Result summaries reflect the final page. Non-list tool successes have null results.
6. Both region templates, MeSH and PRS topics use fixed resource names.
7. A failed file setup disables recording without breaking the call.
8. Each event includes nonnegative elapsed time.
9. Exact lookups exempt from the response limit still record an event.
