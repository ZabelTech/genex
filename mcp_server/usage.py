"""Usage logging — one JSON line per MCP tool/resource call, to identify common usage
patterns ([[usage-logging]] spec).

**On by default** (disable with a falsey GENOSCOPE_USAGE_LOG; see config.usage_log_path).
Events contain metadata only unless the operator explicitly enables argument
logging. Continuations and response contents stay out of both modes.

**Never breaks a tool (Rule 11).** Building/writing an event is wrapped so a failure
cannot propagate into the tool result; the first failure logs one WARNING and disables
further logging (rather than re-failing per call), so a misconfigured log degrades to
"off, and said so" — never to "every query crashes" or "silently dropping everything".
"""

from __future__ import annotations

import json
import logging
import os
import threading
from collections.abc import Callable
from datetime import datetime, timezone

from pydantic import BaseModel

from . import config
from .schemas import Capped, ErrorOut

log = logging.getLogger("genoscope.usage")
log.propagate = False  # usage JSONL stays out of the app/uvicorn logs

_lock = threading.Lock()
_configured_path: str | None = None
_disabled = False


class _JsonLine(logging.Formatter):
    """The record's message is already a complete JSON object — emit it verbatim."""

    def format(self, record: logging.LogRecord) -> str:
        return record.getMessage()


def _ensure_handler(path: str) -> None:
    """Attach a JSONL FileHandler for `path` (idempotent; reconfigures on path change).
    Creates the parent dir so a fresh checkout without data/ doesn't fail the handler."""
    global _configured_path
    if _configured_path == path:
        return
    for h in list(log.handlers):
        log.removeHandler(h)
        try:
            h.close()
        except Exception:
            pass
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    handler = logging.FileHandler(path, encoding="utf-8")
    handler.setFormatter(_JsonLine())
    log.addHandler(handler)
    log.setLevel(logging.INFO)
    _configured_path = path


def _now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds").replace(
        "+00:00", "Z")


def _event(tool: str, args: dict, outcome: str, error_type: str | None,
           result: dict | None, duration_ms: float) -> dict:
    row = {
        "v": 2,
        "ts": _now_iso(),
        "tool": tool,
        "outcome": outcome,
        "error_type": error_type,
        "duration_ms": round(duration_ms, 1),
        "result": result,
    }
    if config.usage_log_args():
        row["args"] = {k: v for k, v in args.items() if k != "continuation" and v is not None}
    return row


def _model_result(final: BaseModel) -> dict | None:
    """Generic result shape off the Capped base — total_matches/returned/truncated, no
    per-type branch. None for a non-Capped success (e.g. infer_ancestry's AncestryOut)."""
    if isinstance(final, Capped):
        lf = type(final).LIST_FIELD
        return {
            "total_matches": getattr(final, "total_matches", None),
            "returned": len(getattr(final, lf)) if lf else None,
            "truncated": final.truncated,
        }
    return None


def event(tool: str, kwargs: dict, final: BaseModel, duration_ms: float) -> dict:
    """Build the event for a tool call. `final` is the returned model (ErrorOut on a
    handled error, else the success model)."""
    if isinstance(final, ErrorOut):
        return _event(tool, kwargs, "error", final.error_type, None, duration_ms)
    return _event(tool, kwargs, "ok", None, _model_result(final), duration_ms)


def resource_event(tool: str, args: dict, payload: dict, duration_ms: float) -> dict:
    """Build the event for a non-tool resource (region/mesh), whose `payload` is a plain
    dict — either an error_payload (has an `error` key) or the result dict."""
    if isinstance(payload, dict) and payload.get("error"):
        return _event(tool, args, "error", payload.get("error_type"), None, duration_ms)
    result = None
    if isinstance(payload, dict):
        shape = {k: payload[k] for k in
                 ("total_matches", "total_descriptors", "count", "truncated")
                 if k in payload}
        result = shape or None
    return _event(tool, args, "ok", None, result, duration_ms)


def _write(build: Callable[[], dict]) -> None:
    """Build (via `build`) and append one event; never raises (Rule 11)."""
    global _disabled
    if _disabled:
        return
    path = config.usage_log_path()
    if path is None:
        return
    try:
        ev = build()
        with _lock:
            _ensure_handler(path)
        log.info(json.dumps(ev, default=str))
    except Exception as exc:  # logging must not break the data path
        _disabled = True
        try:
            log.warning("usage logging disabled after error: %r", exc)
        except Exception:
            pass


def record(tool: str, kwargs: dict, final: BaseModel, duration_ms: float) -> None:
    """Emit a tool-call event (called from tool_guard)."""
    _write(lambda: event(tool, kwargs, final, duration_ms))


def record_resource(tool: str, args: dict, payload: dict, duration_ms: float) -> None:
    """Emit a non-tool resource event (called from resources._emit_resource)."""
    _write(lambda: resource_event(tool, args, payload, duration_ms))


def _reset_for_tests() -> None:
    """Drop handler/flag state between tests (a new path reconfigures anyway)."""
    global _configured_path, _disabled
    for h in list(log.handlers):
        log.removeHandler(h)
        try:
            h.close()
        except Exception:
            pass
    _configured_path, _disabled = None, False
