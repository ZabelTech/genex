"""Request scope, structured errors, response size, pagination and usage for MCP tools."""

import functools
import inspect
import time
from collections.abc import Awaitable, Callable, Mapping
from typing import ParamSpec, TypeVar, cast

from pydantic import BaseModel

from . import config, usage
from .errors import GenoscopeError
from .schemas import Capped, ErrorOut

_P = ParamSpec("_P")
_Result = TypeVar("_Result", bound=BaseModel)


def tool_guard(
    fn: Callable[_P, Awaitable[_Result]],
) -> Callable[_P, Awaitable[_Result | ErrorOut]]:
    """The tool edge. Converts a raised GenoscopeError into a structured ErrorOut
    (never raise across the MCP boundary), then enforces the response-size cap on the
    success payload (response-size-limit spec)."""
    sig = inspect.signature(fn)

    @functools.wraps(fn)
    async def wrapper(*a: _P.args, **k: _P.kwargs) -> _Result | ErrorOut:
        t0 = time.perf_counter()
        try:
            arguments = sig.bind_partial(*a, **k).arguments
            async with config.request_scope(fn.__name__, arguments):
                result = await fn(*a, **k)
                final = _cap_and_flag(result, fn.__name__, sig, a, k)
        except GenoscopeError as e:
            final = ErrorOut(error_type=e.error_type, message=e.message,
                             entity=e.entity, suggestion=e.suggestion)
        usage.record(fn.__name__, k, final, (time.perf_counter() - t0) * 1000)
        return final
    return wrapper


def cap_response(result: _Result, kwargs: Mapping[str, object]) -> _Result | ErrorOut:
    """Hold a tool response to config.max_response_chars() (response-size-limit spec).
    Exact by-id results are cap-exempt and pass through whole; non-list responses
    (ErrorOut) too. A list response over budget sheds trailing items
    (surfaced via `truncated`/`truncation`); if even its first item overflows, that
    single item can't be returned inline, so we hard-error and name its by-id path."""
    if getattr(result, "_cap_exempt", False) or not isinstance(result, Capped):
        return result
    budget = config.max_response_chars()
    if len(result.model_dump_json()) <= budget:
        return result
    # Every paged tool declares an integer offset in its input signature.
    offending = result.cap(budget, cast(int, kwargs.get("offset", 0) or 0))
    if offending is not None:
        hint = getattr(offending, "by_id_hint", lambda: None)()
        return ErrorOut(
            error_type="response_too_large",
            message=f"a single result exceeds the {budget}-char response cap "
                    "and cannot be returned inline",
            suggestion=(f"fetch that record directly: {hint}" if hint
                        else "fetch the individual record by its id"))
    return result


MORE_RESULTS = (
    "results {first}-{end} of {total}: {left} more not returned. Next page: {call}. "
    "If the person asked for all, every, a full, complete, exhaustive or comprehensive "
    "answer, fetch every page before you answer. Otherwise page until you have what the "
    "question needs, and tell the person how many results you left out.")


def _cap_and_flag(
    result: _Result, name: str, sig: inspect.Signature,
    args: tuple[object, ...], kwargs: Mapping[str, object],
) -> _Result | ErrorOut:
    """The size cap, then `more_results` when the response is one page of a longer list.

    A tool that pages with `offset` returns `total_matches`, but a count alone left the
    model to notice that 8 of 84 came back, work out the next call and decide whether to
    mention the rest; in practice it answered from the first page as if it were
    everything. So the tool edge says how many were not returned, gives the exact call
    for the next page, and says when to fetch them all. `next` is left alone: it holds
    drill-down hooks, with rules of their own.

    The flag is part of the response, so the cap has to measure it: a text at least as
    long as the final one is written first, the cap runs, and the real figures replace
    it, taken from the list actually returned (which the cap may have shortened)."""
    if not isinstance(result, Capped):
        return result
    field = type(result).LIST_FIELD
    total = getattr(result, "total_matches", None)
    if "offset" not in sig.parameters or field is None or total is None:
        return cap_response(result, kwargs)
    given = sig.bind_partial(*args, **kwargs).arguments
    offset = given.get("offset") or 0
    shown = [f"{k}={v!r}" for k, v in given.items()
             if k != "offset" and v != sig.parameters[k].default]

    def text(end: int, left: int) -> str:
        call = f"{name}({', '.join(shown + [f'offset={end}'])})"
        return MORE_RESULTS.format(first=offset + 1, end=end, total=total, left=left,
                                   call=call)

    full, count = list(getattr(result, field)), type(result).COUNT_FIELD
    result.more_results = text(total, total)
    final = cap_response(result, kwargs)
    if isinstance(final, ErrorOut):
        # it may be the flag's room, not the first item, that did not fit: ask again
        # without it before calling the item too large
        setattr(result, field, full)
        if count:
            setattr(result, count, len(full))
        result.more_results = None
        final = cap_response(result, kwargs)
        if isinstance(final, ErrorOut):
            return final
    end = offset + len(getattr(final, field))
    final.more_results = text(end, total - end) if offset < end < total else None
    if final.more_results and len(final.model_dump_json()) > config.max_response_chars():
        final.more_results = None     # no room at all; `truncation` still names the offset
    return final
