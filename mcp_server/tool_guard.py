"""Request scope, structured errors, response size, pagination and usage for MCP tools."""

import asyncio
import functools
import inspect
import time
from contextlib import nullcontext
from collections.abc import Awaitable, Callable, Mapping
from typing import ParamSpec, TypeVar, cast

from pydantic import BaseModel

from . import config, usage
from .errors import GenoscopeError, ReconnectRequired
from .pagination import Page, too_large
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
                page = (await asyncio.to_thread(Page.bind, fn.__name__, sig, arguments)
                        if "continuation" in sig.parameters else None)
                try:
                    with page.reading() if page else nullcontext():
                        result = await fn(*a, **k)
                    final = cap_response(result, arguments, page)
                except ReconnectRequired:
                    raise
                except GenoscopeError:
                    if page and page.sources:
                        await asyncio.to_thread(page.check_sources)
                    raise
                if page and page.sources:
                    await asyncio.to_thread(page.check_sources)
        except GenoscopeError as e:
            final = ErrorOut(error_type=e.error_type, message=e.message,
                             entity=e.entity, suggestion=e.suggestion)
        usage.record(fn.__name__, k, final, (time.perf_counter() - t0) * 1000)
        return final
    return wrapper


def cap_response(result: _Result, kwargs: Mapping[str, object],
                 page: Page | None = None) -> _Result | ErrorOut:
    """Hold a tool response to config.max_response_chars() (response-size-limit spec).
    Exact by-id results are cap-exempt and pass through whole; non-list responses
    (ErrorOut) too. A list response over budget sheds trailing items
    (surfaced via `truncated`/`truncation`); if even its first item overflows, that
    single item can't be returned inline, so we hard-error and name its by-id path."""
    if not isinstance(result, Capped):
        return result
    budget = config.max_response_chars()
    if page:
        return page.fit(result, budget)
    if result._cap_exempt or len(result.model_dump_json()) <= budget:
        return result
    offending = result.cap(budget, cast(int, kwargs.get("offset", 0) or 0))
    if offending is not None:
        return too_large(budget, offending)
    return result
