"""Validate the next call before dispatch and measure exactly what the client can replay."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import hmac
import inspect
import json
from typing import Any, TypeVar

from . import config
from .errors import GenoscopeError, ReconnectRequired
from .page_sources import CatalogReads, InvalidContinuation, MirrorRead, PageSources, mirror_scope
from .schemas import Capped, DiscoverOut, ErrorOut, PrsOut

_Result = TypeVar("_Result", bound=Capped)


PAGE_CALL = "results {first}-{end} of {total}: {left} more not returned. Next page: {call}."
GUIDANCE = (
    "If the person asked for all, every, a full, complete, exhaustive or comprehensive "
    "answer, fetch every page before you answer. Otherwise page until you have what the "
    "question needs, and tell the person how many results you left out.")


@dataclass(frozen=True)
class Page:
    name: str
    offset: int
    arguments: str
    binding: bytes | None
    sources: PageSources | None
    lens: str
    continuation: str | None
    mirror: MirrorRead | None = None
    catalogs: CatalogReads | None = None

    @classmethod
    def bind(cls, name: str, sig: inspect.Signature, given: dict[str, Any]) -> Page:
        """Bind one query, omitting explicit defaults just like the generated call.

        A global catalog keeps its bare offsets. Never accept a genome token for
        one, even if a reconnect changed which literature source is global.
        """
        inputs = config.current_inputs()
        raw_offset = given.get("offset", 0)
        if type(raw_offset) is not int:
            raise GenoscopeError("invalid offset: expected an integer", entity="offset")
        offset = max(0, raw_offset)
        query = {k: v for k, v in given.items()
                 if k not in ("offset", "continuation") and v != sig.parameters[k].default}
        arguments = "".join(f"{k}={v!r}, " for k, v in query.items())
        token = given.get("continuation")
        if not inputs.genome_bound(name, given):
            if token is not None:
                raise InvalidContinuation()
            return cls(name, offset, arguments, None, None, "", None)

        if offset or token is not None:
            if not (offset and isinstance(token, str) and len(token) == 64 and token.isascii()):
                raise InvalidContinuation()
        lens = str(given.get("lens", "highlights")).strip().lower()
        sources = PageSources.capture(name, lens)
        binding = json.dumps([inputs.selected.generation, sources.catalogs, sources.revision,
                              name, query], sort_keys=True, separators=(",", ":")).encode()
        page = cls(name, offset, arguments, binding, sources, lens, token,
                   MirrorRead() if "gwas" in sources.versions else None, CatalogReads(sources.versions))
        if token is not None and not hmac.compare_digest(token, page.token(offset, token[:32])):
            raise InvalidContinuation()
        return page

    @contextmanager
    def reading(self) -> Iterator[None]:
        with (config.document_scope(self.sources.documents if self.sources else {}),
              config.catalog_scope(self.catalogs.open if self.catalogs else None),
              mirror_scope(self.mirror)):
            yield

    def token(self, end: int, order: str) -> str:
        # Bind the opaque order fingerprint to the exact query and next offset.
        # This lets us reject malformed or mismatched calls before dispatch.
        assert self.binding is not None
        payload = self.binding + order.encode() + str(end).encode()
        return order + hashlib.blake2s(payload, digest_size=16).hexdigest()

    def check_sources(self) -> None:
        current = PageSources.capture(self.name, self.lens)
        if self.sources != current or (self.catalogs and self.catalogs.changed):
            if config.current_selection().generation != config.resolve_selection().generation:
                raise ReconnectRequired()
            raise InvalidContinuation()

    def _order(self, result: Capped) -> str:
        if self.binding is None:
            return ""
        assert self.sources is not None
        if isinstance(result, (PrsOut, DiscoverOut)) and result._revision is not None:
            if result._revision != self.sources.revision:
                raise InvalidContinuation()
        payload = self.binding + result._page_order
        if self.mirror:
            return self._mirror_order(payload)
        order = hashlib.blake2s(payload, digest_size=16).hexdigest()
        if self.continuation is not None and not hmac.compare_digest(self.continuation[:32], order):
            raise InvalidContinuation()
        return order

    def _mirror_order(self, payload: bytes) -> str:
        assert self.mirror is not None
        if self.mirror.conflict:
            raise InvalidContinuation()
        actual = self.mirror.outcome

        def fingerprint(state: str) -> str:
            return hashlib.blake2s(payload + state.encode(), digest_size=16).hexdigest()

        current = fingerprint(actual)
        if self.continuation is None:
            return current
        previous = self.continuation[:32]
        # An entirely skipped prefix can take its first observed state. A skipped
        # page in the middle must carry its predecessor's exact state forward.
        allowed = ("skipped", actual) if actual != "skipped" else (
            "skipped", "readable", "absent", "unreadable")
        if any(hmac.compare_digest(previous, fingerprint(state)) for state in allowed):
            return previous if actual == "skipped" else current
        raise InvalidContinuation()

    def fit(self, result: _Result, budget: int) -> _Result | ErrorOut:
        """Measure the full page first, then prefixes with all resumption text.

        Build each candidate from the original so hooks, counts and discovery's
        base rate never leak across trials. Even a shed last page needs a call.
        """
        order = self._order(result)
        field = result.LIST_FIELD
        assert field is not None
        rows = getattr(result, field)
        total = getattr(result, "total_matches", None)
        assert isinstance(total, int)  # Every paged response declares a total.

        def candidate(k: int, *, compact: bool = False) -> _Result:
            out = result.model_copy()
            setattr(out, field, rows[:k])
            if out.COUNT_FIELD:
                setattr(out, out.COUNT_FIELD, k)
            end = self.offset + k
            if k and end < total:
                resume = f"offset={end}"
                if self.binding is not None:
                    resume += f", continuation={self.token(end, order)!r}"
                call = f"{self.name}({self.arguments}{resume})"
                out.more_results = PAGE_CALL.format(
                    first=self.offset + 1, end=end, total=total, left=total - end, call=call)
                if not compact:
                    out.more_results += " " + GUIDANCE
                out.page_hook(call)
                if k < len(rows):
                    out.truncated = True
                    out.truncation = (
                        f"response capped at {budget} chars: returned matches {self.offset + 1}-"
                        f"{end} of {total}; continue from {resume}")
            return out

        full = candidate(len(rows))
        if result._cap_exempt or len(full.model_dump_json()) <= budget:
            return full
        lo, hi = 1, len(rows) - 1
        best = None
        while lo <= hi:
            mid = (lo + hi) // 2
            trial = candidate(mid)
            if len(trial.model_dump_json()) <= budget:
                best = trial
                lo = mid + 1
            else:
                hi = mid - 1
        if best is not None:
            return best
        if rows:
            # Even a tiny budget can sometimes carry the actual call if we
            # omit the reminder already present in the server instructions.
            single = candidate(1, compact=True)
            if len(single.model_dump_json()) <= budget:
                return single
        return too_large(budget, rows[0] if rows else None)


def too_large(budget: int, offending: object) -> ErrorOut:
    hint = getattr(offending, "by_id_hint", lambda: None)()
    return ErrorOut(
        error_type="response_too_large",
        message=f"a single result and required metadata exceed the {budget}-char response cap "
                "and cannot be returned inline",
        suggestion=(f"fetch that record directly: {hint}" if hint
                    else "fetch the individual record by its id"))
