"""Validate the next call before dispatch and measure exactly what the client can replay."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import hmac
import inspect
import json
from typing import Any, TypeVar

from . import config
from .errors import GenoscopeError
from .schemas import Capped, ErrorOut

_Result = TypeVar("_Result", bound=Capped)


class InvalidContinuation(GenoscopeError):
    error_type = "invalid_continuation"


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
        binding = None
        if inputs.genome_bound(name, given):
            # A local corpus or manifest can change independently of the genome.
            sources = []
            if name in ("search_literature", "list_vocabulary", "query_findings", "discover"):
                sources.append(inputs.corpus.identity)
            if name == "search_literature":
                sources.append(inputs.manifest.identity)
            binding = json.dumps([config.current_selection().generation, sources, name, query],
                                 sort_keys=True, separators=(",", ":")).encode()
        page = cls(name, offset, arguments, binding)
        token = given.get("continuation")
        if token is not None or (binding is not None and offset):
            if not (offset and binding is not None and isinstance(token, str)
                    and token.isascii() and hmac.compare_digest(token, page.token(offset))):
                raise InvalidContinuation(
                    "Missing, stale or mismatched page continuation.", entity="continuation",
                    suggestion="Restart from the first page and follow more_results exactly.")
        return page

    def token(self, end: int) -> str:
        # A stateless consistency check. No path, generation or query in clear text.
        assert self.binding is not None
        return hashlib.blake2s(self.binding + str(end).encode(), digest_size=16).hexdigest()

    def fit(self, result: _Result, budget: int) -> _Result | ErrorOut:
        """Measure the full page first, then prefixes with all resumption text.

        Build each candidate from the original so hooks, counts and discovery's
        base rate never leak across trials. Even a shed last page needs a call.
        """
        field = result.LIST_FIELD
        assert field is not None
        rows = getattr(result, field)
        total = getattr(result, "total_matches")

        def candidate(k: int, *, compact: bool = False) -> _Result:
            out = result.model_copy()
            setattr(out, field, rows[:k])
            if out.COUNT_FIELD:
                setattr(out, out.COUNT_FIELD, k)
            end = self.offset + k
            if k and end < total:
                resume = f"offset={end}"
                if self.binding is not None:
                    resume += f", continuation={self.token(end)!r}"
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
