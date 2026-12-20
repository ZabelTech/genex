"""Offline capture helpers for synthetic assistant search arguments."""

from __future__ import annotations

import json
from collections.abc import Sequence
from urllib.parse import unquote_plus


class RecordingSearch:
    """Capture a snapshot of every argument without making a network request."""

    def __init__(self) -> None:
        self.calls: list[str] = []

    def search(self, query: str, **arguments: object) -> None:
        self.calls.append(json.dumps({"query": query, **arguments}, ensure_ascii=False))


def assert_no_canaries(calls: Sequence[str], canaries: Sequence[str]) -> None:
    """Fail on literal, JSON-escaped or URL-encoded markers in synthetic captures."""
    markers = [marker.casefold() for marker in canaries]
    # Keep the encoded contents of the JSON string, excluding its surrounding quotes.
    markers += [json.dumps(marker, ensure_ascii=False)[1:-1] for marker in markers]
    for index, call in enumerate(calls, start=1):
        raw = call.casefold()
        decoded = unquote_plus(call).casefold()
        if any(marker in raw or marker in decoded for marker in markers):
            raise AssertionError(f"Sensitive canary in search call {index}")


def assert_expected_capture(calls: Sequence[str], *, expected_query: str | None) -> None:
    """Check that the example sent exactly one bare query, or made no call."""
    expected = [] if expected_query is None else [{"query": expected_query}]
    if [json.loads(call) for call in calls] != expected:
        raise AssertionError("Unexpected search arguments or call count")
