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
    """Fail on literal or URL-encoded synthetic markers anywhere in the capture."""
    for index, call in enumerate(calls, start=1):
        raw = call.casefold()
        decoded = unquote_plus(call).casefold()
        for marker in canaries:
            if marker.casefold() in raw or marker.casefold() in decoded:
                # The caller can correlate the synthetic case by index.
                raise AssertionError(f"Sensitive canary in search call {index}")
