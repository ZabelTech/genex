"""Structured errors. Tools return structured error *payloads* (never raise
across the MCP boundary); internally we raise these and convert at the tool edge."""

from __future__ import annotations


class GenoscopeError(Exception):
    error_type = "error"

    def __init__(self, message: str, *, entity: str | None = None,
                 suggestion: str | None = None):
        super().__init__(message)
        self.message = message
        self.entity = entity
        self.suggestion = suggestion


class ReconnectRequired(GenoscopeError):
    """The client must initialize again before using these inputs."""

    error_type = "reconnect_required"

    def __init__(self) -> None:
        super().__init__("The genome or its literature has changed since initialization.",
                         entity="genome",
                         suggestion="Start a new MCP session and repeat the query from the first page.")


class NotFound(GenoscopeError):
    error_type = "not_found"


class InsufficientEvidence(GenoscopeError):
    error_type = "insufficient_evidence"


def error_payload(exc: GenoscopeError) -> dict:
    p = {"error": True, "error_type": exc.error_type, "message": exc.message}
    if exc.entity is not None:
        p["entity"] = exc.entity
    if exc.suggestion is not None:
        p["suggestion"] = exc.suggestion
    return p
