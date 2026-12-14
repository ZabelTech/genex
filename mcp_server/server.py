"""Registers tools/resources/prompts onto the FastMCP instance and exposes it.

Importing this module has the side effect of registering everything (via the
decorators in the imported modules). webapp.py mounts `mcp.streamable_http_app()`
(same process); `python -m mcp_server` runs it standalone over stdio.
"""

from __future__ import annotations

from .app import mcp  # re-exported for webapp.py / __main__.py

# Import for their decorator side-effects (registration onto `mcp`).
from . import tools as _tools          # noqa: E402,F401
from . import clinical as _clinical    # noqa: E402,F401
from . import resources as _resources  # noqa: E402,F401
from . import vocabulary as _vocabulary  # noqa: E402,F401
from . import prompts as _prompts      # noqa: E402,F401
from . import pgx as _pgx              # noqa: E402,F401
from . import lineage as _lineage    # noqa: E402,F401


def main() -> None:
    mcp.run()  # stdio transport
