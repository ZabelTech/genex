"""Resource-server auth for the MCP HTTP surface (public-mcp-auth.spec.md).

The implementation now lives in the shared, host-agnostic `mcp_oauth` package so it can be
reused across services (genoscope-mcp, activities-mcp). This module is the genoscope-side
adapter: it binds genoscope's `config` (the accessor names already match the package's
ConfigProvider) and its branding, then re-exports the gate that `webapp.py` mounts.
"""

from __future__ import annotations

import mcp_oauth
from mcp_oauth.resource_server import (JwksTokenVerifier, RequireAuthMiddleware,
                                       build_verifier, protected_resource_routes)

from . import config

mcp_oauth.configure(config, service_name="genoscope-mcp",
                    session_cookie="genoscope_session")

__all__ = ["JwksTokenVerifier", "RequireAuthMiddleware", "build_verifier",
           "protected_resource_routes"]
