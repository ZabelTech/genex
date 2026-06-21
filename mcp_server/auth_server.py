"""Self-hosted OAuth 2.1 authorization server + first-party webapp session gate
(self-hosted-oauth-as.spec.md, public-mcp-deploy.spec.md §1).

The implementation now lives in the shared, host-agnostic `mcp_oauth` package. This module
is the genoscope-side adapter: it binds genoscope's `config` + branding (via the same
configure() call as auth.py — idempotent) and re-exports the routes/middleware that
`webapp.py` mounts. The setup CLI is preserved so the documented commands still work:

  python -m mcp_server.auth_server genkey      # print a fresh RSA private key (PEM)
  python -m mcp_server.auth_server hash PW     # print a pbkdf2 hash for GENOSCOPE_AS_PASSWORD_HASH
"""

from __future__ import annotations

import sys

import mcp_oauth
from mcp_oauth.auth_server import (WebappSessionMiddleware, auth_server_routes,
                                   hash_password, make_session, verify_session,
                                   webapp_login_routes)
from mcp_oauth.auth_server import _main as _main

from . import config

mcp_oauth.configure(config, service_name="genoscope-mcp",
                    session_cookie="genoscope_session")

__all__ = ["WebappSessionMiddleware", "auth_server_routes", "hash_password",
           "make_session", "verify_session", "webapp_login_routes"]


if __name__ == "__main__":
    raise SystemExit(_main(sys.argv[1:]))
