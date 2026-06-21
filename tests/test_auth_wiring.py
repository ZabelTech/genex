"""Genoscope-side wiring of the shared mcp_oauth package (public-mcp-auth.spec.md).

The auth *logic* is tested hermetically in test_auth / test_auth_server / test_webapp_auth
against mcp_oauth directly. This file covers the genoscope-specific seam the package can't:
that `mcp_server.auth` / `mcp_server.auth_server` bind genoscope's `config` (the GENOSCOPE_*
env vars) and branding into mcp_oauth, and that config.require_auth() stays fail-closed.

    python -m unittest tests.test_auth_wiring
"""

from __future__ import annotations

import os
import unittest
from contextlib import contextmanager

import mcp_oauth

# Importing the genoscope adapters has the side effect of configuring mcp_oauth.
from mcp_server import auth as mcp_auth          # noqa: E402
from mcp_server import auth_server as mcp_auth_server  # noqa: E402
from mcp_server import config                    # noqa: E402


@contextmanager
def env(**kw):
    saved = {k: os.environ.get(k) for k in kw}
    for k, v in kw.items():
        os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)
    try:
        yield
    finally:
        for k, old in saved.items():
            os.environ.pop(k, None) if old is None else os.environ.__setitem__(k, old)


def _reconfigure():
    """Restore the genoscope binding (other test modules reconfigure the shared global)."""
    mcp_oauth.configure(config, service_name="genoscope-mcp",
                        session_cookie="genoscope_session")


# ── config.require_auth(): fail-closed (acceptance criterion: default require) ──
class RequireAuthFlagTests(unittest.TestCase):
    def test_unset_requires_auth(self):
        with env(GENOSCOPE_REQUIRE_AUTH=None):
            self.assertTrue(config.require_auth())

    def test_non_falsey_requires_auth(self):
        # empty, truthy, and garbage all stay fail-closed (only explicit falsey bypasses)
        for v in ("", "1", "true", "yes", "on", "garbage"):
            with env(GENOSCOPE_REQUIRE_AUTH=v):
                self.assertTrue(config.require_auth(), repr(v))

    def test_explicit_falsey_bypasses(self):
        for v in ("0", "false", "no", "off", "FALSE", "  Off  "):
            with env(GENOSCOPE_REQUIRE_AUTH=v):
                self.assertFalse(config.require_auth(), repr(v))

    def test_allowed_subjects_parsing(self):
        with env(GENOSCOPE_ALLOWED_SUBJECTS=" abc , def ,, "):
            self.assertEqual(config.allowed_subjects(), {"abc", "def"})
        with env(GENOSCOPE_ALLOWED_SUBJECTS=None):
            self.assertEqual(config.allowed_subjects(), set())


# ── the adapters bind genoscope config + branding into mcp_oauth ──
class WiringTests(unittest.TestCase):
    def setUp(self):
        _reconfigure()

    def test_branding_is_genoscope(self):
        b = mcp_oauth.config.branding()
        self.assertEqual(b.service_name, "genoscope-mcp")
        self.assertEqual(b.session_cookie, "genoscope_session")

    def test_provider_is_genoscope_config(self):
        self.assertIs(mcp_oauth.config.provider(), config)

    def test_build_verifier_reads_genoscope_env(self):
        with env(GENOSCOPE_OAUTH_ISSUER="https://idp.example",
                 GENOSCOPE_OAUTH_JWKS_URL="https://idp.example/jwks",
                 GENOSCOPE_OAUTH_RESOURCE="https://rs.example/mcp"):
            v = mcp_auth.build_verifier()
            self.assertIsNotNone(v)
            self.assertEqual(v.issuer, "https://idp.example")
            self.assertEqual(v.audience, "https://rs.example/mcp")
        with env(GENOSCOPE_OAUTH_ISSUER=None, GENOSCOPE_OAUTH_JWKS_URL=None,
                 GENOSCOPE_OAUTH_RESOURCE=None):
            self.assertIsNone(mcp_auth.build_verifier())

    def test_as_routes_gated_by_genoscope_env(self):
        with env(GENOSCOPE_AS_ENABLED="1"):
            self.assertEqual(len(mcp_auth_server.auth_server_routes()), 4)
        with env(GENOSCOPE_AS_ENABLED=None):
            self.assertEqual(mcp_auth_server.auth_server_routes(), [])

    def test_protected_resource_routes_read_genoscope_env(self):
        with env(GENOSCOPE_OAUTH_ISSUER="https://idp.example",
                 GENOSCOPE_OAUTH_RESOURCE="https://rs.example/mcp"):
            self.assertTrue(mcp_auth.protected_resource_routes())
        with env(GENOSCOPE_OAUTH_ISSUER=None, GENOSCOPE_OAUTH_RESOURCE=None):
            self.assertEqual(mcp_auth.protected_resource_routes(), [])


if __name__ == "__main__":
    unittest.main()
