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


# ── refresh tokens map through the genoscope env (the GENOSCOPE_AS_* knobs) ──
class RefreshWiringTests(unittest.TestCase):
    def setUp(self):
        _reconfigure()

    def test_refresh_accessors_map_genoscope_env(self):
        with env(GENOSCOPE_AS_REFRESH_ENABLED="1", GENOSCOPE_AS_REFRESH_ROTATION="0",
                 GENOSCOPE_AS_ACCESS_TTL="1800", GENOSCOPE_AS_REFRESH_TTL="86400"):
            p = mcp_oauth.config.provider()
            self.assertTrue(p.as_refresh_enabled())
            self.assertFalse(p.as_refresh_rotation())
            self.assertEqual(p.as_access_ttl(), 1800)
            self.assertEqual(p.as_refresh_ttl(), 86_400)

    def test_refresh_defaults_off_and_access_ttl_is_a_year(self):
        # The access TTL used to fall to 3600 whenever refresh was on, so a token could
        # never inherit a long as_token_ttl. The owner reversed that (2026-12-13): the
        # default is one year, refresh on or off, and as_token_ttl is no longer inherited.
        # Refresh's own defaults are unchanged and still asserted here.
        with env(GENOSCOPE_AS_REFRESH_ENABLED=None, GENOSCOPE_AS_ACCESS_TTL=None,
                 GENOSCOPE_AS_REFRESH_TTL=None, GENOSCOPE_AS_TOKEN_TTL="604800"):
            self.assertFalse(config.as_refresh_enabled())
            self.assertEqual(config.as_refresh_ttl(), 2_592_000)
            self.assertEqual(config.as_access_ttl(), 31_536_000)
        with env(GENOSCOPE_AS_REFRESH_ENABLED="1", GENOSCOPE_AS_ACCESS_TTL=None,
                 GENOSCOPE_AS_TOKEN_TTL="604800"):
            self.assertEqual(config.as_access_ttl(), 31_536_000)
        # An explicit value still wins, which is the way back to a short token.
        with env(GENOSCOPE_AS_REFRESH_ENABLED="1", GENOSCOPE_AS_ACCESS_TTL="3600"):
            self.assertEqual(config.as_access_ttl(), 3600)

    def test_advertised_grant_types_include_refresh_when_enabled(self):
        # The AS metadata must advertise refresh_token once enabled, or clients won't try to
        # renew — the genoscope-visible behaviour change end to end.
        import asyncio
        import json

        from mcp_oauth import auth_server as asrv
        with env(GENOSCOPE_AS_ENABLED="1", GENOSCOPE_AS_REFRESH_ENABLED="1",
                 GENOSCOPE_OAUTH_ISSUER="https://genoscope.example"):
            class _Req:
                query_params: dict = {}
            resp = asyncio.run(asrv.authorization_server_metadata(_Req()))
            meta = json.loads(resp.body)
            self.assertIn("refresh_token", meta["grant_types_supported"])


if __name__ == "__main__":
    unittest.main()
