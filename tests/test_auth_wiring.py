"""Genoscope-side wiring of the shared mcp_oauth package (public-mcp-auth.spec.md).

The shared auth package tests its own logic. These tests check that the adapters
bind Genoscope's configuration and branding to mcp_oauth and that
config.require_auth() stays fail-closed.

    python -m unittest tests.test_auth_wiring
"""

from __future__ import annotations

import base64
import hashlib
import os
import secrets
import subprocess
import sys
import time
import unittest
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

import jwt
import mcp_oauth
from mcp_oauth import auth_server
from starlette.applications import Starlette
from starlette.responses import Response
from starlette.routing import Route
from starlette.testclient import TestClient

from tests.service_client import auth_environment, signing_key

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

    def test_oauth_adapters_use_installed_package_and_checked_signatures(self):
        # The local package contains only the contracts Genoscope consumes.
        # Compare those signatures to the real implementation, including defaults.
        root = Path(__file__).resolve().parents[1]
        for module in (mcp_oauth, auth_server, mcp_oauth.resource_server):
            source = Path(module.__file__).resolve()
            self.assertFalse(source.is_relative_to(root / "mcp_oauth"))
            self.assertTrue((root / "mcp_oauth" / source.with_suffix(".pyi").name).is_file())
        result = subprocess.run(
            [sys.executable, "-m", "mypy.stubtest", "--ignore-missing-stub", "mcp_oauth"],
            cwd=root, capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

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

    def test_access_default_is_one_hour_independent_of_refresh_and_cookie(self):
        with env(GENOSCOPE_AS_REFRESH_ENABLED=None, GENOSCOPE_AS_REFRESH_TTL=None):
            self.assertFalse(config.as_refresh_enabled())
            self.assertEqual(config.as_refresh_ttl(), 2_592_000)
        for refresh in (None, "1"):
            for ttl in (None, "", "invalid", "0", "-1"):
                with self.subTest(refresh=refresh, ttl=ttl), env(
                        GENOSCOPE_AS_REFRESH_ENABLED=refresh, GENOSCOPE_AS_ACCESS_TTL=ttl,
                        GENOSCOPE_AS_TOKEN_TTL="604800"):
                    self.assertEqual(config.as_access_ttl(), 3600)
                    self.assertEqual(config.as_token_ttl(), 604_800)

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


class CredentialLifecycleTests(unittest.TestCase):
    """Run the pinned package's HTTP routes and real verifier with in-memory keys."""

    base = "https://issuer.example"
    redirect = "https://client.example/callback"

    def setUp(self):
        _reconfigure()
        self.password = secrets.token_urlsafe()
        self.enterContext(env(
            **auth_environment(self.base, signing_key()),
            GENOSCOPE_AS_USERNAME="tester",
            GENOSCOPE_AS_PASSWORD_HASH=mcp_auth_server.hash_password(self.password, rounds=1000),
            GENOSCOPE_AS_ACCESS_TTL=None, GENOSCOPE_AS_REFRESH_ENABLED=None,
            GENOSCOPE_AS_REFRESH_TTL=None, GENOSCOPE_AS_REFRESH_ROTATION=None,
            GENOSCOPE_AS_TOKEN_TTL=None))
        # Move both issuer and verifier past expiry without sleeping or changing
        # the process clock. The verifier allows 30 seconds of clock skew.
        self.now = int(time.time())

        class Clock(datetime):
            @classmethod
            def now(cls, tz=None):
                return datetime.fromtimestamp(self.now, tz)

        self.enterContext(patch("jwt.api_jwt.datetime", Clock))
        self.enterContext(patch.object(auth_server, "time")).time.side_effect = lambda: self.now
        routes = mcp_auth_server.auth_server_routes() + [
            Route("/mcp", mcp_auth.RequireAuthMiddleware(Response(status_code=204)))]
        self.http = self.enterContext(TestClient(Starlette(routes=routes), base_url=self.base,
                                                 follow_redirects=False))
        # Stub external I/O only. JWKS comes from the current signing key each time.
        self.enterContext(patch.object(auth_server, "_fetch_json",
                                       return_value={"redirect_uris": [self.redirect]}))

        def fetch_jwks():
            return self.http.get("/.well-known/jwks.json").json()

        self.enterContext(patch.object(jwt.PyJWKClient, "fetch_data", side_effect=fetch_jwks))

    def login(self):
        verifier = secrets.token_urlsafe(48)
        digest = hashlib.sha256(verifier.encode()).digest()
        params = {"redirect_uri": self.redirect, "resource": self.base + "/mcp",
                  "client_id": "https://client.example/metadata"}
        reply = self.http.post("/authorize", data={
            **params, "response_type": "code", "username": "tester", "password": self.password,
            "code_challenge_method": "S256",
            "code_challenge": base64.urlsafe_b64encode(digest).decode().rstrip("=")})
        self.assertEqual(reply.status_code, 302)
        code, = parse_qs(urlsplit(reply.headers["location"]).query)["code"]
        reply = self.http.post("/token", data={
            **params, "grant_type": "authorization_code", "code": code, "code_verifier": verifier})
        self.assertEqual(reply.status_code, 200)
        return reply.json()

    def refresh(self, grant):
        return self.http.post("/token", data={
            "grant_type": "refresh_token", "refresh_token": grant["refresh_token"],
            "resource": self.base + "/mcp"})

    def assert_access(self, grant, expected):
        reply = self.http.get("/mcp", headers={"Authorization": "Bearer " + grant["access_token"]})
        self.assertEqual(reply.status_code, expected)

    def test_expiry_requires_login_without_refresh(self):
        grant = self.login()
        self.assertFalse("refresh_token" in grant)
        self.assertEqual(grant["expires_in"], 3600)
        self.now += 3599
        self.assert_access(grant, 204)
        self.now += 32
        self.assert_access(grant, 401)
        self.assert_access(self.login(), 204)

    def test_expiry_with_refresh_and_non_sliding_refresh_window(self):
        with env(GENOSCOPE_AS_REFRESH_ENABLED="1"):
            grant = self.login()
            self.assertEqual(grant["expires_in"], 3600)
            issued = self.now
            self.now += 3631
            self.assert_access(grant, 401)
            reply = self.refresh(grant)
            self.assertEqual(reply.status_code, 200)
            renewed = reply.json()
            self.assertTrue(grant["refresh_token"] == renewed["refresh_token"])
            self.assertEqual(renewed["expires_in"], 3600)
            self.assert_access(renewed, 204)
            self.now += 3631
            self.assert_access(renewed, 401)
            self.now = issued + 2_592_031
            self.assertEqual(self.refresh(renewed).status_code, 400)
            self.assert_access(self.login(), 204)

    def test_old_access_survives_policy_change_until_key_replacement(self):
        with env(GENOSCOPE_AS_ACCESS_TTL="31536000", GENOSCOPE_AS_REFRESH_ENABLED="1"):
            grant = self.login()
            self.assertEqual(grant["expires_in"], 31_536_000)
        cookie = mcp_auth_server.make_session("tester")
        self.now += 3631
        self.assert_access(grant, 204)
        self.assertEqual(self.refresh(grant).json()["error"], "unsupported_grant_type")
        with env(GENOSCOPE_AS_REFRESH_ENABLED="1", GENOSCOPE_AS_ACCESS_TTL="1800"):
            self.assertEqual(self.refresh(grant).json()["expires_in"], 1800)
        self.assertTrue(mcp_auth_server.verify_session(cookie) == "tester")
        with env(**auth_environment(self.base, signing_key()), GENOSCOPE_AS_REFRESH_ENABLED="1"):
            self.assert_access(grant, 401)
            self.assertEqual(self.refresh(grant).json()["error"], "invalid_grant")
            self.assertIsNone(mcp_auth_server.verify_session(cookie))
            self.assert_access(self.login(), 204)


if __name__ == "__main__":
    unittest.main()
