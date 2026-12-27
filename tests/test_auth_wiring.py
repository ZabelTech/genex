"""Genoscope-side wiring of the shared mcp_oauth package (public-mcp-auth.spec.md).

The shared auth package tests its own logic. These tests check that the adapters
bind Genoscope's configuration and branding to mcp_oauth and that
config.require_auth() stays fail-closed.

    python -m unittest tests.test_auth_wiring
"""

from __future__ import annotations

import asyncio
import base64
import hashlib
import os
import secrets
import subprocess
import sys
import threading
import time
import unittest
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

import httpx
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

    def test_enabled_without_allowed_apps_says_that_nobody_can_connect(self):
        # An empty list fails closed. Without a word, the operator sees only failed logins.
        for hosts, expected in ((None, 0), ("", 1), (" , ", 1), ("claude.ai", 0)):
            with (self.subTest(hosts=hosts),
                  env(GENOSCOPE_AS_ENABLED="1", GENOSCOPE_AS_CLIENT_ID_ALLOWLIST=hosts),
                  patch.object(mcp_auth_server.log, "warning") as warning):
                mcp_auth_server.auth_server_routes()
                self.assertEqual(warning.call_count, expected)

    def test_other_sites_cannot_use_a_server_without_sign_in(self):
        """Any page open on the same computer could clear the genome. One that points its own
        domain name at this computer could also read it."""
        gate = mcp_auth_server.WebappSessionMiddleware(Response("served"))
        own, other = "http://127.0.0.1:8000", "https://site.example"
        for base, method, origin, status in (
            (own, "POST", own, 200), (own, "POST", None, 200),  # its own page and a script
            ("http://localhost:8000", "POST", "http://localhost:8000", 200),
            ("http://[::1]:8000", "GET", None, 200),
            (own, "POST", other, 403), (own, "POST", "null", 403),
            (own, "POST", "http://127.0.0.1:9000", 403),
            ("http://site.example:8000", "GET", None, 403),
            ("http://site.example:8000", "POST", "http://site.example:8000", 403),
        ):
            with self.subTest(base=base, method=method, origin=origin):
                client = TestClient(gate, base_url=base)
                headers = {"Origin": origin} if origin else {}
                with env(GENOSCOPE_REQUIRE_AUTH="0"):
                    self.assertEqual(client.request(method, "/clean", headers=headers).status_code, status)
                # With a sign-in the server has a public name, and the login decides.
                with env(GENOSCOPE_REQUIRE_AUTH=None):
                    self.assertIn(client.request(method, "/clean", headers=headers,
                                                 follow_redirects=False).status_code, (302, 303, 307, 401))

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
        routes = (mcp_auth_server.auth_server_routes() + mcp_auth_server.webapp_login_routes()
                  + [Route("/mcp", mcp_auth.RequireAuthMiddleware(Response(status_code=204)))])
        self.http = self.enterContext(TestClient(Starlette(routes=routes), base_url=self.base,
                                                 follow_redirects=False))
        # Stub external I/O only. JWKS comes from the current signing key each time.
        self.fetch = self.enterContext(patch.object(auth_server, "_fetch_json",
                                                    return_value={"redirect_uris": [self.redirect]}))

        def fetch_jwks():
            return self.http.get("/.well-known/jwks.json").json()

        self.enterContext(patch.object(jwt.PyJWKClient, "fetch_data", side_effect=fetch_jwks))

    def request(self, verifier="v" * 48, **changes):
        digest = hashlib.sha256(verifier.encode()).digest()
        return {"redirect_uri": self.redirect, "resource": self.base + "/mcp",
                "client_id": "https://client.example/metadata", "response_type": "code",
                "code_challenge_method": "S256",
                "code_challenge": base64.urlsafe_b64encode(digest).decode().rstrip("="), **changes}

    def login(self):
        verifier = secrets.token_urlsafe(48)
        params = self.request(verifier)
        reply = self.http.post("/authorize", data={
            **params, "username": "tester", "password": self.password})
        self.assertEqual(reply.status_code, 302)
        code, = parse_qs(urlsplit(reply.headers["location"]).query)["code"]
        reply = self.http.post("/token", data={
            **{key: params[key] for key in ("redirect_uri", "resource", "client_id")},
            "grant_type": "authorization_code", "code": code, "code_verifier": verifier})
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

    def test_foreign_app_is_refused_before_any_request_to_its_address(self):
        """The owner signs in on the real domain, so the app list is what keeps a prepared
        link from handing the genome to somebody else. The address is not fetched either:
        that would let anybody use this server to reach hosts of their choice."""
        foreign = ("https://evil.example/metadata", "https://client.example.evil.example/metadata",
                   "https://client.example:8443/metadata", "https://client.example@evil.example/metadata",
                   "https://127.0.0.1/metadata", "http://client.example/metadata")
        for client_id in foreign:
            params = self.request(client_id=client_id)
            with self.subTest(client_id=client_id):
                self.assertEqual(self.http.get("/authorize", params=params).status_code, 400)
                reply = self.http.post("/authorize", data={
                    **params, "username": "tester", "password": self.password})
                self.assertEqual(reply.status_code, 400)
        for hosts in (None, ""):  # not a default app, and an empty list admits nobody
            with self.subTest(hosts=hosts), env(GENOSCOPE_AS_CLIENT_ID_ALLOWLIST=hosts):
                self.assertEqual(self.http.get("/authorize", params=self.request()).status_code, 400)
        self.fetch.assert_not_called()

    def test_the_owners_assistants_connect_without_a_setting(self):
        apps = ("https://claude.ai/oauth/mcp-oauth-client-metadata",
                "https://claude.ai/oauth/claude-code-client-metadata",
                "https://chatgpt.com/oauth/client.json",
                "https://chatgpt.com/oauth/codex/client.json",
                "https://accountlinking.google.com/clientidmetadata/user_bound_provider/"
                "user_bound_custom-mcp-1")
        for client_id in apps:
            params = self.request(client_id=client_id)
            with self.subTest(client_id=client_id):
                with env(GENOSCOPE_AS_CLIENT_ID_ALLOWLIST=None):
                    self.assertEqual(self.http.get("/authorize", params=params).status_code, 200)
                with env(GENOSCOPE_AS_CLIENT_ID_ALLOWLIST="client.example"):  # replaces them
                    self.assertEqual(self.http.get("/authorize", params=params).status_code, 400)

    def test_only_a_loopback_address_may_add_a_port(self):
        """Codex and Claude Code pick a free port and register their address without it."""
        self.fetch.return_value = {"redirect_uris": [
            "http://127.0.0.1/callback", "http://localhost/callback", self.redirect]}
        for target, status in (
            ("http://127.0.0.1:49152/callback", 200), ("http://localhost:3118/callback", 200),
            ("http://127.0.0.1/callback", 200), (self.redirect, 200),
            ("http://127.0.0.1:49152/other", 400), ("http://127.0.0.1:49152/callback?x=1", 400),
            ("https://127.0.0.1:49152/callback", 400), ("http://127.0.0.1:/callback", 400),
            ("http://127.0.0.1:1@evil.example/callback", 400),
            ("http://localhost.evil.example:80/callback", 400),
            ("https://client.example:8443/callback", 400),
        ):
            with self.subTest(target=target):
                reply = self.http.get("/authorize", params=self.request(redirect_uri=target))
                self.assertEqual(reply.status_code, status)
        self.redirect = "http://127.0.0.1:49152/callback"
        self.assert_access(self.login(), 204)

    def test_sign_in_page_names_the_app_and_where_the_browser_goes(self):
        """Without the names, a link prepared by somebody else looks like a normal login."""
        target = "https://callback.example/<b>?x=1"
        self.fetch.return_value = {"redirect_uris": [target]}
        params = self.request(redirect_uri=target)
        wrong = {**params, "username": "tester", "password": "wrong"}
        with patch.object(mcp_auth_server, "_FAILURE_PAUSE", 0):
            for status, reply in ((200, self.http.get("/authorize", params=params)),
                                  (401, self.http.post("/authorize", data=wrong))):
                with self.subTest(status=status):
                    self.assertEqual(reply.status_code, status)
                    self.assertIn("<b>client.example</b> wants to read your genome", reply.text)
                    self.assertIn("browser goes to <b>callback.example</b>", reply.text)

    def test_sign_in_pages_fit_a_phone_screen(self):
        """Without a viewport a phone lays the form out at desktop width, too small to tap."""
        self.fetch.return_value = {"redirect_uris": [self.request()["redirect_uri"]]}
        wrong = {"username": "tester", "password": "wrong"}
        with patch.object(mcp_auth_server, "_FAILURE_PAUSE", 0):
            pages = (self.http.get("/login"), self.http.post("/login", data=wrong),
                     self.http.get("/authorize", params=self.request()))
        for page in pages:
            with self.subTest(url=str(page.url), status=page.status_code):
                self.assertIn('name="viewport" content="width=device-width', page.text)
                self.assertIn('type="password"', page.text)

    def test_waiting_for_an_app_does_not_stop_other_requests(self):
        """The metadata request can take seconds and needs no login. It used to hold up
        everything else the server does, including the health check."""
        started, release = threading.Event(), threading.Event()

        def slow(url):
            started.set()
            release.wait(10)
            return {"redirect_uris": [self.redirect]}

        self.fetch.side_effect = slow

        async def exercise():
            transport = httpx.ASGITransport(self.http.app)
            async with httpx.AsyncClient(transport=transport, base_url=self.base) as http:
                page = asyncio.create_task(http.get("/authorize", params=self.request()))
                try:
                    await asyncio.to_thread(started.wait, 10)
                    self.assertTrue(started.is_set())
                    other = await asyncio.wait_for(http.get("/mcp"), 5)
                    self.assertFalse(page.done())
                finally:
                    release.set()
                return other.status_code, (await page).status_code

        self.assertEqual(asyncio.run(exercise()), (401, 200))

    def test_passwords_are_tried_one_at_a_time_and_the_owner_is_never_locked_out(self):
        wrong = {"username": "tester", "password": "wrong"}
        right = {"username": "tester", "password": self.password}
        active, most, guard = 0, 0, threading.Lock()
        check = mcp_auth_server._package_check

        def counted(*args):
            nonlocal active, most
            with guard:
                active += 1
                most = max(most, active)
            time.sleep(0.01)
            try:
                return check(*args)
            finally:
                with guard:
                    active -= 1

        async def exercise(count):
            transport = httpx.ASGITransport(self.http.app)
            async with httpx.AsyncClient(transport=transport, base_url=self.base) as http:
                replies = await asyncio.gather(*(http.post("/login", data=wrong) for _ in range(count)))
                return [r.status_code for r in replies], (await http.post("/login", data=right)).status_code

        limit = mcp_auth_server._MAX_WAITING
        with (patch.object(mcp_auth_server, "_package_check", counted),
              patch.object(mcp_auth_server, "_FAILURE_PAUSE", 0.02)):
            begin = time.monotonic()
            refused, owner = asyncio.run(exercise(limit + 5))
            elapsed = time.monotonic() - begin
        self.assertEqual((refused.count(401), refused.count(429)), (limit, 5))
        self.assertEqual(owner, 302)
        self.assertEqual(most, 1)
        self.assertGreaterEqual(elapsed, limit * 0.02)

    def test_unusual_and_oversized_forms_are_refused_cleanly(self):
        with patch.object(mcp_auth_server, "_FAILURE_PAUSE", 0):
            reply = self.http.post("/login", data={"username": "Jürgen", "password": self.password})
            self.assertEqual(reply.status_code, 401)
        big = {"password": "x" * mcp_auth_server._MAX_FORM_BYTES}
        with patch.object(mcp_auth_server, "_package_check") as check:
            for path in ("/login", "/authorize", "/token"):
                self.assertEqual(self.http.post(path, data=big).status_code, 413, path)
            check.assert_not_called()

    def test_session_cookie_is_secure_when_the_public_address_is_https(self):
        """TLS ends at the proxy, so the app itself always sees http."""
        owner = {"username": "tester", "password": self.password}
        for issuer, secure in ((self.base, True), ("http://127.0.0.1:8080", False), (None, False)):
            with (self.subTest(issuer=issuer), env(GENOSCOPE_OAUTH_ISSUER=issuer),
                  TestClient(self.http.app, base_url="http://internal", follow_redirects=False) as inside):
                reply = inside.post("/login", data=owner)
                self.assertEqual(reply.status_code, 302)
                self.assertIs("secure" in reply.headers["set-cookie"].lower().split("; "), secure)


if __name__ == "__main__":
    unittest.main()
