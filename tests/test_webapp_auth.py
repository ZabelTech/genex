"""Tests for the first-party webapp session gate (public-mcp-deploy.spec.md §1).

Covers session cookie round-trip, the /login + /logout flow, and WebappSessionMiddleware:
local bypass, public-path passthrough, browser redirect-to-login vs API 401, and access
via either a session cookie or a bearer token. Hermetic — local RSA key, stubbed bearer
verifier, no network.

    python -m unittest tests.test_webapp_auth
"""

from __future__ import annotations

import asyncio
import json
import os
import time
import unittest
from contextlib import contextmanager
from urllib.parse import parse_qs, urlencode, urlparse

import jwt
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric import rsa
from mcp.server.auth.provider import AccessToken
from starlette.applications import Starlette
from starlette.responses import PlainTextResponse
from starlette.routing import Route

from mcp_server import auth as rs
from mcp_server import auth_server as a

USERNAME = "owner"
PASSWORD = "s3cret-pw"
_KEY_PEM = rsa.generate_private_key(public_exponent=65537, key_size=2048).private_bytes(
    serialization.Encoding.PEM, serialization.PrivateFormat.PKCS8,
    serialization.NoEncryption()).decode()


def run(coro):
    return asyncio.run(coro)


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


async def _home(request):
    return PlainTextResponse("home")


def _gated_app():
    routes = [Route("/", _home), Route("/health", _home), Route("/mcp/x", _home),
              Route("/upload", _home, methods=["POST"]), *a.webapp_login_routes()]
    return a.WebappSessionMiddleware(Starlette(routes=routes))


async def _req(app, method, path, query="", headers=(), form=None):
    body, hdrs = b"", [(k.lower().encode(), v.encode()) for k, v in headers]
    if form is not None:
        body = urlencode(form).encode()
        hdrs += [(b"content-type", b"application/x-www-form-urlencoded"),
                 (b"content-length", str(len(body)).encode())]
    scope = {"type": "http", "method": method, "path": path, "raw_path": path.encode(),
             "query_string": query.encode(), "headers": hdrs, "scheme": "https",
             "server": ("genome.example", 443), "client": ("203.0.113.5", 1)}
    sent = []

    async def receive():
        return {"type": "http.request", "body": body, "more_body": False}

    async def send(m):
        sent.append(m)

    await app(scope, receive, send)
    start = next(m for m in sent if m["type"] == "http.response.start")
    rbody = b"".join(m.get("body", b"") for m in sent if m["type"] == "http.response.body")
    return start["status"], start["headers"], rbody


def _hdr(headers, name):
    return next((v.decode() for k, v in headers if k == name.encode()), None)


HTML = ("accept", "text/html,application/xhtml+xml")
API = ("accept", "*/*")


class SessionHelperTests(unittest.TestCase):
    def setUp(self):
        self._e = env(GENOSCOPE_AS_SIGNING_KEY=_KEY_PEM, GENOSCOPE_AS_TOKEN_TTL="3600")
        self._e.__enter__()

    def tearDown(self):
        self._e.__exit__(None, None, None)

    def test_session_round_trip(self):
        self.assertEqual(a.verify_session(a.make_session("owner")), "owner")

    def test_tampered_session_rejected(self):
        self.assertIsNone(a.verify_session(a.make_session("owner") + "x"))

    def test_expired_session_rejected(self):
        now = int(time.time())
        tok = jwt.encode({"sub": "owner", "iat": now - 99, "exp": now - 9},
                         a._session_secret(), algorithm="HS256")
        self.assertIsNone(a.verify_session(tok))

    def test_safe_next(self):
        self.assertEqual(a._safe_next("/upload"), "/upload")
        self.assertEqual(a._safe_next("//evil.com"), "/")
        self.assertEqual(a._safe_next("https://evil.com"), "/")
        self.assertEqual(a._safe_next(None), "/")


class GateTests(unittest.TestCase):
    def setUp(self):
        self._e = env(GENOSCOPE_AS_SIGNING_KEY=_KEY_PEM, GENOSCOPE_AS_TOKEN_TTL="3600",
                      GENOSCOPE_AS_USERNAME=USERNAME,
                      GENOSCOPE_AS_PASSWORD_HASH=a.hash_password(PASSWORD),
                      GENOSCOPE_ALLOWED_SUBJECTS=USERNAME,
                      GENOSCOPE_OAUTH_ISSUER="https://genome.example",
                      GENOSCOPE_OAUTH_RESOURCE="https://genome.example/mcp")
        self._e.__enter__()
        self.app = _gated_app()

    def tearDown(self):
        self._e.__exit__(None, None, None)

    def test_bypass_when_not_required(self):
        with env(GENOSCOPE_REQUIRE_AUTH="0"):
            s, _, b = run(_req(self.app, "GET", "/"))
        self.assertEqual((s, b), (200, b"home"))

    def test_unauth_browser_redirects_to_login(self):
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            s, h, _ = run(_req(self.app, "GET", "/", headers=[HTML]))
        self.assertEqual(s, 302)
        self.assertEqual(_hdr(h, "location"), "/login?next=/")

    def test_unauth_api_gets_401(self):
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            s, _, b = run(_req(self.app, "GET", "/", headers=[API]))
        self.assertEqual(s, 401)
        self.assertEqual(json.loads(b)["error_type"], "unauthorized")

    def test_session_cookie_opens_the_gate(self):
        cookie = a.make_session(USERNAME)
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            s, _, b = run(_req(self.app, "GET", "/",
                               headers=[HTML, ("cookie", f"{a.SESSION_COOKIE}={cookie}")]))
        self.assertEqual((s, b), (200, b"home"))

    def test_bearer_token_opens_the_gate(self):
        real, rs.build_verifier = rs.build_verifier, lambda: _StubVerifier()
        try:
            with env(GENOSCOPE_REQUIRE_AUTH="1"):
                s, _, _ = run(_req(self.app, "POST", "/upload",
                                   headers=[("authorization", "Bearer goodtoken")], form={}))
        finally:
            rs.build_verifier = real
        self.assertEqual(s, 200)

    def test_public_paths_pass_through(self):
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            for path in ("/health", "/login", "/.well-known/jwks.json", "/mcp/x"):
                s, _, _ = run(_req(self.app, "GET", path, headers=[API]))
                self.assertNotIn(s, (302, 401), path)   # not challenged by this gate

    def test_login_flow_issues_cookie_that_opens_gate(self):
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            bad = run(_req(self.app, "POST", "/login",
                           form={"username": USERNAME, "password": "wrong", "next": "/"}))
            self.assertEqual(bad[0], 401)
            ok = run(_req(self.app, "POST", "/login",
                          form={"username": USERNAME, "password": PASSWORD, "next": "/upload"}))
            self.assertEqual(ok[0], 302)
            self.assertEqual(_hdr(ok[1], "location"), "/upload")
            setc = _hdr(ok[1], "set-cookie")
            self.assertIn(a.SESSION_COOKIE, setc)
            self.assertIn("HttpOnly", setc)
            cookie = setc.split(";")[0].split("=", 1)[1]
            # the issued cookie now opens the gate
            s, _, b = run(_req(self.app, "GET", "/",
                               headers=[HTML, ("cookie", f"{a.SESSION_COOKIE}={cookie}")]))
            self.assertEqual((s, b), (200, b"home"))

    def test_logout_clears_cookie(self):
        s, h, _ = run(_req(self.app, "GET", "/logout"))
        self.assertEqual(s, 302)
        self.assertEqual(_hdr(h, "location"), "/login")
        self.assertIn(a.SESSION_COOKIE, _hdr(h, "set-cookie"))


class _StubVerifier:
    async def verify_token(self, token):
        return (AccessToken(token=token, client_id="", scopes=[], subject=USERNAME)
                if token == "goodtoken" else None)


if __name__ == "__main__":
    unittest.main()
