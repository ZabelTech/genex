"""Tests for the MCP OAuth gate (public-mcp-auth.spec.md).

Hermetic: a local RSA keypair mints/verifies RS256 JWTs in-process (no IdP, no
network — the JWKS signing-key lookup is monkeypatched). Covers config.require_auth()
fail-closed semantics, JWT validation, the conditional middleware (bypass / 401 / 403 /
200 / 500-misconfigured), and the protected-resource-metadata route. Stdlib + the deps
already required by the server (jwt, cryptography, starlette).

    python -m unittest tests.test_auth
"""

from __future__ import annotations

import asyncio
import json
import os
import time
import unittest
from contextlib import contextmanager
from urllib.parse import urlparse

import jwt
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric import rsa

import mcp_server.auth as auth
from mcp_server import config
from mcp_server.auth import (JwksTokenVerifier, RequireAuthMiddleware,
                             protected_resource_routes)

ISS = "https://idp.example"
AUD = "https://rs.example/mcp"

_priv = rsa.generate_private_key(public_exponent=65537, key_size=2048)
PRIV_PEM = _priv.private_bytes(serialization.Encoding.PEM,
                               serialization.PrivateFormat.PKCS8,
                               serialization.NoEncryption())
PUB_KEY = _priv.public_key()
_other = rsa.generate_private_key(public_exponent=65537, key_size=2048)
OTHER_PEM = _other.private_bytes(serialization.Encoding.PEM,
                                 serialization.PrivateFormat.PKCS8,
                                 serialization.NoEncryption())


def run(coro):
    return asyncio.run(coro)


def mint(sub="user-1", aud=AUD, iss=ISS, exp_delta=3600, key=PRIV_PEM, **extra):
    now = int(time.time())
    claims = {"aud": aud, "iss": iss, "iat": now, "exp": now + exp_delta, **extra}
    if sub is not None:
        claims["sub"] = sub
    return jwt.encode(claims, key, algorithm="RS256")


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


def _verifier():
    v = JwksTokenVerifier("http://jwks.invalid", ISS, AUD)
    v._signing_key = lambda token: PUB_KEY        # inject the public key, no network
    return v


async def _asgi(app, method="POST", path="/", headers=()):
    scope = {"type": "http", "method": method, "path": path, "raw_path": path.encode(),
             "query_string": b"", "scheme": "https", "server": ("rs.example", 443),
             "client": ("203.0.113.9", 4444),
             "headers": [(k.lower().encode(), v.encode()) for k, v in headers]}
    sent = []

    async def receive():
        return {"type": "http.request", "body": b"", "more_body": False}

    async def send(m):
        sent.append(m)

    await app(scope, receive, send)
    start = next(m for m in sent if m["type"] == "http.response.start")
    body = b"".join(m.get("body", b"") for m in sent if m["type"] == "http.response.body")
    return start["status"], dict(start["headers"]), body


class _Inner:
    """A stand-in MCP app that records whether the gate let the request through."""
    def __init__(self):
        self.called = False

    async def __call__(self, scope, receive, send):
        self.called = True
        await send({"type": "http.response.start", "status": 200, "headers": []})
        await send({"type": "http.response.body", "body": b"ok"})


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


# ── JWT verification (signature / iss / aud / exp / sub) ──
class TokenVerifierTests(unittest.TestCase):
    def test_valid_token(self):
        a = run(_verifier().verify_token(mint(sub="abc")))
        self.assertIsNotNone(a)
        self.assertEqual(a.subject, "abc")

    def test_wrong_audience_rejected(self):
        self.assertIsNone(run(_verifier().verify_token(mint(aud="https://evil/mcp"))))

    def test_wrong_issuer_rejected(self):
        self.assertIsNone(run(_verifier().verify_token(mint(iss="https://evil"))))

    def test_expired_rejected(self):
        self.assertIsNone(run(_verifier().verify_token(mint(exp_delta=-3600))))

    def test_bad_signature_rejected(self):
        # signed by a different key than the verifier trusts
        self.assertIsNone(run(_verifier().verify_token(mint(key=OTHER_PEM))))

    def test_missing_sub_rejected(self):
        self.assertIsNone(run(_verifier().verify_token(mint(sub=None))))

    def test_garbage_rejected(self):
        self.assertIsNone(run(_verifier().verify_token("not-a-jwt")))


# ── conditional middleware ──
class MiddlewareTests(unittest.TestCase):
    def setUp(self):
        self._real_build = auth.build_verifier
        auth.build_verifier = _verifier         # avoid the live JWKS path
        self._env = env(GENOSCOPE_OAUTH_ISSUER=ISS, GENOSCOPE_OAUTH_RESOURCE=AUD,
                        GENOSCOPE_OAUTH_JWKS_URL="http://jwks.invalid",
                        GENOSCOPE_ALLOWED_SUBJECTS="abc, def")
        self._env.__enter__()

    def tearDown(self):
        self._env.__exit__(None, None, None)
        auth.build_verifier = self._real_build

    def test_bypass_when_not_required(self):
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="0"):
            status, _, _ = run(_asgi(RequireAuthMiddleware(inner)))   # no token
        self.assertTrue(inner.called)
        self.assertEqual(status, 200)

    def test_401_without_token(self):
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            status, headers, _ = run(_asgi(RequireAuthMiddleware(inner)))
        self.assertFalse(inner.called)
        self.assertEqual(status, 401)
        self.assertIn(b"resource_metadata", headers[b"www-authenticate"])

    def test_401_invalid_token(self):
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            status, headers, _ = run(_asgi(RequireAuthMiddleware(inner),
                                           headers=[("authorization", "Bearer nonsense")]))
        self.assertFalse(inner.called)
        self.assertEqual(status, 401)
        self.assertIn(b'error="invalid_token"', headers[b"www-authenticate"])

    def test_200_valid_token_allowed_subject(self):
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            tok = mint(sub="abc")
            status, _, _ = run(_asgi(RequireAuthMiddleware(inner),
                                     headers=[("authorization", f"Bearer {tok}")]))
        self.assertTrue(inner.called)
        self.assertEqual(status, 200)

    def test_403_authenticated_but_not_allowed(self):
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            tok = mint(sub="intruder")               # valid token, not in allowlist
            status, _, body = run(_asgi(RequireAuthMiddleware(inner),
                                        headers=[("authorization", f"Bearer {tok}")]))
        self.assertFalse(inner.called)
        self.assertEqual(status, 403)
        self.assertEqual(json.loads(body)["error_type"], "forbidden")

    def test_403_when_allowlist_empty(self):
        # a valid token is still not authorization when nobody is allowlisted
        inner = _Inner()
        with env(GENOSCOPE_REQUIRE_AUTH="1", GENOSCOPE_ALLOWED_SUBJECTS=""):
            tok = mint(sub="abc")
            status, _, _ = run(_asgi(RequireAuthMiddleware(inner),
                                     headers=[("authorization", f"Bearer {tok}")]))
        self.assertFalse(inner.called)
        self.assertEqual(status, 403)

    def test_500_when_required_but_unconfigured(self):
        # require_auth on but no verifier buildable -> fail loud + closed, never open
        inner = _Inner()
        auth.build_verifier = lambda: None
        try:
            with env(GENOSCOPE_REQUIRE_AUTH="1"):
                status, _, body = run(_asgi(RequireAuthMiddleware(inner),
                                            headers=[("authorization", "Bearer x")]))
        finally:
            auth.build_verifier = _verifier
        self.assertFalse(inner.called)
        self.assertEqual(status, 500)
        self.assertEqual(json.loads(body)["error_type"], "server_misconfigured")

    def test_lifespan_scope_passes_through(self):
        # non-HTTP scopes must not be gated (the session-manager lifespan still runs)
        seen = []

        async def inner(scope, receive, send):
            seen.append(scope["type"])

        with env(GENOSCOPE_REQUIRE_AUTH="1"):
            run(RequireAuthMiddleware(inner)({"type": "lifespan"},
                                             lambda: None, lambda m: None))
        self.assertEqual(seen, ["lifespan"])


# ── protected-resource metadata route (RFC 9728) ──
class ProtectedResourceMetadataTests(unittest.TestCase):
    def test_metadata_served_and_points_at_as(self):
        from starlette.applications import Starlette
        with env(GENOSCOPE_OAUTH_ISSUER=ISS, GENOSCOPE_OAUTH_RESOURCE=AUD):
            routes = protected_resource_routes()
            app = Starlette(routes=routes)
            from mcp.server.auth.routes import build_resource_metadata_url
            from pydantic import AnyHttpUrl
            path = urlparse(str(build_resource_metadata_url(AnyHttpUrl(AUD)))).path
            status, _, body = run(_asgi(app, method="GET", path=path))
        self.assertTrue(routes)
        self.assertEqual(status, 200)
        self.assertIn(ISS, json.dumps(json.loads(body)))

    def test_no_routes_when_unconfigured(self):
        with env(GENOSCOPE_OAUTH_ISSUER=None, GENOSCOPE_OAUTH_RESOURCE=None):
            self.assertEqual(protected_resource_routes(), [])


if __name__ == "__main__":
    unittest.main()
