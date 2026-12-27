"""Self-hosted OAuth 2.1 authorization server + first-party webapp session gate
(self-hosted-oauth-as.spec.md, public-mcp-deploy.spec.md §1).

The implementation now lives in the shared, host-agnostic `mcp_oauth` package. This module
is the genoscope-side adapter: it binds genoscope's `config` + branding (via the same
configure() call as auth.py — idempotent) and provides the routes/middleware that
`webapp.py` mounts, with the protections the pinned package lacks (see the spec's
"Protections in the adapter"). The setup CLI is preserved so the documented commands
still work:

  python -m mcp_server.auth_server genkey      # print a fresh RSA private key (PEM)
  python -m mcp_server.auth_server hash PW     # print a pbkdf2 hash for GENOSCOPE_AS_PASSWORD_HASH
"""

from __future__ import annotations

import asyncio
import logging
import re
import sys
import time
from collections.abc import Awaitable, Callable
from concurrent.futures import ThreadPoolExecutor
from html import escape
from urllib.parse import urlsplit

import mcp_oauth
from mcp_oauth import auth_server as _shared
from mcp_oauth.auth_server import _main as _main
from mcp_oauth.auth_server import hash_password, make_session, verify_session
from starlette.datastructures import Headers
from starlette.requests import Request
from starlette.responses import PlainTextResponse, Response
from starlette.routing import Route
from starlette.types import Message, Receive, Scope, Send

from . import config

mcp_oauth.configure(config, service_name="genoscope-mcp",
                    session_cookie="genoscope_session")

__all__ = ["WebappSessionMiddleware", "auth_server_routes", "hash_password",
           "make_session", "verify_session", "webapp_login_routes"]

log = logging.getLogger("genoscope.auth_server")

_MAX_FORM_BYTES = 64 * 1024  # the sign-in and token forms are read before any login
_FAILURE_PAUSE = 1.0         # seconds a wrong password keeps the only sign-in thread busy
_MAX_WAITING = 16            # requests per pool, running ones included


# ─── the shared sign-in form and credential check ───────────────────────────
_package_form, _package_check = _shared._login_form, _shared._check_credentials


# The package's forms carry no viewport, so a phone lays them out at desktop width and
# shows them too small to read or tap.
_PAGE_STYLE = (
    '<meta name="viewport" content="width=device-width, initial-scale=1"><style>'
    "body{margin:0;padding:0 1rem;background:#f3f6f8;color:#1a1a1a;line-height:1.5}"
    "form{box-sizing:border-box;padding:1.5rem;background:#fff;border-top:4px solid #0f766e;"
    "border-radius:10px;box-shadow:0 1px 4px rgba(16,24,40,.08);overflow-wrap:anywhere}"
    "h2{margin-top:0;color:#0b5d57}"
    "input,button{box-sizing:border-box;width:100%;font:inherit;font-size:1rem;"
    "padding:.7rem .8rem;border-radius:8px}"
    "input{border:1px solid #d5dde2}"
    "button{color:#fff;background:#0f766e;border:1px solid #0f766e;cursor:pointer}"
    "@media (max-width:600px){form{margin-top:1.5rem!important}}"
    "</style>")


def _styled(page: str) -> str:
    head, mark, rest = page.partition("</title>")
    if not mark:
        raise RuntimeError("the mcp_oauth sign-in form changed: update the page style")
    return f"{head}{mark}{_PAGE_STYLE}{rest}"


def _login_form(p: dict[str, str], error: str | None = None) -> str:
    """Name the app that asks and where the browser goes next. The package's form shows
    only our own name, so a prepared link would look like a normal sign-in."""
    app, target = (escape(urlsplit(p[key]).netloc) for key in ("client_id", "redirect_uri"))
    head, mark, form = _styled(_package_form(p, error)).partition("</h2>")
    if not mark:
        raise RuntimeError("the mcp_oauth sign-in form changed: update the app notice")
    return (f"{head}{mark}<p><b>{app}</b> wants to read your genome. After you sign in, your "
            f"browser goes to <b>{target}</b>.</p><p>Continue only if you have just started "
            f"this connection yourself.</p>{form}")


def _check_credentials(username: str, password: str) -> bool:
    # The package compares with hmac.compare_digest, which raises on non-ASCII text.
    known = isinstance(username, str) and username.isascii()
    return _package_check(username if known else "", password)


_shared._login_form, _shared._check_credentials = _login_form, _check_credentials

_package_session_form = _shared._session_login_form


def _session_login_form(nxt: str, error: str | None = None) -> str:
    return _styled(_package_session_form(nxt, error))


_shared._session_login_form = _session_login_form


# ─── apps on the owner's own computer ───────────────────────────────────────
_LOOPBACK = re.compile(r"(http://(?:127\.0\.0\.1|localhost)):[0-9]{1,5}(/[^?#]*)")


class _RedirectUris(list[str]):
    """Codex and Claude Code listen on a free port and register their address without one.
    RFC 8252 §7.3 has the server accept any port there. The package compares exactly, and
    for every other address that stays so."""

    def __contains__(self, uri: object) -> bool:
        if super().__contains__(uri):
            return True
        local = _LOOPBACK.fullmatch(uri) if isinstance(uri, str) else None
        return local is not None and super().__contains__(local[1] + local[2])


_package_redirect_uris = _shared._client_redirect_uris


def _client_redirect_uris(client_id: str) -> list[str]:
    return _RedirectUris(_package_redirect_uris(client_id))


_shared._client_redirect_uris = _client_redirect_uris


# ─── sign-in requests off the event loop ────────────────────────────────────
class _Threads:
    """The package's handlers wait for the app's metadata and hash the password in place.
    On the event loop, one anonymous request would stop every other one meanwhile."""

    def __init__(self, count: int) -> None:
        self.pool = ThreadPoolExecutor(count, thread_name_prefix="genoscope-auth")
        self.waiting = 0

    async def run(self, work: Callable[[], Response]) -> Response:
        if self.waiting >= _MAX_WAITING:
            return PlainTextResponse("Too many sign-in requests. Try again shortly.", 429,
                                     headers={"Retry-After": "10"})
        self.waiting += 1
        try:
            return await asyncio.get_running_loop().run_in_executor(self.pool, work)
        finally:
            self.waiting -= 1


_lookups = _Threads(4)
# A single thread tries passwords one after another. With the pause after each wrong one
# this bounds guessing without ever locking the owner out.
_logins = _Threads(1)


def _guarded(handler: Callable[[Request], Awaitable[Response]]) -> Callable[[Request], Awaitable[Response]]:
    async def endpoint(request: Request) -> Response:
        body = b""
        async for chunk in request.stream():
            body += chunk
            if len(body) > _MAX_FORM_BYTES:
                return PlainTextResponse("Request too large", 413)

        async def replay() -> Message:
            return {"type": "http.request", "body": body, "more_body": False}

        # TLS ends at the proxy, so the app sees http. The package marks the session
        # cookie Secure by this scheme: use the public address's own.
        public = urlsplit(config.oauth_issuer() or "").scheme or request.url.scheme
        buffered = Request({**request.scope, "scheme": public}, replay)
        if request.url.path == "/token":  # checks signatures only
            return await handler(buffered)

        async def answer() -> Response:
            return await handler(buffered)

        def work() -> Response:
            response = asyncio.run(answer())
            if response.status_code == 401:
                time.sleep(_FAILURE_PAUSE)
            return response

        return await (_logins if request.method == "POST" else _lookups).run(work)

    return endpoint


def _guard_forms(routes: list[Route]) -> list[Route]:
    return [Route(r.path, _guarded(r.endpoint), methods=sorted(r.methods))
            if r.methods and "POST" in r.methods else r for r in routes]


def auth_server_routes() -> list[Route]:
    """The AS endpoints, when $GENOSCOPE_AS_ENABLED."""
    routes = _guard_forms(_shared.auth_server_routes())
    if routes and not config.as_client_id_allowlist():
        log.warning("GENOSCOPE_AS_CLIENT_ID_ALLOWLIST is empty: no app can connect")
    return routes


def webapp_login_routes() -> list[Route]:
    return _guard_forms(_shared.webapp_login_routes())


# ─── webapp gate ────────────────────────────────────────────────────────────
def _from_another_site(scope: Scope) -> bool:
    """Whether a page of another site may have sent this request. Browsers name that page in
    `Origin`. In `Host` they send the address they used. A site can point its own domain
    name at this computer, but neither localhost nor an IP address."""
    headers = Headers(scope=scope)
    host, origin = headers.get("host", ""), headers.get("origin")
    _, dot, ending = host.partition(":")[0].rpartition(".")
    return (origin is not None and origin.partition("://")[2] != host) or (
        dot != "" and not ending.isdigit())


class WebappSessionMiddleware(_shared.WebappSessionMiddleware):
    """An access token only reads. Every connected AI app holds one, so replacing or
    clearing the genome takes the owner's browser session. Without a sign-in only
    pages of this server may ask. The MCP transport checks the same on its own."""

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] == "http" and not scope["path"].startswith("/mcp"):
            if not config.require_auth() and _from_another_site(scope):
                refusal = PlainTextResponse("Without a sign-in, open this server as localhost "
                                            "or by its IP address.", 403)
                return await refusal(scope, receive, send)
            if scope["method"] not in ("GET", "HEAD"):
                scope = {**scope, "headers": [h for h in scope["headers"] if h[0] != b"authorization"]}
        await super().__call__(scope, receive, send)


if __name__ == "__main__":
    raise SystemExit(_main(sys.argv[1:]))
