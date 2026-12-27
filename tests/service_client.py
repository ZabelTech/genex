"""Small synchronous MCP client shared by the loopback and image tests."""
from __future__ import annotations

import time

import httpx
import jwt
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric import rsa
from httpx_sse import EventSource
from mcp import types


def signing_key():
    return rsa.generate_private_key(public_exponent=65537, key_size=2048)


def auth_environment(base, key):
    return {
        "GENOSCOPE_REQUIRE_AUTH": "1",
        "GENOSCOPE_ALLOWED_SUBJECTS": "tester",
        "GENOSCOPE_OAUTH_ISSUER": base,
        "GENOSCOPE_OAUTH_RESOURCE": base + "/mcp",
        "GENOSCOPE_OAUTH_JWKS_URL": base + "/.well-known/jwks.json",
        "GENOSCOPE_AS_ENABLED": "1",
        "GENOSCOPE_AS_CLIENT_ID_ALLOWLIST": "client.example",
        "GENOSCOPE_AS_SIGNING_KEY": key.private_bytes(
            serialization.Encoding.PEM, serialization.PrivateFormat.PKCS8,
            serialization.NoEncryption()).decode(),
        "GENOSCOPE_USAGE_LOG": "off",
    }


def bearer(base, key, *, sub="tester", ttl=600, kid="test"):
    token = jwt.encode({"iss": base, "aud": base + "/mcp", "sub": sub,
                        "exp": int(time.time()) + ttl},
                       key, algorithm="RS256", headers={"kid": kid})
    return {"Authorization": "Bearer " + token}


def client(base, headers=None):
    return httpx.Client(base_url=base, headers=headers, trust_env=False,
                        follow_redirects=False, timeout=30)


def expect(response, status):
    if response.status_code != status:
        raise AssertionError(f"{response.request.url.path}: expected {status}, "
                             f"got {response.status_code}")
    return response


def initialize(http, path):
    return http.post(path, headers={"Accept": "application/json, text/event-stream"},
                     json={"jsonrpc": "2.0", "id": 1, "method": "initialize",
                           "params": {"protocolVersion": types.LATEST_PROTOCOL_VERSION,
                                      "capabilities": {},
                                      "clientInfo": {"name": "probe", "version": "1"}}})


def _result(response, request_id):
    expect(response, 200)
    if response.headers["content-type"].startswith("text/event-stream"):
        message, = [e.json() for e in EventSource(response).iter_sse() if e.data]
    else:
        message = response.json()
    reply = types.JSONRPCResponse.model_validate(message)
    if reply.id != request_id:
        raise AssertionError(f"unexpected MCP reply id {reply.id}")
    return reply.result


class Session:
    def __init__(self, http, path="/mcp"):
        self.http, self.path = http, path
        response = initialize(http, path)
        result = types.InitializeResult.model_validate(_result(response, 1))
        if result.serverInfo.name != "genoscope-mcp" or not result.capabilities.tools:
            raise AssertionError("missing Genoscope MCP tools capability")
        self.id = response.headers["mcp-session-id"]
        self.headers = {"Accept": "application/json, text/event-stream",
                        "Mcp-Session-Id": self.id, "MCP-Protocol-Version": result.protocolVersion}
        self.request_id = 1
        expect(http.post(path, headers=self.headers,
                         json={"jsonrpc": "2.0", "method": "notifications/initialized"}), 202)

    def request(self, method, params):
        self.request_id += 1
        response = self.http.post(self.path, headers=self.headers,
                                  json={"jsonrpc": "2.0", "id": self.request_id,
                                        "method": method, "params": params})
        return _result(response, self.request_id)

    def tools(self):
        return types.ListToolsResult.model_validate(self.request("tools/list", {})).tools

    def call(self, name, model, **kwargs):
        result = types.CallToolResult.model_validate(self.request(
            "tools/call", {"name": name, "arguments": kwargs}))
        if result.isError or result.structuredContent is None:
            raise AssertionError(f"{name}: missing structured MCP success payload")
        return model.model_validate(result.structuredContent["result"], strict=True)
