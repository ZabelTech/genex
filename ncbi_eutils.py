#!/usr/bin/env python3
"""Shared NCBI E-utilities HTTP scaffolding for the pipeline scripts
(rsid_to_pmid.py, pmid_metadata.py, pmc_fulltext.py): per-host rate limiting,
bounded retries with backoff, and request-parameter helpers honoring NCBI
etiquette. Stdlib only.

Single-threaded use is assumed (the throttle state is a plain module dict).
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RETRIES = 4  # attempts per HTTP call before giving up

# Per-host last-call timestamps for rate limiting.
_last_call: dict[str, float] = {}


def _throttle(host: str, min_interval: float) -> None:
    """Sleep so calls to `host` are spaced at least min_interval apart."""
    prev = _last_call.get(host)
    if prev is not None:
        wait = min_interval - (time.monotonic() - prev)
        if wait > 0:
            time.sleep(wait)
    _last_call[host] = time.monotonic()


def request(url: str, *, user_agent: str, min_interval: float,
            data: dict[str, str] | None = None, timeout: int = 120) -> bytes:
    """Fetch `url` and return the raw response body.

    GET unless `data` is given, in which case the data is urlencoded and POSTed.
    Calls to the same host are rate limited to `min_interval` seconds apart and
    retried with exponential backoff on HTTP 429/5xx and transient network
    errors; 4xx other than 429 are not retried. Raises the last error after
    exhausting retries."""
    host = urllib.parse.urlsplit(url).netloc
    body = urllib.parse.urlencode(data).encode("ascii") if data is not None else None
    headers = {"User-Agent": user_agent}
    if body is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    last_err: Exception | None = None
    for attempt in range(RETRIES):
        _throttle(host, min_interval)
        req = urllib.request.Request(
            url, data=body, method="POST" if body is not None else "GET",
            headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as e:
            last_err = e
            if e.code != 429 and e.code < 500:
                raise  # 400/404 etc. — not transient
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last_err = e
        if attempt < RETRIES - 1:
            time.sleep(2 ** attempt)  # 1s, 2s, 4s
    assert last_err is not None
    raise last_err


def get_json(url: str, *, user_agent: str, min_interval: float) -> dict:
    """request() the URL (GET) and parse the body as JSON."""
    return json.loads(request(url, user_agent=user_agent, min_interval=min_interval))


def etiquette_params(tool: str, email: str | None,
                     api_key: str | None) -> dict[str, str]:
    """NCBI request params that identify the caller (and, with an api_key, raise
    the rate limit). Suitable to merge into a query/POST dict."""
    params = {"tool": tool}
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key
    return params


def rate_interval(api_key: str | None) -> float:
    """Minimum seconds between eutils calls: ~3/s without a key, ~10/s with one."""
    return 0.11 if api_key else 0.34
