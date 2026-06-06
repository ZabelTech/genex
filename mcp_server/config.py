"""Runtime config + read-only SQLite access. Every source is OPTIONAL — a missing
file raises NotFound at the accessor, which tools convert to a structured error.

Paths are resolved **per call** (lazily), so a new upload (GENOME_DB) or a changed
env var is picked up without restarting the process."""

from __future__ import annotations

import glob
import os
import sqlite3
from pathlib import Path

from .errors import NotFound

SCRIPT_DIR = Path(__file__).resolve().parent.parent  # repo root (mcp_server/ lives under it)


def _newest_result() -> str | None:
    cands = glob.glob(str(SCRIPT_DIR / "uploads" / "*" / "result.sqlite"))
    return max(cands, key=os.path.getmtime) if cands else None


def genome_db_path() -> str | None:
    """The user's genome: $GENOME_DB, else the most recent webapp run's
    result.sqlite (referenced in place — mcp.spec.md §7)."""
    return os.environ.get("GENOME_DB") or _newest_result()


def snpedia_db_path() -> str:
    return os.environ.get("SNPEDIA_DB") or str(SCRIPT_DIR / "data" / "snpedia.db")


def pubmed_db_path() -> str:
    return os.environ.get("PUBMED_DB") or str(SCRIPT_DIR / "data" / "pubmed.sqlite")


def manifest_db_path() -> str | None:
    """The full-text manifest (pmid -> download status) for `search_literature`'s
    full-text restriction: $FULLTEXT_MANIFEST, else the genome run's sibling
    `fulltext/manifest.sqlite`. None if neither is resolvable."""
    p = os.environ.get("FULLTEXT_MANIFEST")
    if p:
        return p
    g = genome_db_path()
    return os.path.join(os.path.dirname(g), "fulltext", "manifest.sqlite") if g else None


def liftover_chain_path() -> str:
    """UCSC GRCh38->GRCh37 chain for query_variant's build= path (mcp.spec.md §8).
    Optional — only read when a GRCh38 coordinate is queried."""
    return (os.environ.get("LIFTOVER_CHAIN")
            or str(SCRIPT_DIR / "ref" / "hg38ToHg19.over.chain.gz"))


# ─── OAuth / auth gate (public-mcp-auth.spec.md) ────────────────────────────
_FALSEY = {"0", "false", "no", "off"}


def require_auth() -> bool:
    """Whether the HTTP MCP surface requires OAuth (public-mcp-auth.spec.md §2).

    **Fail-closed: default True.** Required unless $GENOSCOPE_REQUIRE_AUTH is set to an
    explicit falsey value (`0`/`false`/`no`/`off`); unset or empty -> required. The
    bypass is the deliberate, named opt-out for the local single-user context — the
    secure mode needs no configuration. No source-IP/peer reasoning anywhere, so there
    is no spoofable signal in this decision."""
    v = os.environ.get("GENOSCOPE_REQUIRE_AUTH")
    return True if v is None else v.strip().lower() not in _FALSEY


def oauth_issuer() -> str | None:
    """The OAuth authorization server (WorkOS AuthKit) issuer URL — advertised in the
    protected-resource metadata and checked as the JWT `iss`. $GENOSCOPE_OAUTH_ISSUER."""
    return os.environ.get("GENOSCOPE_OAUTH_ISSUER")


def oauth_jwks_url() -> str | None:
    """The IdP JWKS endpoint the token signatures are verified against.
    $GENOSCOPE_OAUTH_JWKS_URL."""
    return os.environ.get("GENOSCOPE_OAUTH_JWKS_URL")


def oauth_resource_url() -> str | None:
    """This resource server's public URL (the `/mcp` endpoint) — the JWT `aud` and the
    resource named in the protected-resource metadata (RFC 8707/9728).
    $GENOSCOPE_OAUTH_RESOURCE."""
    return os.environ.get("GENOSCOPE_OAUTH_RESOURCE")


def allowed_subjects() -> set[str]:
    """The single-subject allowlist (public-mcp-auth.spec.md §2 step 3): the token
    `sub`(s) permitted to reach the genome. Comma-separated $GENOSCOPE_ALLOWED_SUBJECTS.
    Empty -> nobody passes the gate (authentication alone is never authorization)."""
    raw = os.environ.get("GENOSCOPE_ALLOWED_SUBJECTS", "")
    return {s.strip() for s in raw.split(",") if s.strip()}


def max_response_chars() -> int:
    """Ceiling on a tool response's serialized JSON length (response-size-limit
    spec). $GENOSCOPE_MAX_RESPONSE_CHARS, else 50_000. Resolved per call so a test or
    operator can retune it without a restart. A non-integer value degrades to the
    default rather than crashing the tool edge."""
    v = os.environ.get("GENOSCOPE_MAX_RESPONSE_CHARS")
    try:
        return int(v) if v else 50_000
    except ValueError:
        return 50_000


_RESOLVE = {"genome": genome_db_path, "snpedia": snpedia_db_path, "pubmed": pubmed_db_path}
_ENV = {"genome": "GENOME_DB", "snpedia": "SNPEDIA_DB", "pubmed": "PUBMED_DB"}


def connect_ro(label: str) -> sqlite3.Connection:
    """Open a read-only connection to the data source named by `label`
    ('genome'|'snpedia'|'pubmed'), resolving its path now. Caller closes.
    check_same_thread=False so it can be used from an asyncio.to_thread worker."""
    path = _RESOLVE[label]()
    if not path or not os.path.exists(path):
        raise NotFound(f"{label} data is not available on this server",
                       entity=label,
                       suggestion=f"set ${_ENV[label]} to a valid path")
    conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True, check_same_thread=False)
    conn.row_factory = sqlite3.Row
    return conn
