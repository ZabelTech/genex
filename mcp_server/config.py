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
