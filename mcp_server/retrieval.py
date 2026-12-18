"""Shared keyword parsing, evidence labels and PubMed corpus access."""

import re
import sqlite3
from collections.abc import Iterable, Iterator, Mapping
from contextlib import closing, contextmanager

from . import config
from .errors import GenoscopeError
from .sqlite_checks import has_columns, has_table

# The relevance-ranking evaluation weights title hits above abstract hits.
BM25_TITLE_W = 10.0
BM25_ABSTRACT_W = 1.0

TIER_LABEL: dict[int, str] = {
    4: "a meta-analysis, systematic review or guideline",
    3: "a controlled or comparative study",
    2: "a review or case report",
    1: "an untyped paper",
}


def norm_pmid(value: object) -> str | None:
    """Return the digits of a PMID, accepting bare digits or a PMID prefix."""
    match = re.fullmatch(r"(?:pmid\s*:?\s*)?([0-9]+)", str(value).strip(), re.I | re.ASCII)
    return match.group(1) if match else None


def terms(value: object) -> list[str]:
    """Normalize keyword items to nonempty strings with surrounding space stripped."""
    if value is None:
        return []
    items = value if isinstance(value, (list, tuple)) else [value]
    return [item for item in (str(raw).strip() for raw in items) if item]


def fts_phrases(item: str) -> list[str]:
    """Quote each token for FTS5, keeping an explicit quoted phrase together."""
    tokens: list[str] = []
    buffer: list[str] = []
    in_quote = False
    for char in item:
        if char == '"':
            in_quote = not in_quote
            if not in_quote:
                tokens.append("".join(buffer))
                buffer = []
        elif char.isspace() and not in_quote:
            if buffer:
                tokens.append("".join(buffer))
                buffer = []
        else:
            buffer.append(char)
    if buffer:
        tokens.append("".join(buffer))
    return ['"' + token.replace('"', '""') + '"' for token in tokens if token.strip()]


def fts_query(text: object) -> str | None:
    """Build an FTS5 MATCH expression with AND within items and OR across items."""
    groups = []
    for item in terms(text):
        phrases = fts_phrases(item)
        if phrases:
            groups.append("(" + " ".join(phrases) + ")")
    return " OR ".join(groups) or None


def qdisplay(value: object) -> str:
    """Join keyword items with readable OR separators for output models."""
    return " OR ".join(terms(value))


def reformulate_suggestion(value: object) -> str:
    """Prompt the client to retry an empty result with clinical MeSH vocabulary."""
    query = qdisplay(value) or "your query"
    return (f"No matches for '{query}'. This corpus indexes formal biomedical (MeSH) "
            "vocabulary — reformulate lay terms to their clinical name (e.g. 'heart "
            "attack' -> 'myocardial infarction', 'sugar diabetes' -> 'type 2 diabetes') "
            "and retry; the genome://mesh resource lists the vocabulary.")


def like_or(terms: Iterable[str], *columns: str) -> tuple[str, list[str]]:
    """Build a parameterized substring match across nonempty terms and SQL columns."""
    groups = []
    params = []
    for term in terms:
        groups.append("(" + " OR ".join(f"{column} LIKE ?" for column in columns) + ")")
        params += [f"%{term}%"] * len(columns)
    return "(" + " OR ".join(groups) + ")", params


@contextmanager
def pubmed() -> Iterator[sqlite3.Connection]:
    """Open the read-only PubMed corpus after validating its evidence schema."""
    with closing(config.connect_ro("pubmed")) as connection:
        if (not has_columns(connection, "articles", "evidence_tier", "retracted")
                or (has_table(connection, "mesh") and not has_columns(connection, "mesh", "ui"))):
            raise GenoscopeError("incompatible PubMed corpus schema", entity="pubmed",
                                 suggestion="rebuild the corpus with pmid_metadata.py")
        yield connection


def row_retracted(row: sqlite3.Row | Mapping[str, object]) -> bool | None:
    """Return the retraction flag or None for unknown status."""
    return None if row["retracted"] is None else bool(row["retracted"])


def tier_label(tier: object) -> str | None:
    """Return the evidence label for an integer tier from 1 through 4."""
    return TIER_LABEL.get(tier) if isinstance(tier, int) else None
