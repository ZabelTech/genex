"""Read-only schema predicates for builders and request handlers."""

import sqlite3


def has_table(conn: sqlite3.Connection, name: str) -> bool:
    """Check for a table with either tuple or named rows."""
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                        "AND name=?", (name,)).fetchone() is not None


def has_columns(conn: sqlite3.Connection, table: str, *cols: str) -> bool:
    """Check a known schema table for all requested columns using named rows."""
    have = {r["name"] for r in conn.execute(f"PRAGMA table_info({table})")}
    return bool(have) and all(c in have for c in cols)


def row_dict(row: sqlite3.Row) -> dict[str, object]:
    return {k: row[k] for k in row.keys()}
