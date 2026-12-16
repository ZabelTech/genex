"""Shared chromosome keys and coverage provenance for builders and read-only tools."""
from __future__ import annotations

from pathlib import Path


def chrom_key(chrom) -> str:
    """Canonical key for lookups. Keep the original label on returned records."""
    name = str(chrom)
    if name[:3].lower() == "chr":
        name = name[3:]
    if name.upper() in ("MT", "M"):
        return "MT"
    return name.upper() if name.upper() in ("X", "Y") else name


def chrom_aliases(chrom) -> tuple[str, ...]:
    key = chrom_key(chrom)
    if key == "MT":
        return ("MT", "M", "chrM", "chrMT")
    return (key, f"chr{key}")


def coverage_source(conn) -> str:
    """Older uploads kept the estimated BED beside the database without a stamp."""
    if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                    ("callable_regions_meta",)).fetchone():
        row = conn.execute("SELECT value FROM callable_regions_meta WHERE key='source'").fetchone()
        if row:
            return row[0]
    db = conn.execute("PRAGMA database_list").fetchone()
    # Only result.sqlite owns this sidecar. Other databases may share its directory.
    if (db and db[2] and Path(db[2]).name == "result.sqlite"
            and Path(db[2]).with_name("callable.estimated.bed").is_file()):
        return "estimated"
    return "legacy"
