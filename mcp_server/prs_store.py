"""Shared storage rules for PRS precomputes and reference distributions."""

import sqlite3
from contextlib import closing
from pathlib import Path

from . import config, scoring

# Genome-only coverage changes must refresh raw scores without changing panel scoring.
COVERAGE_VERSION: int = 1

# An incomplete table cannot support reference sensitivity checks or floating-point ties.
PRECOMPUTED_SQL: str = (
    "SELECT score_id,raw_score,variants_used,variants_mapped,palindromic,ref_frac,abs_sum "
    "FROM prs_precomputed WHERE catalog_sig=?"
)


def precompute_sig(prs_path: str) -> str:
    """Signature for the catalog, shared scoring and genome coverage logic."""
    return f"{config.catalog_sig(prs_path)}:v{scoring.SCORING_VERSION}:coverage{COVERAGE_VERSION}"


def freq_expr(conn: sqlite3.Connection) -> str:
    """Prefer the catalog frequency, with the panel frequency as a fallback if available."""
    columns = {row[1] for row in conn.execute("PRAGMA table_info(prs_models)")}
    return ("COALESCE(effect_allele_freq, panel_eaf)" if "panel_eaf" in columns
            else "effect_allele_freq")


def distributions_current(conn: sqlite3.Connection) -> bool:
    """Check whether the panel was scored under the current shared scoring version."""
    try:
        row = conn.execute(
            "SELECT value FROM prs_meta WHERE key='distributions_version'").fetchone()
    except sqlite3.OperationalError:  # Older catalogs can lack this metadata.
        return False
    return row is not None and row[0] == str(scoring.SCORING_VERSION)


def precompute_fresh(genome_path: str, prs_path: str) -> bool:
    """Check that the genome has current precomputed rows for every catalog score."""
    try:
        sig = precompute_sig(prs_path)
        genome_uri = Path(genome_path).resolve().as_uri() + "?mode=ro"
        prs_uri = Path(prs_path).resolve().as_uri() + "?mode=ro"
        with (
            closing(sqlite3.connect(genome_uri, uri=True)) as genome,
            closing(sqlite3.connect(prs_uri, uri=True)) as prs,
        ):
            have = {row[0] for row in genome.execute(PRECOMPUTED_SQL, (sig,))}
            want = {row[0] for row in prs.execute("SELECT score_id FROM prs_scores")}
        return want <= have and sig == precompute_sig(prs_path)
    except (OSError, sqlite3.Error):  # Missing precompute or a file being replaced.
        return False
