"""Identity evidence shared by genome readers, summary builders and enrichment."""
from __future__ import annotations

import re
import sqlite3
from collections.abc import Iterable
from urllib.parse import unquote

BUNDLE_HEADER = "##GenoscopeDbSnpBundle="
SOURCE = "dbSNP"
SUBMITTED_TAG = "GENOSCOPE_ID="
VALID_ID = "rsid GLOB 'rs[1-9]*' AND substr(rsid, 3) NOT GLOB '*[^0-9]*'"
MATCHED = f"rsid_status='matched' AND {VALID_ID}"
# The parser emits one primary identifier and, rarely, additional catalog IDs.
# The separate index avoids duplicating a call when several IDs name one allele.
ALIAS_DDL = """
CREATE TABLE variant_aliases (
    rsid TEXT NOT NULL, variant_id INTEGER NOT NULL REFERENCES variants(id),
    PRIMARY KEY (rsid, variant_id)
) WITHOUT ROWID;
"""


def annotation_bundle(header: Iterable[str]) -> str:
    """Only call for the output of the worker's own annotator."""
    values = [line.removeprefix(BUNDLE_HEADER).strip() for line in header
              if line.startswith(BUNDLE_HEADER)]
    if len(values) != 1 or not re.fullmatch("[0-9a-f]{64}", values[0]):
        raise ValueError("Missing or ambiguous annotation bundle version")
    return values[0]


def identifiers(vid: str, info: str, bundle: str | None) -> tuple[str | None, list[str], str]:
    """Return original ID, ordered unique catalog rsIDs and row status."""
    if not bundle:
        return None if vid == "." else vid, [], "unverified"
    submitted = next((unquote(field.removeprefix(SUBMITTED_TAG)) for field in info.split(";")
                      if field.startswith(SUBMITTED_TAG)), None)
    matches = list(dict.fromkeys(token for token in vid.split(";")
                                 if re.fullmatch(r"rs[1-9][0-9]*", token)))
    return submitted, matches, "matched" if matches else "unmatched"


def catalog_bundle(db: sqlite3.Connection) -> str | None:
    """An old ID column or a metadata stamp alone cannot certify a match."""
    cols = {r[1] for r in db.execute("PRAGMA main.table_info(variants)")}
    if not {"submitted_id", "rsid_status"} <= cols:
        return None
    aliases = {r[1] for r in db.execute("PRAGMA main.table_info(variant_aliases)")}
    if not {"rsid", "variant_id"} <= aliases:
        return None
    if not db.execute("PRAGMA main.table_info(meta)").fetchone():
        return None
    rows = db.execute("SELECT key,value FROM main.meta WHERE key IN "
                      "('rsid_source','rsid_bundle')").fetchall()
    meta = dict(rows)
    version = meta.get("rsid_bundle")
    if (len(rows) == 2 and meta.get("rsid_source") == SOURCE
            and isinstance(version, str) and re.fullmatch("[0-9a-f]{64}", version)):
        return version
    return None


def prepare_reads(db: sqlite3.Connection) -> None:
    """Shadow legacy IDs for every serving query, including region resources.

    No writes to the genome file. Preserve rowid for bounded summary checks.
    """
    if catalog_bundle(db):
        fields = (f"CASE WHEN {MATCHED} THEN rsid END AS rsid, submitted_id, "
                  f"CASE WHEN {MATCHED} THEN 'matched' WHEN rsid_status='unmatched' "
                  "THEN 'unmatched' ELSE 'unverified' END AS rsid_status")
    else:
        cols = {r[1] for r in db.execute("PRAGMA main.table_info(variants)")}
        original = "coalesce(submitted_id, rsid)" if "submitted_id" in cols else "rsid"
        fields = f"NULL AS rsid, {original} AS submitted_id, 'unverified' AS rsid_status"
    db.execute(f"CREATE TEMP VIEW variants AS SELECT rowid AS rowid, id, chrom, pos, {fields}, "
               "ref, alt, qual, filter, gt, dp, gq, info FROM main.variants")


def matched_ids(db: sqlite3.Connection) -> str:
    """Indexed primary and secondary IDs, never a scan of submitted tokens."""
    if not catalog_bundle(db):
        return "SELECT NULL AS variant_id, NULL AS rsid WHERE 0"
    return ("SELECT rowid AS variant_id, rsid FROM main.variants "
            f"WHERE {MATCHED} "
            "UNION ALL SELECT a.variant_id, a.rsid "
            f"FROM (SELECT * FROM main.variant_aliases WHERE {VALID_ID}) a "
            f"JOIN (SELECT rowid FROM main.variants WHERE {MATCHED}) v ON v.rowid=a.variant_id")
