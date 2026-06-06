#!/usr/bin/env python3
"""Materialize `evidence_tier` + `retracted` onto `articles` from `raw_xml`.

The intrinsic (a-priori) half of evidence-quality scoring — derived purely from
each paper's `<PublicationTypeList>` (no network, no re-download; `raw_xml` is
100%-present). Two derived columns:

    evidence_tier INTEGER  -- 1..4 (4 = synthesized/actionable; 1 = no signal)
    retracted     INTEGER  -- 0/1  (Retracted Publication = a hard filter)

The parse+tier logic (`tier_and_retracted`) is one shared function: invoked
standalone here to backfill the existing corpus, and called from
`pmid_metadata.py`'s upsert so fresh downloads populate the columns incrementally
(evidence-tier.spec.md, Design §1). Idempotent — re-running rebuilds both columns
over every row.

  build_pubtypes.py                       # default data/pubmed.sqlite
  build_pubtypes.py -o data/pubmed.sqlite

Stdlib only.
"""

from __future__ import annotations

import argparse
import os
import sqlite3
import sys
import xml.etree.ElementTree as ET

# Fixed {PublicationType string -> tier} map (evidence-tier.spec.md, Design §2).
# A paper carrying several types takes the MAX tier. Any type not listed here —
# Journal Article, the Research Support family, English Abstract, Comment, Case
# Reports, Editorial, Letter, News — falls through to tier 1 (no qualifying
# signal); so does a paper with no <PublicationType> at all. NULL is never written.
TIER_MAP: dict[str, int] = {
    # tier 4 — synthesized / actionable
    "Meta-Analysis": 4,
    "Systematic Review": 4,
    "Practice Guideline": 4,
    # tier 3 — primary controlled / comparative
    "Randomized Controlled Trial": 3,
    "Controlled Clinical Trial": 3,
    "Clinical Trial": 3,
    "Clinical Trial, Phase I": 3,
    "Clinical Trial, Phase II": 3,
    "Clinical Trial, Phase III": 3,
    "Clinical Trial, Phase IV": 3,
    "Multicenter Study": 3,
    "Observational Study": 3,
    "Comparative Study": 3,
    "Validation Study": 3,
    # tier 2 — expert synthesis (non-systematic)
    "Review": 2,
    "Guideline": 2,
    "Consensus Development Conference": 2,
}

RETRACTED_TYPE = "Retracted Publication"


def _pub_types(raw_xml: str) -> list[str]:
    """The <PublicationType> strings for one article's re-serialized `raw_xml`,
    using the same parse idiom as pmid_metadata.py (line 144). Empty list on
    unparseable XML — a malformed row degrades to tier 1, never a crash."""
    try:
        article = ET.fromstring(raw_xml)
    except ET.ParseError:
        return []
    out = []
    for e in article.findall(".//PublicationTypeList/PublicationType"):
        s = "".join(e.itertext()).strip()
        if s:
            out.append(s)
    return out


def tier_and_retracted(pub_types: list[str]) -> tuple[int, int]:
    """Map a paper's publication-type list to (evidence_tier, retracted).

    Shared by this builder and pmid_metadata.py. tier = max over the listed types
    (default 1 — "no qualifying signal", never NULL); retracted = 1 iff the list
    carries `Retracted Publication` (orthogonal to the tier: a retracted
    meta-analysis is tier=4, retracted=1)."""
    tier = max((TIER_MAP.get(p, 1) for p in pub_types), default=1)
    retracted = 1 if RETRACTED_TYPE in pub_types else 0
    return tier, retracted


def _add_columns(conn: sqlite3.Connection) -> None:
    """Idempotently ensure the two derived columns exist on `articles`."""
    existing = {r[1] for r in conn.execute("PRAGMA table_info(articles)")}
    if "evidence_tier" not in existing:
        conn.execute("ALTER TABLE articles ADD COLUMN evidence_tier INTEGER")
    if "retracted" not in existing:
        conn.execute("ALTER TABLE articles ADD COLUMN retracted INTEGER")


def build(db_path: str) -> tuple[dict[int, int], int]:
    """(Re)compute evidence_tier + retracted for every `articles` row from its
    `raw_xml`. Returns (tier_counts, retracted_count) for reporting. Idempotent."""
    conn = sqlite3.connect(db_path)
    try:
        _add_columns(conn)
        tier_counts: dict[int, int] = {1: 0, 2: 0, 3: 0, 4: 0}
        retracted_count = 0
        updates = []
        for pmid, raw_xml in conn.execute("SELECT pmid, raw_xml FROM articles"):
            tier, retracted = tier_and_retracted(_pub_types(raw_xml or ""))
            tier_counts[tier] = tier_counts.get(tier, 0) + 1
            retracted_count += retracted
            updates.append((tier, retracted, pmid))
            if len(updates) >= 5000:
                conn.executemany("UPDATE articles SET evidence_tier=?, retracted=? "
                                 "WHERE pmid=?", updates)
                updates.clear()
        if updates:
            conn.executemany("UPDATE articles SET evidence_tier=?, retracted=? "
                             "WHERE pmid=?", updates)
        conn.commit()
        return tier_counts, retracted_count
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Materialize evidence_tier + retracted onto articles from raw_xml.")
    ap.add_argument("-o", "--output", default="data/pubmed.sqlite", metavar="PATH",
                    help="SQLite database to update (default: data/pubmed.sqlite)")
    args = ap.parse_args(argv)
    if not os.path.exists(args.output):
        print(f"ERROR: not found: {args.output}", file=sys.stderr)
        return 1
    tier_counts, retracted = build(args.output)
    total = sum(tier_counts.values())
    print(f"Done: {total:,} articles tiered in {args.output}", file=sys.stderr)
    for t in sorted(tier_counts):
        print(f"  tier {t}: {tier_counts[t]:,}", file=sys.stderr)
    print(f"  retracted: {retracted:,}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
